#!/usr/bin/env python3
"""Builds the data files of the pangenome graph viewer from viewer_config.yaml.

For each graph and chromosome it writes, under settings.out_dir (default data/):
  <graph>/<chrom>/index.json.gz   block coordinates and tile list (loaded when a chromosome is opened)
  <graph>/<chrom>/t###.json.gz    tiles of blocks with segments, haplotype lengths and their precomputed layout
  <graph>/<chrom>/h###.json.gz    hapIDs and per-genome coordinates of the same blocks (loaded on demand)
  <graph>/genes.json.gz           merged gene index of the graph's annotation sources
and data/manifest.json, which lists graphs, chromosomes, annotation sources and provenance.

Usage:
  python3 build_viewer_data.py --config viewer_config.yaml [--graph Pan76] [--chrom chr1H]

Sources (graph.source.type):
  phg          hapIDranges.tsv + ref_ranges.bed (+ hvcf_files/*.h.bed for strands and per-genome coordinates)
  legacy_json  old viewer files ({samples, columns, segments, transitions}), for builds whose PHG outputs are gone
"""

import argparse
import bisect
import datetime
import glob
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict

import yaml

UNALIGNED = "~"          # key of the merged placeholder segment of a block
MIN_THICKNESS = 6        # layout constants, same as the viewer (js/render.js)
THICKNESS_PER_SAMPLE = 2.666
PIPE_GAP = 15
# haplotype made of several regions, in the ALT lines of an h.vcf (the regions are then quoted)
JOINED_RE = re.compile(r'##ALT=<ID=([^,>]+),.*?SampleName=([^,>]+),.*?Regions="([^"]+)".*?RefRange=([^:,>]+):(\d+)')


def log(msg):
    print(msg, file=sys.stderr, flush=True)


# ---------------------------------------------------------------- placeholders

def placeholder_hashes():
    """MD5 checksums of single-base sequences: PHG gives these 1-bp hapIDs to blocks AnchorWave could not align,
    so unrelated genomes with the same base share them."""
    return {hashlib.md5(b.encode()).hexdigest() for b in "ACGTNacgtn"}


PLACEHOLDERS = placeholder_hashes()


def clean_hash(h):
    return h.strip("<>")


# ---------------------------------------------------------------- loaders
# Both return, per chromosome, a dict:
#   samples: [names]; cols: [(start, end)] 1-based inclusive;
#   cells: per block, per sample, hash or None; strands: per block, string with one char per sample (+ - ?)
#   coords: per block, per sample, (chr, start, end[, regions]) or None   (only phg with beds)
#   lengths: {hapID: bp} of the whole graph                                   (only phg with beds)
#   anno: per block, [gene names] from the ranges file (non-intergenic)

def load_legacy_chrom(path):
    with gzip.open(path, "rt", encoding="utf-8") as f:
        d = json.load(f)
    samples = d["samples"]
    sidx = {s: i for i, s in enumerate(samples)}
    n = len(d["columns"])
    S = len(samples)
    cols, anno = [], []
    for c in d["columns"]:
        cols.append((int(c["start"]), int(c["end"])))
        names = [a.strip() for a in (c.get("anno") or "").split(",") if a.strip() and "intergenic" not in a.lower()]
        anno.append(names)
    cells = [[None] * S for _ in range(n)]
    strands = [["?"] * S for _ in range(n)]
    for seg in d["segments"]:
        col = seg["col"]
        h = clean_hash(seg["hash"])
        st = seg.get("strands") or {}
        for s in seg["samples"]:
            i = sidx[s]
            cells[col][i] = h
            strands[col][i] = st.get(s, "?")
    return {"samples": samples, "cols": cols, "cells": cells,
            "strands": ["".join(x) for x in strands], "coords": None, "anno": anno}


def load_ref_ranges(path):
    """ref_ranges.bed (0-based) -> {chrom: {start_1based: [gene names]}}"""
    out = defaultdict(dict)
    with open(path) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 4 or line.startswith("#"):
                continue
            names = [g for g in p[3].split(",") if g and "intergenic" not in g.lower()]
            out[p[0]][int(p[1]) + 1] = names
    return out


def load_hvcf_beds(bed_dir, chrom_filter=None):
    """*.h.bed -> {(genome, ref_chr, ref_start): (chr, start, end, strand)}, {hapID: length}.
    A genome with the same hapID in several blocks is only once in its bed, so the lengths go by hapID and are
    read for all the chromosomes."""
    beds = sorted(glob.glob(os.path.join(bed_dir, "*.h.bed")))
    out, lengths = {}, {}
    for bf in beds:
        with open(bf) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 9:
                    continue
                lengths[p[4]] = int(p[2]) - int(p[1]) + 1
                if chrom_filter and p[6] not in chrom_filter:
                    continue
                out[(p[5], p[6], int(p[7]))] = (p[0], int(p[1]), int(p[2]), p[3])
    log(f"  read {len(beds)} .h.bed files, {len(out):,} genome blocks")
    return out, lengths


def merge_regions(regions):
    """[(chr, from, to)] in haplotype order (from > to: reverse strand) -> the same with contiguous
    regions merged. PHG often writes one reverse region as its first base plus the rest."""
    out = []
    for chrom, b, e in regions:
        if out and out[-1][0] == chrom:
            _, pb, pe = out[-1]
            if pb >= pe and b >= e and b == pe - 1:
                out[-1] = (chrom, pb, e)
                continue
            if pb <= pe and b <= e and b == pe + 1:
                out[-1] = (chrom, pb, e)
                continue
        out.append((chrom, b, e))
    return out


def load_joined_haplotypes(hvcf_dir, chrom_filter=None):
    """Haplotypes made of several regions, from the ALT lines of *.h.vcf.gz (Regions="r1,r2,..."):
    {(genome, ref_chr, ref_start): (chr, start, end, strand, [[from, to], ...])}, {hapID: length}.
    hvcf2bed.py writes the reference coordinates for them in the .h.bed, so these replace the bed's."""
    out, lengths = {}, {}
    files = sorted(glob.glob(os.path.join(hvcf_dir, "*.h.vcf.gz")))
    for path in files:
        with gzip.open(path, "rt") as f:
            for line in f:
                if not line.startswith("##"):
                    break
                m = JOINED_RE.match(line) if 'Regions="' in line else None
                if not m:
                    continue
                key, genome, regions, ref_chr, ref_start = *m.groups()[:4], int(m.group(5))
                parts = []
                for r in regions.split(","):
                    c, se = r.rsplit(":", 1)
                    b, e = se.split("-")
                    parts.append((c, int(b), int(e)))
                parts = merge_regions(parts)
                lengths[key] = sum(abs(e - b) + 1 for _, b, e in parts)
                if (chrom_filter and ref_chr not in chrom_filter) or len({p[0] for p in parts}) != 1:
                    continue
                lo = min(min(b, e) for _, b, e in parts)
                hi = max(max(b, e) for _, b, e in parts)
                fwd = sum(e - b + 1 for _, b, e in parts if b <= e)
                rev = sum(b - e + 1 for _, b, e in parts if b > e)
                out[(genome, ref_chr, ref_start)] = (parts[0][0], lo, hi, "-" if rev > fwd else "+",
                                                     [[b, e] for _, b, e in parts])
    if files:
        log(f"  read {len(files)} .h.vcf.gz files, {len(out):,} haplotypes made of joined regions")
    return out, lengths


def iter_phg_chroms(src, reference, chrom_filter=None):
    """Streams hapIDranges.tsv one chromosome at a time."""
    ref_ranges = load_ref_ranges(src["ref_ranges"])
    beds, joined, lengths = None, {}, None
    if src.get("hvcf_bed_dir"):
        beds, lengths = load_hvcf_beds(src["hvcf_bed_dir"], chrom_filter)
        joined, joined_lengths = load_joined_haplotypes(src["hvcf_bed_dir"], chrom_filter)
        lengths.update(joined_lengths)          # the bed has the reference's length for these
    with open(src["hapidranges"]) as f:
        header = f.readline().rstrip("\n").split("\t")
        samples = header[3:]
        S = len(samples)
        cur, block = None, None

        def finish(chrom, b):
            return chrom, {"samples": samples, "cols": b["cols"], "cells": b["cells"],
                           "strands": b["strands"], "coords": b["coords"] if beds is not None else None,
                           "lengths": lengths, "anno": b["anno"]}

        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            chrom, start, end = p[0], int(p[1]), int(p[2])
            if chrom_filter and chrom not in chrom_filter:
                continue
            if chrom != cur:
                if cur is not None:
                    yield finish(cur, block)
                cur = chrom
                block = {"cols": [], "cells": [], "strands": [], "coords": [], "anno": []}
            row, strand, coords = [], [], []
            for i, v in enumerate(p[3:3 + S]):
                if v == "." or not v:
                    row.append(None); strand.append("?"); coords.append(None)
                    continue
                row.append(clean_hash(v))
                g = samples[i]
                if g == reference:
                    strand.append("+"); coords.append((chrom, start, end))
                elif beds is not None:
                    hit = joined.get((g, chrom, start)) or beds.get((g, chrom, start))
                    if hit:
                        strand.append(hit[3])
                        coords.append(hit[:3] + hit[4:])     # joined haplotypes carry their regions too
                    else:
                        strand.append("?"); coords.append(None)
                else:
                    strand.append("?"); coords.append(None)
            block["cols"].append((start, end))
            block["cells"].append(row)
            block["strands"].append("".join(strand))
            block["coords"].append(coords)
            block["anno"].append(ref_ranges.get(chrom, {}).get(start, []))
        if cur is not None:
            yield finish(cur, block)


# ---------------------------------------------------------------- segments, transitions, layout

PLACEHOLDER_MODES = ("drop", "merge", "keep")


def build_segments(chrom_data, placeholders="drop"):
    """Per block: ordered list of segments {key, samples[idx], strands}, as ranges2tubemap.py grouped them
    (insertion order of samples). 1-bp placeholder hapIDs are
      drop   removed: the genome counts as absent in that block (default)
      merge  grouped into one UNALIGNED segment per block
      keep   left as they are (previous viewer; layout parity tests)"""
    if placeholders not in PLACEHOLDER_MODES:
        raise SystemExit(f"settings.placeholders must be one of {PLACEHOLDER_MODES}, not {placeholders!r}")
    S = len(chrom_data["samples"])
    keys_by_col = []
    segs_by_col = []
    n_placeholder = 0
    for c, row in enumerate(chrom_data["cells"]):
        keys = [None] * S
        groups = {}
        for i, h in enumerate(row):
            if h is None:
                continue
            k = h
            if h in PLACEHOLDERS:
                n_placeholder += 1
                if placeholders == "drop":
                    continue
                if placeholders == "merge":
                    k = UNALIGNED
            keys[i] = k
            groups.setdefault(k, []).append(i)
        keys_by_col.append(keys)
        segs = []
        for k, samps in groups.items():
            segs.append({"key": k, "samples": samps,
                         "strands": "".join(chrom_data["strands"][c][i] for i in samps),
                         "placeholder": k == UNALIGNED or k in PLACEHOLDERS})
        segs_by_col.append(segs)
    return keys_by_col, segs_by_col, n_placeholder


def segment_lengths(chrom_data, segs_by_col):
    """Per block, the length (bp) of the haplotype of each segment as PHG has it, 0 if unknown."""
    lengths, coords = chrom_data["lengths"], chrom_data["coords"]
    out = []
    for c, segs in enumerate(segs_by_col):
        col = []
        for s in segs:
            x = coords[c][s["samples"][0]]              # for the reference genome, if it has no bed
            col.append(lengths.get(s["key"]) or (x[2] - x[1] + 1 if x else 0))
        out.append(col)
    return out


def transitions_into(keys_by_col, c):
    """Transitions from block c-1 to block c, grouped by (prev key, key) in sample order (as ranges2tubemap.py)."""
    groups = {}
    prev, cur = keys_by_col[c - 1], keys_by_col[c]
    for i in range(len(cur)):
        if prev[i] is not None and cur[i] is not None:
            groups.setdefault((prev[i], cur[i]), []).append(i)
    return groups


def compute_layout(keys_by_col, segs_by_col):
    """Port of computeChromosomeLayout() of the previous viewer (index.html v2.3): sets seg['y'].
    Kept operation by operation so the y positions are identical for the same segments."""
    prev_backbone_y = 0.0
    seg_by_key = []
    for c, segs in enumerate(segs_by_col):
        for s in segs:
            s["base_t"] = MIN_THICKNESS + ((len(s["samples"]) - 1) * THICKNESS_PER_SAMPLE)
        seg_by_key.append({s["key"]: s for s in segs})

    for c, segs in enumerate(segs_by_col):
        if not segs:
            continue
        if c == 0:
            segs.sort(key=lambda s: -len(s["samples"]))
            current_y = 0.0
            for s in segs:
                s["y"] = current_y + s["base_t"] / 2
                current_y += s["base_t"] + PIPE_GAP
            shift = current_y / 2
            for s in segs:
                s["y"] -= shift
            prev_backbone_y = segs[0]["y"]
            continue

        incoming = defaultdict(list)  # target key -> [(source key, n samples)] in transition order
        for (pk, ck), samps in transitions_into(keys_by_col, c).items():
            incoming[ck].append((pk, len(samps)))

        def best_source_y(key):
            inc = incoming.get(key)
            if not inc:
                return None
            best = inc[0]
            for t in inc[1:]:
                if t[1] > best[1]:
                    best = t
            src = seg_by_key[c - 1].get(best[0])
            return src.get("y") if src is not None else None

        for s in segs:
            y = best_source_y(s["key"])
            s["idealY"] = y if y is not None else prev_backbone_y
        segs.sort(key=lambda s: s["idealY"])

        current_y = 0.0
        for s in segs:
            s["y"] = current_y + s["base_t"] / 2
            current_y += s["base_t"] + PIPE_GAP

        heaviest = segs[0]
        for s in segs:
            if len(s["samples"]) > len(heaviest["samples"]):
                heaviest = s

        target_y = prev_backbone_y
        y = best_source_y(heaviest["key"])
        if y is not None:
            target_y = y
        shift = heaviest["y"] - target_y
        for s in segs:
            s["y"] -= shift
        prev_backbone_y = heaviest["y"]


# ---------------------------------------------------------------- annotation

def load_annotation(name, conf):
    """-> list of (gene, chrom, start, end, strand)"""
    out = []
    path = conf["path"]
    if conf["format"] == "tsv":
        with open(path) as f:
            for line in f:
                if not line.strip() or line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 4:
                    continue
                try:
                    start, end = int(p[2]), int(p[3])
                except ValueError:
                    continue
                strand = p[4] if len(p) > 4 and p[4] in "+-" else "."
                out.append((p[0], p[1].split("_")[0], start, end, strand))
    elif conf["format"] == "gff":
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt") as f:
            for line in f:
                if line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 9 or p[2] != "gene":
                    continue
                m = re.search(r"(?:^|;)ID=([^;]+)", p[8]) or re.search(r"(?:^|;)Name=([^;]+)", p[8])
                if m:
                    out.append((m.group(1), p[0], int(p[3]), int(p[4]), p[6] if p[6] in "+-" else "."))
    else:
        raise SystemExit(f"annotation {name}: unknown format {conf['format']}")
    log(f"  annotation {name}: {len(out):,} genes from {path}")
    return out


# ---------------------------------------------------------------- output

def write_json_gz(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    data = json.dumps(obj, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    if os.path.exists(path):             # unchanged content: keep the file, so git does not see a new version
        try:
            with gzip.open(path, "rb") as f:
                if f.read() == data:
                    return os.path.getsize(path)
        except (OSError, EOFError):
            pass
    with gzip.open(path, "wb", compresslevel=9) as f:
        f.write(data)
    return os.path.getsize(path)


def round_y(y):
    r = round(y, 2)
    return int(r) if r == int(r) else r


def build_chromosome(gid, chrom, chrom_data, settings, out_dir, reference):
    t0 = time.time()
    placeholders = settings.get("placeholders", "drop")
    tile_size = int(settings.get("tile_size", 1000))
    samples = chrom_data["samples"]
    S = len(samples)
    cols = chrom_data["cols"]
    n = len(cols)

    keys_by_col, segs_by_col, n_placeholder = build_segments(chrom_data, placeholders)
    compute_layout(keys_by_col, segs_by_col)
    lens = segment_lengths(chrom_data, segs_by_col) if chrom_data.get("lengths") else None

    # per block: segment index of every sample (after layout sort), for transitions and bridges in the viewer
    k_of = []
    for c, segs in enumerate(segs_by_col):
        m = {}
        for k, s in enumerate(segs):
            for i in s["samples"]:
                m[i] = k
        k_of.append(m)

    has_coords = chrom_data.get("coords") is not None
    cdir = os.path.join(out_dir, gid, chrom)
    sizes = []
    tiles = []
    last_seen = [None] * S           # (block, seg index) where each sample was last present
    n_segs = n_placements = n_bridges = 0
    for t, c0 in enumerate(range(0, n, tile_size)):
        c1 = min(n, c0 + tile_size) - 1
        entry = [list(x) if x else None for x in last_seen]
        tsegs, thash, tcoords = [], [], []
        gspan = [None] * S               # per genome: [min, max] of its coordinates on this chromosome in the tile
        ymin, ymax = float("inf"), float("-inf")
        for c in range(c0, c1 + 1):
            col_segs, col_hash, col_coords = [], [], []
            for s in segs_by_col[c]:
                rec = [round_y(s["y"]), s["samples"]]
                st = s["strands"]
                ph = 1 if s["placeholder"] else 0
                if ph or st != "+" * len(st):
                    rec.append(st if st != "+" * len(st) else 0)
                if ph:
                    rec.append(1)
                col_segs.append(rec)
                col_hash.append("" if s["key"] == UNALIGNED else s["key"])
                if has_coords:
                    cc = []
                    for i in s["samples"]:
                        x = chrom_data["coords"][c][i]
                        if x is None:
                            cc.append(0)
                        elif len(x) > 3:                      # joined regions: [start, end, chr, regions]
                            cc.append([x[1], x[2], x[0], x[3]])
                        elif x[0] == chrom:
                            cc.append([x[1], x[2]])
                        else:
                            cc.append([x[1], x[2], x[0]])
                        if x is not None and x[0].split("_")[0] == chrom.split("_")[0]:
                            g = gspan[i]
                            gspan[i] = [min(g[0], x[1]), max(g[1], x[2])] if g else [x[1], x[2]]
                    col_coords.append(cc)
                ymin = min(ymin, s["y"] - s["base_t"] / 2)
                ymax = max(ymax, s["y"] + s["base_t"] / 2)
                n_segs += 1
                n_placements += len(s["samples"])
            tsegs.append(col_segs)
            thash.append(col_hash)
            if has_coords:
                tcoords.append(col_coords)
            for i, k in k_of[c].items():
                if last_seen[i] is not None and last_seen[i][0] < c - 1:
                    n_bridges += 1
                last_seen[i] = (c, k)
        tile = {"c0": c0, "cols": [list(x) for x in cols[c0:c1 + 1]], "segs": tsegs, "entry": entry}
        if lens:
            tile["lens"] = lens[c0:c1 + 1]
        sizes.append(write_json_gz(os.path.join(cdir, f"t{t:03d}.json.gz"), tile))
        h = {"c0": c0, "hash": thash}
        if has_coords:
            h["coords"] = tcoords
        sizes.append(write_json_gz(os.path.join(cdir, f"h{t:03d}.json.gz"), h))
        if not isfinite(ymin):
            ymin = ymax = 0.0
        tinfo = {"c0": c0, "c1": c1, "start": cols[c0][0], "end": cols[c1][1],
                 "ymin": round_y(ymin), "ymax": round_y(ymax)}
        if has_coords:
            tinfo["gspan"] = [g if g else 0 for g in gspan]
        tiles.append(tinfo)

    index = {"graph": gid, "chrom": chrom, "starts": [c[0] for c in cols], "ends": [c[1] for c in cols],
             "tile_size": tile_size, "tiles": tiles, "has_coords": has_coords,
             "has_lengths": bool(lens)}
    sizes.append(write_json_gz(os.path.join(cdir, "index.json.gz"), index))

    # placements = genome blocks with a hapID, including dropped placeholders
    if placeholders == "drop":
        n_placements += n_placeholder
    stats = {"blocks": n, "segments": n_segs, "placements": n_placements,
             "placeholder_placements": n_placeholder, "placeholders": placeholders,
             "placeholder_pct": round(100 * n_placeholder / max(1, n_placements), 2),
             "bridges": n_bridges, "start": cols[0][0] if n else 0, "end": cols[-1][1] if n else 0}
    log(f"  {gid} {chrom}: {n:,} blocks, {n_segs:,} segments, placeholders ({placeholders}) {stats['placeholder_pct']}% of "
        f"{n_placements:,} placements, {n_bridges:,} gap bridges, {len(tiles)} tiles, "
        f"{sum(sizes) / 1e6:.1f} MB, {time.time() - t0:.0f}s")
    return {"name": chrom, "n_blocks": n, "n_tiles": len(tiles), "has_coords": has_coords,
            "start": stats["start"], "end": stats["end"], "stats": stats}, sizes


def isfinite(x):
    return x not in (float("inf"), float("-inf")) and x == x


def build_genes(gid, graph, annotations, block_names, chroms):
    """Merges the graph's annotation sources into one index, keeping genes on the graph's chromosomes;
    ranges-file genes absent from all sources are added from their block coordinates (source 'ranges')."""
    sources, genes, seen = [], [], set()
    chroms = set(chroms)
    n_out = 0
    for a in graph.get("annotations", []):
        if a not in annotations:
            raise SystemExit(f"graph {gid}: annotation {a} not defined")
        src_idx = len(sources)
        sources.append(a)
        for g in load_annotation(a, annotations[a]):
            seen.add(g[0])
            if g[1] not in chroms:
                n_out += 1
                continue
            genes.append([g[0], g[1], g[2], g[3], g[4], src_idx])
    if n_out:
        log(f"  {gid}: {n_out:,} genes on chromosomes not in the graph left out of the gene index")
    missing = [(name, chrom, s, e) for (name, chrom, s, e) in block_names if name not in seen]
    if missing:
        src_idx = len(sources)
        sources.append("ranges")
        dedup = {}
        for name, chrom, s, e in missing:
            if name not in dedup:
                dedup[name] = [name, chrom, s, e, ".", src_idx]
        genes.extend(dedup.values())
        log(f"  {gid}: {len(dedup):,} genes named in the ranges are missing from the annotation sources, "
            f"added from block coordinates (no strand)")
    genes.sort(key=lambda g: (g[1], g[2], g[0]))
    return {"sources": sources, "genes": genes}


def annotations_for_manifest(annotations):
    out = {}
    for name, a in annotations.items():
        out[name] = {k: a[k] for k in ("label", "color", "origin", "missing_note") if k in a}
        links = a.get("links") or ([a["link"]] if "link" in a else [])
        if links:
            out[name]["links"] = links
    out["ranges"] = {"label": "", "color": "primary"}     # genes only named in the ranges file: no label shown
    return out


def chromosome_accessions(assembly, cache, cache_path):
    """{chr1H: sequence accession} of an assembly (GCA_...), from ENA; kept in cache_path."""
    if assembly not in cache:
        url = f"https://www.ebi.ac.uk/ena/browser/api/xml/{assembly}"
        with urllib.request.urlopen(url, timeout=60) as r:
            root = ET.fromstring(r.read())
        names = {c.findtext("NAME"): c.get("accession") for c in root.iter("CHROMOSOME")}
        if not names:
            raise SystemExit(f"{assembly}: ENA lists no chromosomes ({url})")
        cache[assembly] = {n if n.lower().startswith("chr") else f"chr{n}": a for n, a in sorted(names.items())}
        with open(cache_path, "w") as f:
            f.write("{\n" + ",\n".join(f"{json.dumps(k)}: {json.dumps(v)}" for k, v in sorted(cache.items())) + "\n}\n")
        log(f"  {assembly}: {len(names)} chromosome accessions from ENA")
    return cache[assembly]


def assembly_set(conf, name):
    """The assemblies set `name` with the sets it uses (`use:`) merged in."""
    sets = conf.get("assemblies") or {}
    if name not in sets:
        raise SystemExit(f"assemblies set {name} not defined")
    own = dict(sets[name])
    base = own.pop("use", None)
    return {**(assembly_set(conf, base) if base else {}), **own}


def sequence_info(graph, samples, conf, repo_dir):
    """For the manifest: accessions {genome: {chrom: accession}} of the graph's public assemblies (null if
    the graph has none), and synonyms {other name: genome of this graph}."""
    synonyms = {}
    for names in conf.get("genome_synonyms") or []:
        here = [n for n in names if n in samples]
        if len(here) == 1:
            synonyms.update({n: here[0] for n in names if n != here[0]})
    if not graph.get("assemblies"):
        return {"accessions": None, "synonyms": synonyms}
    by_genome = assembly_set(conf, graph["assemblies"])
    cache_path = os.path.join(repo_dir, "sources", "assembly_accessions.json")
    cache = {}
    if os.path.exists(cache_path):
        with open(cache_path) as f:
            cache = json.load(f)
    accessions, missing = {}, []
    for s in samples:
        gca = by_genome.get(s) or next((by_genome[o] for o, here in synonyms.items() if here == s and o in by_genome), None)
        if gca:
            accessions[s] = chromosome_accessions(gca, cache, cache_path)
        else:
            missing.append(s)
    if missing:
        log(f"WARNING: {graph['id']}: no assembly accession (no FASTA button) for {', '.join(missing)}")
    return {"accessions": accessions, "synonyms": synonyms}


def viewer_settings(settings):
    """Settings the browser needs."""
    return {"tile_size": settings.get("tile_size", 1000), "preview_max_kb": settings.get("preview_max_kb", 10),
            "download_max_mb": settings.get("download_max_mb", 100)}


def refresh_manifest(manifest_path, conf, annotations, repo_dir):
    with open(manifest_path) as f:
        manifest = json.load(f)
    manifest["annotations"] = annotations_for_manifest(annotations)
    manifest.pop("sequence_service", None)
    built_tile_size = manifest.get("settings", {}).get("tile_size")
    manifest["settings"] = viewer_settings(conf.get("settings", {}))
    if built_tile_size:
        manifest["settings"]["tile_size"] = built_tile_size
    by_id = {g["id"]: g for g in conf["graphs"]}
    for g in manifest["graphs"]:
        c = by_id.get(g["id"])
        if c:
            g["label"] = c.get("label", g["id"])
            g["barleygraph"] = c.get("barleygraph")
            g.pop("aliases", None)   # replaced by the barleygraph code
            g["species"] = c.get("species", "")
            g["provenance"] = {k: str(v) for k, v in c.get("provenance", {}).items()}
            g["reference_paper"] = c.get("reference_paper")
            g["data_sources"] = c.get("data_sources", [])
            g.update(sequence_info(c, g["samples"], conf, repo_dir))
    manifest["build_id"] = datetime.datetime.now().strftime("%Y%m%d%H%M%S")
    with open(manifest_path, "w") as f:
        json.dump(manifest, f, indent=1, ensure_ascii=False)
    log(f"# refreshed annotations, links and provenance in {manifest_path}")


def remove_stale(out_dir, graphs):
    """Deletes data of graphs and chromosomes no longer in the manifest, so they are not published."""
    keep = {g["id"]: {c["name"] for c in g["chromosomes"]} for g in graphs}
    for gdir in sorted(os.listdir(out_dir)):
        path = os.path.join(out_dir, gdir)
        if not os.path.isdir(path):
            continue
        if gdir not in keep:
            shutil.rmtree(path)
            log(f"# removed {path} (graph no longer in the config)")
            continue
        for cdir in sorted(os.listdir(path)):
            cpath = os.path.join(path, cdir)
            if os.path.isdir(cpath) and cdir not in keep[gdir]:
                shutil.rmtree(cpath)
                log(f"# removed {cpath} (chromosome no longer in {gdir})")


def git_commit(repo_dir):
    try:
        return subprocess.run(["git", "-C", repo_dir, "rev-parse", "--short", "HEAD"],
                              capture_output=True, text=True, check=True).stdout.strip()
    except Exception:
        return "unknown"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="viewer_config.yaml")
    ap.add_argument("--graph", action="append", help="build only this graph (repeatable); others keep their data")
    ap.add_argument("--chrom", action="append", help="build only these chromosomes (testing; manifest not written)")
    ap.add_argument("--manifest-only", action="store_true",
                    help="only refresh annotation sources, links and provenance in data/manifest.json (no data rebuild)")
    ap.add_argument("--placeholders", choices=PLACEHOLDER_MODES,
                    help="override settings.placeholders: drop, merge or keep 1-bp placeholder hapIDs")
    args = ap.parse_args()

    repo_dir = os.path.dirname(os.path.abspath(args.config))
    with open(args.config) as f:
        conf = yaml.safe_load(f)
    settings = conf.get("settings", {})
    if args.placeholders:
        settings["placeholders"] = args.placeholders
    out_dir = os.path.join(repo_dir, settings.get("out_dir", "data"))
    annotations = conf.get("annotations", {})
    for a in annotations.values():
        if not os.path.isabs(a["path"]):
            a["path"] = os.path.join(repo_dir, a["path"])

    manifest_path = os.path.join(out_dir, "manifest.json")
    old = {}
    if os.path.exists(manifest_path):
        with open(manifest_path) as f:
            old = {g["id"]: g for g in json.load(f).get("graphs", [])}

    if args.manifest_only:
        refresh_manifest(manifest_path, conf, annotations, repo_dir)
        return

    warnings = []
    graphs_out = []
    all_sizes = {}
    for graph in conf["graphs"]:
        gid = graph["id"]
        if args.graph and gid not in args.graph:
            if gid in old:
                graphs_out.append(old[gid])
            else:
                warnings.append(f"{gid}: not built yet and not selected, left out of the manifest")
            continue
        log(f"# {gid}")
        src = graph["source"]
        reference = graph.get("reference")
        chroms_out, samples, block_names = [], None, []
        if src["type"] == "legacy_json":
            pattern = src["files"] if os.path.isabs(src["files"]) else os.path.join(repo_dir, src["files"])
            chrom_iter = ((ch, load_legacy_chrom(pattern.format(chrom=ch))) for ch in src["chromosomes"]
                          if not args.chrom or ch in args.chrom)
        elif src["type"] == "phg":
            chrom_iter = iter_phg_chroms(src, reference, set(args.chrom) if args.chrom else None)
        else:
            raise SystemExit(f"{gid}: unknown source type {src['type']}")

        for chrom, data in chrom_iter:
            if samples is None:
                samples = data["samples"]
                bad = [s for s in samples if not s.isprintable() or "\ufffd" in s]
                if bad:
                    warnings.append(f"{gid}: genome names with invalid characters: {bad!r}")
            for c, names in enumerate(data["anno"]):
                for name in names:
                    block_names.append((name, chrom, data["cols"][c][0], data["cols"][c][1]))
            info, sizes = build_chromosome(gid, chrom, data, settings, out_dir, reference)
            chroms_out.append(info)
            for s in sizes:
                all_sizes.setdefault(gid, []).append(s)
            del data

        genes = build_genes(gid, graph, annotations, block_names, [c["name"] for c in chroms_out])
        gsize = write_json_gz(os.path.join(out_dir, gid, "genes.json.gz"), genes)
        all_sizes.setdefault(gid, []).append(gsize)
        log(f"  {gid}: gene index {len(genes['genes']):,} genes, {gsize / 1e6:.1f} MB")

        tot = {k: sum(c["stats"][k] for c in chroms_out) for k in ("placements", "placeholder_placements")}
        graphs_out.append({
            "id": gid, "barleygraph": graph.get("barleygraph"),
            "label": graph.get("label", gid), "species": graph.get("species", ""),
            "reference": reference, "samples": samples,
            "chromosomes": [{k: v for k, v in c.items()} for c in chroms_out],
            "genes": f"{gid}/genes.json.gz",
            "gene_sources": genes["sources"],
            "provenance": {k: str(v) for k, v in graph.get("provenance", {}).items()},
            "reference_paper": graph.get("reference_paper"),
            "data_sources": graph.get("data_sources", []),
            **sequence_info(graph, samples, conf, repo_dir),
            "source_type": src["type"],
            "stats": {"placeholder_pct": round(100 * tot["placeholder_placements"] / max(1, tot["placements"]), 2)},
            "built": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
        })

    if args.chrom:
        log("# --chrom given: manifest not written")
    else:
        ann_out = annotations_for_manifest(annotations)
        commit = git_commit(repo_dir)
        manifest = {
            "build_id": datetime.datetime.now().strftime("%Y%m%d%H%M%S"),
            "built": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
            "builder_commit": commit,
            "settings": viewer_settings(settings),
            "annotations": ann_out,
            "graphs": graphs_out,
        }
        os.makedirs(out_dir, exist_ok=True)
        with open(manifest_path, "w") as f:
            json.dump(manifest, f, indent=1, ensure_ascii=False)
        remove_stale(out_dir, graphs_out)
        log(f"# wrote {manifest_path}")

    # size report
    warn_mb = settings.get("warn_file_mb", 50)
    max_mb = settings.get("max_file_mb", 95)
    total = 0
    for root, _, files in os.walk(out_dir):
        for fn in files:
            p = os.path.join(root, fn)
            sz = os.path.getsize(p)
            total += sz
            if sz > max_mb * 1e6:
                raise SystemExit(f"ERROR: {p} is {sz / 1e6:.1f} MB (> {max_mb} MB): lower tile_size")
            if sz > warn_mb * 1e6:
                warnings.append(f"{p} is {sz / 1e6:.1f} MB (> {warn_mb} MB)")
    largest = max((max(v) for v in all_sizes.values() if v), default=0)
    log(f"# data size: {total / 1e6:.1f} MB in {out_dir} (largest new file {largest / 1e6:.1f} MB)")
    if total > settings.get("warn_total_mb", 900) * 1e6:
        warnings.append(f"data total {total / 1e6:.0f} MB is close to the 1 GB GitHub Pages limit")
    for w in warnings:
        log(f"WARNING: {w}")


if __name__ == "__main__":
    main()
