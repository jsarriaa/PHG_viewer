#!/usr/bin/env python3
"""Checks that the public assemblies in viewer_config.yaml are the ones each graph was built from.

  python3 check_sequences.py [--graph Pan76_mmap_pro] [--n 1] [--data data]

For each genome with an accession, takes n random blocks of the built data (300 bp to 10 kb), fetches them from
NCBI as the viewer does and compares their MD5 with the hapID. Run it after `make build` when a graph or an
`assemblies` entry is new. Haplotypes made of joined regions are skipped (PHG hashes them in another way).
At most 3 requests per second (the NCBI limit): 76 genomes take about 40 s.
"""
import argparse
import gzip
import hashlib
import json
import os
import random
import sys
import time
import urllib.error
import urllib.request
from collections import defaultdict

NCBI = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={}&rettype=fasta&retmode=text"
        "&seq_start={}&seq_stop={}&tool=barleygraph_phg_viewer")
COMPLEMENT = str.maketrans("ACGTRYKMBVDH", "TGCAYRMKVBHD")


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def fetch(acc, start, end):
    err = None
    for attempt in range(4):
        time.sleep(0.4 + attempt)
        try:
            with urllib.request.urlopen(NCBI.format(acc, start, end), timeout=60) as r:
                text = r.read().decode()
            if text.startswith(">"):
                return "".join(text.split("\n")[1:]).upper()
            err = text[:80]
        except (urllib.error.URLError, TimeoutError) as e:
            err = e
    raise RuntimeError(f"{acc}:{start}-{end}: {err}")


def random_blocks(data_dir, graph, rng):
    """{genome: [(chrom, start, end, strand, hapID)]} of a random tile of every chromosome."""
    out = defaultdict(list)
    for c in graph["chromosomes"]:
        t = rng.randrange(c["n_tiles"])
        base = os.path.join(data_dir, graph["id"], c["name"])
        tile, h = load(f"{base}/t{t:03d}.json.gz"), load(f"{base}/h{t:03d}.json.gz")
        for segs, hashes, coords in zip(tile["segs"], h["hash"], h["coords"]):
            for seg, key, cc in zip(segs, hashes, coords):
                strands = seg[2] if len(seg) > 2 and seg[2] else "+" * len(seg[1])
                for i, strand, x in zip(seg[1], strands, cc):
                    if x and len(x) < 4 and 300 <= x[1] - x[0] < 10000:
                        out[graph["samples"][i]].append((x[2] if len(x) > 2 else c["name"], x[0], x[1], strand, key))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--graph", action="append")
    ap.add_argument("--n", type=int, default=1, help="blocks per genome")
    ap.add_argument("--data", default="data")
    ap.add_argument("--seed", type=int, help="to repeat a run")
    args = ap.parse_args()
    rng = random.Random(args.seed)
    with open(os.path.join(args.data, "manifest.json")) as f:
        graphs = json.load(f)["graphs"]
    n_bad = 0
    for g in graphs:
        if args.graph and g["id"] not in args.graph:
            continue
        if not g.get("accessions"):
            print(f"{g['id']}: no public assemblies, no FASTA buttons")
            continue
        blocks = random_blocks(args.data, g, rng)
        ok, bad = 0, []
        for genome, by_chrom in g["accessions"].items():
            cand = blocks.get(genome, [])
            for chrom, start, end, strand, key in rng.sample(cand, min(args.n, len(cand))):
                acc = chrom.split("|")[2] if chrom.startswith("ENA|") else by_chrom.get(chrom)
                try:
                    seq = fetch(acc, start, end)
                    if strand == "-":
                        seq = seq.translate(COMPLEMENT)[::-1]
                    same = hashlib.md5(seq.encode()).hexdigest() == key
                    why = "sequence differs from the hapID: another assembly version?"
                except RuntimeError as e:
                    same, why = False, str(e)
                if same:
                    ok += 1
                else:
                    bad.append(f"  {genome} {chrom}:{start}-{end}({strand}) {acc}: {why}")
        print(f"{g['id']}: {ok} of {ok + len(bad)} blocks match their hapID ({len(g['accessions'])} of {len(g['samples'])} genomes with accession)")
        print("\n".join(bad) + ("\n" if bad else ""), end="", flush=True)
        n_bad += len(bad)
    sys.exit(1 if n_bad else 0)


if __name__ == "__main__":
    main()
