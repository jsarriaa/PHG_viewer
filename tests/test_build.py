#!/usr/bin/env python3
"""Unit tests of build_viewer_data.py on a small synthetic PHG graph.

Run from the repository root:  python3 tests/test_build.py
(no test framework needed; pytest also finds the test_* functions).

Fixture: reference Ref and genomes G1-G3 on chr1, 5 blocks, tile size 2:
  block 1  all share h1
  block 2  G1 and G2 have different 1-bp placeholder hapIDs (A, C); Ref and G3 share h2
           (dropped by default, so G1 and G2 are bridged from block 1 to block 3)
  block 3  G3 absent (.)
  block 4  G3 back (gap bridge over block 3); G2 on the minus strand
  block 5  G1 absent; G2 placed on another chromosome of its own assembly
"""
import gzip
import hashlib
import json
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import build_viewer_data as bvd  # noqa: E402

A = hashlib.md5(b"A").hexdigest()
C = hashlib.md5(b"C").hexdigest()
H = {i: hashlib.md5(f"h{i}".encode()).hexdigest() for i in range(1, 10)}

BLOCKS = [  # start, end, Ref, G1, G2, G3
    (1, 100, H[1], H[1], H[1], H[1]),
    (101, 200, H[2], A, C, H[2]),
    (201, 300, H[3], H[3], H[4], None),
    (301, 400, H[5], H[5], H[6], H[5]),
    (401, 500, H[7], None, H[8], H[7]),
]
GENOMES = ["Ref", "G1", "G2", "G3"]


def write_fixture(d):
    with open(os.path.join(d, "hapIDranges.tsv"), "w") as f:
        f.write("chrom\tstart\tend\t" + "\t".join(GENOMES) + "\n")
        for b in BLOCKS:
            f.write("\t".join(["chr1", str(b[0]), str(b[1])] + [f"<{h}>" if h else "." for h in b[2:]]) + "\n")
    with open(os.path.join(d, "ref_ranges.bed"), "w") as f:
        for i, b in enumerate(BLOCKS):
            name = "geneA" if i == 3 else f"intergenic_{i}"
            f.write(f"chr1\t{b[0] - 1}\t{b[1]}\t{name}\t0\t.\n")
    beds = os.path.join(d, "beds")
    os.makedirs(beds)
    for g, off in (("G1", 1000), ("G2", 5000), ("G3", 9000)):
        with open(os.path.join(beds, f"{g}.h.bed"), "w") as f:
            for i, b in enumerate(BLOCKS):
                if b[2 + GENOMES.index(g)] is None:
                    continue
                chrom, strand = "chr1", "+"
                if g == "G2" and i == 3:
                    strand = "-"
                if g == "G2" and i == 4:
                    chrom = "chr3"
                f.write(f"{chrom}\t{off + b[0]}\t{off + b[1]}\t{strand}\tx\t{g}\tchr1\t{b[0]}\t{b[1]}\ty\n")
    with open(os.path.join(d, "genes.gff"), "w") as f:
        f.write("chr1\tsrc\tgene\t310\t390\t.\t-\t.\tID=geneA;Name=geneA\n")
        f.write("chr1\tsrc\tmRNA\t310\t390\t.\t-\t.\tID=geneA.1;Parent=geneA\n")


def build(placeholders="drop"):
    d = tempfile.mkdtemp(prefix="viewer_test_")
    write_fixture(d)
    src = {"hapidranges": os.path.join(d, "hapIDranges.tsv"), "ref_ranges": os.path.join(d, "ref_ranges.bed"),
           "hvcf_bed_dir": os.path.join(d, "beds")}
    (chrom, data), = list(bvd.iter_phg_chroms(src, "Ref"))
    out = os.path.join(d, "data")
    info, _ = bvd.build_chromosome("T", chrom, data, {"tile_size": 2, "placeholders": placeholders}, out, "Ref")
    return d, data, info, os.path.join(out, "T", "chr1")


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def test_placeholders():
    assert bvd.PLACEHOLDERS >= {A, C}
    g1, g2 = GENOMES.index("G1"), GENOMES.index("G2")
    # drop (default): G1 and G2 absent in block 2, bridged from block 1 to block 3
    _, data, info, cdir = build()
    block2 = load(os.path.join(cdir, "t000.json.gz"))["segs"][1]
    assert all(g1 not in s[1] and g2 not in s[1] for s in block2), block2
    assert all(len(s) < 4 for s in block2)
    assert info["stats"]["placeholder_placements"] == 2
    assert info["stats"]["placements"] == 18            # 20 cells - 2 absent (.)
    assert info["stats"]["bridges"] == 3                # G1 and G2 over block 2, G3 over block 3
    # merge: one flagged segment with both
    _, _, _, cdir = build("merge")
    block2 = load(os.path.join(cdir, "t000.json.gz"))["segs"][1]
    ph = [s for s in block2 if len(s) == 4 and s[3] == 1]
    assert len(ph) == 1 and sorted(ph[0][1]) == [g1, g2], block2
    assert "" in load(os.path.join(cdir, "h000.json.gz"))["hash"][1]   # merged placeholder has no hapID
    # keep: two separate (flagged) segments
    _, _, _, cdir = build("keep")
    block2 = load(os.path.join(cdir, "t000.json.gz"))["segs"][1]
    assert len([s for s in block2 if len(s) == 4 and s[3] == 1]) == 2


def test_gap_bridge_and_tile_entry():
    _, _, info, cdir = build("keep")
    assert info["stats"]["bridges"] == 1               # G3 absent in block 3, back in block 4
    t1 = load(os.path.join(cdir, "t001.json.gz"))      # blocks 3-4
    assert t1["c0"] == 2
    g3 = GENOMES.index("G3")
    assert t1["entry"][g3][0] == 1                     # last seen in block 2 (index 1) before this tile
    assert all(g3 not in s[1] for s in t1["segs"][0])  # absent in block 3


def test_strands_and_coords():
    _, data, _, cdir = build()
    g2 = GENOMES.index("G2")
    assert data["strands"][3][g2] == "-"
    assert data["strands"][3][GENOMES.index("Ref")] == "+"
    t1 = load(os.path.join(cdir, "t001.json.gz"))
    block4 = t1["segs"][1]
    seg = next(s for s in block4 if g2 in s[1])
    assert seg[2] == "-"                                # strand string stored for non-plus segments
    h2 = load(os.path.join(cdir, "h002.json.gz"))       # block 5
    seg5 = h2["coords"][0]
    flat = [c for seg in seg5 for c in seg]
    assert [5401, 5500, "chr3"] in flat                 # other chromosome kept with its name
    assert [401, 500] in flat                           # reference uses block coordinates


def test_index_and_gspan():
    _, _, info, cdir = build()
    idx = load(os.path.join(cdir, "index.json.gz"))
    assert idx["starts"] == [b[0] for b in BLOCKS] and idx["ends"] == [b[1] for b in BLOCKS]
    assert [t["c0"] for t in idx["tiles"]] == [0, 2, 4]
    assert idx["has_coords"] is True
    g2 = GENOMES.index("G2")
    assert idx["tiles"][2]["gspan"][g2] == 0            # block 5 of G2 is on chr3: not in the chr1 span
    assert idx["tiles"][0]["gspan"][GENOMES.index("G1")] == [1001, 1100]   # block 2 dropped (placeholder)
    assert info["n_tiles"] == 3


def test_layout_positions():
    _, _, _, cdir = build()
    for t in range(3):
        for col in load(os.path.join(cdir, f"t{t:03d}.json.gz"))["segs"]:
            ys = [s[0] for s in col]
            assert len(set(ys)) == len(ys), col         # no two segments of a block at the same height


def test_gff_annotation_strand():
    d, _, _, _ = build()
    genes = bvd.load_annotation("t", {"format": "gff", "path": os.path.join(d, "genes.gff")})
    assert genes == [("geneA", "chr1", 310, 390, "-")]  # gene features only, own strand


if __name__ == "__main__":
    tests = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    for t in tests:
        t()
        print(f"ok  {t.__name__}")
    print(f"{len(tests)} tests passed")
