#!/usr/bin/env python3
"""Checks that build_viewer_data.compute_layout gives the same y positions as the previous viewer's JS layout.
Usage: python3 tests/check_layout_parity.py old_chrom.json.gz
Runs tests/layout_parity.js with node on the same file (placeholders not merged) and compares every segment."""
import os, subprocess, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import build_viewer_data as b

path = sys.argv[1]
js = subprocess.run(["node", os.path.join(os.path.dirname(__file__), "layout_parity.js"), path],
                    capture_output=True, text=True, check=True).stdout
js_y = {}
for line in js.splitlines():
    c, h, y = line.split("\t")
    js_y[(int(c), h)] = float(y)
d = b.load_legacy_chrom(path)
keys, segs, _ = b.build_segments(d, placeholders="keep")
b.compute_layout(keys, segs)
n = diff = 0
worst = 0.0
for c, ss in enumerate(segs):
    for s in ss:
        n += 1
        dy = abs(s["y"] - js_y[(c, s["key"])])
        worst = max(worst, dy)
        if dy > 1e-9:
            diff += 1
print(f"{path}: {n} segments compared, {diff} differ, max |dy| = {worst}")
sys.exit(1 if diff or n != len(js_y) else 0)
