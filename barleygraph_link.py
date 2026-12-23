#!/usr/bin/env python3
"""Links from barleygraph (barleymap "Align to graph") to the PHG viewer.

  python3 barleygraph_link.py check [--config viewer_config.yaml] [--url BARLEYGRAPH_FORM]
      Reads the graph codes offered by the barleygraph form (<select name="graphs">) and compares
      them with the `barleygraph:` codes of viewer_config.yaml.

  python3 barleygraph_link.py url GRAPH CHR START END [--other "a;b;..."] [--marker NAME]
      Prints the viewer link for one barleygraph result row, as viewer_url() builds it.

viewer_url() is the function proposed to barleygraph: it takes the values of a result row exactly
as barleygraph holds them (graph name of the table, chr, start, end, the ';'-separated
"other alignments" string with its FASTA path, the marker) and needs only the standard library.
"""
import argparse
import re
import sys
import urllib.request
from urllib.parse import quote

VIEWER = "https://jsarriaa.github.io/barleygraph_phg_viwer/"
BARLEYGRAPH_FORM = "https://barleymap.eead.csic.es/barleymap/graph/"


def viewer_url(graph_name, chrom, start, end, other_alignments="", marker=""):
    """Viewer link for one barleygraph result row:
    <viewer>?<graph>/<chr>/<start>-<end>&hits=<other alignment>;<other alignment>;...

    graph_name       the graph of the results table ("Graph: Pan20_mmap_pro")
    chrom, start, end the row's position, as printed (chr4H_LR890099.1, 604188191, 604202141)
    other_alignments the row's "other alignments" string, ';'-separated; its FASTA path is skipped
    marker           optional label for the hits (&marker=VRN2)
    """
    hits = [h.strip() for h in str(other_alignments or "").split(";") if "@" in h and "/" not in h]
    url = f"{VIEWER}?{quote(str(graph_name))}/{quote(str(chrom))}/{start}-{end}"
    if hits:
        url += "&hits=" + quote(";".join(hits), safe=",:@;()-_.")
    if marker:
        url += "&marker=" + quote(str(marker), safe="-_.")
    return url


def barleygraph_codes(url):
    with urllib.request.urlopen(url, timeout=60) as r:
        html = r.read().decode("utf-8", "replace")
    m = re.search(r'<select[^>]*name="graphs"[^>]*>(.*?)</select>', html, re.S)
    if not m:
        sys.exit(f"ERROR: no <select name=\"graphs\"> in {url}")
    return re.findall(r'<option[^>]*value="([^"]+)"', m.group(1))


def viewer_codes(config):
    import yaml
    with open(config) as fh:
        cfg = yaml.safe_load(fh)
    return {g["id"]: g.get("barleygraph") for g in cfg["graphs"]}


def check(args):
    online = barleygraph_codes(args.url)
    graphs = viewer_codes(args.config)
    codes = {c: gid for gid, c in graphs.items() if c}
    print(f"barleygraph form: {args.url}")
    print(f"{'barleygraph graph':<20} {'viewer graph':<20} status")
    for code in online:
        print(f"{code:<20} {codes.get(code, '-'):<20} {'linked' if code in codes else 'NOT IN VIEWER'}")
    for code, gid in codes.items():
        if code not in online:
            print(f"{code:<20} {gid:<20} not in barleygraph (yet)")
    for gid, code in graphs.items():
        if not code:
            print(f"{'-':<20} {gid:<20} no barleygraph code (viewer only)")
    missing = [c for c in online if c not in codes]
    return 1 if missing else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check", help="compare barleygraph graph codes with the config")
    c.add_argument("--config", default="viewer_config.yaml")
    c.add_argument("--url", default=BARLEYGRAPH_FORM)
    u = sub.add_parser("url", help="viewer link for one barleygraph result row")
    u.add_argument("graph"), u.add_argument("chr"), u.add_argument("start"), u.add_argument("end")
    u.add_argument("--other", default="", help='"other alignments" string, ;-separated')
    u.add_argument("--marker", default="")
    args = ap.parse_args()
    if args.cmd == "check":
        sys.exit(check(args))
    print(viewer_url(args.graph, args.chr, args.start, args.end, args.other, args.marker))


if __name__ == "__main__":
    main()
