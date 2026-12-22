#!/usr/bin/env python3
"""Checks that the gene links of viewer_config.yaml work, on a random sample of genes of each annotation source.

For each link: rewrites the id (id_regex/id_replace), resolves it if the link has a resolve step, then requests
check_url (if given) or the page url, and reports OK, HTTP errors, and pages that contain error_text.
Then it follows the viewer's click: links whose resolve or verify step fails are skipped, and the first remaining
link is opened. Genes no link has are reported to the user in the viewer (fine); a click that opens a broken page
is a failure.
Exits 1 if a click would open a broken page, or if a link works for none of the sampled genes.

Usage:
  python3 check_links.py [--config viewer_config.yaml] [--n 20] [--source pgsb_morexv3] [--seed 1]
Requests are sent one at a time with a pause, to be polite to the gene portals.
"""
import argparse
import json
import random
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

import yaml

from build_viewer_data import load_annotation

UA = "Mozilla/5.0 (pangenome graph viewer link check)"


def get(url, timeout=30):
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, r.read(400000).decode("utf-8", "replace")
    except urllib.error.HTTPError as e:
        return e.code, ""
    except Exception as e:
        return None, str(e)


def py_replace(id_, link):
    if not link.get("id_regex"):
        return id_
    return re.sub(link["id_regex"], link.get("id_replace", r"\g<0>"), id_, count=1) \
        if re.search(link["id_regex"], id_) else id_


def check_one(name, link, pause):
    id_ = py_replace(name, link)
    if link.get("resolve"):
        r = link["resolve"]
        status, body = get(r["url"].replace("{id}", urllib.parse.quote(id_, safe="")))
        time.sleep(pause)
        if status != 200:
            return "resolve-fail", f"resolve HTTP {status}"
        try:
            data = json.loads(body)
            rec = data[0] if isinstance(data, list) else data
            id_ = str(rec[r.get("field", "id")])
            if r.get("strip"):
                id_ = re.sub(r["strip"], "", id_)
        except Exception as e:
            return "resolve-fail", f"resolve: no id ({e.__class__.__name__})"
    url = (link.get("check_url") or link["url"]).replace("{id}", urllib.parse.quote(id_, safe=""))
    status, body = get(url)
    time.sleep(pause)
    if status != 200:
        return "http-error", f"HTTP {status} {url}"
    if link.get("error_text") and link["error_text"] in body:
        return "error-page", f"error page: {url}"
    return "ok", link["url"].replace("{id}", id_)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--config", default="viewer_config.yaml")
    ap.add_argument("--n", type=int, default=20, help="genes sampled per source")
    ap.add_argument("--source", action="append", help="only these annotation sources")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--pause", type=float, default=0.5, help="seconds between requests")
    args = ap.parse_args()
    import os
    repo = os.path.dirname(os.path.abspath(args.config))
    conf = yaml.safe_load(open(args.config))
    rng = random.Random(args.seed)
    failed = 0
    for name, ann in conf.get("annotations", {}).items():
        if args.source and name not in args.source:
            continue
        links = ann.get("links") or ([ann["link"]] if "link" in ann else [])
        if not links:
            print(f"{name}: no links configured")
            continue
        if not os.path.isabs(ann["path"]):
            ann["path"] = os.path.join(repo, ann["path"])
        genes = [g[0] for g in load_annotation(name, ann)]
        sample = rng.sample(genes, min(args.n, len(genes)))
        results = {}
        for link in links:
            counts, examples = {}, []
            for g in sample:
                res, info = check_one(g, link, args.pause)
                results[(g, link["label"])] = res
                counts[res] = counts.get(res, 0) + 1
                if res != "ok" and len(examples) < 5:
                    examples.append(f"{g}: {info}")
            ok = counts.get("ok", 0)
            if not ok:
                failed += 1
            print(f"{name} -> {link.get('label', link['url'])}: {ok}/{len(sample)} OK  {counts}")
            for e in examples:
                print(f"    {e}")
        # what a click does: skip links whose resolve/verify fails, open the first other one
        opened, missing, broken = 0, 0, []
        for g in sample:
            for link in links:
                res = results[(g, link["label"])]
                skipped = res == "resolve-fail" or (link.get("verify") and res != "ok")
                if skipped:
                    continue
                if res == "ok":
                    opened += 1
                else:
                    broken.append(f"{g}: {link['label']} {res}")
                break
            else:
                missing += 1
        failed += len(broken)
        print(f"{name} click: {opened}/{len(sample)} open a working page, {missing} reported as not found, "
              f"{len(broken)} open a broken page")
        for b in broken[:5]:
            print(f"    {b}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
