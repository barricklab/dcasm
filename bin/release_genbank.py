#!/usr/bin/env python3
"""Upload the NCBI GenBank files (dcasm/genbank/<acc>.gbff.gz) to the GitHub releases genbank_1,
genbank_2, ... and record each assembly's release in assemblies.csv (genbank_release).

Assets are only ever added: none is deleted or replaced. A release holds at most 1000 assets, so when
the newest is full the next one is created. An assembly whose file is already an asset of a release
gets that release recorded; one whose file no release holds is uploaded (after its SHA-256 is checked
against source_sha256) to the release its row names, if any, else the newest release with room.

  bin/release_genbank.py --dry-run   # what would be uploaded, and to which release
  bin/release_genbank.py             # upload (needs gh, logged in with write access)
"""

import argparse
import json
import os
import re
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layout  # noqa: E402
from make_reference import csv_lock, csv_rows, download_sha256, write_csv  # noqa: E402

REPO = "barricklab/dcasm"
MAX_ASSETS = 1000
# GitHub limits content-creating requests (about 80 a minute, 500 an hour): upload one file at a
# time, pause between files, and wait out a secondary rate limit instead of failing
PAUSE = 2
RETRY_WAIT = 300
RETRIES = 6


def gh(*args, check=True):
    r = subprocess.run(["gh", *args, "-R", REPO], capture_output=True, text=True)
    if check and r.returncode:
        sys.exit(f"gh {' '.join(args)} failed:\n{r.stderr}")
    return r


def releases():
    """{release name: set of asset names} of the genbank_<n> releases, in order."""
    r = gh("release", "list", "--limit", "1000", "--json", "tagName")
    names = sorted((t["tagName"] for t in json.loads(r.stdout or "[]") if re.match(r"^genbank_\d+$", t["tagName"])),
                   key=lambda n: int(n.split("_")[1]))
    out = {}
    for n in names:
        v = gh("release", "view", n, "--json", "assets")
        out[n] = {a["name"] for a in json.loads(v.stdout)["assets"]}
    return out


def upload(release, acc):
    """Upload one file, waiting out GitHub's rate limits. Never --clobber: an asset is never replaced."""
    for attempt in range(RETRIES + 1):
        r = gh("release", "upload", release, layout.genbank_path(acc), check=False)
        if not r.returncode:
            return
        if "rate limit" not in r.stderr or attempt == RETRIES:
            sys.exit(f"{acc}: gh release upload failed:\n{r.stderr}")
        print(f"  rate limited at {acc}; waiting {RETRY_WAIT} s", flush=True)
        time.sleep(RETRY_WAIT)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--dry-run", action="store_true", help="only say what would be uploaded")
    args = p.parse_args()

    rows = csv_rows()
    kept = {}
    for r in rows:
        if r["review"] == "ok":
            kept.setdefault(r["accession"], r)
    rel = releases()
    existing = set(rel)
    held = {a[:-len(".gbff.gz")]: n for n, assets in rel.items() for a in assets if a.endswith(".gbff.gz")}
    record, plan = {}, {}
    for acc, r in sorted(kept.items()):
        if acc in held:
            record[acc] = held[acc]
            continue
        path = layout.genbank_path(acc)
        if not os.path.exists(path):
            sys.exit(f"{path}: missing (bin/dcasm download --ncbi {acc})")
        if download_sha256(path) != r["source_sha256"]:
            sys.exit(f"{path}: not the download source_sha256 records")
        target = r.get("genbank_release") or ""
        if not re.match(r"^genbank_\d+$", target) or len(rel.get(target, ())) + \
                sum(1 for t in plan.values() if t == target) >= MAX_ASSETS:
            target = next((n for n in reversed(list(rel)) if len(rel[n]) + sum(1 for t in plan.values() if t == n)
                           < MAX_ASSETS), None)
            if target is None:
                target = f"genbank_{len(rel) + 1}"
                rel[target] = set()
        plan[acc] = target
        rel.setdefault(target, set())

    for n in sorted(set(plan.values()), key=lambda n: int(n.split("_")[1])):
        accs = sorted(a for a, t in plan.items() if t == n)
        print(f"{n}: upload {len(accs)} file(s)" + ("" if n in existing else " (new release)"))
        if args.dry_run:
            continue
        if n not in existing:
            gh("release", "create", n, "--title", f"GenBank files {n.split('_')[1]}", "--notes",
               "NCBI GenBank flat files of dcasm's assemblies, as NCBI served them (gzip). Each file's "
               "uncompressed SHA-256 is source_sha256 in assemblies.csv; bin/dcasm download checks it.")
        for i, a in enumerate(accs, 1):
            upload(n, a)
            record[a] = n
            if i % 25 == 0 or i == len(accs):
                print(f"  {i}/{len(accs)}", flush=True)
            time.sleep(PAUSE)
    print(f"{len(record)} assembly(ies) held by a release, {len(plan)} to upload")
    if args.dry_run:
        return
    with csv_lock():
        rows = csv_rows()
        for r in rows:
            if r["accession"] in record:
                r["genbank_release"] = record[r["accession"]]
        write_csv(rows)
    print(f"assemblies.csv: genbank_release recorded for {len(record)} assembly(ies)")


if __name__ == "__main__":
    main()
