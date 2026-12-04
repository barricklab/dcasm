#!/usr/bin/env python3
"""Record whether each assembly's SRA reads were loaded from mapped BAM files.

Some submitters deposit the BAM their own pipeline produced instead of the reads off the sequencer.
The SRA keeps the alignments, and reads that pipeline did not keep (often those inside repeats) are
simply absent, so breseq finding nothing against the assembly would prove nothing. A row of
assemblies.csv whose runs are mapped-BAM uploads cannot be `clean`.

ENA's filereport does not show this. NCBI's run record does: a run loaded from mapped data carries an
`assembly` attribute and an `AlignInfo` element naming the reference it was aligned to. This script
reads those records and writes `sra_source` in each row of assemblies.csv: `mapped-bam` if any run
the row's test uses (test_runs) was loaded from mapped data, `reads` if none was, empty if a run
could not be looked up.

  bin/sra_source.py GCA_001683415.1     # one or more assemblies
  bin/sra_source.py --all               # every row
  bin/sra_source.py --all --refresh     # look every run up again instead of using the cache

Run records are cached in .cache/sra_source/runs.json, so a repeat run only asks NCBI about new runs.
bin/find_assemblies.py uses the same lookups to drop mapped-BAM candidates before selecting.
"""

import argparse
import csv
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_reference import CSV_PATH, FIELDS  # noqa: E402

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
CACHE_PATH = os.path.join(".cache", "sra_source", "runs.json")
BATCH = 150
COLUMN = "sra_source"
MAPPED, READS = "mapped-bam", "reads"


def load_cache():
    if os.path.exists(CACHE_PATH):
        try:
            return json.load(open(CACHE_PATH))
        except ValueError:
            pass
    return {}


def save_cache(cache):
    os.makedirs(os.path.dirname(CACHE_PATH), exist_ok=True)
    with open(CACHE_PATH, "w") as f:
        json.dump(cache, f, indent=0, sort_keys=True)


def parse_runs(xml):
    """{run accession: {"mapped": bool, "assembly": str, "original": [formats]}} from an efetch reply."""
    out = {}
    for m in re.finditer(r'<RUN ([^>]*)>(.*?)</RUN>', xml, re.S):
        attrs, body = m.group(1), m.group(2)
        acc = re.search(r'accession="(\w+)"', attrs)
        if not acc:
            continue
        assembly = re.search(r'assembly="([^"]*)"', attrs)
        aligned_to = re.findall(r'<Alignment [^>]*seqid="([^"]+)"', body)
        originals = sorted(set(re.findall(
            r'<SRAFile [^>]*semantic_name="([^"]+)"[^>]*supertype="Original"', body)))
        out[acc.group(1)] = {
            # Either sign is enough: the attribute and the element are written by the same load
            "mapped": bool(assembly or "<AlignInfo" in body),
            "assembly": assembly.group(1) if assembly else " ".join(aligned_to[:3]),
            "original": originals,
        }
    return out


def fetch(runs, cache):
    """Look up the runs not already in the cache. NCBI allows three requests a second without a key."""
    todo = sorted(r for r in set(runs) if r not in cache)
    for i in range(0, len(todo), BATCH):
        group = todo[i:i + BATCH]
        data = urllib.parse.urlencode({"db": "sra", "rettype": "full", "id": ",".join(group)}).encode()
        xml = ""
        for attempt in range(4):
            try:
                with urllib.request.urlopen(urllib.request.Request(EFETCH, data=data), timeout=180) as r:
                    xml = r.read().decode("utf-8", "replace")
                break
            except Exception as e:  # network errors and NCBI's 429/5xx alike: wait and try again
                print(f"  NCBI request failed ({e}); retrying", flush=True)
                time.sleep(5 * (attempt + 1))
        found = parse_runs(xml)
        for run in group:
            if run in found:
                cache[run] = found[run]
        save_cache(cache)
        print(f"  looked up {min(i + BATCH, len(todo))} of {len(todo)} runs "
              f"({len(group) - sum(r in found for r in group)} not found in this batch)", flush=True)
        time.sleep(0.4)


def runs_source(runs, cache):
    """`mapped-bam`, `reads`, or empty when a run has not been looked up."""
    if not runs or any(r not in cache for r in runs):
        return ""
    return MAPPED if any(cache[r]["mapped"] for r in runs) else READS


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("accessions", nargs="*", help="assembly accessions, e.g. GCA_001683415.1")
    p.add_argument("--all", action="store_true", help="every row of assemblies.csv")
    p.add_argument("--refresh", action="store_true", help="look runs up again instead of using the cache")
    args = p.parse_args()
    if not args.all and not args.accessions:
        p.error("give assembly accessions or --all")

    rows = list(csv.DictReader(open(CSV_PATH, newline="")))
    wanted = [r for r in rows if args.all or r["accession"] in args.accessions]
    missing = set(args.accessions) - {r["accession"] for r in rows}
    if missing:
        sys.exit(f"not in {CSV_PATH}: {' '.join(sorted(missing))}")

    cache = {} if args.refresh else load_cache()
    runs = sorted({run for r in wanted for run in r["runs"].split()})
    print(f"{len(wanted)} assemblies, {len(runs)} runs, {sum(r not in cache for r in runs)} to look up")
    fetch(runs, cache)

    flagged = []
    for r in wanted:
        # judged on the runs the row's test uses
        r[COLUMN] = runs_source(r["test_runs"].split(), cache)
        if r[COLUMN] != READS:
            flagged.append(f"  {r['accession']} [{r['test_reads']}]: {r[COLUMN] or 'not looked up'}")
    with open(CSV_PATH, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"{len(wanted) - len(flagged)} assemblies have reads only")
    if flagged:
        print("mapped-BAM uploads, or runs that could not be looked up:")
        print("\n".join(flagged))


if __name__ == "__main__":
    main()
