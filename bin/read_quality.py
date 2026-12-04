#!/usr/bin/env python3
"""Measure how accurate each assembly's long-read runs are, and add a test for the accurate ones.

An assembly built from Illumina and nanopore reads can also be tested with its nanopore reads on
their own, by running breseq with them, but only if they are accurate enough: R10.4.1 reads
basecalled with an accurate model, not older R9.4.1 reads (even basecalled with SUP). The run
records seldom say which flow cell and basecaller were used, so this measures it: it samples the
first --sample reads of each run with fastq-dump and computes each read's quality from its mean
error rate (-10 log10 of the mean of 10^(-Q/10) over its bases). A run's median read quality says
how accurate it is: about Q20 or more for R10.4.1 SUP reads, Q13 to Q15 for R9.4.1.

  bin/read_quality.py --type illumina-nanopore        # measure every hybrid's nanopore runs
  bin/read_quality.py GCA_062080418.1                 # one assembly's long-read runs
  bin/read_quality.py --type illumina-nanopore --add-tests --min-q 18

Results are cached in .cache/read_quality.json, by run. --add-tests adds a test (a row of
assemblies.csv; see bin/residuals.py add) for each assembly whose long reads are accurate enough,
recording the lowest median read quality of its runs in test_read_q: a nanopore-hac test when all
its nanopore runs reach --min-q (Q18), a pacbio-hifi test when all its PacBio runs reach --min-hifi-q
(Q20, as HiFi/CCS reads do; CLR reads are Q10 or less) on a HiFi-capable instrument. Run the new
tests with bin/residuals.py run --built --reads nanopore-hac (or pacbio-hifi).
"""

import argparse
import concurrent.futures
import glob
import json
import math
import os
import re
import statistics
import subprocess
import sys
import time
import urllib.request
import xml.etree.ElementTree as ET

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_reference import (TEST_FIELDS, choose_test_run, csv_lock, csv_rows, runs_for_test,  # noqa: E402
                            write_csv)
import sra_source  # noqa: E402

CACHE = os.path.join(".cache", "read_quality.json")
SRA_RUNS = os.path.join(".cache", "sra_runs.json")   # bin/find_assemblies.py's run records
CONDA_ENVS = os.path.expanduser("~/snakemake-conda-envs")
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&rettype=full&id="
LONG_TYPES = ("nanopore", "pacbio")
HIFI_INSTRUMENTS = re.compile(r"sequel ii|sequel 2|revio|vega", re.I)   # as in bin/find_assemblies.py


def fastq_dump():
    """The SRA Toolkit fastq-dump of one of brefito's conda envs."""
    for exe in sorted(glob.glob(os.path.join(CONDA_ENVS, "*", "bin", "fastq-dump"))):
        return exe
    sys.exit("no fastq-dump found in ~/snakemake-conda-envs; run any brefito download first")


def read_q(qualities):
    """A read's quality: the Phred value of its mean per-base error rate."""
    errors = [10 ** (-(ord(c) - 33) / 10) for c in qualities]
    return -10 * math.log10(sum(errors) / len(errors))


def measure(run, n, exe):
    r = subprocess.run([exe, "-X", str(n), "--stdout", run], capture_output=True, text=True)
    lines = r.stdout.split("\n")
    qs, lengths = [], []
    for i in range(3, len(lines), 4):
        q = lines[i]
        if q:
            qs.append(read_q(q))
            lengths.append(len(q))
    if not qs:
        return {"error": (r.stderr.strip().splitlines() or ["no reads"])[-1][:200]}
    return {"n_reads": len(qs), "median_read_q": round(statistics.median(qs), 1),
            "frac_q20": round(sum(q >= 20 for q in qs) / len(qs), 2),
            "median_length": int(statistics.median(lengths))}


def describe(run):
    """The run's instrument and library text from its SRA record."""
    try:
        with urllib.request.urlopen(EFETCH + run, timeout=60) as f:
            root = ET.fromstring(f.read())
    except Exception as e:   # noqa: BLE001 - the description is only informative
        return {"description": f"(lookup failed: {e})"}
    texts = []
    for tag in ("DESIGN_DESCRIPTION", "LIBRARY_CONSTRUCTION_PROTOCOL"):
        for e in root.iter(tag):
            if e.text and e.text.strip() and e.text.strip() not in texts:
                texts.append(e.text.strip())
    model = next((e.text for e in root.iter("INSTRUMENT_MODEL") if e.text), "")
    return {"instrument": model, "description": " | ".join(texts)[:400]}


def not_long_reads(run, records):
    """Why a run listed as long reads is not, from its SRA record, or ''. Some submitters upload
    their Illumina reads a second time labelled as a nanopore run: the record then has two reads
    per spot, and the same base and read counts as one of the BioSample's Illumina runs."""
    r = records.get(run)
    if not r:
        return ""
    if int(r.get("biological_reads") or 1) > 1:
        return "paired spots, not long reads"
    for other in records.values():
        if (other["run_accession"] != run and other.get("biosample") == r.get("biosample")
                and other.get("base_count") == r.get("base_count") and other.get("read_count") == r.get("read_count")):
            return f"same base and read counts as {other['run_accession']} ({other.get('instrument_model', '')})"
    return ""


def long_runs(row):
    return [(run, t) for run, t in zip(row["runs"].split(), row["read_types"].split()) if t in LONG_TYPES]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("accessions", nargs="*")
    p.add_argument("--type", help="every assembly of this assembly_type, e.g. illumina-nanopore")
    p.add_argument("--sample", type=int, default=4000, help="reads to sample from the start of each run")
    p.add_argument("--jobs", type=int, default=6, help="runs sampled at once")
    p.add_argument("--refresh", action="store_true", help="measure runs again instead of using the cache")
    p.add_argument("--add-tests", action="store_true", help="add a nanopore-hac test for each accurate assembly")
    p.add_argument("--min-q", type=float, default=18.0, help="least nanopore median read quality for --add-tests")
    p.add_argument("--min-hifi-q", type=float, default=20.0, help="least PacBio median read quality for --add-tests")
    args = p.parse_args()

    rows = csv_rows()
    records = {}
    if os.path.exists(SRA_RUNS):
        records = {x["run_accession"]: x for v in json.load(open(SRA_RUNS)).values() for x in v}
    assemblies = {}
    for r in rows:
        if ((args.type and r["assembly_type"] == args.type) or r["accession"] in args.accessions):
            assemblies.setdefault(r["accession"], r)
    if not assemblies:
        sys.exit("give assembly accessions or --type")
    cache = {} if not os.path.exists(CACHE) else json.load(open(CACHE))
    todo = sorted({run for r in assemblies.values() for run, _ in long_runs(r)
                   if args.refresh or run not in cache})
    print(f"{len(assemblies)} assemblies, {len(todo)} long-read run(s) to sample", flush=True)
    exe = fastq_dump()
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        futures = {pool.submit(measure, run, args.sample, exe): run for run in todo}
        for i, f in enumerate(concurrent.futures.as_completed(futures), 1):
            run = futures[f]
            cache[run] = f.result()
            if i % 10 == 0:
                print(f"  {i}/{len(todo)} sampled", flush=True)
    for run in todo:
        cache[run].update(describe(run))
        time.sleep(0.4)
    if todo:
        os.makedirs(os.path.dirname(CACHE), exist_ok=True)
        json.dump(cache, open(CACHE, "w"), indent=1, sort_keys=True)

    print(f"\n{'accession':<17} {'run':<12} {'instrument':<11} {'readQ':>5} {'>=Q20':>5} {'len':>6}  organism")
    accurate = {}   # (accession, test type) -> lowest median read quality
    for acc, r in sorted(assemblies.items()):
        qs = {"nanopore": [], "pacbio": []}
        for run, t in long_runs(r):
            c = cache.get(run, {})
            q = c.get("median_read_q")
            bad = not_long_reads(run, records)
            if bad:
                c = dict(c, error=bad)
                q = None   # never accurate enough to test
            if t == "pacbio" and not HIFI_INSTRUMENTS.search(records.get(run, {}).get("instrument_model", "")):
                q = None   # an RS II or first Sequel: CLR reads
            qs[t].append(q)
            print(f"{acc:<17} {run:<12} {c.get('instrument', '')[:11]:<11} "
                  f"{q if q is not None else '-':>5} {c.get('frac_q20', '-'):>5} {c.get('median_length', '-'):>6}  "
                  f"{r['organism'][:40]}" + (f"  ({c['error']})" if "error" in c else ""))
        for t, test, least in (("nanopore", "nanopore-hac", args.min_q), ("pacbio", "pacbio-hifi", args.min_hifi_q)):
            if qs[t] and all(q is not None and q >= least for q in qs[t]):
                accurate[(acc, test)] = min(qs[t])
    print(f"\n{sum(t == 'nanopore-hac' for _, t in accurate)} assemblies have nanopore runs at Q{args.min_q:g} or more, "
          f"{sum(t == 'pacbio-hifi' for _, t in accurate)} have PacBio HiFi runs at Q{args.min_hifi_q:g} or more")

    if args.add_tests:
        source_cache = sra_source.load_cache()
        added = []
        with csv_lock():
            rows = csv_rows()
            for (acc, test), q in sorted(accurate.items()):
                mine = [r for r in rows if r["accession"] == acc]
                if any(r["test_reads"] == test for r in mine):
                    continue
                base = mine[0]
                runs = [choose_test_run(base, test, runs_for_test(base, test))]
                q = cache.get(runs[0], {}).get("median_read_q", q)
                new = {k: ("" if k in TEST_FIELDS else v) for k, v in base.items()}
                new.update({"test_reads": test, "test_runs": " ".join(runs), "test_read_q": q,
                            "sra_source": sra_source.runs_source(runs, source_cache), "status": "pending"})
                rows.append(new)
                added.append(f"{acc} [{test}]")
            write_csv(rows)
        print(f"added {len(added)} test(s): {' '.join(added)}")


if __name__ == "__main__":
    main()
