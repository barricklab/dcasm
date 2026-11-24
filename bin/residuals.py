#!/usr/bin/env python3
"""Run breseq with each pair's Illumina reads against its committed reference, and record the result.

A pair is useful only if breseq predicts no mutations when the reads an assembly was built from are
mapped back to it. This runs brefito's predict-mutations-breseq for the requested assemblies and
writes into assemblies.csv:

  n_residual        mutations breseq predicted (SNP SUB DEL INS MOB AMP CON INV)
  n_unassigned_jc   new-junction evidence not assigned to any mutation (rejected junctions excluded)
  n_unassigned_mc   missing-coverage evidence not assigned to any mutation
  mean_coverage     average read depth over the reference, from breseq's summary.json
  status            clean when n_residual is 0 and the reads are not a mapped-BAM upload, else residual

  bin/residuals.py run GCA_019263745.1 GCA_004126515.1   # these pairs
  bin/residuals.py run --built                           # every pair with a reference not yet run
  bin/residuals.py summarize --built                     # re-read finished runs into assemblies.csv
  bin/residuals.py show GCA_004126515.1                  # list a pair's residual mutations

All runs share one brefito sheet, build/residuals/data.csv, written from assemblies.csv each time:
each assembly is a sample of its own, named by its accession, with its Illumina runs (long-read runs
are left out for now) and its own reference row pointing at references/<accession>.isescan.gbk.gz.
brefito then schedules the downloads and breseq runs of all the requested pairs together. Reads are
fetched from the SRA with the SRA Toolkit and deleted once a pair's breseq run is done (--keep-reads
keeps them); breseq's output in build/residuals/breseq-references/ is always kept.
"""

import argparse
import collections
import csv
import glob
import json
import os
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_reference import BREFITO_BIN, REF_DIR, brefito_env, csv_rows, file_name, update_row  # noqa: E402
import sra_source  # noqa: E402

WORK = os.path.join("build", "residuals")
PREFIX = "breseq-references"
MUTATION_TYPES = {"SNP", "SUB", "DEL", "INS", "MOB", "AMP", "CON", "INV"}
DEFAULT_CORES = 24
DEFAULT_THREADS = 8          # breseq threads per run; cores / threads runs go at once
DEFAULT_BRESEQ_OPTIONS = "-l 120"   # enough reads for 120-fold coverage, as in dcamp


def illumina_runs(row):
    """[(run, brefito type)] of a row's Illumina runs."""
    return [(run, t) for run, t in zip(row["runs"].split(), row["read_types"].split())
            if t.startswith("illumina-")]


def write_sheet(rows):
    """build/residuals/data.csv for every row whose reference has been built."""
    os.makedirs(WORK, exist_ok=True)
    lines = [["sample", "type", "setting"]]
    for r in rows:
        ref = os.path.join(REF_DIR, file_name(r["accession"]))
        if not r["file"] or not os.path.exists(ref) or not illumina_runs(r):
            continue
        for run, t in illumina_runs(r):
            lines.append([r["accession"], t, "sra://" + run])
        # brefito symlinks a bare existing path, so the run uses exactly the committed file
        lines.append([r["accession"], "reference", os.path.relpath(ref, WORK)])
    with open(os.path.join(WORK, "data.csv"), "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(lines)
    return {l[0] for l in lines[1:]}


def gd_path(acc):
    return os.path.join(WORK, PREFIX, "gd", acc + ".gd")


def parse_gd(path):
    """(mutation lines, unassigned JC count, unassigned MC count, #=PROGRAM) from a breseq output.gd."""
    mutations, evidence, used, program = [], [], set(), ""
    for line in open(path, errors="replace"):
        line = line.rstrip("\n")
        if line.startswith("#=PROGRAM"):
            program = line.split("\t", 1)[1] if "\t" in line else line[len("#=PROGRAM"):].strip()
        if not line or line.startswith("#"):
            continue
        f = line.split("\t")
        if f[0] in MUTATION_TYPES:
            mutations.append(line)
            used.update(f[2].split(","))
        elif f[0] in ("JC", "MC"):
            evidence.append(f)
    def unassigned(kind):
        return sum(1 for f in evidence if f[0] == kind and f[1] not in used
                   and not any(x.startswith("reject=") for x in f[3:]))
    return mutations, unassigned("JC"), unassigned("MC"), program


def mean_coverage(acc):
    """Length-weighted average coverage from breseq's summary.json, or '' if it cannot be read."""
    path = os.path.join(WORK, PREFIX, "data", acc, "data", "summary.json")
    try:
        refs = json.load(open(path))["references"]["reference"]
        total = sum(v.get("length", 0) for v in refs.values())
        cov = sum(v.get("coverage_average", 0) * v.get("length", 0) for v in refs.values())
        return round(cov / total, 1) if total else ""
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return ""


def summarize(acc, row):
    """Write one finished run's results into assemblies.csv; returns the mutation lines."""
    mutations, jc, mc, program = parse_gd(gd_path(acc))
    status = "clean" if not mutations and row["sra_source"] == sra_source.READS else "residual"
    if not mutations and row["sra_source"] != sra_source.READS:
        print(f"  {acc}: no mutations, but sra_source is '{row['sra_source']}', so not clean")
    update_row(acc, {"n_residual": len(mutations), "n_unassigned_jc": jc, "n_unassigned_mc": mc,
                     "mean_coverage": mean_coverage(acc), "status": status})
    kinds = collections.Counter(m.split("\t")[0] for m in mutations)
    print(f"  {acc}: {status}: {len(mutations)} mutation(s)"
          + (f" ({', '.join(f'{n} {k}' for k, n in sorted(kinds.items()))})" if kinds else "")
          + f", unassigned {jc} JC / {mc} MC, coverage {mean_coverage(acc)}  [{program}]")
    return mutations


def cleanup_reads(acc, row):
    """Delete a finished pair's downloaded and trimmed reads; breseq's output stays."""
    freed = 0
    for run, _ in illumina_runs(row):
        for pattern in (f"illumina-reads/{run}*", f"illumina-reads-trimmed/{run}*",
                        f"illumina-reads/{acc}*", f"illumina-reads-trimmed/{acc}*",
                        f"sra-downloads/{run}*"):
            for p in glob.glob(os.path.join(WORK, pattern)):
                freed += os.path.getsize(p) if os.path.isfile(p) else 0
                if os.path.isdir(p):
                    shutil.rmtree(p, ignore_errors=True)
                else:
                    os.remove(p)
    return freed


def selected_rows(args, rows):
    by_acc = {r["accession"]: r for r in rows}
    if args.accessions:
        missing = [a for a in args.accessions if a not in by_acc]
        if missing:
            sys.exit(f"not in assemblies.csv: {' '.join(missing)}")
        return [by_acc[a] for a in args.accessions]
    if args.built:
        return [r for r in rows if r["file"]]
    sys.exit("give assembly accessions or --built")


def cmd_run(args):
    rows = csv_rows()
    wanted = selected_rows(args, rows)
    no_ref = [r["accession"] for r in wanted if not r["file"]]
    if no_ref:
        sys.exit(f"no reference built yet (run bin/make_reference.py): {' '.join(no_ref)}")
    in_sheet = write_sheet(rows)
    todo = [r for r in wanted if r["accession"] in in_sheet
            and (args.redo or not os.path.exists(gd_path(r["accession"])))]
    if args.built and not args.accessions:
        todo = [r for r in todo if r["status"] == "pending" or args.redo]
    if not todo:
        print("nothing to run")
    else:
        samples = [r["accession"] for r in todo]
        cmd = [os.path.join(BREFITO_BIN, "brefito"), "predict-mutations-breseq", "--breseq-prerelease",
               *samples, "--cores", str(args.cores), "--resources", "connections=4",
               "--config", f"BRESEQ_THREADS={args.threads}",
               "--config", f"BRESEQ_OPTIONS={args.breseq_options}", "--rerun-incomplete",
               # one pair failing (a download, say) must not stop the others
               "--keep-going"]
        if args.redo:
            cmd += ["--forcerun", "predict_mutations_breseq"]
        if args.dry_run:
            cmd += ["-n"]
        print(f"{len(samples)} pair(s): " + " ".join(cmd[1:]), flush=True)
        r = subprocess.run(cmd, cwd=WORK, env=brefito_env())
        if r.returncode:
            print("brefito exited with an error; summarizing the runs that finished", file=sys.stderr)
        if args.dry_run:
            return
    finished = [r for r in wanted if os.path.exists(gd_path(r["accession"]))]
    freed = 0
    for r in finished:
        summarize(r["accession"], r)
        if not args.keep_reads:
            freed += cleanup_reads(r["accession"], r)
    if freed:
        print(f"deleted {freed / 1e9:.1f} GB of reads")
    missing = [r["accession"] for r in wanted if r not in finished]
    if missing:
        print(f"no breseq output for: {' '.join(missing)} (see {WORK}/logs/)")


def cmd_summarize(args):
    rows = csv_rows()
    for r in selected_rows(args, rows):
        if os.path.exists(gd_path(r["accession"])):
            summarize(r["accession"], r)


def cmd_show(args):
    rows = csv_rows()
    for r in selected_rows(args, rows):
        path = gd_path(r["accession"])
        if not os.path.exists(path):
            print(f"{r['accession']}: not run")
            continue
        mutations, jc, mc, _ = parse_gd(path)
        print(f"{r['accession']} {r['organism']}: {len(mutations)} mutation(s), unassigned {jc} JC / {mc} MC")
        for m in mutations:
            f = m.split("\t")
            print("   " + "\t".join([f[0]] + f[3:]))
        print(f"   evidence: {os.path.join(WORK, PREFIX, 'html', r['accession'], 'index.html')}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    for name, fn in [("run", cmd_run), ("summarize", cmd_summarize), ("show", cmd_show)]:
        s = sub.add_parser(name)
        s.set_defaults(fn=fn)
        s.add_argument("accessions", nargs="*", help="assembly accessions")
        s.add_argument("--built", action="store_true", help="every row whose reference has been built")
        if name == "run":
            s.add_argument("--cores", type=int, default=DEFAULT_CORES)
            s.add_argument("--threads", type=int, default=DEFAULT_THREADS, help="breseq threads per run")
            s.add_argument("--breseq-options", default=DEFAULT_BRESEQ_OPTIONS)
            s.add_argument("--keep-reads", action="store_true", help="keep the reads after breseq has run")
            s.add_argument("--redo", action="store_true", help="run breseq again for pairs already run")
            s.add_argument("-n", "--dry-run", action="store_true")
    args = p.parse_args()
    args.fn(args)


if __name__ == "__main__":
    main()
