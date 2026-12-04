#!/usr/bin/env python3
"""Verify a pair's assembly corrections with minimap2 alignments of its raw long reads.

breseq's own alignments are not independent evidence for a correction: breseq moves reads that
match a new junction off the reference, so its BAM shows a gap at a deletion whether or not reads
span it. This maps the pair's long reads (nanopore or PacBio runs from assemblies.csv) with minimap2
to the corrected reference and checks each change in dcasm/correction/<acc>.gd at its
position in the corrected sequence:

  SNP, SUB  reads with the corrected base(s) against reads with the original ones
  INS       reads spanning the site: with no indel of about the inserted length there (they agree
            with the correction), or with a deletion of about that length (they agree with the
            original assembly)
  DEL       the same, with an insertion of about the deleted length agreeing with the original
  CON       reads spanning the replaced stretch, and their mismatch rate over it next to the rate
            in the flanks

Reads are fetched with the SRA Toolkit into --reads-dir (kept, so a later check can reuse them)
unless a FASTQ for the run is already there. minimap2's preset follows the reads: lr:hq for nanopore
runs with a median read quality of Q18 or more (.cache/read_quality.json), map-ont for other
nanopore runs, map-pb for PacBio. Unique and multi-mapped (MAPQ 0) reads are counted separately.

  bin/verify_corrections.py GCA_048571855.1
  bin/verify_corrections.py --all        # every pair with corrections and long reads

This is curation: minimap2 is never used for the residual tests themselves.
"""

import argparse
import csv
import glob
import json
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import residuals  # noqa: E402
import layout  # noqa: E402
from make_reference import REF_DIR, csv_rows  # noqa: E402

CONDA_ENVS = os.path.expanduser("~/snakemake-conda-envs")
READS_DIR = os.path.join("build", "longreads")
READ_QUALITY = os.path.join(".cache", "read_quality.json")
MUTATION_TYPES = ("SNP", "SUB", "INS", "DEL", "CON")
WINDOW = 15     # bases on each side of an indel site where a read's indel counts as the same event
FLANK = 30      # bases of flank a read must cover on each side to count as spanning


def tool(name):
    """The newest copy of a program in brefito's conda envs (minimap2 needs 2.27+ for lr:hq)."""
    found = []
    for exe in glob.glob(os.path.join(CONDA_ENVS, "*", "bin", name)):
        r = subprocess.run([exe, "--version"], capture_output=True, text=True)
        m = re.search(r"(\d+)\.(\d+)(?:\.(\d+))?", r.stdout + r.stderr)
        found.append((tuple(int(x or 0) for x in m.groups()) if m else (0,), exe))
    if not found:
        sys.exit(f"no {name} in ~/snakemake-conda-envs")
    return max(found)[1]


def long_runs(row):
    return [(run, t) for run, t in zip(row["runs"].split(), row["read_types"].split()) if t in ("nanopore", "pacbio")]


def fetch(run, reads_dir):
    """A FASTQ of the run's reads, downloaded if it is not in reads_dir already."""
    for pattern in (f"{run}/{run}.fastq", f"{run}/{run}.fastq.gz", f"{run}.fastq.gz", f"{run}.fastq"):
        hits = glob.glob(os.path.join(reads_dir, pattern))
        if hits:
            return hits[0]
    out = os.path.join(reads_dir, run)
    os.makedirs(out, exist_ok=True)
    bindir = os.path.dirname(tool("fasterq-dump"))
    print(f"  downloading {run}", flush=True)
    subprocess.run([os.path.join(bindir, "prefetch"), "--max-size", "50G", "-O", out, run], check=True,
                   stdout=subprocess.DEVNULL)
    subprocess.run([os.path.join(bindir, "fasterq-dump"), "--threads", "6", "--split-spot", "-O", out,
                    os.path.join(out, run, run + ".sra")], check=True, stdout=subprocess.DEVNULL)
    subprocess.run(["rm", "-rf", os.path.join(out, run)])
    return os.path.join(out, run + ".fastq")


def preset(run, read_type):
    if read_type == "pacbio":
        return "map-pb"
    q = json.load(open(READ_QUALITY)).get(run, {}).get("median_read_q") if os.path.exists(READ_QUALITY) else None
    return "lr:hq" if q is not None and q >= 18 else "map-ont"


def mutations(acc):
    return [l.rstrip("\n").split("\t") for l in open(layout.correction_path(acc))
            if l.split("\t", 1)[0] in MUTATION_TYPES]


def size_change(f, seqs):
    t = f[0]
    if t == "INS":
        return len(f[5])
    if t == "DEL":
        return -int(f[5])
    if t == "SUB":
        return len(f[6]) - int(f[5])
    if t == "CON":
        sid, rng = f[6].split(":")
        a, b = (int(x) for x in rng.split("-"))
        return abs(b - a) + 1 - int(f[5])
    return 0


def corrected_position(seq_id, pos, muts, seqs):
    """Position in the corrected sequence of original position pos (changes before it shift it)."""
    shift = 0
    for f in muts:
        if f[3] == seq_id and int(f[4]) < pos:
            shift += size_change(f, seqs)
    return pos + shift


def reads_over(bam, seq_id, start, end, exe):
    """Primary and supplementary alignments overlapping start..end: (mapq, pos, cigar ops, seq)."""
    r = subprocess.run([exe, "view", "-F", "0x104", bam, f"{seq_id}:{start}-{end}"], capture_output=True, text=True)
    out = []
    for line in r.stdout.splitlines():
        f = line.split("\t")
        out.append((int(f[4]), int(f[3]), [(int(n), o) for n, o in re.findall(r"(\d+)([MIDNSHP=X])", f[5])], f[9]))
    return out


def walk(pos, ops, seq):
    """Yield (reference position, read base or None for a deletion, insertion after it or '')."""
    r, q = pos, 0
    for i, (n, o) in enumerate(ops):
        if o in "M=X":
            for k in range(n):
                ins = ""
                if k == n - 1 and i + 1 < len(ops) and ops[i + 1][1] == "I":
                    ins = seq[q + k + 1:q + k + 1 + ops[i + 1][0]]
                yield r + k, seq[q + k], ins
            r += n
            q += n
        elif o == "I":
            q += n
        elif o == "D":
            for k in range(n):
                yield r + k, None, ""
            r += n
        elif o == "S":
            q += n


def end_of(pos, ops):
    return pos + sum(n for n, o in ops if o in "MD=XN") - 1


def check_site(f, c, ref, bam, exe):
    t, sid = f[0], f[3]
    seq = ref[sid]
    unique, multi = {}, {}
    def add(d, k):
        d[k] = d.get(k, 0) + 1
    if t in ("SNP", "SUB"):
        n = 1 if t == "SNP" else len(f[6])
        new = (f[5] if t == "SNP" else f[6]).upper()
        for mapq, pos, ops, rs in reads_over(bam, sid, c, c + n - 1, exe):
            got = {p: b for p, b, _ in walk(pos, ops, rs) if c <= p < c + n}
            if len(got) < n:
                continue
            call = "".join((got[p] or "-") for p in range(c, c + n)).upper()
            add(unique if mapq > 0 else multi, "corrected" if call == new else call)
        return unique, multi
    if t in ("INS", "DEL"):
        length = len(f[5]) if t == "INS" else int(f[5])
        # in the corrected sequence an INS added bases after c and a DEL removed bases at c: reads
        # agreeing with the original assembly have a deletion (INS) or insertion (DEL) of about that size
        lo, hi = c - WINDOW, c + WINDOW + (length if t == "INS" else 0)
        for mapq, pos, ops, rs in reads_over(bam, sid, lo, hi, exe):
            if pos > lo - FLANK or end_of(pos, ops) < hi + FLANK:
                continue
            dels = ins = 0
            run_del = 0
            for p, b, i in walk(pos, ops, rs):
                if lo <= p <= hi:
                    if b is None:
                        run_del += 1
                    else:
                        dels = max(dels, run_del)
                        run_del = 0
                    if i:
                        ins = max(ins, len(i))
            dels = max(dels, run_del)
            want = length
            close = lambda x: x >= max(1, round(0.6 * want)) and x <= round(1.5 * want) + 1
            agrees_original = close(dels) if t == "INS" else close(ins)
            add(unique if mapq > 0 else multi, "original" if agrees_original else "corrected")
        return unique, multi
    if t == "CON":
        n = abs(int(f[6].split(":")[1].split("-")[1]) - int(f[6].split(":")[1].split("-")[0])) + 1
        for mapq, pos, ops, rs in reads_over(bam, sid, c, c + n - 1, exe):
            if pos > c - FLANK or end_of(pos, ops) < c + n - 1 + FLANK:
                continue
            mism = sum(1 for p, b, _ in walk(pos, ops, rs) if c <= p < c + n and (b is None or b.upper() != seq[p - 1]))
            add(unique if mapq > 0 else multi, "under 5% mismatches" if mism / n < 0.05 else "5% or more mismatches")
        return unique, multi
    return unique, multi


def verify(row, args, exe):
    acc = row["accession"]
    runs = long_runs(row)
    if not runs:
        print(f"{acc}: no long-read runs")
        return
    muts = mutations(acc)
    work = os.path.join(args.work, acc)
    os.makedirs(work, exist_ok=True)
    corrected = residuals.reference_sequences(os.path.join(REF_DIR, row["file"]))
    fa = os.path.join(work, "corrected.fasta")
    with open(fa, "w") as f:
        for k, v in corrected.items():
            f.write(f">{k}\n{v}\n")
    run, read_type = runs[0]
    reads = fetch(run, args.reads_dir)
    bam = os.path.join(work, f"{run}.bam")
    if not os.path.exists(bam + ".bai"):
        mm, st = tool("minimap2"), exe
        x = preset(run, read_type)
        print(f"{acc}: mapping {run} ({read_type}, minimap2 -x {x})", flush=True)
        p1 = subprocess.Popen([mm, "-t", str(args.threads), "-ax", x, "--secondary=no", fa, reads],
                              stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        subprocess.run([st, "sort", "-@", "4", "-o", bam, "-"], stdin=p1.stdout, check=True)
        p1.wait()
        subprocess.run([st, "index", bam], check=True)
    print(f"{acc} {row['organism']}: {len(muts)} correction(s), checked with {run} ({read_type})")
    for f in muts:
        c = corrected_position(f[3], int(f[4]), muts, corrected)
        unique, multi = check_site(f, c, corrected, bam, exe)
        u = ", ".join(f"{k} {v}" for k, v in sorted(unique.items(), key=lambda x: -x[1])) or "no spanning reads"
        m = ", ".join(f"{k} {v}" for k, v in sorted(multi.items(), key=lambda x: -x[1]))
        print(f"  {' '.join(f[3:])[:70]:70s} (corrected {f[3]}:{c})  unique reads: {u}" + (f"; multi-mapped: {m}" if m else ""))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("accessions", nargs="*")
    p.add_argument("--all", action="store_true", help="every pair with corrections and long reads")
    p.add_argument("--reads-dir", default=READS_DIR, help="where long reads are kept")
    p.add_argument("--work", default=os.path.join("build", "verify"), help="where alignments go")
    p.add_argument("--threads", type=int, default=12)
    args = p.parse_args()
    rows = [r for r in csv_rows() if r["test_reads"] == "illumina"
            and os.path.exists(layout.correction_path(r["accession"]))
            and (args.all or r["accession"] in args.accessions)]
    exe = tool("samtools")
    for r in rows:
        if long_runs(r):
            verify(r, args, exe)


if __name__ == "__main__":
    main()
