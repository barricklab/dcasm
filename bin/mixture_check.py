#!/usr/bin/env python3
"""Check whether a long-read test's reads are a mix of genotypes, using the pair's Illumina reads.

breseq's consensus mode sets aside base substitutions seen in only part of the reads, so a test whose
reads come from a mix of two genotypes can come out clean. Nanopore reads also have systematic
errors that put a wrong base in part of the reads at some sites, so the count of such sites alone
cannot tell the two apart. The pair's Illumina reads can: a nanopore systematic error is absent
from them, but a real second genotype is there too (in all of the Illumina reads if they come from
that genotype alone, or in part of them if they come from the same mixed culture).

For each long-read test, this takes the base substitutions breseq saw at a frequency between
--low and --high (and set aside), and counts how often the Illumina reads, in the Illumina test's
breseq alignment, carry the same new base at the same site. A site is shared when at least
--shared of the Illumina reads do. Sites are found in the Illumina test's reference by their
sequence context when the two tests ran against different versions of the reference (after a
correction).

  bin/mixture_check.py --reads nanopore-hac            # every finished nanopore-hac test
  bin/mixture_check.py GCA_055388115.1 --reads nanopore-hac --sites   # and list the shared sites

The Illumina test's BAM must still be on disk (bin/run_pipeline.py deletes those of pairs with
many residuals).

Substitutions breseq called outright count too when only part of the reads support them (0.2 to
0.8 of breseq's own read counts at the site, new_cov / total_cov): consensus mode writes them with
frequency=1, so they would otherwise look like clean differences.

--illumina checks Illumina tests on their own, from breseq's output alone, for pairs without a
second read type. Illumina errors seldom put the same wrong base in a large part of the reads at one
site, except in repeats and in strand- or quality-biased contexts, so a site counts as a candidate
second genotype when the new base is in --low to --high of the reads, in at least MIN_STRAND_READS
reads on each strand, with no strand bias or quality skew (breseq's Fisher and KS p-values at least
MIN_P), in single-copy sequence (its reference context occurs once in the assembly, and the context
with the new base not at all), at 0.5 to 1.8 times the test's mean coverage. A test with at least
--min-sites candidates is flagged.

  bin/mixture_check.py --illumina                    # every Illumina test that has been run
  bin/mixture_check.py --illumina --status clean --sites
"""

import argparse
import collections
import glob
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import residuals  # noqa: E402
from make_reference import TEST_READS, csv_rows, test_reference  # noqa: E402

CONDA_ENVS = os.path.expanduser("~/snakemake-conda-envs")
CONTEXT = 15   # bases on each side used to find a site in another version of the reference


def samtools():
    for exe in sorted(glob.glob(os.path.join(CONDA_ENVS, "*", "bin", "samtools"))):
        return exe
    sys.exit("no samtools found in ~/snakemake-conda-envs")


def fasta(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        elif name:
            seqs[name].append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}


def cov_fraction(a):
    """Fraction of the reads at an RA site that have the new base, from breseq's own counts
    (new_cov / total_cov). Called mutations are written with frequency=1 whatever their reads say,
    so this is what shows a called mutation in only part of the reads."""
    try:
        new = sum(int(x) for x in str(a.get("new_cov", "0/0")).split("/"))
        total = sum(int(x) for x in str(a.get("total_cov", "0/0")).split("/"))
    except ValueError:
        return None
    return new / total if total else None


def is_substitution(a):
    ref, new = str(a.get("ref_base")).upper(), str(a.get("new_base")).upper()
    return (int(a.get("insert_position", 0)) == 0 and len(ref) == len(new) == 1
            and ref in "ACGT" and new in "ACGT")


def called_mid_frequency(acc, test_reads, low, high):
    """Substitutions breseq called (RA evidence it did not set aside) that only part of the reads
    support: [(seq_id, position, ref_base, new_base, fraction)]."""
    out = []
    for r in residuals.read_gd(residuals.gd_path(acc, test_reads)).evidence:
        a = r.attributes
        if r.type != "RA" or residuals.rejected(r) or not is_substitution(a):
            continue
        f = cov_fraction(a)
        if f is not None and low <= f <= high:
            out.append((a["seq_id"], int(a["position"]), str(a["ref_base"]).upper(), str(a["new_base"]).upper(), f))
    return out


def data_dir(acc, test_reads):
    return residuals.out_path(acc, test_reads, "data", acc, "data")


def mid_frequency_substitutions(acc, test_reads, low, high):
    """[(seq_id, position, ref_base, new_base, frequency)] set aside at a mid frequency."""
    gd = residuals.read_gd(residuals.gd_path(acc, test_reads))
    out = []
    for r in gd.evidence:
        a = r.attributes
        if r.type != "RA" or a.get("frequency") in (None, "NA"):
            continue
        if int(a.get("insert_position", 0)) != 0 or not (str(a.get("ref_base")).upper() in "ACGT"
                                                         and str(a.get("new_base")).upper() in "ACGT"):
            continue   # an indel, or no new base called (NONE)
        f = float(a["frequency"])
        if low <= f <= high:
            out.append((a["seq_id"], int(a["position"]), str(a["ref_base"]).upper(), str(a["new_base"]).upper(), f))
    return out


def place(sites, long_seqs, short_seqs):
    """The Illumina reference's position of each site: the same one when the sequences agree there,
    else the one unique place its context occurs (None if it occurs in none or several)."""
    placed = []
    for sid, pos, ref, new, f in sites:
        a, b = long_seqs.get(sid, ""), short_seqs.get(sid, "")
        if a == b:
            placed.append((sid, pos))
            continue
        left, right = a[max(0, pos - 1 - CONTEXT):pos - 1], a[pos:pos + CONTEXT]
        hits = [m.start() for m in re.finditer(re.escape(left) + ref + re.escape(right), b)] if left and right else []
        placed.append((sid, hits[0] + len(left) + 1) if len(hits) == 1 else None)
    return placed


def illumina_counts(bam, ref_fasta, positions, exe):
    """{(seq_id, position): (depth, {base: count})} from one mpileup pass over the positions."""
    bed = bam + ".mixture_sites.bed"
    with open(bed, "w") as f:
        for sid, pos in sorted(set(p for p in positions if p)):
            f.write(f"{sid}\t{pos - 1}\t{pos}\n")
    r = subprocess.run([exe, "mpileup", "-l", bed, "-f", ref_fasta, "-Q", "0", "-q", "0", "-B", "-d", "100000", bam],
                       capture_output=True, text=True)
    os.remove(bed)
    out = {}
    for line in r.stdout.splitlines():
        f = line.split("\t")
        if len(f) < 5:
            continue
        s = re.sub(r"\^.", "", f[4]).replace("$", "")
        bases, i = collections.Counter(), 0
        while i < len(s):           # drop the inserted and deleted bases that follow a read's base
            if s[i] in "+-":
                m = re.match(r"[+-](\d+)", s[i:])
                i += len(m.group(0)) + int(m.group(1))
                continue
            bases[s[i].upper()] += 1
            i += 1
        out[(f[0], int(f[1]))] = (int(f[3]), bases)
    return out


def shared_sites(row, low=0.2, high=0.8, shared=0.2, exe=None):
    """How many of a long-read test's mid-frequency substitutions the Illumina reads share, or None
    when the Illumina test's BAM is gone."""
    acc, t = row["accession"], row["test_reads"]
    long_dir, short_dir = data_dir(acc, t), data_dir(acc, "illumina")
    bam = os.path.join(short_dir, "reference.bam")
    if not os.path.exists(bam):
        return None
    sites = mid_frequency_substitutions(acc, t, low, high)
    if not sites:
        return 0
    placed = place(sites, fasta(os.path.join(long_dir, "reference.fasta")), fasta(os.path.join(short_dir, "reference.fasta")))
    counts = illumina_counts(bam, os.path.join(short_dir, "reference.fasta"), placed, exe or samtools())
    n = 0
    for (sid, pos, ref, new, f), p in zip(sites, placed):
        depth, bases = counts.get(p, (0, {})) if p else (0, {})
        if depth >= 10 and bases.get(new, 0) / depth >= shared:
            n += 1
    return n


def mixture_sites(row, mean_coverage=None):
    """The mixture_sites value of a test: candidate second-genotype sites of an Illumina test, or
    the long-read sites the Illumina reads share; '' when it cannot be told."""
    class Defaults:
        low, high, shared = 0.2, 0.8, 0.2
    r = dict(row)
    if mean_coverage not in (None, ""):
        r["mean_coverage"] = mean_coverage
    if row["test_reads"] == "illumina":
        return len(illumina_candidates(r, Defaults))
    n = shared_sites(row)
    if n is None and row["test_reads"] == "pacbio-hifi":
        # no Illumina reads to compare with: HiFi reads are accurate enough to be checked on their own
        return len(illumina_candidates(r, Defaults))
    called = len(called_mid_frequency(row["accession"], row["test_reads"], Defaults.low, Defaults.high))
    return called if n is None and called else ("" if n is None else n + called)


def check(row, args, exe):
    acc, t = row["accession"], row["test_reads"]
    long_dir, short_dir = data_dir(acc, t), data_dir(acc, "illumina")
    bam = os.path.join(short_dir, "reference.bam")
    if not os.path.exists(bam):
        return f"{acc}: no Illumina BAM (deleted after its run); rerun its Illumina test to check it"
    sites = mid_frequency_substitutions(acc, t, args.low, args.high)
    if not sites:
        return f"{acc}: no mid-frequency substitutions"
    long_seqs = fasta(os.path.join(long_dir, "reference.fasta"))
    short_seqs = fasta(os.path.join(short_dir, "reference.fasta"))
    placed = place(sites, long_seqs, short_seqs)
    counts = illumina_counts(bam, os.path.join(short_dir, "reference.fasta"), placed, exe)
    shared, absent, low_cov, unplaced = [], 0, 0, 0
    for (sid, pos, ref, new, f), p in zip(sites, placed):
        if not p:
            unplaced += 1
            continue
        depth, bases = counts.get(p, (0, {}))
        if depth < 10:
            low_cov += 1
            continue
        frac = bases.get(new, 0) / depth
        if frac >= args.shared:
            shared.append((sid, pos, ref, new, f, frac, depth))
        elif frac < 0.05:
            absent += 1
    n = len(sites)
    verdict = ("MIXTURE?" if len(shared) >= max(3, 0.2 * (n - low_cov - unplaced)) else "ok")
    text = (f"{acc} [{t}] {row['organism'][:34]:34s} {n:4d} mid-frequency substitutions: {len(shared):3d} shared with "
            f"Illumina, {absent:3d} absent from Illumina, {low_cov} with little Illumina coverage, {unplaced} not placed  {verdict}")
    if args.sites and shared:
        text += "\n" + "\n".join(f"    {sid}:{pos} {ref}>{new}  {t} {f:.2f}  Illumina {frac:.2f} of {depth}"
                                 for sid, pos, ref, new, f, frac, depth in shared)
    return text


MIN_STRAND_READS = 3
MIN_P = 0.01


def rc(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def strands(text):
    try:
        return [int(x) for x in str(text).split("/")]
    except ValueError:
        return [0, 0]


def illumina_candidates(row, args):
    """Mid-frequency substitutions of a test with accurate reads (Illumina, or PacBio HiFi on its own)
    that look like a second genotype."""
    acc = row["accession"]
    seqs = residuals.reference_sequences(os.path.join(residuals.REF_DIR, test_reference(row)))
    genome = "|".join(seqs.values())
    mean = float(row["mean_coverage"] or 0)
    out = []
    for r in residuals.read_gd(residuals.gd_path(acc, row["test_reads"])).evidence:
        a = r.attributes
        if r.type != "RA" or not is_substitution(a):
            continue
        ref, new = str(a.get("ref_base")).upper(), str(a.get("new_base")).upper()
        # breseq's estimate for a site it set aside; the read counts for one it called (frequency=1)
        if residuals.rejected(r) and a.get("frequency") not in (None, "NA"):
            f = float(a["frequency"])
        else:
            f = cov_fraction(a)
        if f is None or not args.low <= f <= args.high:
            continue
        if min(strands(a.get("new_cov"))) < MIN_STRAND_READS:
            continue
        if float(a.get("fisher_strand_p_value", 1)) < MIN_P or float(a.get("ks_quality_p_value", 1)) < MIN_P:
            continue
        depth = sum(strands(a.get("total_cov")))
        if mean and not 0.5 * mean <= depth <= 1.8 * mean:
            continue
        seq, pos = seqs.get(a["seq_id"], ""), int(a["position"])
        left, right = seq[max(0, pos - 1 - CONTEXT):pos - 1], seq[pos:pos + CONTEXT]
        ref_k, alt_k = left + ref + right, left + new + right
        if genome.count(ref_k) + genome.count(rc(ref_k)) != 1 or genome.count(alt_k) + genome.count(rc(alt_k)):
            continue
        out.append((a["seq_id"], pos, ref, new, f, depth))
    return out


def illumina_main(args):
    rows = [r for r in csv_rows() if r["test_reads"] == "illumina" and r["file"]
            and (not args.accessions or r["accession"] in args.accessions)
            and (not args.status or r["status"] == args.status)
            and os.path.exists(residuals.gd_path(r["accession"], "illumina"))]
    flagged = 0
    for r in rows:
        sites = illumina_candidates(r, args)
        if len(sites) >= args.min_sites:
            flagged += 1
        if sites or not args.flagged_only:
            mark = "MIXTURE?" if len(sites) >= args.min_sites else ""
            print(f"{r['accession']} {r['status']:12s} {r['organism'][:34]:34s} {len(sites):3d} candidate site(s) {mark}", flush=True)
            if args.sites:
                for sid, pos, ref, new, f, depth in sites:
                    print(f"    {sid}:{pos} {ref}>{new}  {f:.2f} of {depth}")
    print(f"{flagged} of {len(rows)} Illumina tests have at least {args.min_sites} candidate sites")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("accessions", nargs="*")
    p.add_argument("--reads", default="nanopore-hac", choices=TEST_READS[1:])
    p.add_argument("--low", type=float, default=0.2, help="lowest long-read frequency of a site")
    p.add_argument("--high", type=float, default=0.8, help="highest long-read frequency of a site")
    p.add_argument("--shared", type=float, default=0.2, help="least Illumina frequency of the base to call a site shared")
    p.add_argument("--sites", action="store_true", help="list the shared (or candidate) sites")
    p.add_argument("--illumina", action="store_true", help="check Illumina tests on their own")
    p.add_argument("--status", help="with --illumina: only tests with this status")
    p.add_argument("--min-sites", type=int, default=3, help="with --illumina: candidates that flag a test")
    p.add_argument("--flagged-only", action="store_true", help="with --illumina: print only tests with candidates")
    args = p.parse_args()
    if args.illumina:
        return illumina_main(args)
    exe = samtools()
    rows = [r for r in csv_rows() if r["test_reads"] == args.reads
            and (not args.accessions or r["accession"] in args.accessions)
            and os.path.exists(residuals.gd_path(r["accession"], args.reads))]
    for r in rows:
        print(check(r, args, exe), flush=True)


if __name__ == "__main__":
    main()
