#!/usr/bin/env python3
"""Correct a reference so that it matches the reads it was assembled from, using gdtools APPLY.

A pair is meant to give no breseq predictions. When an assembly has a few errors that its reads
clearly disagree with (a homopolymer indel, a mis-copied terminal repeat), the pair can be kept by
applying those changes to the reference. The changes are curated by hand in a GenomeDiff,
dcasm/correction/<accession>.gd, written in the coordinates of the GenBank assembly; applying it to
the ISEScan-annotated reference dcasm/isescan/<accession>.gbk.gz gives the final reference
dcasm/reference/<accession>.gbk.gz, which the pair then uses.

  bin/correct_reference.py init  GCA_052433285.1   # dcasm/correction/<acc>.gd from the breseq residuals
  (edit dcasm/correction/GCA_052433285.1.gd: drop or change calls, add others)
  bin/correct_reference.py apply GCA_052433285.1   # build the corrected reference
  bin/residuals.py run GCA_052433285.1 --redo      # check it: there should be no residuals now
                                                   # (and each long-read test, with --reads TYPE)

init copies the mutation lines of the pair's breseq run (its Illumina test, or --reads TYPE) into
the GenomeDiff, so curation starts from
what breseq predicted; it will not overwrite a GenomeDiff that exists without --force. apply runs
gdtools APPLY with the gdtools of the breseq build that made the residual calls, notes in each
record's COMMENT that the sequence now differs from GenBank, points every row of the assembly (one
per test) at the reference, records `n_corrections`, and sets each test back to pending until
breseq has been run on it again (except a test rejected in review). A correction file with no
mutation lines makes the final reference a copy of the annotated one again.

The corrections are always applied to the GenBank+ISEScan reference, so every call in the GenomeDiff
is in GenBank coordinates. A residual found by a later run against the corrected reference is in the
corrected coordinates, and has to be converted before it is added (a correction that changes the
length shifts every position after it).

A sequence whose two ends are joined in the reads (read pairs and split reads run straight from the
last base into the first, so breseq reports a DP joining 1 and the sequence length) but that GenBank
records as linear is marked circular with breseq's #=TOPOLOGY header line (breseq-prerelease cd63dd53
or later), which gdtools APPLY carries out before the mutations in the same GenomeDiff:

  #=TOPOLOGY	MK994515	CIRCULAR

(or LINEAR). A GenomeDiff with #=TOPOLOGY lines is applied with the newest installed breseq-prerelease
gdtools unless --gdtools says otherwise. Each #=TOPOLOGY line counts as one correction in
n_corrections.

Changes for one read technology only. A test can need changes that are not the organism's sequence
but its reads' systematic errors (nanopore reads call long homopolymers short, say). For a test to
come out clean anyway, those go in dcasm/correction/<accession>.<test_reads>.gd, in the
coordinates of the assembly's reference (the corrected one if there is one), which is what the
test's residuals are in:

  bin/correct_reference.py init  GCA_062080418.1 --reads nanopore-hac --test
  bin/correct_reference.py apply GCA_062080418.1 --reads nanopore-hac
  bin/residuals.py run GCA_062080418.1 --reads nanopore-hac --redo

Overlapping changes stay in GenBank coordinates, chained with GenomeDiff attributes: before=ID applies
an entry before entry ID (a SUB that replaces a stretch already holding point corrections is applied
after them, the corrections carrying before=<SUB id>), and within=ID:k places an entry inside bases
another one adds (base k of an INS; within=ID alone for the new element of a MOB; copy k of an AMP).
gdtools grows a pending entry's size by every change applied inside it first, so sizes are written in
GenBank coordinates too. INT and CON copy their donor from the uncorrected sequence, while AMP copies
the corrected one: to move corrected sequence (rotating a linear record that carries corrections), all
corrections carry before=<AMP id>, the AMP duplicates the record, and DELs within=<AMP id>:1 and :2 cut
each copy (GCA_024347835.1).

The end-user command bin/dcasm build makes the same files from the NCBI downloads with the breseq
pinned in environment.yml; apply, for curation, uses the gdtools of the breseq build that made the
residual calls.

apply --reads builds dcasm/reference/<accession>.<test_reads>.gbk.gz from the
assembly's reference, says in its COMMENT that it is for those reads only, and points only that
test at it (test_file, n_test_corrections); the assembly's other tests are not touched. apply without
--reads rebuilds the assembly's reference and then every test's own reference on top of it.
"""

import argparse
import glob
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import build  # noqa: E402
import layout  # noqa: E402
from build import mutation_lines, topology_lines  # noqa: E402
from make_reference import TEST_READS, csv_lock, csv_rows, write_csv  # noqa: E402
import residuals  # noqa: E402


def newest_prerelease_gdtools():
    """gdtools of the newest breseq-prerelease installed in brefito's conda envs (by its dev number)."""
    best = None
    for meta in glob.glob(os.path.join(CONDA_ENVS, "*", "conda-meta", "breseq-prerelease-*.json")):
        m = re.search(r"dev(\d+)", os.path.basename(meta))
        exe = os.path.join(os.path.dirname(os.path.dirname(meta)), "bin", "gdtools")
        if m and os.path.exists(exe) and (best is None or int(m.group(1)) > best[0]):
            best = (int(m.group(1)), exe)
    return best[1] if best else None


def set_reference(acc, name, n):
    """Point every row of the assembly at reference `name`; each test runs again (status pending)
    unless it was rejected in review."""
    with csv_lock():
        rows = csv_rows()
        for r in rows:
            if r["accession"] == acc:
                r.update({"file": name, "n_corrections": n})
                if r["review"] != "reject":
                    r["status"] = "pending"
        write_csv(rows)


def program_of(acc, test_reads="illumina"):
    path = residuals.gd_path(acc, test_reads)
    for line in open(path, errors="replace"):
        if line.startswith("#=PROGRAM"):
            return line.split("\t", 1)[-1].strip()
        if not line.startswith("#"):
            break
    return ""


CONDA_ENVS = os.path.expanduser("~/snakemake-conda-envs")


def find_gdtools(program):
    """The gdtools of the breseq build that reports `program` (its #=PROGRAM line)."""
    for exe in sorted(glob.glob(os.path.join(CONDA_ENVS, "*", "bin", "gdtools"))):
        breseq = os.path.join(os.path.dirname(exe), "breseq")
        if not os.path.exists(breseq):
            continue
        r = subprocess.run([breseq, "--version"], capture_output=True, text=True)
        if program and program in (r.stdout + r.stderr):
            return exe
    return None


def cmd_init(args):
    rows = {(r["accession"], r["test_reads"]): r for r in csv_rows()}
    for acc in args.accessions:
        out = layout.correction_path(acc, args.reads if args.test else None)
        row = rows.get((acc, args.reads))
        if args.test and row and row.get("test_file") and not args.force:
            print(f"{acc} [{args.reads}]: the test already runs against its own reference ({row['test_file']}), "
                  f"so its residuals are not in the coordinates of the assembly's reference; pass --force "
                  f"to start {out} from them anyway")
            continue
        if os.path.exists(out) and not args.force:
            print(f"{out} exists; pass --force to start it again from the breseq residuals")
            continue
        gd = residuals.gd_path(acc, args.reads)
        if not os.path.exists(gd):
            sys.exit(f"{acc}: no {args.reads} breseq run yet (bin/residuals.py run {acc} --reads {args.reads})")
        lines = []
        for l in mutation_lines(gd):
            f = l.split("\t")
            # ids are cleared, so a hand edit does not renumber anything; key=value fields that
            # breseq adds for display are kept, since gdtools APPLY ignores what it does not use
            lines.append("\t".join([f[0], ".", "."] + f[3:]))
        with open(out, "w") as f:
            f.write("#=GENOME_DIFF\t1.0\n")
            f.write(f"#=PROGRAM\t{program_of(acc, args.reads)}\n")
            for l in lines:
                f.write(l + "\n")
        print(f"{out}: {len(lines)} correction(s) from the breseq residuals; curate, then run apply")


def gdtools_for(acc, args):
    """gdtools of the breseq build that made the calls the corrections were curated from."""
    if args.gdtools:
        return args.gdtools
    for t in TEST_READS:
        if os.path.exists(residuals.gd_path(acc, t)):
            gdtools = find_gdtools(program_of(acc, t))
            if gdtools:
                return gdtools
    sys.exit("could not find the gdtools of the breseq build that made the calls; pass --gdtools")


def apply_shared(acc, args):
    """Build the assembly's final reference from its correction file; every test runs again."""
    gd = layout.correction_path(acc)
    n = len(mutation_lines(gd)) if os.path.exists(gd) else 0
    topology = topology_lines(gd) if os.path.exists(gd) else []
    gdtools = None
    if n or topology:
        gdtools = args.gdtools or (newest_prerelease_gdtools() if topology else None) or gdtools_for(acc, args)
    count = build.build_assembly_reference(acc, gdtools)
    set_reference(acc, layout.reference_name(acc), count)
    if not count:
        print(f"{acc}: no corrections; {layout.reference_path(acc)} is the annotated reference")
        return
    print(f"{acc}: applied {n} correction(s)"
          + (f", topology {' '.join(f'{a} {b.lower()}' for a, b in topology)}" if topology else "")
          + f" -> {layout.reference_path(acc)}; rerun bin/residuals.py run {acc} --redo")


def set_test_reference(acc, test_reads, name, n):
    """Point one test at its own reference (or back at the assembly's, with name ''); it runs again
    unless it was rejected in review."""
    with csv_lock():
        rows = csv_rows()
        for r in rows:
            if r["accession"] == acc and r["test_reads"] == test_reads:
                r.update({"test_file": name, "n_test_corrections": n if name else ""})
                if r["review"] != "reject":
                    r["status"] = "pending"
        write_csv(rows)


def apply_tests(acc, args, only=None):
    """Build each test's own reference: the assembly's reference with <acc>.<test_reads>.gd."""
    rows = [r for r in csv_rows() if r["accession"] == acc and (only is None or r["test_reads"] == only)]
    for r in rows:
        t = r["test_reads"]
        gd, out = layout.correction_path(acc, t), layout.reference_path(acc, t)
        n = len(mutation_lines(gd)) if os.path.exists(gd) else 0
        if not n:
            if r.get("test_file"):
                if os.path.exists(out):
                    os.remove(out)
                set_test_reference(acc, t, "", 0)
                print(f"{acc} [{t}]: no changes in {gd}; the test uses the assembly's reference again")
            continue
        build.build_test_reference(acc, t, gdtools_for(acc, args))
        set_test_reference(acc, t, layout.reference_name(acc, t), n)
        print(f"{acc} [{t}]: applied {n} {t}-only change(s) to {r['file']} -> {out}; "
              f"rerun bin/residuals.py run {acc} --reads {t} --redo")


def cmd_apply(args):
    known = {r["accession"] for r in csv_rows()}
    for acc in args.accessions:
        if acc not in known:
            sys.exit(f"{acc}: not in assemblies.csv")
        if not os.path.exists(layout.annotated_path(acc)):
            sys.exit(f"{layout.annotated_path(acc)}: build it first (bin/dcasm build {acc}, or "
                     f"bin/make_reference.py {acc} for a new assembly)")
        if args.reads:
            # one test's own changes only: the assembly's reference and its other tests are untouched
            apply_tests(acc, args, only=args.reads)
        else:
            apply_shared(acc, args)
            # the assembly's reference changed (or may have), so every test's own reference is rebuilt on it
            apply_tests(acc, args)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("init", help="start dcasm/correction/<acc>.gd from the breseq residuals")
    s.add_argument("accessions", nargs="+")
    s.add_argument("--force", action="store_true", help="overwrite an existing correction file")
    s.add_argument("--reads", default="illumina", choices=TEST_READS, help="the test whose residuals to start from")
    s.add_argument("--test", action="store_true",
                   help="start the test's own dcasm/correction/<acc>.<reads>.gd (changes for that read technology only)")
    s.set_defaults(fn=cmd_init)
    s = sub.add_parser("apply", help="apply dcasm/correction/<acc>.gd to build dcasm/reference/<acc>.gbk.gz")
    s.add_argument("accessions", nargs="+")
    s.add_argument("--gdtools", help="gdtools to use (default: the build that made the breseq calls)")
    s.add_argument("--reads", choices=TEST_READS,
                   help="rebuild only this test's own reference (from dcasm/correction/<acc>.<reads>.gd)")
    s.set_defaults(fn=cmd_apply)
    args = p.parse_args()
    args.fn(args)


if __name__ == "__main__":
    main()
