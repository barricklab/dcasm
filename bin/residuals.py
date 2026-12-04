#!/usr/bin/env python3
"""Run breseq with a pair's reads against its committed reference, and record the result.

A pair is useful only if breseq predicts no mutations when the reads an assembly was built from are
mapped back to it. Each row of assemblies.csv is one such test: an assembly and one read set, named
by test_reads (illumina, or a long-read type such as nanopore-hac for accurate nanopore reads), using
the runs in test_runs. This runs brefito's predict-mutations-breseq (breseq's own alignment, for long
reads too) for the requested tests and writes into each row:

  n_residual           mutations breseq predicted (SNP SUB DEL INS MOB AMP CON INV), except
                       homopolymer indels
  n_homopolymer_indel  INS and DEL that only lengthen or shorten a run of one base at least
                       HOMOPOLYMER_MIN long in the reference: the characteristic error of nanopore
                       reads, so they do not keep a nanopore test from being clean (they do for
                       every other test)
  ev_ra ... ev_pd      breseq's evidence of each type that was not rejected or ignored (reject=,
                       consensus_reject=, polymorphism_reject=, ignore=), whether or not it was
                       assigned to a mutation (RA MC JC UN CN DP MP PD; see EVIDENCE_TYPES)
  mean_coverage        average read depth over the reference, from breseq's summary.json
  coverage_dispersion  variance / mean of the fitted coverage distribution on the largest sequence
                       (1 for perfectly Poisson-even coverage; uneven libraries give many MC)
  mixture_sites        sites where part of the reads look like a second genotype (bin/mixture_check.py):
                       for an Illumina test, mid-frequency substitutions in single-copy sequence with
                       no strand or quality bias; for a long-read test, mid-frequency substitutions
                       the Illumina reads share. MAX_MIXTURE_SITES or more rejects the test
  breseq_minutes       wall time of the breseq run (from its brefito log: created when breseq
                       started, last written when it finished)
  breseq_min_per_gb    breseq_minutes per Gb of reads breseq analyzed; a run at SLOW_FACTOR or more
                       times the median for its kind of test, and taking SLOW_MINUTES or more, gets
                       an automatic note as a target for breseq optimization
  test_breseq_version  the breseq that ran the test, from its output.gd's #=PROGRAM (e.g. 0.50.0
                       revision 687fe1f4590d)
  status               clean when n_residual is 0 (and n_homopolymer_indel is, unless it is a
                       nanopore test) and the reads are not a mapped-BAM upload, else residual;
                       low-coverage instead of clean when more than MAX_UN_FRACTION (20%) of the
                       reference is UN, or the mean coverage is under 40-fold

and writes dcasm/residual/<accession>.<test_reads>.gd: the mutations and every piece of
evidence breseq did not reject or ignore except UN (regions where breseq could not call a base,
which are not evidence of a difference; their count stays in ev_un), from the latest run against the reference the pair uses
(after any corrections), so what is left can be looked at without the breseq output.

  bin/residuals.py run GCA_019263745.1 GCA_004126515.1   # these pairs' Illumina tests
  bin/residuals.py run --built                           # every Illumina test not yet run
  bin/residuals.py add GCA_062080418.1 --reads nanopore-hac --read-q 22.4   # a long-read test row
  bin/residuals.py run GCA_062080418.1 --reads nanopore-hac                 # ... and run it
  bin/residuals.py summarize --built                     # re-read finished runs into assemblies.csv
  bin/residuals.py show GCA_004126515.1                  # list a test's residual mutations

Each kind of test has its own brefito directory and sheet, written from assemblies.csv each time:
build/residuals/ for Illumina tests and build/residuals-<test_reads>/ for each long-read type. Each
assembly is a sample of its own there, named by its accession, with the test's runs and its own
reference row pointing at its file in dcasm/reference/. brefito then schedules the downloads and breseq
runs of all the requested tests together. Reads are fetched from the SRA with the SRA Toolkit and
deleted once a test's breseq run is done (--keep-reads keeps them); breseq's output in
<directory>/breseq-references/ is always kept. Every test is run with -l 120 (reads for about
120-fold coverage) and no other options; accurate long reads need no -x.
"""

import argparse
import collections
import csv
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time

import genomediff
import gzip
import re

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_reference import (BREFITO_BIN, EVIDENCE_TYPES, FIELDS, REF_DIR, TEST_FIELDS,  # noqa: E402
                            TEST_READS, brefito_env, choose_test_run, csv_lock, csv_rows, runs_for_test,
                            COVERAGE_EXCEPTIONS, test_reference, test_runs, update_row, write_csv)
import layout  # noqa: E402
import sra_source  # noqa: E402

PREFIX = "breseq-references"
MUTATION_TYPES = {"SNP", "SUB", "DEL", "INS", "MOB", "AMP", "CON", "INT", "INV"}
DEFAULT_CORES = 24
DEFAULT_THREADS = 8          # breseq threads per run; cores / threads runs go at once
# breseq options for every test: enough reads for 120-fold coverage, as in dcamp (long-read runs
# can be several hundred fold); accurate long reads need no -x
DEFAULT_BRESEQ_OPTIONS = "-l 120"
# noisier nanopore reads (accuracy not stated, or a fast basecalling model) also get breseq's -x
NOISY_NANOPORE = {"nanopore", "nanopore-fast"}


def work_dir(test_reads="illumina"):
    """The brefito directory of one kind of test."""
    return os.path.join("build", "residuals" if test_reads == "illumina" else "residuals-" + test_reads)


WORK = work_dir()   # the Illumina tests' directory


def write_sheet(rows, test_reads):
    """<work dir>/data.csv for every row of this kind of test whose reference has been built."""
    work = work_dir(test_reads)
    os.makedirs(work, exist_ok=True)
    lines = [["sample", "type", "setting"]]
    for r in rows:
        if r["test_reads"] != test_reads:
            continue
        # the test's reference: the GenBank+ISEScan reference, one corrected by correct_reference.py,
        # or the test's own (test_file: corrected further for its read technology)
        ref = layout.test_reference_path(r)
        if not r["file"] or not os.path.exists(ref) or not test_runs(r):
            continue
        for run, t in test_runs(r):
            lines.append([r["accession"], t, "sra://" + run])
        # brefito symlinks a bare existing path, so the run uses exactly the committed file
        lines.append([r["accession"], "reference", os.path.relpath(ref, work)])
    with open(os.path.join(work, "data.csv"), "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(lines)
    return {l[0] for l in lines[1:]}


def label(row):
    """How a test is named in messages: its accession, and its read set unless it is Illumina."""
    return row["accession"] + ("" if row["test_reads"] == "illumina" else f" [{row['test_reads']}]")


def out_path(acc, test_reads, *parts):
    return os.path.join(work_dir(test_reads), PREFIX, *parts)


def gd_path(acc, test_reads="illumina"):
    return out_path(acc, test_reads, "gd", acc + ".gd")


def summary_path(acc, test_reads="illumina"):
    return out_path(acc, test_reads, "data", acc, "data", "summary.json")


def rejected(record):
    """Whether breseq set this evidence aside: it has a reject, consensus_reject,
    polymorphism_reject or ignore field (ignore= marks, e.g., read pairs spanning the origin of a
    circular chromosome)."""
    return any(f in record.attributes for f in REJECT_FIELDS)


def read_gd(path):
    with open(path) as f:
        return genomediff.GenomeDiff.read(f)


def parse_gd(path):
    """(mutation lines, {evidence type: non-rejected count}, #=PROGRAM) from a breseq output.gd."""
    gd = read_gd(path)
    evidence = collections.Counter()
    for r in gd.evidence:
        if not rejected(r):
            if r.type not in EVIDENCE_TYPES:
                print(f"  WARNING: {path}: evidence type {r.type} is not counted (add it to EVIDENCE_TYPES)")
            evidence[r.type] += 1
    return [str(m) for m in gd.mutations], evidence, gd.metadata.get("PROGRAM", "")


def program_version(program):
    """'0.50.0 revision 687fe1f4590d' from a GenomeDiff #=PROGRAM value 'breseq 0.50.0 revision ...'
    (the form test_breseq_version has)."""
    return re.sub(r"^breseq\s+", "", program.strip())


# Homopolymer indels: an INS or DEL of one repeated base in a run of that base at least this long
# in the reference (counting the run before the change). Nanopore reads miscount long runs, so these
# are their own category; breseq marks only runs of 5 or more (repeat_*), so runs are measured here.
HOMOPOLYMER_MIN = 4
_SEQUENCES = {}


def reference_sequences(path):
    """{seq_id: sequence} from a GenBank flat file (gzipped or not), cached."""
    if path not in _SEQUENCES:
        opener = gzip.open if path.endswith(".gz") else open
        seqs = {}
        with opener(path, "rt") as f:
            text = f.read()
        for record in re.split(r"(?m)^(?=LOCUS )", text):
            m = re.match(r"LOCUS\s+(\S+)", record)
            if not m or "\nORIGIN" not in record:
                continue
            origin = record.split("\nORIGIN", 1)[1].split("\n//", 1)[0]
            seqs[m.group(1)] = re.sub(r"[^A-Za-z]", "", origin).upper()
        _SEQUENCES[path] = seqs
    return _SEQUENCES[path]


def homopolymer_run(seq, left, right, base):
    """Length of the run of `base` in seq that spans 0-based positions left..right (a run may be
    empty on either side)."""
    i = left
    while i >= 0 and seq[i] == base:
        i -= 1
    j = right
    while j < len(seq) and seq[j] == base:
        j += 1
    return j - i - 1


def is_homopolymer_indel(m, seqs):
    """Whether a genomediff mutation only changes the length of a homopolymer run of at least
    HOMOPOLYMER_MIN bases."""
    if m.type not in ("INS", "DEL"):
        return False
    seq = seqs.get(m.attributes.get("seq_id"))
    if not seq:
        return False
    pos = int(m.attributes["position"]) - 1          # 0-based
    if m.type == "DEL":
        size = int(m.attributes.get("size", 0))
        deleted = seq[pos:pos + size]
        if size < 1 or len(set(deleted)) != 1:
            return False
        return homopolymer_run(seq, pos, pos + size - 1, deleted[0]) >= HOMOPOLYMER_MIN
    new = str(m.attributes.get("new_seq", "")).upper()
    if not new or len(set(new)) != 1:
        return False
    # INS after position pos+1 (1-based): the run can include the bases on either side
    return homopolymer_run(seq, pos, pos + 1, new[0]) >= HOMOPOLYMER_MIN


def split_homopolymer_indels(path, ref):
    """(other mutation lines, homopolymer indel lines) of a breseq output.gd."""
    seqs = reference_sequences(ref)
    other, hp = [], []
    for m in read_gd(path).mutations:
        (hp if is_homopolymer_indel(m, seqs) else other).append(str(m))
    return other, hp


def is_nanopore_test(test_reads):
    return test_reads.startswith("nanopore")


def evidence_text(evidence):
    return " ".join(f"{t}={evidence[t]}" for t in EVIDENCE_TYPES if evidence[t]) or "none"


def coverage_dispersion(acc, test_reads="illumina"):
    """variance / mean of breseq's fitted coverage distribution on the largest sequence, or ''."""
    path = summary_path(acc, test_reads)
    try:
        refs = json.load(open(path))["references"]["reference"]
        main = max(refs.values(), key=lambda v: v.get("length", 0))
        v = main.get("coverage_nbinom_relative_variance") or main.get("coverage_relative_variance")
        return round(v, 2) if v else ""
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return ""


# A pair counts as clean only with enough reads that really come from its genome: mostly reads
# from another genome (the host of a phage lysate, a contaminant, the wrong SRA run) make it
# useless, and too little coverage means breseq could not have seen a residual if there was one.
MIN_MAPPED_FRACTION = 0.5
MIN_CLEAN_COVERAGE = 40.0
# A test with more of its reference than this in UN (bases breseq could not call, for lack of usable
# reads) is not clean, whatever its mean coverage: e.g. reads deposited in genome order, of which an
# old breseq's -l took only the first, covered a phage's two ends and nothing else.
MAX_UN_FRACTION = 0.20
# More residual mutations than this means the reads are not from the assembled strain (a related
# strain, a swapped or mislabelled run) or the assembly is too poor to correct: reject the pair.
MAX_RESIDUALS = 100
# This many sites with a second genotype in part of the reads means the culture is heterogeneous:
# reject the test (pairs with known polymorphisms are not kept).
MAX_MIXTURE_SITES = 10


def mapped_fraction(acc, test_reads="illumina"):
    """Fraction of the reads breseq analyzed that mapped to the reference, or '' if unknown."""
    path = summary_path(acc, test_reads)
    try:
        s = json.load(open(path))
        total = s["reads"]["total_reads"]
        mapped = sum(v.get("num_reads_mapped_to_reference", 0) for v in s["references"]["reference"].values())
        return round(mapped / total, 3) if total else ""
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return ""


def mean_coverage(acc, test_reads="illumina"):
    """Length-weighted average coverage from breseq's summary.json, or '' if it cannot be read."""
    path = summary_path(acc, test_reads)
    try:
        refs = json.load(open(path))["references"]["reference"]
        total = sum(v.get("length", 0) for v in refs.values())
        cov = sum(v.get("coverage_average", 0) * v.get("length", 0) for v in refs.values())
        return round(cov / total, 1) if total else ""
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return ""


# Fields breseq uses to set evidence aside
REJECT_FIELDS = ["reject", "consensus_reject", "polymorphism_reject", "ignore"]

# Header lines of breseq's output.gd that are not kept in a residuals GD: #=READSEQ, #=REFSEQ and
# #=COMMAND name local files, and the rest change with every run, so keeping them would give every
# file a diff each time a pair is re-run even when the calls are the same (as in dcamp).
DROP_HEADERS = ("#=NOTE", "#=READSEQ", "#=REFSEQ", "#=COMMAND", "#=TITLE", "#=CREATED", "#=CONVERTED-BASES",
                "#=CONVERTED-READS", "#=INPUT-BASES", "#=INPUT-READS", "#=MAPPED-BASES", "#=MAPPED-READS")


# Huge outliers in breseq run time only: CPU contention alone slows a run 2-3 fold, not 5
SLOW_FACTOR = 5.0
SLOW_MINUTES = 30.0
MIN_MINUTES_FOR_RATE = 10.0   # shorter runs are mostly fixed setup time, so their rate means little


def run_time(acc, test_reads="illumina"):
    """(wall minutes, minutes per Gb of reads analyzed) of a test's breseq run, or ('', '')."""
    log = os.path.join(work_dir(test_reads), "logs", f"{PREFIX}-{acc}.log")
    try:
        st = os.stat(log)
        minutes = (st.st_mtime - st.st_birthtime) / 60
        gb = json.load(open(summary_path(acc, test_reads)))["reads"]["total_bases"] / 1e9
    except (OSError, ValueError, KeyError, AttributeError):
        return "", ""
    return round(minutes, 1), (round(minutes / gb, 1) if gb else "")


def median_rate(test_reads, exclude):
    """Median breseq_min_per_gb of the other runs of this kind long enough to time."""
    vals = [float(r["breseq_min_per_gb"]) for r in csv_rows()
            if r["test_reads"] == test_reads and r["accession"] != exclude and r["breseq_min_per_gb"]
            and r["breseq_minutes"] and float(r["breseq_minutes"]) >= MIN_MINUTES_FOR_RATE]
    vals.sort()
    return vals[len(vals) // 2] if len(vals) >= 10 else None


def residuals_path(acc, test_reads="illumina"):
    return layout.residual_path(acc, test_reads)


def write_residuals_gd(row):
    """dcasm/residual/<acc>.<test_reads>.gd: breseq's output.gd from the test's latest run, read with the
    genomediff package and cleaned down to the mutations and the evidence breseq did not reject or
    ignore, without UN (unknown-base regions, which say nothing differs; a UN a mutation names as
    its parent is kept). Evidence ids are breseq's, so a mutation's parent ids still name its evidence. Header
    lines that name local files or change with every run are dropped."""
    acc, t = row["accession"], row["test_reads"]
    gd = read_gd(gd_path(acc, t))
    parents = {p for m in gd.mutations for p in (m.parent_ids or [])}
    gd.evidence = [r for r in gd.evidence if not rejected(r) and (r.type != "UN" or r.id in parents)]
    for name in DROP_HEADERS:
        if name[2:] in gd.metadata:
            del gd.metadata[name[2:]]
    with open(residuals_path(acc, t), "w") as f:
        gd.write(f)
    return residuals_path(acc, t)


def summarize(row):
    """Write one finished test's results into its assemblies.csv row and its residuals GD;
    returns the mutation lines."""
    acc, t = row["accession"], row["test_reads"]
    mutations, evidence, program = parse_gd(gd_path(acc, t))
    other, hp = split_homopolymer_indels(gd_path(acc, t), os.path.join(REF_DIR, test_reference(row)))
    write_residuals_gd(row)
    coverage, fraction = mean_coverage(acc, t), mapped_fraction(acc, t)
    fields = {}
    # homopolymer indels are the nanopore reads' own errors, so only other tests count them
    blocking = other if is_nanopore_test(t) else mutations
    status = "clean" if not blocking and row["sra_source"] == sra_source.READS else "residual"
    if not blocking and row["sra_source"] != sra_source.READS:
        print(f"  {label(row)}: no mutations, but sra_source is '{row['sra_source']}', so not clean")
    un_bases = sum(int(r.attributes["end"]) - int(r.attributes["start"]) + 1
                   for r in read_gd(gd_path(acc, t)).evidence if r.type == "UN")
    ref_len = sum(len(v) for v in reference_sequences(os.path.join(REF_DIR, test_reference(row))).values())
    un_fraction = un_bases / ref_len if ref_len else 0
    if status == "clean" and un_fraction > MAX_UN_FRACTION:
        status = "low-coverage"
        note = (f"auto: {un_fraction:.0%} of the reference is UN (no usable reads), over "
                f"{MAX_UN_FRACTION:.0%}; not clean whatever the mean coverage")
        notes = fields.get("notes", row["notes"])
        if not any(n.startswith("auto: ") and "of the reference is UN" in n for n in notes.split("; ")):
            fields["notes"] = (notes + "; " if notes else "") + note
    exception = COVERAGE_EXCEPTIONS.get((acc, t))
    if status == "clean" and coverage != "" and coverage < MIN_CLEAN_COVERAGE:
        if exception:
            note = f"clean below {MIN_CLEAN_COVERAGE:g}-fold coverage by exception: {exception}"
            if note not in row["notes"]:
                fields["notes"] = (row["notes"] + "; " if row["notes"] else "") + note
        else:
            status = "low-coverage"
    if fraction != "" and fraction < MIN_MAPPED_FRACTION:
        # mostly reads of another genome: not a pair we want, whatever breseq predicted
        status = "rejected"
        note = (f"auto: only {fraction:.1%} of reads map to the reference; mostly reads from another "
                f"genome (host of a phage lysate, a contaminant, or the wrong run)")
        if note not in row["notes"]:
            fields["notes"] = (row["notes"] + "; " if row["notes"] else "") + note
    if len(mutations) > MAX_RESIDUALS and status != "rejected":
        status = "rejected"
        note = (f"auto: {len(mutations)} residual mutations (over {MAX_RESIDUALS}): reads from another "
                f"strain or sample, or an assembly too poor to correct")
        notes = fields.get("notes", row["notes"])
        if note not in notes:
            fields["notes"] = (notes + "; " if notes else "") + note
    import mixture_check   # here, since it imports this module
    mixture = mixture_check.mixture_sites(row, coverage)
    if mixture != "" and mixture >= MAX_MIXTURE_SITES and status != "rejected":
        status = "rejected"
        note = (f"auto: {mixture} sites where part of the reads carry a second genotype (mixture_sites, "
                f"{MAX_MIXTURE_SITES} or more): a heterogeneous culture")
        notes = fields.get("notes", row["notes"])
        if note not in notes:
            fields["notes"] = (notes + "; " if notes else "") + note
    if mixture == "" and t.startswith("nanopore"):
        # no Illumina reads to compare with, and nanopore reads alone are no mixture test: their
        # mid-frequency sites are dominated by errors at methylated motifs (GANTC, GATC, ...) in
        # pure genomes, while breseq does not even record the sites of a real 50:50 mixture
        note = ("mixture not checkable: no Illumina reads to compare with, and nanopore mid-frequency sites "
                "are dominated by methylation-motif errors")
        notes = fields.get("notes", row["notes"])
        if note not in notes:
            fields["notes"] = (notes + "; " if notes else "") + note
    if row["status"] == "rejected":
        status = "rejected"   # set by hand (or earlier); a re-run only refreshes the numbers
    dispersion = coverage_dispersion(acc, t)
    minutes, rate = run_time(acc, t)
    med = median_rate(t, acc)
    if rate != "" and med and minutes >= SLOW_MINUTES and rate >= SLOW_FACTOR * med:
        note = (f"auto: slow breseq run, {minutes:.0f} min at {rate / med:.1f}x the median time per Gb of reads "
                f"for {t} tests; a target for breseq optimization")
        notes = fields.get("notes", row["notes"])
        if not any(n.startswith("auto: slow breseq run") for n in notes.split("; ")):
            fields["notes"] = (notes + "; " if notes else "") + note
    fields.update({"breseq_minutes": minutes, "breseq_min_per_gb": rate,
                   "test_breseq_version": program_version(program)})
    fields.update({"n_residual": len(other), "n_homopolymer_indel": len(hp),
                   "mean_coverage": coverage, "mapped_fraction": fraction,
                   "coverage_dispersion": dispersion, "mixture_sites": mixture, "status": status})
    fields.update({"ev_" + e.lower(): evidence[e] for e in EVIDENCE_TYPES})
    update_row(acc, fields, test_reads=t)
    kinds = collections.Counter(m.split("\t")[0] for m in other)
    mapped_text = f" ({fraction:.0%} of reads mapped)" if fraction != "" else ""
    print(f"  {label(row)}: {status}: {len(other)} mutation(s)"
          + (f" ({', '.join(f'{n} {k}' for k, n in sorted(kinds.items()))})" if kinds else "")
          + (f" + {len(hp)} homopolymer indel(s)" if hp else "")
          + f"; evidence {evidence_text(evidence)}; coverage {coverage}{mapped_text}, "
          f"dispersion {dispersion}, mixture sites {mixture}  [{program}]")
    return mutations


def remove_output(acc, test_reads="illumina"):
    """Delete a test's breseq output so that snakemake runs it again."""
    for p in (gd_path(acc, test_reads), out_path(acc, test_reads, "html", acc),
              out_path(acc, test_reads, "data", acc)):
        if os.path.isdir(p):
            shutil.rmtree(p, ignore_errors=True)
        elif os.path.exists(p):
            os.remove(p)


def cleanup_reads(row):
    """Delete a finished test's downloaded and trimmed reads; breseq's output stays."""
    acc, t = row["accession"], row["test_reads"]
    kind = t   # brefito's read directories are named for the type
    freed = 0
    for run, _ in test_runs(row):
        for pattern in (f"{kind}-reads/{run}*", f"{kind}-reads-trimmed/{run}*",
                        f"{kind}-reads/{acc}*", f"{kind}-reads-trimmed/{acc}*",
                        f"sra-downloads/{run}*"):
            for p in glob.glob(os.path.join(work_dir(t), pattern)):
                freed += os.path.getsize(p) if os.path.isfile(p) else 0
                if os.path.isdir(p):
                    shutil.rmtree(p, ignore_errors=True)
                else:
                    os.remove(p)
    return freed


def selected_rows(args, rows):
    """The rows of the --reads tests asked for."""
    by_acc = {r["accession"]: r for r in rows if r["test_reads"] == args.reads}
    if args.accessions:
        missing = [a for a in args.accessions if a not in by_acc]
        if missing:
            sys.exit(f"no {args.reads} test in assemblies.csv for: {' '.join(missing)}"
                     + ("" if args.reads == "illumina" else f" (add one with: bin/residuals.py add ACC --reads {args.reads})"))
        return [by_acc[a] for a in args.accessions]
    if args.built:
        return [r for r in by_acc.values() if r["file"]]
    sys.exit("give assembly accessions or --built")


def cmd_run(args):
    rows = csv_rows()
    wanted = selected_rows(args, rows)
    no_ref = [r["accession"] for r in wanted if not r["file"]]
    if no_ref:
        sys.exit(f"no reference built yet (run bin/make_reference.py): {' '.join(no_ref)}")
    t = args.reads
    work = work_dir(t)
    in_sheet = write_sheet(rows, t)
    todo = [r for r in wanted if r["accession"] in in_sheet
            and (args.redo or not os.path.exists(gd_path(r["accession"], t)))]
    if args.built and not args.accessions:
        todo = [r for r in todo if r["status"] == "pending" or args.redo]
    started = 0
    if not todo:
        print("nothing to run")
    else:
        samples = [r["accession"] for r in todo]
        options = DEFAULT_BRESEQ_OPTIONS if args.breseq_options is None else args.breseq_options
        if args.breseq_options is None and t in NOISY_NANOPORE:
            options += " -x"   # breseq's nanopore mode, for reads not basecalled with an accurate model
        cmd = [os.path.join(BREFITO_BIN, "brefito"), "predict-mutations-breseq", "--breseq-prerelease",
               *samples, "--cores", str(args.cores), "--resources", "connections=4",
               "--config", f"BRESEQ_THREADS={args.threads}"]
        if options:
            cmd += ["--config", f"BRESEQ_OPTIONS={options}"]
        # one pair failing (a download, say) must not stop the others
        cmd += ["--rerun-incomplete", "--keep-going"]
        if args.redo and not args.dry_run:
            # brefito does not pass --forcerun on to snakemake, so clear the old output instead
            for acc in samples:
                remove_output(acc, t)
        if args.dry_run:
            cmd += ["-n"]
        print(f"{len(samples)} {t} test(s): " + " ".join(cmd[1:]), flush=True)
        started = time.time()
        r = subprocess.run(cmd, cwd=work, env=brefito_env())
        if r.returncode:
            print("brefito exited with an error; summarizing the runs that finished", file=sys.stderr)
        if args.dry_run:
            return
    # a pair run this time counts only if this run wrote its output; one not asked to run (it was
    # done already) is summarized from what is there
    ran = {r["accession"] for r in todo}
    wanted_files = {r["accession"]: test_reference(r) for r in wanted}
    finished = [r for r in wanted if os.path.exists(gd_path(r["accession"], t))
                and (r["accession"] not in ran or os.path.getmtime(gd_path(r["accession"], t)) >= started)]
    # summarize from each row as it is now, not as it was when this run started (hours ago, for a
    # long batch): its status or reference may have been changed by hand in the meantime
    current = {(r["accession"], r["test_reads"]): r for r in csv_rows()}
    freed = 0
    for r in finished:
        r = current.get((r["accession"], r["test_reads"]), r)
        if r["status"] == "pending" and r["accession"] in ran and test_reference(r) != wanted_files[r["accession"]]:
            print(f"  {label(r)}: its reference changed during the run; not summarized (run it again)")
            continue
        summarize(r)
        if not args.keep_reads:
            freed += cleanup_reads(r)
    if freed:
        print(f"deleted {freed / 1e9:.1f} GB of reads")
    missing = [r["accession"] for r in wanted if r not in finished]
    if missing:
        print(f"no breseq output for: {' '.join(missing)} (see {work}/logs/)")


def cmd_summarize(args):
    rows = csv_rows()
    for r in selected_rows(args, rows):
        if os.path.exists(gd_path(r["accession"], r["test_reads"])):
            summarize(r)


def cmd_show(args):
    rows = csv_rows()
    for r in selected_rows(args, rows):
        acc, t = r["accession"], r["test_reads"]
        path = gd_path(acc, t)
        if not os.path.exists(path):
            print(f"{label(r)}: not run")
            continue
        mutations, evidence, _ = parse_gd(path)
        other, hp = split_homopolymer_indels(path, os.path.join(REF_DIR, test_reference(r)))
        print(f"{label(r)} {r['organism']}: {len(other)} mutation(s), {len(hp)} homopolymer indel(s); "
              f"evidence {evidence_text(evidence)}")
        for m in other + hp:
            f = m.split("\t")
            print("   " + "\t".join([f[0]] + f[3:]) + ("   [homopolymer indel]" if m in hp else ""))
        print(f"   evidence: {out_path(acc, t, 'html', acc, 'index.html')}")


def cmd_add(args):
    """Add a test of an assembly with another read set: a row that copies the assembly's columns
    from its existing row and uses the assembly's runs of that kind."""
    if args.reads == "illumina":
        sys.exit("every assembly has an Illumina test already; add takes a long-read type")
    cache = sra_source.load_cache()
    with csv_lock():
        rows = csv_rows()
        for acc in args.accessions:
            mine = [r for r in rows if r["accession"] == acc]
            if not mine:
                sys.exit(f"{acc}: not in assemblies.csv")
            if any(r["test_reads"] == args.reads for r in mine):
                print(f"{acc}: has a {args.reads} test already")
                continue
            runs = runs_for_test(mine[0], args.reads)
            runs = [choose_test_run(mine[0], args.reads, runs)] if runs else []
            if not runs:
                sys.exit(f"{acc}: no runs of the kind {args.reads} uses (runs {mine[0]['runs']}, "
                         f"read_types {mine[0]['read_types']})")
            new = {k: ("" if k in TEST_FIELDS else v) for k, v in mine[0].items()}
            new.update({"test_reads": args.reads, "test_runs": " ".join(runs),
                        "test_read_q": args.read_q if args.read_q is not None else "",
                        "sra_source": sra_source.runs_source(runs, cache), "status": "pending",
                        "notes": args.note or ""})
            rows.append(new)
            print(f"{acc}: added a {args.reads} test with {' '.join(runs)}")
        write_csv(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    for name, fn in [("run", cmd_run), ("summarize", cmd_summarize), ("show", cmd_show), ("add", cmd_add)]:
        s = sub.add_parser(name)
        s.set_defaults(fn=fn)
        s.add_argument("accessions", nargs="*", help="assembly accessions")
        s.add_argument("--reads", default="illumina", choices=TEST_READS,
                       help="which test: the Illumina reads (default) or a long-read type")
        if name != "add":
            s.add_argument("--built", action="store_true", help="every test of this kind whose reference has been built")
        else:
            s.add_argument("--read-q", help="median per-read quality measured on a sample of the reads")
            s.add_argument("--note", help="text for the new row's notes")
        if name == "run":
            s.add_argument("--cores", type=int, default=DEFAULT_CORES)
            s.add_argument("--threads", type=int, default=DEFAULT_THREADS, help="breseq threads per run")
            s.add_argument("--breseq-options", default=None,
                           help="breseq options (default: -l 120)")
            s.add_argument("--keep-reads", action="store_true", help="keep the reads after breseq has run")
            s.add_argument("--redo", action="store_true", help="run breseq again for pairs already run")
            s.add_argument("-n", "--dry-run", action="store_true")
    args = p.parse_args()
    args.fn(args)


if __name__ == "__main__":
    main()
