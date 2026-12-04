#!/usr/bin/env python3
"""Check dcasm repository conventions. Run from the repository root.

Checks:
  * assemblies.csv has the expected columns, and one row per test: a GenBank assembly (GCA_...)
    and a read set (test_reads: illumina or a brefito long-read type); every Illumina-based assembly
    has an Illumina test and every long-read-only one a test of its long reads; an assembly's own
    columns (everything but the test's) agree across its rows
  * test_runs are runs of the assembly of the kind test_reads names; test_read_q is a number
  * group is bacteria, archaea or phage; assembly_type is illumina-nanopore, illumina-pacbio,
    illumina-only, pacbio-only or nanopore-only
  * biosample is a BioSample accession (SAMN/SAMEA/SAMD), runs are SRA run accessions, read_types
    gives one type per run, sra_source is 'reads', 'mapped-bam' or empty
  * for each assembly with a test reviewed ok (the ones the repository keeps files for): a
    genbank_release (genbank_<n>), its ISEScan table dcasm/isescan/<accession>.csv (header only when
    ISEScan found no IS elements; one row per mobile_element otherwise) and its corrections
    (dcasm/correction/<accession>.gd, as many changes as n_corrections, and each ok test's
    <accession>.<test_reads>.gd, as many as n_test_corrections); with the NCBI downloads present
    (dcasm/genbank/, release assets, not in git), each one's uncompressed SHA-256 is source_sha256;
    with the references built (bin/dcasm build), dcasm/isescan/<accession>.gbk.gz and the final
    references in dcasm/reference/ that its ok tests use; every ok test has
    dcasm/residual/<accession>.<test_reads>.gd; and every file under dcasm/ belongs to a row
  * status is pending, clean, residual, low-coverage or rejected; a clean row has n_residual 0 (and
    n_homopolymer_indel 0, unless it is a nanopore test) and reads that were not loaded from mapped
    BAM files; a residual row has residual mutations that count against it
  * test_breseq_version matches the #=PROGRAM of the test's residuals.gd (which an ok row must have)
  * review is ok (only on a clean row, or a residual row with review_notes), reject (only on a rejected row), todo or empty
  * no private lab-server paths appear in assemblies.csv
Rows still pending are listed but are not problems. Exits 1 if any problem is found.
"""

import csv
import glob
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layout  # noqa: E402
from build import n_corrections  # noqa: E402
from make_reference import (COVERAGE_EXCEPTIONS, CSV_PATH, ISESCAN_HEADER, EVIDENCE_TYPES, FIELDS, TEST_FIELDS,  # noqa: E402
                            TEST_READS, download_sha256, runs_for_test)

PRIVATE = re.compile(r"BarrickLab-Private|BarrickLab-Public|/scratch/|corral|utexas_gsaf|msu_rtsf", re.I)
ACCESSION_RE = re.compile(r"^GCA_\d+\.\d+$")
BIOSAMPLE_RE = re.compile(r"^SAM(N|EA|D)\d+$")
RUN_RE = re.compile(r"^[SED]RR\d+$")
READ_TYPES = {"illumina-PE", "illumina-SE", "nanopore", "pacbio"}
GROUPS = {"bacteria", "archaea", "phage"}
ASSEMBLY_TYPES = {"illumina-nanopore", "illumina-pacbio", "illumina-only", "pacbio-only", "nanopore-only"}
SRA_SOURCES = {"", "reads", "mapped-bam"}
MUTATION_TYPES = {"SNP", "SUB", "DEL", "INS", "MOB", "AMP", "CON", "INT", "INV"}
STATUSES = {"pending", "clean", "residual", "low-coverage", "rejected"}
GD_HEADERS = ("#=GENOME_DIFF", "#=PROGRAM", "#=TOPOLOGY")
REVIEWS = {"", "ok", "reject", "todo"}
MIN_MAPPED_FRACTION, MIN_CLEAN_COVERAGE, MAX_RESIDUALS = 0.5, 40.0, 100   # as in bin/residuals.py
MAX_MIXTURE_SITES = 10                                                     # as in bin/residuals.py


def check_row(r, problems, pending):
    acc = r["accession"]
    where = f"{CSV_PATH}: {acc} [{r['test_reads']}]"
    if not ACCESSION_RE.match(acc):
        problems.append(f"{where}: accession is not a GenBank assembly (GCA_...)")
    if r["biosample"] and not BIOSAMPLE_RE.match(r["biosample"]):
        problems.append(f"{where}: biosample {r['biosample']} is not a BioSample accession")
    for run in r["runs"].split():
        if not RUN_RE.match(run):
            problems.append(f"{where}: run {run} is not an SRA run accession")
    if r["test_reads"] not in TEST_READS:
        problems.append(f"{where}: test_reads '{r['test_reads']}' is not one of {TEST_READS}")
    elif r["runs"]:
        allowed = set(runs_for_test(r, r["test_reads"]))
        if not r["test_runs"]:
            problems.append(f"{where}: no test_runs")
        elif len(r["test_runs"].split()) > 1:
            problems.append(f"{where}: test_runs lists {len(r['test_runs'].split())} runs; a test uses one run")
        for run in r["test_runs"].split():
            if run not in allowed:
                problems.append(f"{where}: test run {run} is not one of the assembly's {r['test_reads']} runs")
    if r["test_read_q"]:
        try:
            float(r["test_read_q"])
        except ValueError:
            problems.append(f"{where}: test_read_q '{r['test_read_q']}' is not a number")
    types = r["read_types"].split()
    for t in types:
        if t not in READ_TYPES:
            problems.append(f"{where}: read type {t} is not one of {sorted(READ_TYPES)}")
    if types and len(types) != len(r["runs"].split()):
        problems.append(f"{where}: read_types must give one type per run")
    if r["group"] not in GROUPS:
        problems.append(f"{where}: group '{r['group']}' is not one of {sorted(GROUPS)}")
    if r["assembly_type"] not in ASSEMBLY_TYPES:
        problems.append(f"{where}: assembly_type '{r['assembly_type']}' is not one of {sorted(ASSEMBLY_TYPES)}")
    if r["sra_source"] not in SRA_SOURCES:
        problems.append(f"{where}: sra_source '{r['sra_source']}' is not 'reads', 'mapped-bam' or empty")
    if any(PRIVATE.search(v or "") for v in r.values()):
        problems.append(f"{where}: mentions a private path")

    # Files are checked for the assemblies the repository keeps, those with a test reviewed ok
    # (COMMITTED); the others' files are left out of git and need not be on disk. The GenBank files
    # are not in git at all: the NCBI downloads come from the genbank_<n> releases and the
    # references are built from them (bin/dcasm build), so each kind is checked only when some are
    # on disk (HAVE_DOWNLOADS, HAVE_GENBANK).
    keep = acc in COMMITTED
    if keep and acc not in CHECKED_ASSEMBLIES:
        CHECKED_ASSEMBLIES.add(acc)
        if not re.match(r"^genbank_\d+$", r.get("genbank_release", "")):
            problems.append(f"{where}: genbank_release '{r.get('genbank_release', '')}' is not genbank_<n>")
        download = layout.genbank_path(acc)
        if HAVE_DOWNLOADS:
            if not os.path.exists(download):
                problems.append(f"{where}: {download} (the NCBI download) not found")
            elif download_sha256(download) != r["source_sha256"]:
                problems.append(f"{where}: {download} is not the download source_sha256 records")
        if HAVE_GENBANK:
            for path in (layout.annotated_path(acc), layout.reference_path(acc)):
                if not os.path.exists(path):
                    problems.append(f"{where}: {path} not found (bin/dcasm build {acc})")
        # the corrections: n_corrections counts the mutation lines and #=TOPOLOGY lines of correction/<acc>.gd
        gd = layout.correction_path(acc)
        n = n_corrections(gd)
        if str(n) != (r["n_corrections"] or "0"):
            problems.append(f"{where}: n_corrections is '{r['n_corrections']}' but {gd} makes {n}")
        # the ISEScan table, one row per IS element; ISEScan writes none when it finds no IS elements,
        # so make_reference.py then keeps a table with only its header, as the record that it ran
        table = layout.isescan_table(acc)
        if os.path.exists(table):
            with open(table) as f:
                header = f.readline().rstrip("\n")
                n_is = sum(1 for l in f if l.strip())
            if header != ISESCAN_HEADER:
                problems.append(f"{where}: {table} does not start with ISEScan's header")
            if str(n_is) != r["n_mobile_element"]:
                problems.append(f"{where}: {table} has {n_is} IS element(s) but n_mobile_element is {r['n_mobile_element']}")
        else:
            problems.append(f"{where}: {table} (the ISEScan table; header only when it found none) not found")
    if r["file"] and r["file"] != layout.reference_name(acc):
        problems.append(f"{where}: file is {r['file']}, expected {layout.reference_name(acc)}")
    # a test's own reference: the assembly's with changes for that read technology only
    t = r["test_reads"]
    if r.get("test_file"):
        want, tgd = layout.reference_name(acc, t), layout.correction_path(acc, t)
        if r["test_file"] != want:
            problems.append(f"{where}: test_file is {r['test_file']}, expected {want}")
        elif r["review"] == "ok" and HAVE_GENBANK and not os.path.exists(layout.reference_path(acc, t)):
            problems.append(f"{where}: {layout.reference_path(acc, t)} not found (bin/dcasm build {acc})")
        if not os.path.exists(tgd):
            if r["review"] == "ok":
                problems.append(f"{where}: has a test_file but {tgd} is missing")
        elif str(n_corrections(tgd)) != r["n_test_corrections"]:
            problems.append(f"{where}: n_test_corrections is '{r['n_test_corrections']}' but {tgd} makes {n_corrections(tgd)}")
    elif r.get("n_test_corrections"):
        problems.append(f"{where}: n_test_corrections is set but there is no test_file")

    status, n = r["status"], r["n_residual"]
    if r["review"] not in REVIEWS:
        problems.append(f"{where}: review '{r['review']}' is not one of ok, reject, todo or empty")
    if r["review"] == "reject" and status != "rejected":
        problems.append(f"{where}: review is reject but status is {status}")
    # ok also on a residual row whose remaining evidence was reviewed and accepted (explained in review_notes)
    if r["review"] == "ok" and not (status == "clean" or (status == "residual" and r.get("review_notes", "").strip())):
        problems.append(f"{where}: review is ok but status is {status}" + (" without review_notes" if status == "residual" else ""))
    if status not in STATUSES:
        problems.append(f"{where}: status '{status}' is not one of {sorted(STATUSES)}")
    # test_breseq_version: the breseq that wrote the test's residuals.gd (its #=PROGRAM line)
    rgd = layout.residual_path(acc, r["test_reads"])
    if os.path.exists(rgd):
        prog = next((l.rstrip("\n").split("\t", 1)[1] for l in open(rgd) if l.startswith("#=PROGRAM\t")), "")
        want = re.sub(r"^breseq\s+", "", prog.strip())
        if r["test_breseq_version"] != want:
            problems.append(f"{where}: test_breseq_version is '{r['test_breseq_version']}' but {rgd} was written by '{want}'")
    elif r["review"] == "ok":
        problems.append(f"{where}: review is ok but {rgd} is missing")
    hp = r["n_homopolymer_indel"]
    # homopolymer indels keep any test but a nanopore one from being clean
    blocking_hp = hp.isdigit() and int(hp) > 0 and not r["test_reads"].startswith("nanopore")
    for col in ["n_residual", "n_homopolymer_indel", "mixture_sites"] + ["ev_" + t.lower() for t in EVIDENCE_TYPES]:
        if r[col] and not r[col].isdigit():
            problems.append(f"{where}: {col} '{r[col]}' is not a count")
    if status == "pending":
        pending.append(f"{where}: " + ("no reference built yet" if not r["file"] else "breseq not run yet"))
    elif status == "clean":
        if (r["mean_coverage"] and float(r["mean_coverage"]) < MIN_CLEAN_COVERAGE
                and (acc, r["test_reads"]) not in COVERAGE_EXCEPTIONS):
            problems.append(f"{where}: clean but mean_coverage is {r['mean_coverage']} (< {MIN_CLEAN_COVERAGE:g})")
        if r["mapped_fraction"] and float(r["mapped_fraction"]) < MIN_MAPPED_FRACTION:
            problems.append(f"{where}: clean but only {r['mapped_fraction']} of reads map")
        if n != "0":
            problems.append(f"{where}: clean but n_residual is '{n}'")
        if blocking_hp:
            problems.append(f"{where}: clean but n_homopolymer_indel is {hp} (only a nanopore test may have them)")
        if r["sra_source"] != "reads":
            problems.append(f"{where}: clean but sra_source is '{r['sra_source']}', not 'reads'")
        if not r["file"]:
            problems.append(f"{where}: clean but no reference has been built")
        if r["mixture_sites"].isdigit() and int(r["mixture_sites"]) >= MAX_MIXTURE_SITES:
            problems.append(f"{where}: clean but mixture_sites is {r['mixture_sites']} (a mixed culture)")
        if not r["runs"]:
            problems.append(f"{where}: clean but no runs are listed")
    elif status == "residual" and n.isdigit() and hp.isdigit() and int(n) + int(hp) > MAX_RESIDUALS:
        problems.append(f"{where}: {int(n) + int(hp)} residual mutations is over {MAX_RESIDUALS}; should be rejected")
    elif status == "residual" and not (n.isdigit() and int(n) > 0) and not blocking_hp:
        problems.append(f"{where}: residual but n_residual is '{n}'")


COMMITTED, HAVE_GENBANK, HAVE_DOWNLOADS, CHECKED_ASSEMBLIES = set(), True, True, set()


def main():
    problems, pending = [], []
    rows = []
    if not os.path.exists(CSV_PATH):
        problems.append(f"{CSV_PATH}: missing")
    else:
        reader = csv.DictReader(open(CSV_PATH, newline=""))
        if reader.fieldnames != FIELDS:
            problems.append(f"{CSV_PATH}: header must be {','.join(FIELDS)}")
        else:
            rows = list(reader)

    global COMMITTED, HAVE_GENBANK, HAVE_DOWNLOADS
    COMMITTED = {r["accession"] for r in rows if r["review"] == "ok"}
    HAVE_DOWNLOADS = bool(glob.glob(os.path.join(layout.GENBANK_DIR, "*.gbff.gz")))
    HAVE_GENBANK = bool(glob.glob(os.path.join(layout.REFERENCE_DIR, "*.gbk.gz")))
    if not HAVE_DOWNLOADS:
        print(f"note: no NCBI downloads in {layout.GENBANK_DIR}/ (bin/dcasm download); download checks skipped")
    if not HAVE_GENBANK:
        print(f"note: no built references in {layout.REFERENCE_DIR}/ (bin/dcasm build); "
              "reference file checks skipped")
    seen, tests, first = set(), set(), {}
    shared = [k for k in FIELDS if k not in TEST_FIELDS]
    for r in rows:
        key = (r["accession"], r["test_reads"])
        if key in tests:
            problems.append(f"{CSV_PATH}: {r['accession']} has more than one {r['test_reads']} row")
        tests.add(key)
        seen.add(r["accession"])
        check_row(r, problems, pending)
        if r["accession"] in first:
            differ = [k for k in shared if r[k] != first[r["accession"]][k]]
            if differ:
                problems.append(f"{CSV_PATH}: {r['accession']}: its rows disagree on {', '.join(differ)}")
        else:
            first[r["accession"]] = r
    for acc in sorted(seen):
        atype = first[acc]["assembly_type"]
        if atype.startswith("illumina") and (acc, "illumina") not in tests:
            problems.append(f"{CSV_PATH}: {acc} has no illumina row")
        elif atype == "pacbio-only" and not any((acc, t) in tests for t in TEST_READS if t.startswith("pacbio")):
            problems.append(f"{CSV_PATH}: {acc} is pacbio-only but has no PacBio test")
        elif atype == "nanopore-only" and not any((acc, t) in tests for t in TEST_READS if t.startswith("nanopore")):
            problems.append(f"{CSV_PATH}: {acc} is nanopore-only but has no nanopore test")

    # every file under dcasm/ belongs to a row: <accession>[.<test_reads>].<extension>, by folder
    name_re = re.compile(r"^(GCA_\d+\.\d+)(?:\.([a-z-]+))?\.(gbff\.gz|gbk\.gz|csv|gd)$")
    allowed = {layout.GENBANK_DIR: ("gbff.gz", False), layout.ISESCAN_DIR: (("csv", "gbk.gz"), False),
               layout.CORRECTION_DIR: ("gd", None), layout.REFERENCE_DIR: ("gbk.gz", None),
               layout.RESIDUAL_DIR: ("gd", True)}   # (extensions, test part: required / not allowed / optional)
    test_files = {(r["accession"], r["test_reads"]) for r in rows if r.get("test_file")}
    ok_tests = {(r["accession"], r["test_reads"]) for r in rows if r["review"] == "ok"}
    for path in sorted(glob.glob(os.path.join(layout.DCASM_DIR, "*"))):
        if path not in allowed:
            problems.append(f"{path}: not one of the dcasm/ folders ({', '.join(sorted(allowed))})")
    for folder, (exts, test_part) in allowed.items():
        for path in sorted(glob.glob(os.path.join(folder, "*"))):
            name = os.path.basename(path)
            m = name_re.match(name)
            if name.startswith("."):
                continue
            if not m or m.group(3) not in (exts if isinstance(exts, tuple) else (exts,)) \
                    or (test_part is True and not m.group(2)) or (test_part is False and m.group(2)) \
                    or (m.group(2) and m.group(2) not in TEST_READS):
                problems.append(f"{path}: not a file this folder holds")
                continue
            acc, test = m.group(1), m.group(2)
            if acc not in COMMITTED:
                problems.append(f"{path}: {acc} has no test reviewed ok")
            elif test and (acc, test) not in tests:
                problems.append(f"{path}: no {CSV_PATH} row for this {test} test")
            elif test and (acc, test) not in ok_tests:
                problems.append(f"{path}: the {test} test is not reviewed ok, so its files are not kept")
            elif test and folder in (layout.CORRECTION_DIR, layout.REFERENCE_DIR) and (acc, test) not in test_files:
                problems.append(f"{path}: the {test} test does not use it (bin/correct_reference.py apply {acc} --reads {test})")
            if m.group(3) == "gd":
                # GenomeDiff headers: only #=GENOME_DIFF, #=PROGRAM and #=TOPOLOGY (no notes)
                with open(path) as f:
                    bad = sorted({l.split("\t")[0].strip() for l in f
                                  if l.startswith("#") and l.split("\t")[0].strip() not in GD_HEADERS})
                if bad:
                    problems.append(f"{path}: header lines other than {', '.join(GD_HEADERS)}: {', '.join(bad)}")

    for p in pending:
        print("pending: " + p)
    for p in problems:
        print(p)
    counts = {s: sum(r["status"] == s for r in rows) for s in sorted(STATUSES)}
    print(f"\n{len(seen)} assemblies, {len(rows)} tests ({', '.join(f'{v} {k}' for k, v in counts.items())}); "
          f"{len(problems)} problem(s)")
    sys.exit(1 if problems else 0)


if __name__ == "__main__":
    main()
