#!/usr/bin/env python3
"""Build a committed reference for dcasm: a GenBank assembly with its IS elements annotated by ISEScan.

breseq needs IS element annotations to call a mobile element insertion: without them an IS insertion
shows up only as an unexplained junction (JC) rather than a MOB mutation. ISEScan finds the elements
and `breseq CONVERT-REFERENCE -s` writes them into the reference.

ISEScan runs on every assembly, including ones whose GenBank record already annotates IS elements, so
that every reference in the repository is annotated the same way. Its output depends on which ISEScan
and FragGeneScan are installed, so ISEScan runs once per assembly: its table is committed as
dcasm/isescan/<accession>.csv, and its versions and the command that produced it are recorded in
assemblies.csv.

  bin/make_reference.py GCA_001683415.1          # build it
  bin/make_reference.py GCA_001683415.1 --force  # rebuild one that already exists
  bin/make_reference.py --list                   # what is in dcasm/reference/ already

The download is kept as dcasm/genbank/<accession>.gbff.gz, the GenBank flat file exactly as NCBI
served it (its SHA-256, uncompressed, is source_sha256 in assemblies.csv): the starting point that
bin/dcasm build makes everything else from, with the committed ISEScan table and corrections.

The annotated reference is dcasm/isescan/<accession>.gbk.gz, which says in the COMMENT of each record
that its annotations differ from GenBank's. The sequence and sequence ids are GenBank's, so
coordinates and seq_ids match the assembly. An assembly without corrections uses a copy of it as its
final reference, dcasm/reference/<accession>.gbk.gz (bin/correct_reference.py apply makes the
corrected one).

Only the build columns are written, into every assemblies.csv row of the assembly (one row per read
set it is tested with; see test_reads); the rest of each row (runs, status, notes) is kept. A new row
starts with status=pending, as an Illumina test.
"""

import argparse
import contextlib
import csv
import fcntl
import datetime
import glob
import json
import gzip
import hashlib
import os
import re
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layout  # noqa: E402

BREFITO_BIN = os.path.expanduser("~/miniconda3/envs/brefito/bin")
# the final references; assemblies.csv file and test_file are file names in it
REF_DIR = layout.REFERENCE_DIR
BUILD_DIR = "build"
CSV_PATH = "assemblies.csv"
# the header line of ISEScan's (1.7.3) table; an assembly where it finds no IS elements gets a table
# with only this line (ISEScan itself writes none)
ISESCAN_HEADER = ("seqID,family,cluster,isBegin,isEnd,isLen,ncopy4is,start1,end1,start2,end2,score,irId,irLen,"
                  "nGaps,orfBegin,orfEnd,strand,orfLen,E-value,E-value4copy,type,ov,tir")
# Every column of assemblies.csv, in order. check_repo.py reads the same list.
#
# A row is one test of an assembly: breseq run with one read set, named by test_reads, against the
# assembly's reference. An assembly has one row per read set it is tested with (its Illumina reads,
# and its long reads when they are accurate enough), so (accession, test_reads) is the key. The
# pair and build columns describe the assembly and are the same in each of its rows; test_runs,
# test_read_q, sra_source and the result columns belong to the test. test_read_q is the median
# per-read quality (Phred, from the mean error rate of each read) of a sample of a long-read test's
# reads, which is how a nanopore run is judged accurate enough to test on its own.
PAIR_FIELDS = ["accession", "test_reads", "test_runs", "test_read_q", "group", "assembly_type", "organism", "strain", "biosample", "bioproject", "runs", "read_types",
               "sra_source", "sequencing_tech", "assembler"]
BUILD_FIELDS = ["file", "n_corrections", "n_sequences", "seq_ids", "genome_size", "source_sha256", "genbank_release",
                "isescan_version",
                "fraggenescan_version", "n_mobile_element", "n_repeat_region",
                "date", "command"]
# Evidence types in a breseq output.gd, in the order their counts appear in assemblies.csv: read
# alignment, missing coverage, new junction, unknown base, copy number, discordant pair, missing
# pair, pair distance.
EVIDENCE_TYPES = ["RA", "MC", "JC", "UN", "CN", "DP", "MP", "PD"]
# written by bin/residuals.py: mutations breseq predicts, its non-rejected evidence of each type,
# how deep and how even the coverage was, and which breseq ran the test (test_breseq_version, as
# its output.gd's #=PROGRAM gives it; the breseq that builds the references is pinned in environment.yml)
RESULT_FIELDS = (["n_residual", "n_homopolymer_indel"] + ["ev_" + t.lower() for t in EVIDENCE_TYPES]
                 + ["mean_coverage", "mapped_fraction", "coverage_dispersion", "mixture_sites",
                    "breseq_minutes", "breseq_min_per_gb", "test_breseq_version", "status", "notes"]
                 # hand review of a pair's breseq results: ok, reject or todo, with the reviewer's notes
                 + ["review", "review_notes"])
# A test's own reference, when it needs changes that only its read technology does (a nanopore
# test's systematic homopolymer errors, say): dcasm/reference/<acc>.<test_reads>.gbk.gz, the
# assembly's reference (file) with dcasm/correction/<acc>.<test_reads>.gd applied, and how
# many changes that GenomeDiff makes. Empty when the test uses the assembly's reference.
TEST_REFERENCE_FIELDS = ["test_file", "n_test_corrections"]
FIELDS = PAIR_FIELDS + BUILD_FIELDS + TEST_REFERENCE_FIELDS + RESULT_FIELDS
# Columns that are the test's own; every other column is the assembly's, shared by its rows.
TEST_FIELDS = ["test_reads", "test_runs", "test_read_q", "sra_source"] + TEST_REFERENCE_FIELDS + RESULT_FIELDS

# What a test's reads are: illumina (every Illumina run), or one brefito long-read type, in the
# order rows of an assembly are listed. A long-read type says how accurate the reads are, which the
# read_types column (nanopore, pacbio) does not. Nanopore types are named for Dorado's basecaller
# models (sup, hac, fast); plain nanopore is accuracy not stated.
TEST_READS = ["illumina", "nanopore-sup", "nanopore-hac", "nanopore", "nanopore-fast", "pacbio-hifi", "pacbio-clr"]


# Tests allowed to be clean below bin/residuals.py's MIN_CLEAN_COVERAGE, each with the reason,
# decided in review: {(accession, test_reads): reason}
COVERAGE_EXCEPTIONS = {}


def test_reference(row):
    """The reference file (in dcasm/reference/) a test runs against: its own, or else the assembly's."""
    return row.get("test_file") or row["file"]


def test_runs(row):
    """[(run, brefito type)] of the runs a row's test uses."""
    types = dict(zip(row["runs"].split(), row["read_types"].split()))
    t = row["test_reads"]
    # a long-read test's reads are given brefito's type of the same name
    return [(run, types.get(run, "") if t == "illumina" else t) for run in row["test_runs"].split()]


def read_family(test_reads):
    """The read_types value of the runs a test uses: illumina-*, nanopore or pacbio."""
    return "illumina" if test_reads == "illumina" else test_reads.split("-")[0]


def runs_for_test(row, test_reads):
    """The assembly's runs of the kind a test uses, from its runs and read_types columns."""
    family = read_family(test_reads)
    return [run for run, t in zip(row["runs"].split(), row["read_types"].split())
            if (t.startswith("illumina-") if family == "illumina" else t == family)]


_RUN_RECORDS = None


def run_records():
    """run accession -> its SRA record, from bin/find_assemblies.py's cache (empty if missing)."""
    global _RUN_RECORDS
    if _RUN_RECORDS is None:
        try:
            with open(os.path.join(".cache", "sra_runs.json")) as f:
                _RUN_RECORDS = {x["run_accession"]: x for v in json.load(f).values() for x in v}
        except (OSError, ValueError):
            _RUN_RECORDS = {}
    return _RUN_RECORDS


TEST_COVERAGE = 120   # breseq is run with -l 120, so a run deeper than this gains nothing


def choose_test_run(row, test_reads, runs=None, records=None):
    """The one run a test uses, from the assembly's runs of that kind: the most coverage up to
    TEST_COVERAGE, then paired-end reads (Illumina), then longer reads or, for long reads, the better
    median read quality (.cache/read_quality.json), then the more recent run. A test uses one run
    so that its reads all come from one library: breseq -l 120 reads files in the order given and
    stops at 120-fold, so with several runs which ones it read depended only on their order."""
    runs = runs if runs is not None else runs_for_test(row, test_reads)
    if len(runs) <= 1:
        return runs[0] if runs else ""
    recs = records if records is not None else run_records()
    size = float(row.get("genome_size") or 0)
    quality = {}
    if test_reads != "illumina":
        try:
            with open(os.path.join(".cache", "read_quality.json")) as f:
                quality = json.load(f)
        except (OSError, ValueError):
            pass

    def key(run):
        r = recs.get(run, {})
        bases = float(r.get("base_count") or 0)
        reads = float(r.get("read_count") or 0)
        pe = int(r.get("biological_reads") or (2 if r.get("library_layout") == "PAIRED" else 1))
        coverage = min(bases / size, TEST_COVERAGE) if size else 0
        length = bases / (reads * pe) if reads else 0
        third = quality.get(run, {}).get("median_read_q") or 0 if test_reads != "illumina" else length
        return (round(coverage), pe if test_reads == "illumina" else 0, third, r.get("published", ""), run)
    return max(runs, key=key)


def row_order(r):
    t = r.get("test_reads", "")
    return (r["accession"], TEST_READS.index(t) if t in TEST_READS else len(TEST_READS), t)


def run(cmd, cwd=None, env=None, check=True, log=None):
    """Run a command, keeping its output in `log` so the conda envs it used can be read back."""
    print("  $ " + " ".join(cmd), flush=True)
    with open(log, "w") if log else open(os.devnull, "w") as f:
        r = subprocess.run(cmd, cwd=cwd, env=env,
                           stdout=f if log else None,
                           stderr=subprocess.STDOUT if log else None)
    if r.returncode and log:
        print("".join(open(log, errors="replace").readlines()[-25:]))
    if check and r.returncode:
        sys.exit(f"failed: {' '.join(cmd)}")
    return r.returncode


def brefito_env():
    """The environment to run brefito in: its own bin first, and no conda environment active.

    Run from an active environment (`conda run -p env ...`), the conda envs snakemake activates
    for each rule would take that environment's place in PATH rather than going in front, so
    brefito's own bin would stay ahead of them and its Python would run the rule's scripts.
    ISEScan then fails to load libssw.so, which only its own env provides."""
    env = dict(os.environ)
    active = env.get("CONDA_PREFIX")
    path = [p for p in env.get("PATH", "").split(os.pathsep)
            if not (active and os.path.normpath(p) == os.path.normpath(os.path.join(active, "bin")))]
    for k in list(env):
        if k in ("CONDA_PREFIX", "CONDA_DEFAULT_ENV", "CONDA_PROMPT_MODIFIER") or re.match(r"CONDA_PREFIX_\d+$", k):
            del env[k]
    env["CONDA_SHLVL"] = "0"
    env["PATH"] = os.pathsep.join([BREFITO_BIN] + path)
    return env


def count_features(text):
    """mobile_element and repeat_region feature counts in a GenBank flat file."""
    return (len(re.findall(r"^     mobile_element ", text, re.M)),
            len(re.findall(r"^     repeat_region ", text, re.M)))


def describe(text):
    """(organism, strain, seq_ids, total length) read from a GenBank flat file."""
    loci = re.findall(r"^LOCUS\s+(\S+)\s+(\d+)\s+bp", text, re.M)
    seq_ids = [l[0] for l in loci] or re.findall(r"^LOCUS\s+(\S+)", text, re.M)
    size = sum(int(l[1]) for l in loci)
    organism = ""
    m = re.search(r"^\s+ORGANISM\s+(.+)$", text, re.M)
    if m:
        organism = m.group(1).strip()
    strain = ""
    m = re.search(r'/strain="([^"]+)"', text)
    if m:
        strain = m.group(1).strip()
    return organism, strain, seq_ids, size


def download_sha256(path):
    """SHA-256 of the download's uncompressed bytes (what assemblies.csv records as source_sha256)."""
    h = hashlib.sha256()
    with gzip.open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def mark_modified(text, acc, isescan_version):
    """Say in each record's COMMENT that the annotations are not the ones GenBank distributes."""
    note = (f"Modified from GenBank assembly {acc}: IS elements annotated with ISEScan"
            f"{' ' + isescan_version if isescan_version else ''} by dcasm bin/make_reference.py "
            f"(mobile_element features with /source=\"isescan\"). The sequence is unchanged.")
    lines, line = [], ""
    for word in note.split():
        if line and len(line) + 1 + len(word) > 67:   # 12 columns of indent, 79 in all
            lines.append(line)
            line = word
        else:
            line = (line + " " + word).strip()
    lines.append(line)
    block = "COMMENT     " + ("\n" + " " * 12).join(lines) + "\n"

    def mark(record):
        if "Modified from GenBank assembly" in record.split("\nFEATURES", 1)[0]:
            return record
        if re.search(r"^COMMENT     ", record, re.M):
            # keep the submitters' comment, after ours and a blank comment line
            return re.sub(r"^COMMENT     ", lambda m: block + " " * 12 + "\n" + " " * 12,
                          record, count=1, flags=re.M)
        return re.sub(r"^FEATURES ", lambda m: block + "FEATURES ", record, count=1, flags=re.M)

    return "".join(mark(r) for r in re.split(r"(?m)^(?=LOCUS )", text) if r)


def read_text(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", errors="replace") as f:
        return f.read()


def env_versions(env_dir, names=("isescan", "fraggenescan")):
    """Package versions actually installed in a conda env snakemake built."""
    out = {}
    for name in names:
        for meta in glob.glob(os.path.join(env_dir, "conda-meta", name + "-*.json")):
            m = re.match(rf"{re.escape(name)}-([^-]+)-", os.path.basename(meta))
            if m:
                out[name] = m.group(1)
    return tuple(out.get(n, "") for n in names)


def envs_used(build_dir):
    """The conda env directories this build's snakemake jobs actually activated.

    Read from the run logs rather than by globbing every env on the machine: several envs can hold
    a different isescan or breseq, and recording a version the run did not use would make the
    provenance wrong in exactly the way it exists to prevent."""
    dirs = []
    for log in sorted(glob.glob(os.path.join(build_dir, "*.log"))):
        for m in re.finditer(r"Activating conda environment: (\S+)", open(log, errors="replace").read()):
            d = os.path.normpath(os.path.join(build_dir, m.group(1)))
            if os.path.isdir(d) and d not in dirs:
                dirs.append(d)
    return dirs


def tool_versions(build_dir):
    """(isescan, fraggenescan) versions from the envs this build used."""
    isescan = fraggenescan = ""
    for d in envs_used(build_dir):
        i, f = env_versions(d)
        isescan, fraggenescan = isescan or i, fraggenescan or f
    return isescan, fraggenescan


@contextlib.contextmanager
def csv_lock():
    """Hold an exclusive lock while reading, changing and writing assemblies.csv, so that builds
    and breseq runs going at the same time do not overwrite each other's rows."""
    with open(CSV_PATH + ".lock", "w") as f:
        fcntl.flock(f, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(f, fcntl.LOCK_UN)


def update_row(acc, fields, test_reads=None, new_status="pending"):
    """Merge `fields` into assemblies.csv under the lock: into the row of one test (acc, test_reads),
    or with test_reads None into every row of the assembly. A missing row is made (an Illumina test
    when test_reads is None). A callable value is given the old value and returns the new one."""
    with csv_lock():
        rows = csv_rows()
        targets = [r for r in rows if r["accession"] == acc
                   and (test_reads is None or r["test_reads"] == test_reads)]
        if not targets:
            t = test_reads or "illumina"
            row = {"accession": acc, "test_reads": t, "status": new_status}
            rows.append(row)
            targets = [row]
        for row in targets:
            for k, v in fields.items():
                row[k] = v(row.get(k, "")) if callable(v) else v
        write_csv(rows)


def csv_rows():
    if not os.path.exists(CSV_PATH):
        return []
    return list(csv.DictReader(open(CSV_PATH, newline="")))


def write_csv(rows):
    """Write assemblies.csv with FIELDS, keeping (at the end) any column already in the file that
    this code does not know: a process started before a column was added must not drop it."""
    rows.sort(key=row_order)
    header = list(FIELDS)
    if os.path.exists(CSV_PATH):
        with open(CSV_PATH, newline="") as f:
            header += [k for k in (csv.DictReader(f).fieldnames or []) if k not in header]
    with open(CSV_PATH, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=header, lineterminator="\n")
        w.writeheader()
        w.writerows({k: r.get(k, "") for k in header} for r in rows)


def cmd_list(args):
    rows = {r["file"]: r for r in csv_rows() if r.get("file") and r["test_reads"] == "illumina"}
    files = sorted(glob.glob(os.path.join(REF_DIR, "*.gbk.gz")))
    print(f"{len(files)} reference file(s) in {REF_DIR}/, {len(rows)} built row(s) in {CSV_PATH}")
    for path in files:
        name = os.path.basename(path)
        r = rows.get(name, {})
        print(f"  {name:<32} {os.path.getsize(path) / 1e6:5.1f} MB  "
              f"IS={r.get('n_mobile_element', '?'):>4}  status={r.get('status', '?'):<8} "
              f"{r.get('organism', '(no row in ' + CSV_PATH + ')')[:40]}")
    for name in sorted(set(rows) - {os.path.basename(p) for p in files}):
        print(f"  {name:<32} in {CSV_PATH} but the file is missing")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("accession", nargs="?", help="GenBank assembly accession, e.g. GCA_001683415.1")
    p.add_argument("--list", action="store_true", help="list what is already in dcasm/reference/")
    p.add_argument("--force", action="store_true", help="rebuild even if the file exists")
    p.add_argument("--keep-build", action="store_true", help="keep the build directory for inspection")
    args = p.parse_args()

    if args.list or not args.accession:
        return cmd_list(args)
    acc = args.accession
    if not re.match(r"^GCA_\d+\.\d+$", acc):
        sys.exit(f"{acc}: expected a GenBank assembly accession such as GCA_001683415.1")

    out_path = layout.annotated_path(acc)
    if os.path.exists(out_path) and not args.force:
        sys.exit(f"{out_path} exists; pass --force to rebuild it")

    build = os.path.join(BUILD_DIR, acc)
    os.makedirs(build, exist_ok=True)
    with open(os.path.join(build, "data.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["sample", "type", "setting"])
        w.writerow([acc, "reference", "ncbi-genome://" + acc])

    print(f"{acc}: downloading the assembly")
    run([os.path.join(BREFITO_BIN, "brefito"), "download-data", "--breseq-prerelease"],
        cwd=build, env=brefito_env(), log=os.path.join(build, "download-data.log"))
    downloaded = os.path.join(build, "references", acc)
    if not os.path.exists(downloaded):
        sys.exit(f"{downloaded}: brefito did not produce the reference")
    source_text = read_text(downloaded)
    source_sha = hashlib.sha256(open(downloaded, "rb").read()).hexdigest()
    # keep the download as NCBI served it: the starting point the annotated reference is rebuilt from
    os.makedirs(layout.GENBANK_DIR, exist_ok=True)
    with open(downloaded, "rb") as fi, open(layout.genbank_path(acc), "wb") as raw, \
            gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as fo:
        shutil.copyfileobj(fi, fo)
    before = count_features(source_text)
    organism, strain, seq_ids, size = describe(source_text)
    print(f"{acc}: {organism} {strain}, {len(seq_ids)} sequence(s) {' '.join(seq_ids)}, {size} bp; "
          f"GenBank has {before[0]} mobile_element, {before[1]} repeat_region")

    print(f"{acc}: running ISEScan and adding its results to the reference")
    # --notemp keeps the ISEScan output directory, which the workflow marks temp(); without it
    # snakemake deletes the table as soon as it has been folded into the reference.
    config = ["--config", "SKIP_PROKKA=1", "--config", "SKIP_PHISPY=1", "--notemp"]
    command = "brefito annotate-genomes --breseq-prerelease " + " ".join(config)
    run([os.path.join(BREFITO_BIN, "brefito"), "annotate-genomes", "--breseq-prerelease"] + config,
        cwd=build, env=brefito_env(), log=os.path.join(build, "annotate-genomes.log"))
    produced = os.path.join(build, "annotated-references", acc + ".gbk")
    if not os.path.exists(produced):
        sys.exit(f"{produced}: annotate-genomes did not produce the annotated reference")
    isescan_version, fraggenescan_version = tool_versions(build)
    final_text = mark_modified(read_text(produced), acc, isescan_version)
    if not isescan_version:
        print("  WARNING: could not tell which ISEScan the run used, so assemblies.csv "
              "will not record its version")
    # the ISEScan table itself, committed as the record of what was found
    table = layout.isescan_table(acc)
    os.makedirs(layout.ISESCAN_DIR, exist_ok=True)
    tables = glob.glob(os.path.join(build, "annotated-references-isescan", acc, "**", "*.csv"),
                       recursive=True)
    if tables:
        shutil.copyfile(tables[0], table)
        print(f"  kept the ISEScan table: {table}")
    elif isescan_version:
        # ISEScan writes no table when it finds no IS elements (common for phages): keep a table with
        # only ISEScan's header, as the record that it ran and found none
        with open(table, "w") as f:
            f.write(ISESCAN_HEADER + "\n")
        print(f"  ISEScan found no IS elements: wrote the empty table {table}")
    else:
        print("  WARNING: no ISEScan table and no ISEScan version, so there is no record that it ran")

    after = count_features(final_text)
    with gzip.open(out_path, "wt") as f:
        f.write(final_text)
    print(f"{acc}: wrote {out_path} ({os.path.getsize(out_path) / 1e6:.1f} MB gzipped, "
          f"{len(final_text) / 1e6:.1f} MB raw); "
          f"{after[0]} mobile_element, {after[1]} repeat_region")
    # the final reference: a copy of the annotated one until corrections are applied
    if os.path.exists(layout.correction_path(acc)):
        print(f"  {layout.correction_path(acc)} exists: run bin/correct_reference.py apply {acc} to rebuild "
              f"{layout.reference_path(acc)} on this reference")
    else:
        os.makedirs(layout.REFERENCE_DIR, exist_ok=True)
        shutil.copyfile(out_path, layout.reference_path(acc))

    update_row(acc, {
        # organism and strain come from the assembly only if nothing has been filled in already
        "organism": lambda old: old or organism, "strain": lambda old: old or strain,
        "file": layout.reference_name(acc), "n_sequences": len(seq_ids), "seq_ids": " ".join(seq_ids),
        "genome_size": size, "source_sha256": source_sha, "isescan_version": isescan_version,
        "fraggenescan_version": fraggenescan_version,
        "n_mobile_element": after[0], "n_repeat_region": after[1],
        "date": datetime.date.today().isoformat(), "command": command,
    })
    print(f"{CSV_PATH}: recorded {acc}")
    if not args.keep_build:
        shutil.rmtree(build, ignore_errors=True)


if __name__ == "__main__":
    main()
