"""Building dcasm's references from the NCBI downloads, shared by bin/dcasm (build) and the curation
tools (bin/make_reference.py, bin/correct_reference.py apply).

  download   dcasm/genbank/<acc>.gbff.gz, from the GitHub release named in genbank_release (or from
             NCBI with --ncbi); its uncompressed SHA-256 must be source_sha256
  annotate   dcasm/isescan/<acc>.gbk.gz: breseq CONVERT-REFERENCE adds the IS elements in
             dcasm/isescan/<acc>.csv to the download (-s only when ISEScan found any)
  reference  dcasm/reference/<acc>.gbk.gz: gdtools APPLY of dcasm/correction/<acc>.gd to the
             annotated file (a copy of it when there are no corrections), then each test's own
             dcasm/reference/<acc>.<test_reads>.gbk.gz from dcasm/correction/<acc>.<test_reads>.gd
"""

import gzip
import os
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.request
import zipfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layout  # noqa: E402
from make_reference import download_sha256, mark_modified, read_text  # noqa: E402

MUTATION_TYPES = {"SNP", "SUB", "DEL", "INS", "MOB", "AMP", "CON", "INT", "INV"}


# ---- the breseq that builds the references (pinned in environment.yml) ----

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def env_tool(name):
    """A program from the repository's env (env/bin, environment.yml), else beside the interpreter
    running this, else on PATH."""
    for d in (os.path.join(REPO, "env", "bin"), os.path.dirname(sys.executable)):
        if os.path.exists(os.path.join(d, name)):
            return os.path.join(d, name)
    return shutil.which(name)


def breseq_tools(gdtools=None, breseq=None):
    """(breseq, gdtools): by default the ones in the repository's env (pinned in environment.yml)."""
    gdtools = gdtools or env_tool("gdtools") or "gdtools"
    breseq = breseq or os.path.join(os.path.dirname(gdtools), "breseq")
    for exe in (gdtools, breseq):
        if not os.path.exists(exe):
            sys.exit(f"{exe}: not found; run with the repository's env (see README), or pass --gdtools "
                     "and --breseq")
    return breseq, gdtools


def tool_version(exe):
    r = subprocess.run([exe, "--version"], capture_output=True, text=True)
    return (r.stdout + r.stderr).strip().split("\n")[0]


# ---- download ----

def download_ok(acc, row):
    path = layout.genbank_path(acc)
    return os.path.exists(path) and download_sha256(path) == row["source_sha256"]


def _install(acc, row, gz_tmp, origin):
    if download_sha256(gz_tmp) != row["source_sha256"]:
        os.remove(gz_tmp)
        sys.exit(f"{acc}: the file from {origin} is not the download assemblies.csv records (source_sha256)")
    os.makedirs(layout.GENBANK_DIR, exist_ok=True)
    os.replace(gz_tmp, layout.genbank_path(acc))


def fetch_release(acc, row):
    """Download dcasm/genbank/<acc>.gbff.gz from its GitHub release (DCASM_RELEASE_URL overrides the
    base URL, e.g. file:///path/to/assets for testing)."""
    release = row.get("genbank_release")
    if not release:
        sys.exit(f"{acc}: no genbank_release in assemblies.csv; use --ncbi")
    base = os.environ.get("DCASM_RELEASE_URL")
    url = f"{base.rstrip('/')}/{acc}.gbff.gz" if base else layout.release_url(release, acc)
    os.makedirs(layout.GENBANK_DIR, exist_ok=True)
    tmp = layout.genbank_path(acc) + ".part"
    try:
        with urllib.request.urlopen(url) as r, open(tmp, "wb") as f:
            shutil.copyfileobj(r, f)
    except OSError as e:
        if os.path.exists(tmp):
            os.remove(tmp)
        sys.exit(f"{acc}: could not download {url}: {e}")
    _install(acc, row, tmp, url)


def fetch_ncbi(acc, row, datasets=None):
    """Download the assembly's GenBank flat file from NCBI as brefito does (datasets download genome
    accession <acc> --include gbff) and keep it gzipped."""
    datasets = datasets or env_tool("datasets") or sys.exit("NCBI datasets not found (it is in the repository's env)")
    os.makedirs(layout.GENBANK_DIR, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        zpath = os.path.join(tmp, "genome.zip")
        r = subprocess.run([datasets, "download", "genome", "accession", acc, "--include", "gbff",
                            "--filename", zpath], capture_output=True, text=True)
        if r.returncode or not os.path.exists(zpath):
            sys.exit(f"{acc}: NCBI datasets download failed:\n{r.stdout[-1000:]}{r.stderr[-1000:]}")
        gz_tmp = layout.genbank_path(acc) + ".part"
        with zipfile.ZipFile(zpath) as z, z.open(f"ncbi_dataset/data/{acc}/genomic.gbff") as fi, \
                open(gz_tmp, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as fo:
            shutil.copyfileobj(fi, fo)
    _install(acc, row, gz_tmp, "NCBI")


# ---- annotate ----

def annotate(acc, row, breseq, out=None):
    """dcasm/isescan/<acc>.gbk.gz from the download and the ISEScan table, as bin/make_reference.py
    made it through brefito annotate-genomes: breseq CONVERT-REFERENCE, with -s only when ISEScan
    found IS elements."""
    download, table = layout.genbank_path(acc), layout.isescan_table(acc)
    out = out or layout.annotated_path(acc)
    if download_sha256(download) != row["source_sha256"]:
        sys.exit(f"{download}: its SHA-256 is not the source_sha256 in assemblies.csv")
    with open(table) as f:
        has_elements = len(f.read().splitlines()) > 1
    with tempfile.TemporaryDirectory() as tmp:
        raw, produced = os.path.join(tmp, acc + ".gbff"), os.path.join(tmp, acc + ".gbk")
        with gzip.open(download, "rb") as fi, open(raw, "wb") as fo:
            shutil.copyfileobj(fi, fo)
        cmd = [breseq, "CONVERT-REFERENCE", "-f", "GENBANK"] + (["-s", table] if has_elements else []) \
            + ["-o", produced, raw]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0 or not os.path.exists(produced):
            sys.exit(f"{acc}: breseq CONVERT-REFERENCE failed:\n{r.stdout[-2000:]}{r.stderr[-2000:]}")
        text = mark_modified(read_text(produced), acc, row["isescan_version"])
    write_gz(out, text)


# ---- corrections ----

def mutation_lines(path):
    return [l.rstrip("\n") for l in open(path, errors="replace")
            if l.split("\t", 1)[0] in MUTATION_TYPES]


def topology_lines(path):
    """[(seq_id, CIRCULAR or LINEAR)] from #=TOPOLOGY header lines."""
    out = []
    for l in open(path, errors="replace"):
        if l.startswith("#=TOPOLOGY"):
            f = l.split()
            if len(f) == 3:
                out.append((f[1], f[2].upper()))
    return out


def n_corrections(path):
    """Changes a correction GenomeDiff makes: its mutation lines and #=TOPOLOGY lines (0 if none)."""
    if not os.path.exists(path):
        return 0
    return len(mutation_lines(path)) + len(topology_lines(path))


def write_gz(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(path, "wt") as f:
        f.write(text)


def tidy_features(text):
    """Set each record's source feature to 1..<LOCUS length> (a DEL at a record's end, or the AMP and
    DELs that rotate it, leave it short in breseq builds before e052f4de), and drop a whole-record
    'region' landmark that such builds write after an AMP from base 1."""
    out = []
    for rec in re.split(r"(?m)^(?=LOCUS )", text):
        m = re.match(r"LOCUS\s+\S+\s+(\d+) bp", rec)
        if m:
            rec = re.sub(r"(?m)^(     source          )\S+", rf"\g<1>1..{m.group(1)}", rec, count=1)
            rec = re.sub(r'(?m)^     region          \S+\n                     /accession=\S*\n'
                         r'                     /type="region"\n', "", rec)
        out.append(rec)
    return "".join(out)


def gdtools_apply(gdtools, source, gd, acc):
    """The GenBank text of source with the mutations in gd applied."""
    with tempfile.TemporaryDirectory() as tmp:
        produced = os.path.join(tmp, acc + ".gbk")
        r = subprocess.run([gdtools, "APPLY", "-f", "GENBANK", "-r", source, "-o", produced, gd],
                           capture_output=True, text=True)
        if r.returncode or not os.path.exists(produced):
            print(r.stdout[-2000:] + r.stderr[-2000:])
            sys.exit(f"{acc}: gdtools APPLY failed")
        return tidy_features(read_text(produced))


def _wrap(sentence):
    lines, line = [], ""
    for w in sentence.split():
        if line and len(line) + 1 + len(w) > 67:   # 12 columns of indent, 79 in all
            lines.append(line)
            line = w
        else:
            line = (line + " " + w).strip()
    lines.append(line)
    return lines


def note_corrected(text, acc, n, topology=()):
    """Replace the 'sequence is unchanged' ending of our COMMENT note in each record."""
    old = re.compile(r"(\(mobile_element features with /source=\"isescan\"\)\.)\s+The\s+sequence\s+is\s+unchanged\.",
                     re.S)
    if n:
        new_sentence = (f"The sequence was then corrected by dcasm with {n} change(s) from "
                        f"{layout.correction_path(acc)} (gdtools APPLY), so that it matches the reads it "
                        f"was assembled from; coordinates after a change differ from GenBank's.")
    else:
        new_sentence = "The sequence is unchanged."
    for sid, value in topology:
        new_sentence += (f" {sid} set {value.lower()} by dcasm (#=TOPOLOGY)"
                         + (": its reads join its last base to its first, though GenBank records it as linear."
                            if value == "CIRCULAR" else "."))
    text, count = old.subn(lambda m: ("\n" + " " * 12).join(_wrap(m.group(1) + " " + new_sentence)), text)
    if not count:
        print("  WARNING: did not find the ISEScan note to amend in the COMMENT")
    return text


def note_test(text, acc, test_reads, n):
    """Add to each record's COMMENT that this copy is changed for one read technology only."""
    sentence = (f"For {test_reads} reads only: changed further by dcasm with {n} change(s) from "
                f"{layout.correction_path(acc, test_reads)} (gdtools APPLY), so that breseq gives no "
                f"predictions with this read technology (for example, homopolymer lengths that its reads "
                f"call systematically short). These changes need not be the organism's sequence; use this "
                f"file only with {test_reads} reads.")
    block = "".join(" " * 12 + l + "\n" for l in _wrap(sentence))
    out, count = [], 0
    for rec in re.split(r"(?m)^(?=LOCUS )", text):
        m = re.search(r"(?m)^COMMENT     .*\n(?: {12}\S.*\n)*", rec)
        if m:
            rec = rec[:m.end()] + block + rec[m.end():]
            count += 1
        out.append(rec)
    if not count:
        print("  WARNING: no COMMENT to note the per-test changes in")
    return "".join(out)


def build_assembly_reference(acc, gdtools):
    """dcasm/reference/<acc>.gbk.gz from the annotated reference and dcasm/correction/<acc>.gd (a copy
    of the annotated reference when there are no corrections). Returns the number of changes."""
    source, gd, out = layout.annotated_path(acc), layout.correction_path(acc), layout.reference_path(acc)
    os.makedirs(layout.REFERENCE_DIR, exist_ok=True)
    n = len(mutation_lines(gd)) if os.path.exists(gd) else 0
    topology = topology_lines(gd) if os.path.exists(gd) else []
    if not n and not topology:
        shutil.copyfile(source, out)
        return 0
    text = note_corrected(gdtools_apply(gdtools, source, gd, acc), acc, n, topology)
    for sid, value in topology:
        if not re.search(rf"(?m)^LOCUS\s+{re.escape(sid)}\s.*\b{value.lower()}\b", text):
            sys.exit(f"{acc}: gdtools did not set {sid} {value.lower()} (it needs breseq-prerelease cd63dd53 or later)")
    write_gz(out, text)
    return n + len(topology)


def build_test_reference(acc, test_reads, gdtools):
    """dcasm/reference/<acc>.<test_reads>.gbk.gz: the assembly's final reference with the test's own
    dcasm/correction/<acc>.<test_reads>.gd. Returns the number of changes (0: none built)."""
    gd = layout.correction_path(acc, test_reads)
    n = len(mutation_lines(gd)) if os.path.exists(gd) else 0
    if not n:
        return 0
    text = note_test(gdtools_apply(gdtools, layout.reference_path(acc), gd, acc), acc, test_reads, n)
    write_gz(layout.reference_path(acc, test_reads), text)
    return n
