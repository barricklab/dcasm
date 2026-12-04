"""Where dcasm keeps each kind of file, relative to the repository root.

  dcasm/genbank/<acc>.gbff.gz             the assembly's GenBank flat file as NCBI served it (gzip -n);
                                          not in git: a release asset (genbank_<n>, assemblies.csv
                                          genbank_release), checked against source_sha256
  dcasm/isescan/<acc>.csv                 ISEScan's table (header only when it found no IS elements)
  dcasm/isescan/<acc>.gbk.gz              the download with ISEScan's IS elements added (built)
  dcasm/correction/<acc>.gd               corrections to the assembly, in GenBank coordinates
  dcasm/correction/<acc>.<test_reads>.gd  changes for one read technology only
  dcasm/reference/<acc>.gbk.gz            the assembly's final reference (built)
  dcasm/reference/<acc>.<test_reads>.gbk.gz  a test's own final reference, when it needs one (built)
  dcasm/residual/<acc>.<test_reads>.gd    what breseq still reports with the test's reads

assemblies.csv names a test's reference by file name (file, test_file), in dcasm/reference/.
"""

import os

DCASM_DIR = "dcasm"
GENBANK_DIR = os.path.join(DCASM_DIR, "genbank")
ISESCAN_DIR = os.path.join(DCASM_DIR, "isescan")
CORRECTION_DIR = os.path.join(DCASM_DIR, "correction")
REFERENCE_DIR = os.path.join(DCASM_DIR, "reference")
RESIDUAL_DIR = os.path.join(DCASM_DIR, "residual")
DIRS = [GENBANK_DIR, ISESCAN_DIR, CORRECTION_DIR, REFERENCE_DIR, RESIDUAL_DIR]

RELEASE_URL = "https://github.com/barricklab/dcasm/releases/download"


def genbank_path(acc):
    return os.path.join(GENBANK_DIR, acc + ".gbff.gz")


def isescan_table(acc):
    return os.path.join(ISESCAN_DIR, acc + ".csv")


def annotated_path(acc):
    return os.path.join(ISESCAN_DIR, acc + ".gbk.gz")


def correction_path(acc, test_reads=None):
    return os.path.join(CORRECTION_DIR, acc + (f".{test_reads}" if test_reads else "") + ".gd")


def reference_name(acc, test_reads=None):
    """File name of a final reference (assemblies.csv file and test_file)."""
    return acc + (f".{test_reads}" if test_reads else "") + ".gbk.gz"


def reference_path(acc, test_reads=None):
    return os.path.join(REFERENCE_DIR, reference_name(acc, test_reads))


def residual_path(acc, test_reads):
    return os.path.join(RESIDUAL_DIR, f"{acc}.{test_reads}.gd")


def test_reference_path(row):
    """The final reference a test runs against: its own (test_file), or else the assembly's."""
    return os.path.join(REFERENCE_DIR, row.get("test_file") or row["file"] or reference_name(row["accession"]))


def release_url(release, acc):
    return f"{RELEASE_URL}/{release}/{acc}.gbff.gz"
