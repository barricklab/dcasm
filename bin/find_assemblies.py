#!/usr/bin/env python3
"""Find complete GenBank assemblies, with the SRA reads they were built from, to add to dcasm.

The goal is a taxonomically diverse set covering bacteria, archaea and phages and three kinds of
assembly: Illumina + Oxford Nanopore hybrids, Illumina + PacBio hybrids, and Illumina-only. Each step
reads what the step before it cached in .cache/, so a step can be rerun on its own:

  bin/find_assemblies.py fetch  [--group archaea]   # NCBI Datasets records for complete assemblies
  bin/find_assemblies.py screen [--group archaea]   # assembly filters, assembly type, genus/family
  bin/find_assemblies.py reads  [--group archaea]   # SRA runs of each BioSample, read filters
  bin/find_assemblies.py select                     # diversity pick, written to candidates.csv
  bin/find_assemblies.py add                        # selected candidates -> assemblies.csv (pending)

Without --group a step works on all three groups.

screen keeps an assembly that is GenBank, current, Complete Genome and not atypical; has no gaps and
one contig per replicon; has a BioSample; (bacteria and archaea) has CheckM completeness >= 98% and
contamination <= 2% (archaea: >= 95% and <= 3%) and an annotation; and whose sequencing technology
names Illumina plus at most one of Nanopore or PacBio and nothing else (454, Ion Torrent, MGI/BGI,
Sanger, ... are dropped).

reads looks up each genus's assemblies best first, in rounds, until PER_GENUS of them pass or
MAX_TRIES_PER_GENUS have been tried (so NCBI is asked about thousands of BioSamples, not tens of
thousands, without losing a genus whose best assemblies were deposited without reads). It reads each BioSample's runs from NCBI's SRA, the
archive brefito downloads `sra://` runs from with the SRA Toolkit (vdb-dump, fastq-dump), and
requires them to bear out the sequencing technology: public Illumina WGS runs (at most 4, at least
50-fold coverage, reads of at least 100 bp on average), plus a Nanopore run for an Illumina + Nanopore
hybrid or a PacBio run for an Illumina + PacBio hybrid, and no long-read runs for an Illumina-only
assembly. The same SRA records show which runs were loaded from mapped BAM files (see
bin/sra_source.py), and those are dropped too.

select takes at most one assembly per genus and MAX_PER_BIOPROJECT per BioProject, filling a quota for each group and assembly type
(--quota group:type=N changes one). The quotas are for the final set; select picks SHORTLIST_FACTOR
times as many, since some pairs will turn out to have residual mutations. Each pick favours whatever
is least represented so far: family (for a phage, its host genus), BioProject, GC%, genome size,
replicon count, Illumina instrument, assembler and release year. Ties go to the better candidate (coverage, read length, CheckM, recency) and then to
the accession, so the same caches always give the same candidates.csv.
"""

import argparse
import collections
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_reference import CSV_PATH, csv_lock, csv_rows, write_csv  # noqa: E402
import sra_source  # noqa: E402

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE = ".cache"
DATASETS_CACHE = os.path.join(CACHE, "datasets")
TAXONOMY_CACHE = os.path.join(CACHE, "taxonomy.json")
SRA_CACHE = os.path.join(CACHE, "sra_runs.json")
CANDIDATES = "candidates.csv"

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
SRA_BATCH = 50          # BioSamples per esearch
SRA_FETCH_BATCH = 100   # SRA experiment records per efetch
NCBI_DELAY = 0.4        # NCBI allows three requests a second without an API key
MIN_BIOLOGICAL_READ = 30   # mean length (bp) below which a read of a spot is technical (an index)

# NCBI taxa pulled for each group. Phages: Caudoviricetes (tailed dsDNA phages), Microviridae,
# Inoviridae and Tectiviridae.
GROUPS = {"bacteria": ["2"], "archaea": ["2157"], "phage": ["2731619", "10841", "10860", "10656"]}
TYPES = ["illumina-ont", "illumina-pacbio", "illumina-only"]
# Quotas for the final set of clean pairs; select picks SHORTLIST_FACTOR times as many.
QUOTAS = {
    "bacteria": {"illumina-ont": 60, "illumina-pacbio": 50, "illumina-only": 40},
    "archaea": {"illumina-ont": 8, "illumina-pacbio": 7, "illumina-only": 5},
    "phage": {"illumina-ont": 10, "illumina-pacbio": 5, "illumina-only": 15},
}
SHORTLIST_FACTOR = 1.5
# reads looks a genus's assemblies up best first, in rounds, until PER_GENUS of them pass or
# MAX_TRIES_PER_GENUS have been tried: most BioSamples have no reads in the SRA at all, so a fixed
# top few would lose every genus whose best assemblies were deposited without their reads.
PER_GENUS = 2
MAX_TRIES_PER_GENUS = 10
MAX_PER_BIOPROJECT = 3      # picks from any one BioProject, so that no single study dominates

# CheckM (completeness %, contamination %) limits. Archaea are looser because CheckM's archaeal marker
# sets score most closed archaeal genomes below 98% complete or above 2% contaminated.
CHECKM_LIMITS = {"bacteria": (98.0, 2.0), "archaea": (95.0, 3.0)}
MAX_ILLUMINA_RUNS = 4
MIN_COVERAGE, MIN_READ_LENGTH = 50.0, 100.0

ILLUMINA = re.compile(r"illumina|miseq|miniseq|hiseq|nextseq|novaseq|iseq|genome analy[sz]er|\bgaii|solexa", re.I)
ONT = re.compile(r"nanopore|minion|gridion|promethion|flongle|\bont\b", re.I)
PACBIO = re.compile(r"pacbio|pacific bio|sequel|\brs ?ii\b|revio|\bsmrt", re.I)
OTHER = re.compile(r"454|ion ?torrent|ion s5|ion pgm|\bpgm\b|ion proton|\bbgi|\bmgi|dnbseq|\bsolid\b|sanger|"
                   r"abi ?3[17]30|dideoxy|capillary|aviti|element bio|ultima|onso|arima|hi-?c\b|\b10x genomics|chromium",
                   re.I)
ASSEMBLERS = [  # first match wins, so pipelines come before the assemblers they run
    (r"trycycler", "Trycycler"), (r"autocycler", "Autocycler"), (r"hybracter", "Hybracter"),
    (r"dragonflye", "Dragonflye"), (r"unicycler", "Unicycler"), (r"\bflye", "Flye"), (r"canu", "Canu"),
    (r"hgap|smrt ?link|smrt ?analysis|smrtportal", "HGAP/SMRT Link"), (r"hifiasm", "hifiasm"),
    (r"raven", "Raven"), (r"miniasm", "miniasm"), (r"necat", "NECAT"), (r"falcon", "Falcon"),
    (r"masurca", "MaSuRCA"), (r"spades|shovill", "SPAdes"), (r"megahit", "MEGAHIT"), (r"velvet", "Velvet"),
    (r"newbler|gs de ?novo", "Newbler"), (r"celera|wgs-assembler", "Celera"),
    (r"clc|genomics workbench", "CLC"), (r"\ba5\b", "A5"), (r"abyss", "ABySS"), (r"soap ?denovo", "SOAPdenovo"),
    (r"idba", "IDBA"), (r"geneious", "Geneious"),
]
# "hiseq" contains "iseq", so iSeq needs a word boundary
INSTRUMENTS = [(r"hiseq|genome analy[sz]er", "HiSeq/GA"), (r"miniseq", "MiniSeq"), (r"miseq", "MiSeq"),
               (r"nextseq", "NextSeq"), (r"novaseq", "NovaSeq"), (r"\biseq", "iSeq")]
SIZE_BINS = {"phage": [20e3, 40e3, 60e3, 100e3, 200e3],
             "default": [1e6, 2e6, 3e6, 4e6, 5e6, 6.5e6, 8e6]}
GC_BINS = [35, 45, 55, 65]
YEAR_BINS = [(2015, "<=2015"), (2018, "2016-18"), (2020, "2019-20"), (2022, "2021-22"), (2024, "2023-24")]
CANDIDATE_FIELDS = [
    "accession", "group", "assembly_type", "organism", "strain", "family", "genus", "host", "taxid", "biosample",
    "bioproject", "release_date", "genome_size", "n_replicons", "gc_percent", "checkm_completeness",
    "checkm_contamination", "sequencing_tech", "assembly_method", "assembler", "illumina_instrument",
    "illumina_coverage", "illumina_read_length", "long_read_platform", "runs", "read_types",
    "sra_source", "score", "selected", "drop_reason",
]


# ---------------------------------------------------------------- helpers

def datasets_bin():
    exe = shutil.which("datasets") or os.path.join(REPO, "env", "bin", "datasets")
    if not os.path.exists(exe):
        sys.exit("NCBI Datasets CLI not found: create the environment with\n"
                 "  conda env create -f environment.yml --prefix=$PWD/env")
    return exe


def groups_of(args):
    return [args.group] if getattr(args, "group", None) else list(GROUPS)


def screen_path(group):
    return os.path.join(CACHE, f"screen.{group}.json")


def reads_path(group):
    return os.path.join(CACHE, f"reads.{group}.json")


def load_json(path, default):
    if os.path.exists(path):
        with open(path) as f:
            return json.load(f)
    return default


def save_json(path, data):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(data, f, indent=0, sort_keys=True)
    os.replace(tmp, path)


def number(x, default=0.0):
    m = re.match(r"\s*([0-9]*\.?[0-9]+)", str(x or ""))
    return float(m.group(1)) if m else default


def bin_label(value, edges, fmt="{:g}"):
    """Label of the bin `value` falls in, for bins split at `edges`."""
    for i, e in enumerate(edges):
        if value < e:
            return ("<" + fmt.format(e)) if i == 0 else f"{fmt.format(edges[i - 1])}-{fmt.format(e)}"
    return ">=" + fmt.format(edges[-1])


def first_match(text, table, default="other"):
    for pattern, name in table:
        if re.search(pattern, text or "", re.I):
            return name
    return default


def assembly_type(tech):
    """(assembly type, None) or (None, drop reason) from NCBI's free-text sequencing technology."""
    if not tech or tech.strip().lower() in ("none", "na", "n/a", "unknown"):
        return None, "no_sequencing_tech"
    if OTHER.search(tech):
        return None, "other_platform"
    ill, ont, pb = bool(ILLUMINA.search(tech)), bool(ONT.search(tech)), bool(PACBIO.search(tech))
    if not ill:
        return None, "no_illumina"
    if ont and pb:
        return None, "illumina_ont_and_pacbio"
    return ("illumina-ont" if ont else "illumina-pacbio" if pb else "illumina-only"), None


def phage_host(organism):
    """Host genus from a phage name such as 'Staphylococcus phage ECel-2020a', or ''."""
    m = re.match(r"^([A-Z][a-z]+) (?:bacteriophage|phage|virus)(?=[\s_]|$)", organism)
    return m.group(1) if m else ""


def checkm_term(c):
    if c["group"] == "phage":
        return 1.0
    return (c["checkm_completeness"] - 5 * c["checkm_contamination"]) / 100


def year_term(c):
    return min(max((c["year"] - 2010) / 15, 0.0), 1.0)


# ---------------------------------------------------------------- fetch

def cmd_fetch(args):
    exe = datasets_bin()
    os.makedirs(DATASETS_CACHE, exist_ok=True)
    for group in groups_of(args):
        for taxon in GROUPS[group]:
            path = os.path.join(DATASETS_CACHE, f"{group}.{taxon}.jsonl")
            if os.path.exists(path) and not args.refresh:
                print(f"{path}: cached ({sum(1 for _ in open(path))} records)")
                continue
            cmd = [exe, "summary", "genome", "taxon", taxon, "--assembly-level", "complete",
                   "--assembly-source", "genbank", "--as-json-lines"]
            print("$ " + " ".join(cmd[1:]), flush=True)
            with open(path + ".tmp", "w") as f:
                r = subprocess.run(cmd, stdout=f)
            if r.returncode:
                sys.exit(f"datasets failed for taxon {taxon}")
            os.replace(path + ".tmp", path)
            print(f"{path}: {sum(1 for _ in open(path))} records")


# ---------------------------------------------------------------- screen

def screen_record(r, group):
    """(compact candidate dict, None) or (None, drop reason) for one Datasets genome report."""
    a, s = r.get("assembly_info", {}), r.get("assembly_stats", {})
    acc = r.get("accession", "")
    if not acc.startswith("GCA_") or r.get("source_database") != "SOURCE_DATABASE_GENBANK":
        return None, "not_genbank"
    if a.get("assembly_status") != "current":
        return None, "not_current"
    if a.get("assembly_level") != "Complete Genome":
        return None, "not_complete"
    if a.get("atypical", {}).get("is_atypical"):
        return None, "atypical"
    org = r.get("organism", {})
    name = org.get("organism_name", "")
    if re.search(r"uncultured|metagenome", name, re.I):
        return None, "uncultured"
    if r.get("average_nucleotide_identity", {}).get("taxonomy_check_status") == "Failed":
        return None, "taxonomy_check_failed"
    total, ungapped = int(number(s.get("total_sequence_length"))), int(number(s.get("total_ungapped_length")))
    if not total or total != ungapped or int(number(s.get("gaps_between_scaffolds_count"))):
        return None, "gaps"
    n_contigs, n_components = s.get("number_of_contigs"), s.get("number_of_component_sequences")
    if not n_contigs or n_contigs != n_components:
        return None, "replicon_in_several_contigs"
    biosample = a.get("biosample", {}).get("accession", "")
    if not biosample:
        return None, "no_biosample"
    ck = r.get("checkm_info", {})
    if group != "phage":
        if "completeness" not in ck:
            return None, "no_checkm"
        min_completeness, max_contamination = CHECKM_LIMITS[group]
        if ck["completeness"] < min_completeness or ck.get("contamination", 99) > max_contamination:
            return None, "checkm"
        if not r.get("annotation_info"):
            return None, "not_annotated"
    atype, why = assembly_type(a.get("sequencing_tech", ""))
    if why:
        return None, why
    names = org.get("infraspecific_names", {})
    release = a.get("release_date", "")
    method = a.get("assembly_method", "")
    return {
        "accession": acc, "group": group, "assembly_type": atype, "organism": name,
        "strain": names.get("strain") or names.get("isolate", ""), "taxid": str(org.get("tax_id", "")),
        "biosample": biosample, "bioproject": a.get("bioproject_accession", ""),
        "release_date": release, "year": int(release[:4]) if release[:4].isdigit() else 2000,
        "genome_size": total, "n_replicons": n_components, "gc_percent": s.get("gc_percent", 0.0),
        "checkm_completeness": ck.get("completeness", ""), "checkm_contamination": ck.get("contamination", ""),
        "genome_coverage": number(s.get("genome_coverage"), 0.0),
        "sequencing_tech": a.get("sequencing_tech", ""), "assembly_method": method,
        "assembler": first_match(method, ASSEMBLERS),
    }, None


def lineages(taxids):
    """taxid -> {"genus": name, "family": name, "species": name}, cached."""
    cache = load_json(TAXONOMY_CACHE, {})
    todo = sorted(t for t in set(taxids) if t not in cache)
    exe = datasets_bin() if todo else None
    for i in range(0, len(todo), 1000):
        batch = todo[i:i + 1000]
        listing = os.path.join(CACHE, "taxids.txt")
        with open(listing, "w") as f:
            f.write("\n".join(batch) + "\n")
        out = subprocess.run([exe, "summary", "taxonomy", "taxon", "--inputfile", listing, "--as-json-lines"],
                             capture_output=True, text=True)
        for line in out.stdout.splitlines():
            try:
                rec = json.loads(line)
            except ValueError:
                continue
            tax = rec.get("taxonomy", {})
            cl = tax.get("classification", {})
            entry = {k: cl.get(k, {}).get("name", "") for k in ("genus", "family", "species")}
            for q in rec.get("query", []) + [str(tax.get("tax_id", ""))]:
                cache[q] = entry
        for t in batch:
            cache.setdefault(t, {"genus": "", "family": "", "species": ""})
        save_json(TAXONOMY_CACHE, cache)
        print(f"  taxonomy: {min(i + 1000, len(todo))} of {len(todo)} looked up", flush=True)
        os.remove(listing)
    return cache


def cmd_screen(args):
    for group in groups_of(args):
        paths = [os.path.join(DATASETS_CACHE, f"{group}.{t}.jsonl") for t in GROUPS[group]]
        if not all(os.path.exists(p) for p in paths):
            sys.exit(f"{group}: run fetch first")
        kept, drops, seen = [], collections.Counter(), set()
        for p in paths:
            for line in open(p):
                r = json.loads(line)
                if r.get("accession") in seen:   # a phage can sit under two of the pulled taxa
                    continue
                seen.add(r.get("accession"))
                c, why = screen_record(r, group)
                if why:
                    drops[why] += 1
                else:
                    kept.append(c)
        tax = lineages(c["taxid"] for c in kept)
        for c in kept:
            t = tax.get(c["taxid"], {})
            c["family"] = t.get("family", "")
            c["host"] = phage_host(c["organism"]) if group == "phage" else ""
            # The unit of diversity: the genus. A phage with no genus counts as one of its host's
            # unclassified phages; otherwise an unclassified genome falls back to family, then species.
            c["genus"] = t.get("genus") or (f"{c['host']} phage (no genus)" if c["host"] else "") \
                or (f"{c['family']} (no genus)" if c["family"] else "") or t.get("species") or c["organism"]
            c["pre_score"] = round(checkm_term(c) + year_term(c) + min(c["genome_coverage"], 200) / 200, 4)
        # One assembly per BioSample. A sample assembled more than once keeps its best assembly, but a
        # BioSample shared by different organisms (several phages registered as one sample, say) is
        # dropped: its runs are pooled, so they are not simply the reads of any one of them.
        organisms = collections.defaultdict(set)
        for c in kept:
            organisms[c["biosample"]].add(c["taxid"])
        best = {}
        for c in sorted(kept, key=lambda c: (-c["pre_score"], c["accession"])):
            if len(organisms[c["biosample"]]) > 1:
                drops["biosample_shared_by_organisms"] += 1
            elif c["biosample"] in best:
                drops["duplicate_biosample"] += 1
            else:
                best[c["biosample"]] = c
        kept = sorted(best.values(), key=lambda c: c["accession"])
        save_json(screen_path(group), kept)
        print(f"\n{group}: {len(kept)} of {len(seen)} assemblies pass the assembly filters")
        for why, n in drops.most_common():
            print(f"  dropped {n:>6}  {why}")
        for t in TYPES:
            cs = [c for c in kept if c["assembly_type"] == t]
            print(f"  {t:<16} {len(cs):>6} assemblies, {len({c['genus'] for c in cs}):>5} genera")


# ---------------------------------------------------------------- reads

def ncbi(name, params, tries=5):
    """POST an E-utilities request, retrying on network errors and NCBI's 429/5xx."""
    data = urllib.parse.urlencode(params).encode()
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(EUTILS + name, data=data), timeout=300) as r:
                text = r.read().decode("utf-8", "replace")
            time.sleep(NCBI_DELAY)
            return text
        except Exception as e:
            print(f"  NCBI {name} failed ({e}); retrying", flush=True)
            time.sleep(5 * (attempt + 1))
    return None


def parse_sra_packages(xml):
    """[run dict] from an efetch db=sra rettype=full reply: one dict per run, carrying its
    experiment's platform and library and its sample's BioSample."""
    out = []
    try:
        root = ET.fromstring(xml)
    except ET.ParseError:
        return None
    for pkg in root.iter("EXPERIMENT_PACKAGE"):
        exp = pkg.find("EXPERIMENT")
        if exp is None:
            continue
        platform_el = exp.find("PLATFORM")
        platform = platform_el[0].tag if platform_el is not None and len(platform_el) else ""
        model = exp.findtext("PLATFORM/*/INSTRUMENT_MODEL", "")
        lib = exp.find("DESIGN/LIBRARY_DESCRIPTOR")
        layout_el = lib.find("LIBRARY_LAYOUT") if lib is not None else None
        layout = layout_el[0].tag if layout_el is not None and len(layout_el) else ""
        biosample = ""
        for ext in pkg.findall("SAMPLE/IDENTIFIERS/EXTERNAL_ID"):
            if ext.get("namespace") == "BioSample":
                biosample = (ext.text or "").strip()
        for run in pkg.findall("RUN_SET/RUN"):
            stats = run.find("Statistics")
            # nreads is the reads per spot, or "variable" for long-read runs (one read a spot)
            nreads = stats.get("nreads", "") if stats is not None else ""
            nreads = int(nreads) if nreads.isdigit() else (1 if nreads == "variable" else 0)
            # The reads of a spot that hold sequence. nreads also counts empty placeholder reads
            # (count 0) and short technical ones such as index reads, so a run declared SINGLE can
            # say nreads=2 with nothing in the second read, and a declared layout can be wrong
            # either way. 0 when the SRA gives no per-read statistics.
            bio_reads = sum(1 for rd in (stats.findall("Read") if stats is not None else [])
                            if int(rd.get("count", 0) or 0) > 0 and float(rd.get("average", 0) or 0) >= MIN_BIOLOGICAL_READ)
            out.append({
                "run_accession": run.get("accession", ""), "biosample": biosample,
                "instrument_platform": platform, "instrument_model": model,
                "library_layout": layout,
                "library_strategy": lib.findtext("LIBRARY_STRATEGY", "") if lib is not None else "",
                "library_source": lib.findtext("LIBRARY_SOURCE", "") if lib is not None else "",
                "read_count": run.get("total_spots", ""), "base_count": run.get("total_bases", ""),
                "reads_per_spot": nreads, "biological_reads": bio_reads,
                "is_public": run.get("is_public", "") == "true",
                "published": run.get("published", ""),
                # the same signs bin/sra_source.py reads: a run loaded from mapped data
                "mapped": bool(run.get("assembly") or run.find(".//AlignInfo") is not None),
            })
    return out


def sra_runs(biosamples):
    """BioSample -> [SRA run records], cached; a BioSample with no runs in the SRA maps to [].

    The SRA records also fill bin/sra_source.py's cache of mapped-BAM flags, so it need not ask
    NCBI about these runs again."""
    cache = load_json(SRA_CACHE, {})
    source_cache = sra_source.load_cache()
    # entries cached before per-read statistics were kept are looked up again
    todo = sorted(b for b in set(biosamples)
                  if b not in cache or any("biological_reads" not in r for r in cache[b]))
    for i in range(0, len(todo), SRA_BATCH):
        batch = todo[i:i + SRA_BATCH]
        text = ncbi("esearch.fcgi", {"db": "sra", "retmode": "json", "retmax": 10000,
                                     "term": " OR ".join(f"{b}[BioSample]" for b in batch)})
        if text is None:
            print(f"  SRA: giving up on {len(batch)} BioSamples; rerun reads to try them again")
            continue
        uids = json.loads(text)["esearchresult"]["idlist"]
        found, failed = collections.defaultdict(list), False
        for j in range(0, len(uids), SRA_FETCH_BATCH):
            xml = ncbi("efetch.fcgi", {"db": "sra", "rettype": "full",
                                       "id": ",".join(uids[j:j + SRA_FETCH_BATCH])})
            runs = parse_sra_packages(xml) if xml else None
            if runs is None:
                failed = True
                break
            for r in runs:
                found[r["biosample"]].append(r)
            source_cache.update(sra_source.parse_runs(xml))
        if failed:
            print(f"  SRA: could not read the records of {len(batch)} BioSamples; rerun reads to try again")
            continue
        for b in batch:
            cache[b] = sorted(found.get(b, []), key=lambda r: r["run_accession"])
        if (i // SRA_BATCH) % 10 == 9 or i + SRA_BATCH >= len(todo):
            save_json(SRA_CACHE, cache)
            sra_source.save_cache(source_cache)
            print(f"  SRA: {min(i + SRA_BATCH, len(todo))} of {len(todo)} BioSamples looked up", flush=True)
    save_json(SRA_CACHE, cache)
    sra_source.save_cache(source_cache)
    return cache


def paired(run):
    """Whether an Illumina run really is paired: its reads, or else its declared layout."""
    if run.get("biological_reads") in (1, 2):
        return run["biological_reads"] == 2
    return run["library_layout"] == "PAIRED"


def read_length(run):
    reads, bases = number(run["read_count"]), number(run["base_count"])
    return bases / (reads * (2 if paired(run) else 1)) if reads else 0.0


def judge_reads(c, runs):
    """Fill c's read columns from its BioSample's runs; return a drop reason or ''."""
    runs = [r for r in runs if r["is_public"] and r["library_source"] == "GENOMIC"]
    illumina = [r for r in runs if r["instrument_platform"] == "ILLUMINA" and r["library_strategy"] == "WGS"]
    ont = [r for r in runs if r["instrument_platform"] == "OXFORD_NANOPORE"]
    pacbio = [r for r in runs if r["instrument_platform"] == "PACBIO_SMRT"]
    long_runs = ont if c["assembly_type"] == "illumina-ont" else pacbio if c["assembly_type"] == "illumina-pacbio" else []
    used = sorted(illumina, key=lambda r: r["run_accession"]) + sorted(long_runs, key=lambda r: r["run_accession"])
    c["runs"] = " ".join(r["run_accession"] for r in used)
    c["read_types"] = " ".join(
        ("illumina-PE" if paired(r) else "illumina-SE") if r["instrument_platform"] == "ILLUMINA"
        else "nanopore" if r["instrument_platform"] == "OXFORD_NANOPORE" else "pacbio" for r in used)
    bases = sum(number(r["base_count"]) for r in illumina)
    c["illumina_coverage"] = round(bases / c["genome_size"], 1) if c["genome_size"] else 0.0
    lengths = [(read_length(r), number(r["base_count"])) for r in illumina]
    c["illumina_read_length"] = round(sum(l * b for l, b in lengths) / bases, 1) if bases else 0.0
    c["illumina_instrument"] = " ".join(sorted({first_match(r["instrument_model"], INSTRUMENTS) for r in illumina}))
    c["long_read_platform"] = " ".join(sorted({r["instrument_model"] for r in long_runs}))
    c["score"] = round(min(c["illumina_coverage"], 200) / 200 + min(c["illumina_read_length"], 250) / 250
                       + checkm_term(c) + year_term(c), 4)
    if not runs:
        return "no_public_sra_runs"
    if not illumina:
        return "no_illumina_wgs_runs"
    if len(illumina) > MAX_ILLUMINA_RUNS:
        return "too_many_illumina_runs"
    if c["assembly_type"] == "illumina-ont" and not ont:
        return "no_nanopore_run"
    if c["assembly_type"] == "illumina-pacbio" and not pacbio:
        return "no_pacbio_run"
    if c["assembly_type"] == "illumina-only" and (ont or pacbio):
        return "long_read_runs_present"
    if c["illumina_coverage"] < MIN_COVERAGE:
        return "low_illumina_coverage"
    if c["illumina_read_length"] < MIN_READ_LENGTH:
        return "short_illumina_reads"
    return ""


def judge(c, runs):
    """Judge one candidate's reads, including the mapped-BAM check."""
    these = runs.get(c["biosample"], [])
    c["drop_reason"] = judge_reads(c, these)
    used = set(c["runs"].split())
    mapped = any(r["mapped"] for r in these if r["run_accession"] in used)
    c["sra_source"] = (sra_source.MAPPED if mapped else sra_source.READS) if used else ""
    if not c["drop_reason"] and mapped:
        c["drop_reason"] = "mapped_bam"


def cmd_reads(args):
    for group in groups_of(args):
        screened = load_json(screen_path(group), None)
        if screened is None:
            sys.exit(f"{group}: run screen first")
        queues = collections.defaultdict(list)
        for c in screened:
            queues[(c["assembly_type"], c["genus"])].append(c)
        for key in queues:
            queues[key].sort(key=lambda c: (-c["pre_score"], c["accession"]))
        print(f"\n{group}: looking up runs genus by genus, best assemblies first, until {PER_GENUS} pass "
              f"or {MAX_TRIES_PER_GENUS} have been tried ({len(queues)} genus/assembly-type pairs)")
        tried = []
        for round_no in range(MAX_TRIES_PER_GENUS):
            batch = []
            for key in sorted(queues):
                q = queues[key]
                # a genus that stopped in an earlier round has untried assemblies before round_no
                n_pass = sum(1 for c in q[:round_no] if "drop_reason" in c and not c["drop_reason"])
                if round_no < len(q) and n_pass < PER_GENUS:
                    batch.append(q[round_no])
            if not batch:
                break
            runs = sra_runs(c["biosample"] for c in batch)
            for c in batch:
                judge(c, runs)
            tried += batch
            print(f"  round {round_no + 1}: {len(batch)} BioSamples, "
                  f"{sum(not c['drop_reason'] for c in batch)} passed", flush=True)
        save_json(reads_path(group), sorted(tried, key=lambda c: c["accession"]))
        drops = collections.Counter(c["drop_reason"] or "kept" for c in tried)
        for why, n in drops.most_common():
            print(f"  {n:>6}  {why}")
        for t in TYPES:
            cs = [c for c in tried if c["assembly_type"] == t and not c["drop_reason"]]
            print(f"  {t:<16} {len(cs):>6} candidates, {len({c['genus'] for c in cs}):>5} genera")


# ---------------------------------------------------------------- select

def features(c):
    """The values a pick is compared on for diversity."""
    edges = SIZE_BINS["phage"] if c["group"] == "phage" else SIZE_BINS["default"]
    return {
        # phages are spread over their hosts; cellular genomes over their families
        "family": (c.get("host") or c["family"] or c["genus"]) if c["group"] == "phage" else (c["family"] or c["genus"]),
        "bioproject": c["bioproject"],
        "gc": bin_label(float(c["gc_percent"] or 0), GC_BINS),
        "size": bin_label(c["genome_size"], edges, "{:.3g}"),
        "replicons": "1" if c["n_replicons"] == 1 else "2" if c["n_replicons"] == 2 else "3+",
        "instrument": c["illumina_instrument"],
        "assembler": c["assembler"],
        "year": next((label for last, label in YEAR_BINS if c["year"] <= last), "2025+"),
    }


def parse_quotas(overrides):
    quotas = {g: dict(q) for g, q in QUOTAS.items()}
    for o in overrides or []:
        m = re.match(r"^(\w+):([\w-]+)=(\d+)$", o)
        if not m or m.group(1) not in quotas or m.group(2) not in TYPES:
            sys.exit(f"--quota {o}: expected group:type=N, e.g. bacteria:illumina-ont=60")
        quotas[m.group(1)][m.group(2)] = int(m.group(3))
    return quotas


def tie_key(acc, seed):
    return hashlib.sha1(f"{seed}:{acc}".encode()).hexdigest() if seed is not None else acc


def pick_group(cands, targets, seed, per_project):
    """Greedy diversity pick for one group: round-robin over its assembly types, one genus each.
    per_project counts picks per BioProject and is shared between groups, since one study can
    deposit bacteria, archaea and phages alike."""
    pools = {t: [c for c in cands if c["assembly_type"] == t] for t in TYPES}
    counts = collections.defaultdict(collections.Counter)
    used_genera, picked = set(), {t: [] for t in TYPES}
    total = sum(targets.values())

    def best(t):
        pool = [c for c in pools[t] if c["genus"] not in used_genera
                and per_project[c["bioproject"]] < MAX_PER_BIOPROJECT]
        if not pool:
            return None

        def novelty(c):
            return sum(1 / (1 + counts[k][v]) for k, v in features(c).items())
        return min(pool, key=lambda c: (-round(novelty(c), 6), -c["score"], tie_key(c["accession"], seed)))

    exhausted = set()
    while sum(len(p) for p in picked.values()) < total and len(exhausted) < len(TYPES):
        # types still under target first; once those are full or exhausted, the rest take up the slack
        under = [t for t in TYPES if t not in exhausted and len(picked[t]) < targets[t]]
        order = under or [t for t in TYPES if t not in exhausted]
        progressed = False
        for t in order:
            if sum(len(p) for p in picked.values()) >= total:
                break
            c = best(t)
            if c is None:
                exhausted.add(t)
                continue
            picked[t].append(c)
            used_genera.add(c["genus"])
            per_project[c["bioproject"]] += 1
            for k, v in features(c).items():
                counts[k][v] += 1
            progressed = True
        if not progressed and not under:
            break
    return picked


def cmd_select(args):
    quotas = parse_quotas(args.quota)
    rows, per_project = [], collections.Counter()
    # the scarcest group first, so a BioProject at its cap is not filled by bacteria at their expense
    for group in sorted(groups_of(args), key=lambda g: ["archaea", "phage", "bacteria"].index(g)):
        cands = load_json(reads_path(group), None)
        if cands is None:
            print(f"{group}: no reads step yet, skipped")
            continue
        ok = [c for c in cands if not c["drop_reason"]]
        targets = {t: round(quotas[group][t] * SHORTLIST_FACTOR) for t in TYPES}
        picked = pick_group(ok, targets, args.seed, per_project)
        chosen = {c["accession"] for p in picked.values() for c in p}
        print(f"\n{group}: picked {len(chosen)} of {sum(targets.values())} wanted")
        for t in TYPES:
            ps = picked[t]
            print(f"  {t:<16} {len(ps):>4} picked (target {targets[t]}, quota {quotas[group][t]}), "
                  f"{len([c for c in ok if c['assembly_type'] == t])} candidates")
        if chosen:
            fs = [features(c) for p in picked.values() for c in p]
            for k in ("gc", "size", "replicons", "instrument", "assembler", "year"):
                spread = collections.Counter(f[k] for f in fs)
                print(f"    {k:<10} " + ", ".join(f"{v} {n}" for v, n in sorted(spread.items())))
        for c in cands:
            c["selected"] = "yes" if c["accession"] in chosen else ""
            rows.append(c)
    order = {g: i for i, g in enumerate(GROUPS)}
    rows.sort(key=lambda c: (order[c["group"]], TYPES.index(c["assembly_type"]), c["selected"] != "yes",
                             bool(c["drop_reason"]), c["genus"], c["accession"]))
    with open(CANDIDATES, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=CANDIDATE_FIELDS, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"\n{CANDIDATES}: {len(rows)} rows, {sum(c['selected'] == 'yes' for c in rows)} selected")


# ---------------------------------------------------------------- add

PAIR_COLUMNS = ["group", "assembly_type", "organism", "strain", "biosample", "bioproject", "runs",
                "read_types", "sra_source", "sequencing_tech", "assembler"]


def pair_columns(c):
    return {"group": c["group"], "assembly_type": c["assembly_type"], "organism": c["organism"],
            "strain": c["strain"], "biosample": c["biosample"], "bioproject": c["bioproject"],
            "runs": c["runs"], "read_types": c["read_types"], "sra_source": c["sra_source"],
            "sequencing_tech": c["sequencing_tech"], "assembler": c["assembly_method"]}


def cmd_add(args):
    """Bring assemblies.csv in line with the selection in candidates.csv.

    New picks are added as pending rows. A row already there that is still selected has its pair
    columns refreshed (a corrected read layout, say). A pending row that is no longer selected is
    removed if no reference has been built for it; one with work done is kept, and listed."""
    if not os.path.exists(CANDIDATES):
        sys.exit(f"{CANDIDATES}: run select first")
    selected = {c["accession"]: c for c in csv.DictReader(open(CANDIDATES, newline="")) if c["selected"] == "yes"}
    with csv_lock():
        rows = csv_rows()
        have = {r["accession"] for r in rows}
        added = refreshed = 0
        kept, removed = [], []
        out = []
        for r in rows:
            c = selected.get(r["accession"])
            if c:
                new = pair_columns(c)
                if any(r.get(k, "") != v for k, v in new.items()):
                    changed = [k for k, v in new.items() if r.get(k, "") != v]
                    print(f"  {r['accession']}: refreshed {', '.join(changed)}")
                    r.update(new)
                    refreshed += 1
                out.append(r)
            elif r["status"] == "pending" and not r["file"]:
                removed.append(r["accession"])
            else:
                kept.append(r["accession"])
                out.append(r)
        for acc, c in selected.items():
            if acc not in have:
                out.append(dict(pair_columns(c), accession=acc, status="pending"))
                added += 1
        write_csv(out)
    print(f"{CSV_PATH}: {added} added, {refreshed} refreshed, {len(removed)} removed (no longer selected)")
    if kept:
        print(f"  no longer selected but kept, since work has been done on them: {' '.join(kept)}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    for name, fn, help in [("fetch", cmd_fetch, "pull NCBI Datasets records"),
                           ("screen", cmd_screen, "apply the assembly filters"),
                           ("reads", cmd_reads, "look up and judge each BioSample's runs"),
                           ("select", cmd_select, "pick a diverse set into candidates.csv"),
                           ("add", cmd_add, "add selected candidates to assemblies.csv")]:
        s = sub.add_parser(name, help=help)
        s.set_defaults(fn=fn)
        if name != "add":
            s.add_argument("--group", choices=list(GROUPS), help="only this group")
        if name == "fetch":
            s.add_argument("--refresh", action="store_true", help="pull again even if cached")
        if name == "select":
            s.add_argument("--quota", action="append", metavar="GROUP:TYPE=N",
                           help="final-set quota for one stratum, e.g. bacteria:illumina-ont=60")
            s.add_argument("--seed", help="break remaining ties by a hash of this seed and the accession")
    args = p.parse_args()
    args.fn(args)


if __name__ == "__main__":
    main()
