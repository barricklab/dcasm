# dcasm

Microbial genome assemblies from NCBI, each paired with the public SRA/ENA reads it was assembled from,
for which [breseq](https://barricklab.org/breseq) predicts **no residual mutations** when those reads
are mapped back to the assembly.

A pair like this is a known starting point for testing mutation prediction on real reads. Apply a set
of mutations to the assembly (`gdtools APPLY`) to make a mutated reference, and run breseq with the
original reads against it. The mutations breseq should predict are exactly the ones that turn the
mutated reference back into the real assembly. Because the reads gave no predictions against the real
assembly, anything else breseq reports is an error, and anything it misses is a false negative.

Sister repository: [dcamp](https://github.com/barricklab/dcamp), curated mutation predictions for
published evolution experiments.

## Setup

The tools run in a conda environment created inside the repository root from `environment.yml`
(gitignored as `env/`):

```bash
conda env create -f environment.yml --prefix=$PWD/env
conda run -p $PWD/env bin/check_repo.py      # or: conda activate $PWD/env
```

It holds Python and the NCBI Datasets CLI. brefito, which `bin/make_reference.py` and
`bin/residuals.py` use to run ISEScan and breseq, keeps its own environment
(`~/miniconda3/envs/brefito`). Both scripts run brefito with no conda environment active. Otherwise
the conda envs brefito's workflow rules activate would take the active environment's place in PATH,
instead of going in front of brefito's own bin.

## Layout

* `assemblies.csv`: one row per assembly. Its columns are described below.
* `candidates.csv`: the assemblies `bin/find_assemblies.py` considered, with the stats it judged them
  on, whether each was `selected`, and the `drop_reason` of each it set aside.
* `references/`: the committed references. `<accession>.isescan.gbk.gz` is the GenBank assembly with
  ISEScan's IS element annotations added, and `<accession>.isescan.csv` is ISEScan's table of what it
  found. ISEScan writes no table when it finds no IS elements, which is common for phages. Other projects can use these files by their raw URLs.
* `bin/`: the tools (see Tools).
* `build/`: gitignored working directories, one per assembly, where brefito downloads the assembly and
  reads and runs ISEScan and breseq.

There are no per-dataset folders. The committed reference and its `assemblies.csv` row together hold
everything about a pair, and brefito sample sheets are written into `build/<accession>/` when needed.

### assemblies.csv

| Columns | Contents |
| --- | --- |
| `accession` | GenBank assembly accession (`GCA_…`), one row per assembly |
| `group` | `bacteria`, `archaea` or `phage` |
| `assembly_type` | `illumina-ont` (Illumina + Oxford Nanopore hybrid), `illumina-pacbio` (Illumina + PacBio hybrid) or `illumina-only` |
| `organism`, `strain` | from the assembly record |
| `biosample`, `bioproject` | the BioSample the assembly was built from and its BioProject |
| `runs` | the SRA runs (`SRR`/`ERR`/`DRR`, space-separated) used to build the assembly, all from that BioSample |
| `read_types` | one type per run, in the same order: the brefito types `illumina-PE`, `illumina-SE`, `nanopore`, or `pacbio` (recorded, but brefito cannot use PacBio runs, so breseq is run without them) |
| `sra_source` | `reads`, or `mapped-bam` if the SRA loaded the runs from mapped BAM files (see Conventions) |
| `sequencing_tech`, `assembler` | as given in the NCBI assembly report |
| `file` … `command` | how the committed reference was built, written by `bin/make_reference.py`: file name, sequence count and ids, genome size, SHA-256 of the GenBank download, ISEScan / FragGeneScan / breseq versions, `mobile_element` and `repeat_region` feature counts, date and command |
| `n_residual` | number of mutations breseq predicted with these reads against the committed reference |
| `n_unassigned_jc`, `n_unassigned_mc` | new-junction and missing-coverage evidence breseq could not assign to a mutation (rejected junctions excluded); not counted as residuals, but worth a look in a pair meant to have no differences |
| `mean_coverage` | average read depth over the reference in that breseq run |
| `status` | `pending` (not evaluated yet), `clean` (`n_residual` is 0), `residual` (breseq predicted mutations), or `rejected` (unusable for another reason, given in `notes`) |
| `notes` | free text |

## Conventions

* References are GenBank assemblies (GCA), not RefSeq (GCF). An assembly brings all of its chromosomes
  and plasmids, and its sequence ids are the GenBank names that GenomeDiff seq_ids must match.
* ISEScan runs on **every** assembly, even if its GenBank record already annotates IS elements, so all
  references are annotated the same way. Without IS annotations, breseq cannot predict a mobile element
  insertion, and an IS insertion appears only as an unexplained junction. ISEScan's output depends on
  which ISEScan and FragGeneScan are installed, so each reference is built once, committed, and recorded
  with those versions instead of being regenerated for each analysis. The committed file says in each
  record's `COMMENT` that its annotations differ from GenBank's. Its sequence and sequence ids are
  GenBank's.
* Reads are public runs in NCBI's SRA, the archive brefito downloads `sra://` runs from with the SRA
  Toolkit (`vdb-dump` to check the layout, `fastq-dump` to dump the reads). They must be the runs used
  to build the assembly: runs of the assembly's own BioSample, on the platforms its sequencing
  technology names.
* Mapped-BAM uploads can't be `clean`. Some submitters deposit the BAM file from their own pipeline in
  place of the raw reads. Reads that pipeline didn't keep are missing (often those inside repeats), so
  the absence of predictions proves nothing.
* `clean` requires `n_residual` = 0, `sra_source` = `reads`, a committed reference, and listed runs.

## Finding assemblies

`bin/find_assemblies.py` builds the candidate list in steps, each caching its results in `.cache/`:

```bash
bin/find_assemblies.py fetch     # NCBI Datasets records of complete GenBank assemblies, per group
bin/find_assemblies.py screen    # assembly filters, assembly type, genus and family
bin/find_assemblies.py reads     # each BioSample's SRA runs, read filters, mapped-BAM check
bin/find_assemblies.py select    # diverse pick into candidates.csv
bin/find_assemblies.py add       # selected candidates -> assemblies.csv as pending rows
```

`--group bacteria|archaea|phage` limits a step to one group.

* **Assembly filters.** The assembly must be GenBank, current, Complete Genome and not flagged
  atypical. It must have no gaps, one contig per replicon and a BioSample. Bacteria need CheckM
  completeness ≥ 98% and contamination ≤ 2%, plus an annotation; archaea need ≥ 95% and ≤ 3%, because
  CheckM's archaeal marker sets score many closed genomes lower. The assembly's sequencing technology
  must name Illumina plus at most one of Nanopore or PacBio. Any other platform (454, Ion Torrent,
  MGI/BGI, Sanger, ...) drops it.
* **Read filters.** Each BioSample's runs are read from the SRA. The assemblies of each genus and
  assembly type are looked up best first, until 2 pass or 10 have been tried, because most
  BioSamples have no reads in the SRA at all. It needs public Illumina WGS runs: at most 4 of them, with at
  least 50-fold coverage and reads of at least 100 bp on average. A hybrid also needs its Nanopore or
  PacBio run, and an Illumina-only assembly must have no long-read runs. Runs loaded from mapped BAM
  files are dropped.
* **Selection.** At most one assembly is taken per genus, filling a quota for each group and assembly
  type. The quotas are for the final set, and 1.5 times as many are picked, since some pairs will have
  residual mutations. Each pick favours whatever is least represented so far: family, GC%, genome
  size, replicon count, Illumina instrument, assembler and release year. Ties go to coverage, read
  length, CheckM and recency, then to the accession, so the same caches always give the same
  candidates.csv. `--quota bacteria:illumina-ont=60` changes one quota.

## Adding an assembly

1. Build its reference. This downloads the assembly, runs ISEScan, writes
   `references/<accession>.isescan.gbk.gz` and its table, and adds a `pending` row to `assemblies.csv`:

   ```bash
   bin/make_reference.py GCA_001683415.1
   ```

2. Fill in the row's pair columns, or let `bin/find_assemblies.py add` write the row first. A row
   made by hand gets `sra_source` from `bin/sra_source.py <accession>`.
3. Run breseq with the reads against the committed reference. This records `n_residual`, the
   unassigned evidence, `mean_coverage` and `status`:

   ```bash
   bin/residuals.py run GCA_001683415.1     # or: run --built, for every pair with a reference
   bin/residuals.py show GCA_001683415.1    # list a pair's residual mutations
   ```

   All runs share one brefito sheet, `build/residuals/data.csv`. Each assembly is a sample of its
   own, with only its Illumina runs for now, and its own reference row. brefito downloads the reads
   from the SRA, trims them with fastp and runs breseq with `-l 120`. The reads are deleted
   afterwards, and breseq's output in `build/residuals/breseq-references/` is kept.
4. Check everything:

   ```bash
   python3 bin/check_repo.py
   ```

## Tools

* `bin/make_reference.py <accession>`: builds a committed reference through
  `brefito annotate-genomes --config SKIP_PROKKA=1 --config SKIP_PHISPY=1`. This adds ISEScan's IS
  elements and leaves the existing gene annotations alone. It also writes the build columns of the
  assembly's `assemblies.csv` row and keeps the rest of the row. `--force` rebuilds a reference that
  already exists, `--list` shows what is in `references/`, and `--keep-build` keeps `build/<accession>/`
  for inspection.
* `bin/find_assemblies.py`: finds and selects candidate pairs (see Finding assemblies).
* `bin/sra_source.py <accession>... | --all`: looks up each row's runs at NCBI and records in
  `sra_source` whether they were loaded from mapped BAM files. Run records are cached in `.cache/`.
* `bin/residuals.py run|summarize|show`: runs breseq on pairs and records the results (see Adding
  an assembly).
* `bin/check_repo.py`: checks the conventions above and lists rows still `pending`.
