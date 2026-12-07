# Maintaining dcasm

How the pairs are found, tested and corrected, for maintainers, human or AI. Users need only
[README.md](README.md) and [USER.md](USER.md): the end-user command is `bin/dcasm`; everything else
in `bin/` is for maintainers.

## Ground rules

* Never commit or push without the repository owner's explicit OK, each time.
* Run `bin/check_repo.py` before committing; it must report 0 problems.
* Data files live under `dcasm/` (paths in `bin/layout.py`). GenBank files are never committed.
* Corrections are GenomeDiff edits only (`dcasm/correction/`): never edit a reference file, and
  never hand-edit an existing entry's sequence to fold in a change (add entries; see Corrections).
* Back up a correction file before rewriting it, and never overwrite one without checking for it
  first (`bin/correct_reference.py init` refuses; a hand-written file does not).
* Keep work files (reads, alignments, scratch scripts) out of the repository; `build/` is
  gitignored for brefito's working directories.

## Environments

* `env/` (`environment.yml`): Python, the NCBI Datasets CLI, genomediff, and the breseq that
  builds the references, pinned to one build. Change the pin only together with a full
  `bin/dcasm build --all` whose sequences and features are checked against the previous
  references (they must not change; only their text may).
* brefito (`~/miniconda3/envs/brefito`) runs ISEScan for `bin/make_reference.py` and breseq on
  each test's reads for `bin/residuals.py`, with its own conda envs (its breseq-prerelease env is
  the build each test is run with; `test_breseq_version` records it). Both scripts run brefito with
  no conda environment active; otherwise the envs brefito's rules activate would take the active
  environment's place in PATH.

## Layout

* `assemblies.csv`: one row per test of an assembly, that is, an assembly and one of its read sets.
  Its columns are described below.
* `candidates.csv`: the assemblies `bin/find_assemblies.py` considered, with the stats it judged them
  on, whether each was `selected`, and the `drop_reason` of each it set aside.
* `dcasm/`: the files of every assembly with a test reviewed `ok` (an assembly with none keeps only
  its `assemblies.csv` rows); see [USER.md](USER.md#the-dcasm-folders) for the folders.
  * `genbank/<acc>.gbff.gz` (not in git): the GenBank flat file as NCBI served it, gzipped with no
    name or time in the header; its uncompressed SHA-256 is `source_sha256`. Release asset of
    `genbank_release`.
  * `isescan/<acc>.csv`: ISEScan's table, one row per IS element. ISEScan writes no table when it
    finds no IS elements (common for phages), so `bin/make_reference.py` then keeps a table with
    only ISEScan's header line, as the record that it ran and found none.
  * `isescan/<acc>.gbk.gz` (built): the download with the table's elements added (`breseq
    CONVERT-REFERENCE -s`).
  * `correction/<acc>.gd`: curated changes that make the assembly match its reads, in GenBank
    coordinates (see Corrections).
  * `correction/<acc>.<test_reads>.gd`: changes for one read technology only, such as homopolymer
    lengths that nanopore reads call systematically short. They need not be the organism's
    sequence. They are in the coordinates of the assembly's final reference.
  * `reference/<acc>.gbk.gz` (built): the final reference; `reference/<acc>.<test_reads>.gbk.gz`
    (built): a test's own, for the tests with `test_file`.
  * `residual/<acc>.<test_reads>.gd`: what breseq still finds with one test's reads against its
    reference: any mutations, and all the evidence that was not rejected or ignored, except UN
    (bases breseq could not call, which are not evidence of a difference; their count is still in
    `ev_un`).
* `bin/`: the tools (see Tools). `bin/layout.py` has every path; `bin/build.py` the build steps
  shared by `bin/dcasm` and the curation tools.
* `build/`: gitignored working directories where brefito downloads the assemblies and reads and runs
  ISEScan (`build/<accession>/`) and breseq (`build/residuals/` for the Illumina tests,
  `build/residuals-<test_reads>/` for each long-read type).

## assemblies.csv

| Columns | Contents |
| --- | --- |
| `accession` | GenBank assembly accession (`GCA_…`) |
| `test_reads` | the read set this row tests: `illumina` (every Illumina-based assembly has this test), or a brefito long-read type, named for Dorado's basecaller models: `nanopore-sup`, `nanopore-hac` (accurate nanopore reads), `nanopore` (accuracy not stated) and `nanopore-fast`; or `pacbio-hifi` or `pacbio-clr`. `accession` and `test_reads` together identify a row |
| `test_runs` | the one run this test uses, chosen from the assembly's runs of that kind: the most coverage up to 120-fold, then paired-end reads, then longer reads (or better read quality for long reads), then the more recent run |
| `test_read_q` | for a long-read test, the median per-read quality of a sample of its reads (from `bin/read_quality.py`) |
| `group` | `bacteria`, `archaea` or `phage` |
| `assembly_type` | `illumina-nanopore` (Illumina + Oxford Nanopore hybrid), `illumina-pacbio` (Illumina + PacBio hybrid), `illumina-only`, or a long-read-only assembly from accurate reads: `pacbio-only` (PacBio HiFi, tested as `pacbio-hifi`) or `nanopore-only` (nanopore HAC/SUP reads, tested as `nanopore-hac`) |
| `organism`, `strain` | from the assembly record |
| `biosample`, `bioproject` | the BioSample the assembly was built from and its BioProject |
| `runs` | the SRA runs (`SRR`/`ERR`/`DRR`, space-separated) used to build the assembly, all from that BioSample |
| `read_types` | one type per run, in the same order: `illumina-PE`, `illumina-SE`, `nanopore`, or `pacbio` |
| `sra_source` | `reads`, or `mapped-bam` if the SRA loaded the test's runs from mapped BAM files (see Conventions) |
| `sequencing_tech`, `assembler` | as given in the NCBI assembly report |
| `file` | the final reference, `<accession>.gbk.gz` in `dcasm/reference/` (empty until built) |
| `n_corrections` | changes `dcasm/correction/<accession>.gd` makes: its mutation lines plus its `#=TOPOLOGY` lines |
| `n_sequences`, `seq_ids`, `genome_size` | the assembly's sequences |
| `source_sha256` | SHA-256 of the GenBank download (uncompressed) |
| `genbank_release` | the GitHub release holding the download (`genbank_<n>`) |
| `isescan_version`, `fraggenescan_version` | the ISEScan and FragGeneScan that made the table |
| `n_mobile_element`, `n_repeat_region` | feature counts in the annotated reference |
| `date`, `command` | when and how `bin/make_reference.py` built it |
| `test_file`, `n_test_corrections` | the test's own reference when it needs changes for its read technology only (`<accession>.<test_reads>.gbk.gz`, built by `bin/correct_reference.py apply --reads`), and how many changes its `dcasm/correction/<accession>.<test_reads>.gd` makes; empty when the test uses the assembly's reference (`file`) |
| `n_residual` | number of mutations breseq predicted with the test's reads against its reference, not counting homopolymer indels |
| `n_homopolymer_indel` | INS and DEL that only lengthen or shorten a run of one base at least 4 bp long in the reference (measured from the sequence, since breseq marks only runs of 5 or more) |
| `ev_ra` … `ev_pd` | breseq's evidence of each type that was not rejected or ignored (`reject=`, `consensus_reject=`, `polymorphism_reject=`, `ignore=`), assigned to a mutation or not: `ra` read alignment, `mc` missing coverage, `jc` new junction, `un` unknown base, `cn` copy number, `dp` discordant pair, `mp` missing pair, `pd` pair distance. Not counted as residuals, but a pair meant to have no differences should have little |
| `mean_coverage` | average read depth over the reference in that breseq run |
| `mapped_fraction` | fraction of the reads breseq analyzed that mapped to the reference |
| `coverage_dispersion` | variance / mean of breseq's fitted coverage distribution on the largest sequence: 1 is Poisson-even, and uneven libraries (GC bias, say) give higher values and many `MC` |
| `mixture_sites` | sites where part of the reads carry a second genotype (`bin/mixture_check.py`). For an Illumina test, base substitutions in 20-80% of the reads, on both strands, with no strand or quality bias, in single-copy sequence, at normal depth. For a long-read test, its mid-frequency substitutions that the Illumina reads share. 10 or more rejects the test |
| `breseq_minutes`, `breseq_min_per_gb` | wall time of the test's breseq run, and per Gb of reads |
| `test_breseq_version` | the breseq that ran the test, from its `output.gd` `#=PROGRAM` (e.g. `0.50.0 revision 687fe1f4590d`). Tests were finished over several breseq development builds, so this records which one each test's residual file comes from; the breseq that builds the references is pinned in `environment.yml` instead |
| `status` | `pending` (not evaluated yet), `clean` (`n_residual` is 0, at least 40-fold coverage, and at least half the reads map), `low-coverage` (no mutations, but under 40-fold coverage, or more than 20% of the reference in UN regions with no usable reads, so breseq could have missed them), `residual` (breseq predicted mutations), or `rejected` (unusable, with the reason in `notes`; `bin/residuals.py` rejects a pair on its own when fewer than half of its reads map, e.g. a phage lysate that is mostly host DNA) |
| `notes` | free text, including the reason for an automatic rejection |
| `review` | the hand review of the test's breseq results: `ok` (accepted), `reject` (status becomes `rejected`), or `todo` (needs more work, described in `review_notes`) |
| `review_notes` | the reviewer's notes |

## Conventions

* The columns from `group` to `command` describe the assembly and its reference, and are the same in
  each of its rows. `test_reads` and the columns after `command` belong to the test. dcasm offers
  the tests with `review` `ok` (`status` `clean`, or `residual` with review notes): an assembly can
  pass with one read set and fail with another (uneven Illumina coverage, say, where its nanopore
  reads are even).
* A test whose reads come from a heterogeneous culture is rejected: automatically at 10 or more
  `mixture_sites`, and by hand when a mixture is found otherwise. breseq's consensus mode sets aside
  the sites where only part of the reads differ, so such a test can look clean. Pairs with known
  polymorphisms are not kept.
* A nanopore test can be checked for mixture only against the pair's Illumina reads. Nanopore reads
  alone are no test: in pure genomes their mid-frequency sites are mostly errors at methylated motifs
  (GANTC in Alphaproteobacteria, GATC, ...), while breseq does not record the sites of a real 50:50
  mixture at all. So a nanopore-only assembly's `mixture_sites` is blank and its row says the mixture
  could not be checked. PacBio HiFi reads are accurate enough to be checked on their own.
* Homopolymer indels are their own category. Nanopore reads miscount long runs of one base, so they
  do not keep a nanopore test from being `clean`. They do count for every other test: Illumina reads
  are accurate in runs this short, so an Illumina-supported homopolymer indel is an error in the
  assembly.
* A test uses one run, so that all of its reads come from one library. breseq reads its input files in
  the order given and stops at 120-fold coverage (`-l 120`), so with several runs which ones it read
  depended only on their order, and runs from different preparations could be mixed. Mate-pair
  libraries are never used: breseq would treat their reads as ordinary pairs.
* Tests use breseq's own read alignment for every kind of read. minimap2 is used only to curate
  corrections to an assembly. Every test runs with `-l 120` (reads for about 120-fold coverage)
  and no other options; accurate nanopore reads need no `-x`.
* References are GenBank assemblies (GCA), not RefSeq (GCF). An assembly brings all of its chromosomes
  and plasmids, and its sequence ids are the GenBank names that GenomeDiff seq_ids must match.
* ISEScan runs on **every** assembly, even if its GenBank record already annotates IS elements, so all
  references are annotated the same way. Without IS annotations, breseq cannot predict a mobile element
  insertion, and an IS insertion appears only as an unexplained junction. ISEScan's output depends on
  which ISEScan and FragGeneScan are installed, so it runs once per assembly and its table is
  committed. The annotated file says in each record's `COMMENT` that its annotations differ from
  GenBank's. Its sequence and sequence ids are GenBank's.
* Reads are public runs in NCBI's SRA, the archive brefito downloads `sra://` runs from with the SRA
  Toolkit (`vdb-dump` to check the layout, `fastq-dump` to dump the reads). They must be the runs used
  to build the assembly: runs of the assembly's own BioSample, on the platforms its sequencing
  technology names.
* Mapped-BAM uploads can't be `clean`. Some submitters deposit the BAM file from their own pipeline in
  place of the raw reads. Reads that pipeline didn't keep are missing (often those inside repeats), so
  the absence of predictions proves nothing.
* `clean` requires `n_residual` = 0 (and `n_homopolymer_indel` = 0, except in a nanopore test),
  `sra_source` = `reads`, a built reference, listed runs, `mean_coverage` of at least 50, and a
  `mapped_fraction` of at least 0.5. A pair whose reads come mostly from another genome (the host
  DNA of a phage lysate, a contaminant, or a mislabelled SRA run) is rejected: we want samples that
  are essentially pure.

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
  must name Illumina plus at most one of Nanopore or PacBio, or Nanopore or PacBio alone (a
  long-read-only assembly). Any other platform (454, Ion Torrent, MGI/BGI, Sanger, ...) drops it.
* **Read filters.** Each BioSample's runs are read from the SRA. The assemblies of each genus and
  assembly type are looked up best first, until 2 pass or 10 have been tried, because most
  BioSamples have no reads in the SRA at all. It needs public Illumina WGS runs: at most 4 of them, with at
  least 50-fold coverage and reads of at least 100 bp on average. A hybrid also needs its Nanopore or
  PacBio run, and an Illumina-only assembly must have no long-read runs. Runs loaded from mapped BAM
  files are dropped. So are bacteria and archaea with more than 1000-fold nominal coverage:
  brefito downloads a run whole, as uncompressed FASTQ, before breseq subsamples it to 120-fold, so
  such runs cost tens of GB for no benefit. Phages are exempt, since their genomes are small.
  A long-read-only assembly is tested on its long reads alone, so they must be accurate. It needs
  public runs of its platform (at most 4) with 50- to 1000-fold coverage, from a HiFi-capable
  instrument for PacBio (Sequel II/IIe or Revio). The first 4,000 reads of each run are sampled
  (`bin/read_quality.py`), and the median read quality must be at least Q20 for PacBio (HiFi) or
  Q18 for nanopore (HAC/SUP basecalling). A run whose record shows paired spots, which happens when
  Illumina reads are uploaded a second time under a long-read label, is dropped.
* **Selection.** At most one assembly is taken per genus, filling a quota for each group and assembly
  type. The quotas are for the final set, and 1.5 times as many are picked, since some pairs will have
  residual mutations. Each pick favours whatever is least represented so far: family, GC%, genome
  size, replicon count, Illumina instrument, assembler and release year. Ties go to coverage, read
  length, CheckM and recency, then to the accession, so the same caches always give the same
  candidates.csv. `--quota bacteria:illumina-nanopore=60` changes one quota (the long-read-only types
  default to 0), `--shortlist` changes the 1.5, and `--exclude-existing` skips the assemblies already
  in `assemblies.csv` and the genera that already have a clean test there, for a later round. Only the
  first quota's worth of each stratum's picks (in pick order) is selected for processing; the rest are
  kept in `candidates.csv` as `reserve`, and `bin/find_assemblies.py promote` replaces each selected
  pick that did not come out clean with the next reserve (then run `add`).

## Adding an assembly

1. Build its reference. This downloads the assembly (kept as `dcasm/genbank/<acc>.gbff.gz`), runs
   ISEScan, writes `dcasm/isescan/<acc>.csv` and `.gbk.gz` and the final reference
   `dcasm/reference/<acc>.gbk.gz`, and adds a `pending` row to `assemblies.csv`:

   ```bash
   bin/make_reference.py GCA_001683415.1
   ```

2. Fill in the row's pair columns, or let `bin/find_assemblies.py add` write the row first. A row
   made by hand gets `sra_source` from `bin/sra_source.py <accession>`.
3. Run breseq with the reads against the reference. This records `n_residual`, the evidence counts,
   `mean_coverage`, `coverage_dispersion` and `status`, and writes the residual file:

   ```bash
   bin/residuals.py run GCA_001683415.1     # or: run --built, for every pair with a reference
   bin/residuals.py show GCA_001683415.1    # list a pair's residual mutations
   ```

   The Illumina tests share one brefito sheet, `build/residuals/data.csv`. Each assembly is a sample
   of its own, with its Illumina runs and its own reference row. brefito downloads the reads from the
   SRA, trims them with fastp and runs breseq with `-l 120`. The reads are deleted afterwards, and
   breseq's output in `build/residuals/breseq-references/` is kept.
4. For a hybrid assembly, measure its long reads, and test them on their own if they are accurate:

   ```bash
   bin/read_quality.py GCA_001683415.1                       # median read quality of each long-read run
   bin/residuals.py add GCA_001683415.1 --reads nanopore-hac --read-q 21.5
   bin/residuals.py run GCA_001683415.1 --reads nanopore-hac  # in build/residuals-nanopore-hac/
   ```

   `bin/read_quality.py --type illumina-nanopore --add-tests` does the first two steps for every
   hybrid, adding a `nanopore-hac` test where each nanopore run's median read quality is at least Q18
   (and `--type illumina-pacbio` adds a `pacbio-hifi` test where each PacBio run is HiFi: Q20 or more,
   from a Sequel II/IIe or Revio). A long-read-only assembly starts with its long-read test.
5. Review each test (below), correct the assembly where its reads show it is wrong, and set
   `review`.
6. Upload its GenBank file to the current release (see Releasing GenBank files).
7. Check everything: `bin/check_repo.py`.

## Corrections

A pair is meant to give no breseq predictions. When the reads show the assembly is wrong, the fix
goes in `dcasm/correction/<acc>.gd` and is applied with `gdtools APPLY`:

```bash
bin/correct_reference.py init  GCA_052433285.1    # start it from the breseq residuals
(edit dcasm/correction/GCA_052433285.1.gd: drop or change calls, add others)
bin/correct_reference.py apply GCA_052433285.1    # build dcasm/reference/GCA_052433285.1.gbk.gz
bin/residuals.py run GCA_052433285.1 --redo       # there should be no residuals now
bin/verify_corrections.py GCA_052433285.1         # check each change against raw long reads
```

`apply` uses the gdtools pinned in `environment.yml` (`env/`), records `n_corrections`, and sets
the assembly's tests back to `pending`. `--reads TYPE` (with `init --test`) works on a test's own
`<acc>.<test_reads>.gd` instead.

Writing corrections:

* **GenBank coordinates, one file.** Every entry is in the coordinates of the GenBank assembly.
  Overlapping changes are chained with GenomeDiff attributes: `before=ID` applies an entry before
  entry ID (point corrections inside a stretch that a SUB replaces carry `before=<SUB id>`), and
  `within=ID:k` places an entry inside bases another one adds (base k of an INS; `within=ID` alone
  for the new element of a MOB; copy k of an AMP). gdtools grows a pending entry's size by every
  change applied inside it first, so sizes are in GenBank coordinates too.
* **Never hand-edit an entry's sequence** to fold in a change; add an entry with `within=` or
  `before=`.
* **INT and CON copy their donor from the uncorrected sequence; AMP copies the corrected one.** To
  move corrected sequence (rotating a linear record that carries corrections), every correction
  carries `before=<AMP id>`, an AMP duplicates the record, and DELs `within=<AMP id>:1` and `:2` cut
  each copy (GCA_024347835.1).
* **Topology.** `#=TOPOLOGY <seq_id> CIRCULAR` (or `LINEAR`) in the header sets a record's
  topology before the mutations are applied (breseq-prerelease cd63dd53 or later). Use it for a
  sequence GenBank records as linear whose reads join its last base to its first (breseq otherwise
  reports a DP joining its ends). Each such line counts as one correction.
* **IS elements.** Add a copy of a mobile element with a `MOB` (position = first base of the
  target-site duplication, repeat name = the element's `/name` in the reference, strand,
  duplication size), never a plain INS of its sequence, so the new copy keeps its annotation.
* **Gene conversion.** Look for it only through breseq's `possible_donors` marks (on mutations and
  on unassigned MC evidence); do not run breseq with `--predict-gene-conversions`. Check a candidate
  against raw-read counts of each copy's version before writing it (a SUB or CON, by hand).
* **Verify** every change against the reads, and after applying compare the result with the
  intended sequence (strand conventions are easy to flip).

How residual cases are resolved (with an example accession each):

* **Tandem repeat that no read crosses** (reads from both sides stop at the repeat, zero-coverage
  MC, normal flanks): collapse it to one copy, unless some read has the two-copy junction
  (GCA_902712985.1).
* **A repeat or rRNA copy carrying alleles no read has** (k-mer or anchored read counts: none with
  the copy's version, nearly all with the other copies'): gene conversion; change only the
  unsupported stretch to the other copies' version (GCA_001484725.1, GCA_060079155.1). Also fix N
  bases inside repeat copies.
* **Polymorphic simple-sequence repeat** (JCs at partial frequency): count lengths from raw reads
  anchored in unique flanks (breseq moves junction reads off its BAM) and set each tract to the
  modal length; accept what is left (GCA_003363775.1).
* **Collapsed tandem repeat or missing sequence shown by long reads** (nearly all spanning reads
  carry the same insertion; a high-frequency MP can be the sign): rebuild the stretch from a
  long-read consensus polished with Illumina, as an INS (GCA_012932215.1, GCA_002290245.2).
* **Mobile element seen only through partial-frequency junctions** (also excised, or a plasmid also
  integrated): don't add a copy or record on junction evidence alone; leave the junctions as
  residuals (GCA_035320825.1).
* **Invertible or phase-variable locus**: set the majority orientation in long reads (whole-locus
  reads by block order); with a long-read tie, the Illumina majority (GCA_059488745.1,
  GCA_025149285.1).
* **Plasmid assembled as a dimer, or a stretch present twice**: collapse to one copy, keeping the
  version the reads carry (GCA_024927945.1, GCA_003076495.1).
* **Phage with read-start/read-end pileups inside the record**: those are the molecule's ends;
  rotate to them (linear), dropping the assembler's overlap (GCA_900016755.1, GCA_018535405.1).
* **Fold-back long reads at fixed points** (hairpin telomeres of a linear replicon): drop the mirror
  copies an assembler builds between the tips, set LINEAR and rotate tip to tip (GCA_024347835.1).
* **Copy number (CN)**: check every CN call for a real copy-number change: a junction joining the
  region's ends (at any frequency), long-read depth and reads crossing copy into copy, repeats,
  replication-origin depth, GC bias. A consensus duplication is applied as an AMP
  (GCA_057812215.1); an amplification in part of the population is written at the Illumina copy
  number (GCA_022591895.1). Only a CN with no junction and an explained cause stays a residual,
  with the check in the review note.
* **Zero coverage over a whole record can be redundancy**: an exact copy elsewhere leaves no unique
  coverage; check before deleting a record (GCA_008121535.1).
* **Repeat copies**: split long reads by the flank that anchors them, since pooled reads can hide a
  chimeric copy (GCA_002847845.2). Before applying calls in repeats or rRNA from a long-read test,
  check that foreign reads are not piling onto one copy (GCA_964273045.1).
* **Walking repeat copies**: where Illumina reads split between copies, write in one go every site
  that most flank-anchored long reads carry, some Illumina reads carry, and unique Illumina reads do
  not contradict; if long reads cannot confirm, reject the test.
* **Low-AT Illumina dropout** (a short zero-coverage run in very low-GC sequence, no other copy, no
  `possible_donors` mark, long-read consensus identical to the reference): stays a residual, noted;
  the test can still be `ok`.
* **Low-frequency MP with no structural support**: an artifact; it stays a residual.

## Releasing GenBank files

The NCBI downloads are GitHub release assets, one file per assembly, in releases `genbank_1`,
`genbank_2`, …. Assets are only ever added: never delete or replace one (no `--clobber`). A release
holds at most 1000 assets, so when `genbank_<n>` is full, start `genbank_<n+1>`. Each assembly's
`genbank_release` names its release; there is no checksum asset, since `source_sha256` in
`assemblies.csv` is the checksum.

```bash
bin/release_genbank.py --dry-run          # what would be uploaded, and to which release
bin/release_genbank.py                    # upload, and record genbank_release
gh release view genbank_1 --json assets --jq '.assets | length'
```

`bin/release_genbank.py` uploads the download of every assembly with a test reviewed ok that no
release holds yet, after checking its SHA-256, creating the next release when needed. By hand:
`gh release create genbank_<n> --title "GenBank files <n>" --notes "…"` once, then `gh release
upload genbank_<n> dcasm/genbank/<acc>.gbff.gz` and set the assembly's `genbank_release`.

## Tools

* `bin/dcasm`: the end-user commands (`download`, `build`, `datasets`; see [USER.md](USER.md)).
* `bin/make_reference.py <accession>`: builds a new assembly's reference through
  `brefito annotate-genomes --config SKIP_PROKKA=1 --config SKIP_PHISPY=1`. This adds ISEScan's IS
  elements and leaves the existing gene annotations alone. It also writes the build columns of each
  of the assembly's `assemblies.csv` rows and keeps the rest of the row. `--force` rebuilds one that
  already exists, `--list` shows what is in `dcasm/reference/`, and `--keep-build` keeps
  `build/<accession>/` for inspection.
* `bin/find_assemblies.py`: finds and selects candidate pairs (see Finding assemblies).
* `bin/sra_source.py <accession>... | --all`: looks up each row's test runs at NCBI and records in
  `sra_source` whether they were loaded from mapped BAM files. Run records are cached in `.cache/`.
* `bin/residuals.py run|summarize|show|add [--reads TYPE]`: runs breseq for tests and records the
  results, or adds a long-read test (see Adding an assembly).
* `bin/correct_reference.py init|apply`: starts and applies corrections (see Corrections).
* `bin/verify_corrections.py`: checks each change in a correction file against minimap2 alignments
  of the pair's raw long reads.
* `bin/mixture_check.py [--illumina]`: looks for a second genotype in part of a test's reads (see
  `mixture_sites`); `residuals.py summarize` records the count.
* `bin/read_quality.py`: samples each long-read run's reads and records their median read quality in
  `.cache/read_quality.json`; `--add-tests` adds `nanopore-hac` tests for the accurate ones.
* `bin/run_pipeline.py [--status]`: builds references and runs breseq for every pending test,
  one kind of test per batch, unattended: up to 3 builds and one breseq batch at a time, at most 2
  tries per pair, sized to the free disk (each pair needs about 2.5 times its Illumina bases while
  it downloads). `touch build/PAUSE` stops new breseq batches, and `touch build/STOP` lets the jobs
  in flight finish and then exits. It logs to `build/pipeline.log`.
* `bin/release_genbank.py`: uploads GenBank files to the releases (see Releasing GenBank files).
* `bin/tandem_repeats.py ACC… | --all [-o CSV]`: lists the simple tandem repeats in the references
  the ok tests use: exact (unit ≥ 250 bp) or, for units ≥ 2 kb, ≥ 97% identical copies, the whole
  repeat < 20% of its record, its unit found nowhere else in the genome. One row per repeat, with
  the GenomeDiff DEL that collapses it to one copy and the datasets that go with it: candidates
  for simulating duplications. `--all-repeats` lists every repeat found. Needs `env/` (numpy).
* `bin/check_repo.py`: checks the conventions above and lists rows still `pending`.
