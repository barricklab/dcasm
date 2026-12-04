# Using dcasm

[README.md](README.md) has the quick start. This page describes the commands and files in full.

## What a pair is

Each dataset is one **test**: an assembly and one read set from the reads it was assembled from
(its Illumina reads, or its long reads when they are accurate enough to test on their own). An
assembly can have more than one test. dcasm offers the tests that passed review: breseq, run with
the test's reads against its reference, predicts no mutations (one test, noted in `dcasm.csv`, keeps
a reviewed residual). Each test uses exactly one SRA run, so all of its reads come from one library.

## Commands

All commands run from any directory and take GenBank assembly accessions (`GCA_…`) or `--all`.
Only dcasm's assemblies are accepted.

### `bin/dcasm build ACC… | --all`

Builds the references in `dcasm/reference/`, downloading what it needs first:

1. `dcasm/genbank/<acc>.gbff.gz`: the assembly's GenBank flat file exactly as NCBI served it (see
   `download` below).
2. `dcasm/isescan/<acc>.gbk.gz`: that file with the IS elements ISEScan found (from the committed
   table `dcasm/isescan/<acc>.csv`) added as `mobile_element` features by breseq
   `CONVERT-REFERENCE`. breseq needs IS annotations to predict mobile element insertions.
3. `dcasm/reference/<acc>.gbk.gz`: the patched reference, made with `gdtools APPLY` from the
   corrections in `dcasm/correction/<acc>.gd` (a copy of step 2 when the assembly needs none).
4. `dcasm/reference/<acc>.<test_reads>.gbk.gz` for a test that needs changes for its read
   technology only (`dcasm/correction/<acc>.<test_reads>.gd`).

breseq and gdtools come from `env/` (`environment.yml` pins the build), so every clone builds the
same files. Options:

* `--force`: rebuild step 2 even when the file exists (steps 3 and 4 are always rebuilt).
* `--ncbi`: download missing GenBank files from NCBI instead of the GitHub release.
* `--gdtools PATH`, `--breseq PATH`: use another breseq build (the sequences should come out the
  same, but the files are only checked with the pinned one).

### `bin/dcasm datasets ACC… | --all`

Lists the tests: one row per read dataset.

* with no other option, prints a table: accession, read type, SRA run, reference, organism;
* `-o dcasm.csv`: writes every column below as CSV;
* `--brefito data.csv`: writes a brefito sample sheet (see below);
* `--reads TYPE`: only tests of one read type (`illumina`, `nanopore-hac`, `nanopore-fast`,
  `pacbio-hifi`).

The `reference` paths are relative to the repository; build them with `bin/dcasm build` first.

### `bin/dcasm download ACC… | --all`

Downloads only the GenBank files, `dcasm/genbank/<acc>.gbff.gz`. They come from the GitHub
releases `genbank_1`, `genbank_2`, … (one file per assembly; `genbank_release` in
`assemblies.csv` says which), or with `--ncbi` from NCBI (`datasets download genome accession
<acc> --include gbff`). Either way the file must be byte-for-byte what NCBI served when the pair
was made: its uncompressed SHA-256 must equal `source_sha256` in `assemblies.csv`, or the command
stops. A file already present and correct is not downloaded again.

## dcasm.csv

| Column | Contents |
| --- | --- |
| `accession` | GenBank assembly accession |
| `test_reads` | the read type: `illumina`, `nanopore-hac` (accurate nanopore reads), `nanopore-fast`, or `pacbio-hifi` |
| `sra_run` | the SRA run (`SRR`/`ERR`/`DRR`) to compare with the reference |
| `read_layout` | `illumina-PE` (paired), `illumina-SE`, `nanopore` or `pacbio` |
| `reference` | the reference to map this run to, under `dcasm/reference/` |
| `organism`, `strain`, `group` | from the assembly record; `group` is `bacteria`, `archaea` or `phage` |
| `assembly_type` | how the assembly was made: `illumina-nanopore`, `illumina-pacbio`, `illumina-only`, `nanopore-only` or `pacbio-only` |
| `genome_size`, `n_sequences`, `seq_ids` | total length, and the GenBank sequence ids (chromosomes and plasmids) |
| `n_corrections` | changes made to the assembly (0: it is GenBank's sequence) |
| `n_test_corrections` | further changes in this test's own reference, for its read technology only |
| `mean_coverage` | read depth breseq used (breseq stops at about 120-fold with `-l 120`) |
| `status` | `clean`, or `residual` for the one test whose remaining evidence was reviewed and accepted |
| `residual` | the GenomeDiff of what breseq still reports with these reads (see below) |
| `notes` | the review note of a `residual` test |
| `biosample`, `bioproject` | NCBI BioSample and BioProject |

## brefito sample sheet

`--brefito data.csv` writes one sample per test, named `<accession>.<test_reads>`: its SRA run
(`sra://<run>`, with brefito's read type) and its reference (a path relative to the sheet). From the
sheet's directory, brefito downloads the reads and runs breseq:

```bash
brefito predict-mutations-breseq --breseq-prerelease --config BRESEQ_OPTIONS="-l 120"
```

## The dcasm/ folders

| Folder | Holds | In git |
| --- | --- | --- |
| `dcasm/genbank/` | `<acc>.gbff.gz`: the NCBI GenBank file | no: release asset (`bin/dcasm download`) |
| `dcasm/isescan/` | `<acc>.csv`: ISEScan's table of IS elements (only a header line when it found none) | yes |
| | `<acc>.gbk.gz`: the GenBank file with the IS elements added | no: built |
| `dcasm/correction/` | `<acc>.gd`: corrections to the assembly, in GenBank coordinates | yes |
| | `<acc>.<test_reads>.gd`: changes for one read technology only | yes |
| `dcasm/reference/` | `<acc>.gbk.gz`, `<acc>.<test_reads>.gbk.gz`: the final references | no: built |
| `dcasm/residual/` | `<acc>.<test_reads>.gd`: what breseq still reports with the test's reads | yes |

`assemblies.csv` (in the repository root) is the full record of every assembly considered,
including the ones that were rejected; `dcasm.csv` is the part a user needs.

## Benchmarking with a pair

Apply mutations to a reference with `gdtools APPLY` and run breseq with the pair's original reads
against the mutated reference:

```bash
gdtools APPLY -f GENBANK -r dcasm/reference/GCA_002847845.2.gbk.gz -o mutated.gbk my_mutations.gd
breseq -l 120 -r mutated.gbk reads...
```

The mutations breseq should predict are exactly the ones that turn the mutated reference back into
the real one. Because the reads give no predictions against the real reference, anything else breseq
reports is an error, and anything it misses is a false negative. Use the test's own reference (the
one `dcasm.csv` gives) as the starting point.

## Caveats

* **A test's own reference** (`<acc>.<test_reads>.gbk.gz`) carries changes that are not the
  organism's sequence but its reads' systematic errors, such as homopolymer lengths that nanopore
  reads call short. Use it only with reads of that technology; for the organism's sequence use
  `<acc>.gbk.gz`.
* **Nanopore reads** miscount long runs of one base. Homopolymer indels do not keep a nanopore test
  from being clean, so they can remain in its `residual` file.
* **Residual files** list everything breseq still finds with the test's reads: mutations (none in a
  clean test) and the evidence breseq did not reject, such as low-frequency junctions or uneven
  coverage, which breseq does not turn into predictions. Bases breseq could not call (UN) are left
  out.
* **The one `residual` test** (GCA_030296955.1, Illumina) keeps evidence that was reviewed and
  accepted; its note in `dcasm.csv` says what remains.
* **References keep less than the GenBank file.** breseq keeps only the last value of a repeated
  qualifier (most `/inference` lines) and drops GenBank's own `repeat_region` features when it adds
  ISEScan's. The sequence and the features breseq uses are intact. That is why the release holds
  NCBI's files and the references are rebuilt from them.

## Provenance

* GenBank files: NCBI's, checked by SHA-256 against `source_sha256`, kept as release assets.
* IS elements: ISEScan (version in `assemblies.csv`), run once per assembly; its tables are
  committed, so ISEScan is not run again.
* Corrections: curated GenomeDiffs, each checked against the pair's reads (see
  [MAINTAINER.md](MAINTAINER.md)).
* References: built with the breseq pinned in `environment.yml`.
* Tests: run with brefito and breseq `-l 120`; the breseq build of each test is in the `#=PROGRAM`
  line of its residual file.
