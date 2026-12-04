# dcasm

Microbial genome assemblies from NCBI, each paired with a public SRA read dataset it was assembled
from, for which [breseq](https://barricklab.org/breseq) predicts **no mutations** when those reads
are mapped back to the assembly. Where the reads showed that an assembly was wrong, the assembly is
patched to match them.

A pair like this is a known starting point for testing mutation prediction on real reads: apply
mutations to the reference, run breseq with the original reads, and every difference from the
mutations you applied is an error.

**419 assemblies** (353 bacteria, 21 archaea, 45 phages; 16 kb to 12 Mb) and **459 read datasets**:
318 Illumina, 77 nanopore (HAC), 1 nanopore (fast) and 63 PacBio HiFi. 262 assemblies are patched.

Sister repository: [dcamp](https://github.com/barricklab/dcamp), curated mutation predictions for
published evolution experiments.

## Setup

```bash
git clone https://github.com/barricklab/dcasm.git
cd dcasm
conda env create -f environment.yml --prefix=$PWD/env
conda activate $PWD/env
```

## Quick start

Build the patched references, for every assembly or only the ones you name. This downloads each
assembly's GenBank file and builds its reference in `dcasm/reference/`:

```bash
bin/dcasm build --all
bin/dcasm build GCA_002847845.2 GCA_024347835.1
```

List the read datasets and the reference to compare each one with, as a table (`dcasm.csv`) and as a
sample sheet for [brefito](https://github.com/barricklab/brefito) (`data.csv`):

```bash
bin/dcasm datasets --all -o dcasm.csv --brefito data.csv
bin/dcasm datasets GCA_002847845.2                 # print one assembly's datasets
```

Each dataset is one SRA run (`sra_run`) and the reference file to map it to (`reference`). Run
breseq on it with `-l 120` and no other options, as the datasets were tested:

```bash
breseq -l 120 -r dcasm/reference/GCA_002847845.2.illumina.gbk.gz SRR25068135_1.fastq.gz SRR25068135_2.fastq.gz
```

Use each dataset with the reference `dcasm.csv` gives for it: some datasets have their own reference,
with changes for that read technology only.

## More

* [USER.md](USER.md): every `bin/dcasm` option, the `dcasm.csv` columns, the `dcasm/` folders,
  benchmarking with the pairs, and caveats.
* [MAINTAINER.md](MAINTAINER.md): how the pairs are found, tested and corrected (for maintainers,
  human or AI).
