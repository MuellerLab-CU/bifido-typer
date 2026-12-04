# bifido-typer

Identifies commercial *Bifidobacterium* probiotic strains in shotgun
metagenomes, by comparing samples with a database of probiotic genomes
using [ZipStrain](https://doi.org/10.64898/2026.05.20.726564).

> **Status:** under development.
>
> - Tested so far only on a Linux HPC cluster with Slurm (`--profile slurm`).
> - Running on a single computer (the default local profile) has not been
>   tested on real studies; it was used only for small development runs on MacOS with Apple M3 Max chip.
> - Studies with many samples (thousands) may be slow and lead to memory issues in the
>   comparison step with default setting; a batch mode for them is under development for speed.

## How it works

1. **Map.** Each sample's reads are mapped to *Bifidobacterium* species representatives genome in GTDB.
2. **Detect.** ZipStrain profiles each sample and decides which species are
   present, based on user-defined thresholds ([default](https://olmlab.github.io/ZipStrain/usermanual/#profile))
3. **Compare.** Every probiotic genome in the database was profiled in advance
   against the same referencesm([Check the pipeline to generate the database](https://github.com/MuellerLab-CU/probiotics-zipstrain-db)). For each species detected in the sample, the sample's profile is compared with the profile of every probiotic genome that maps to that reference.
4. **Call.** A probiotic genome is called when it is identical to the sample:
   popANI ≥ 99.999 over ≥ 500,000 positions, by default. A genome that maps to
   two species' references is called only if it is identical on both
   ([double-mapped genomes](RESULTS.md#double-mapped-genomes)).
5. **Cluster.** Called genomes that are identical to each other are grouped
   into strain clusters ([why some probiotic genomes are clustered](RESULTS.md#why-genomes-are-clustered)).

**Why not map reads to the probiotic genomes directly?** Many of them are
nearly identical. A read that fits several genomes equally well is placed on
one of them at random, so the reads of one strain would be scattered across
all of its near-identical genomes, and which one ends up with the most reads
would be chance. Genomes in a mapping database should be no more than about
98% ANI apart for this reason
([more detailed explanation](https://instrain.readthedocs.io/en/latest/important_concepts.html#establishing-and-evaluating-genome-databases)).
Bifido-typer maps to the GTDB species representatives instead, and then compares the samples with each probiotic genome separately. Genomes no longer compete for reads. Then by comparing the mapping profile of the probiotic genomes and the samples, we are able to identify the probiotic genomes present in the samples.

## Install

conda is required: it installs bifido-typer's environment, and the [Snakemake](https://snakemake.readthedocs.io/en/stable/) workflow uses it to build the running environment.

```console
$ git clone https://github.com/MuellerLab-CU/bifido-typer
$ cd bifido-typer
$ conda env create -f environment.yml
$ conda activate bifido-typer
$ pip install .
```

## Run

### 1. Get the database

```console
$ bifido-typer db get bifido --dest db
# the default database location: db/bifido-db-v1.0.2
```

### 2. Set up a project

From a folder of FASTQ files, searched with its subfolders. `--read-type` is
required, because file names alone cannot reliably tell paired-end reads from
single-end reads:

```console
$ bifido-typer init my-study --fastq-dir /data/fastq --read-type paired \
      --db db/bifido-db-v1.0.2
```

Or from your own sample sheet (see [Your own sample sheet](#your-own-sample-sheet)):

```console
$ bifido-typer init my-study --samples my_samples.tsv --db db/bifido-db-v1.0.2
```

`init` writes four files, and nothing else:

```
my-study/
├── config/
│   ├── samples.tsv.    # the sample sheet: from the FASTQ folder and --read-type, 
│   │                   #  or a checked copy of your own sheet. One row per sample.
│   └── config.yaml     # the pipeline parameters: the database, the thresholds, whether
│                       #   to keep BAMs and profiles, where comparisons work
└── profiles/
    ├── local/
    │   └── config.yaml # local run resources: cores, retries
    └── slurm/
        └── config.yaml # slurm run resources: CPUs, memory and time per step
```

**Review them before running.** Every setting has a comment explaining it.
In particular:

- **`samples.tsv`**: check every sample is there and correctly paired.    Files it cannot place with confidence are written as
  **commented-out lines, with the reason**, and are not run. To include one,
  correct the line and remove the `#`:

  ```
  # NOT INCLUDED: R2 with no R1
  #baby02	paired		/data/fastq/baby02_2.fq.gz	
  ```

  With `--read-type paired`, a third, standalone file of a sample (as in runs
  downloaded from NCBI) is listed as `fastq_unpaired` and is not mapped.
- **`profiles/slurm/config.yaml`**: set the partition for your cluster.

### 3. Run

**Always do a dry run first.** It lists every job that would run, and runs
nothing:

```console
$ bifido-typer run my-study --dry-run
```

Then run on this computer, or as Slurm jobs:

```console
$ bifido-typer run my-study
$ bifido-typer run my-study --profile slurm
```

Where Slurm's `sbatch` is available, `--profile` must be given, so that nothing
heavy starts on a cluster's login node by accident. Any other Snakemake option
can be added the same way, for example `--jobs 50` or `--unlock`. The full
command is printed before it starts.

### 4. Results

What each output means, and which file to read first:
[RESULTS.md](RESULTS.md).

The report is in a folder named after the thresholds in `config/config.yaml`:

```
my-study/results/report/popani99.999/minpos500000/
├── sample_summary.tsv        # start here: one row per sample, how many species
│                             #   were detected and how many strains were called
├── hit_summary.tsv           # one row per sample and species: the status (called,
│                             #   not_called, low_evidence, untypeable) and the
│                             #   strains called
├── hit_clusters.tsv          # the called genomes grouped into strain clusters,
│                             #   genomes too close to each other to tell apart
├── typing_hits.parquet       # every comparison of a sample with a database genome
├── identical_hit_matrix.parquet  # the pairwise popANI behind each cluster
└── provenance.tsv            # the database, versions and every setting used
```

## Your own sample sheet

Tab-separated, with a header row and these columns:

| column | paired | single |
|---|---|---|
| `sample` | required | required |
| `read_type` | `paired` | `single` |
| `fastq_1` | R1 | the reads |
| `fastq_2` | R2 | empty |
| `fastq_unpaired` | singletons, or empty | empty |

- **Sample names** must be unique, start with a letter or digit, and contain
  only letters, digits, `.`, `_` and `-`. Names that differ only in upper or
  lower case are rejected.
- **Paths** must be absolute and must exist. A sample sequenced on several
  lanes lists its files in one cell, separated by commas (R1 lanes in
  `fastq_1`, R2 lanes in `fastq_2`, in the same order); so a file name cannot
  itself contain a comma.
- Lines starting with `#` are ignored.

`init` checks the sheet and copies it to `config/samples.tsv`. If anything is
wrong it reports every problem and writes nothing.

## The database

The database is built by a separate pipeline:
[probiotics-zipstrain-db](https://github.com/MuellerLab-CU/probiotics-zipstrain-db).
`db get` downloads a finished release from Zenodo; you do not need that
pipeline to run bifido-typer.

## Citing

If you use bifido-typer, please cite:

- **bifido-typer** itself: see [`CITATION.cff`](CITATION.cff) (GitHub's
  "Cite this repository" button gives it as APA or BibTeX).
- **The database version you used**: v1.0.2 is
  [doi:10.5281/zenodo.24698051](https://doi.org/10.5281/zenodo.24698051).
  Each report's `provenance.tsv` records the version.
- **The software it runs**: ZipStrain, Bowtie 2, SAMtools, Snakemake and SciPy.
  Their references are in [`CITATIONS.bib`](CITATIONS.bib).

## Acknowledgement

This software was developed with the assistance of Claude (Anthropic), used
through Claude Code. The author reviewed and checked all of the code, and takes
full responsibility for it.
