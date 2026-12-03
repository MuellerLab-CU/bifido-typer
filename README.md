# bifido-typer

Identifies commercial *Bifidobacterium* probiotic strains in shotgun
metagenomes, by comparing each sample with a database of probiotic genomes
using [ZipStrain](https://doi.org/10.64898/2026.05.20.726564).

> **Status:** under development.
>
> - Tested so far only on a Linux HPC cluster with Slurm (`--profile slurm`).
> - Running on a single computer (the default local profile) has not been
>   tested on real studies; it was used only for small development runs.
> - Studies with many samples (thousands per species) may be slow in the
>   comparison step; a batch mode for them is under development.

## Install

conda is required: it installs bifido-typer's environment, and the workflow
uses it to build a second one holding ZipStrain, bowtie2 and samtools.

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
db/bifido-db-v1.0.2
```

### 2. Set up a project

From a folder of FASTQ files, searched with its subfolders. `--read-type` is
required, because file names alone cannot reliably tell paired reads from
single reads:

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
│   ├── samples.tsv     # the sample sheet: from the FASTQ folder and --read-type,
│   │                   #   or a checked copy of your own sheet. One row per sample.
│   └── config.yaml     # what is computed: the database, the thresholds, whether
│                       #   to keep BAMs and profiles, where comparisons work
└── profiles/
    ├── local/
    │   └── config.yaml # how to run on this computer: cores, retries
    └── slurm/
        └── config.yaml # how to run as Slurm jobs: CPUs, memory and time per
                        #   step; the partition is left for you to fill in
```

**Review them before running.** Every setting has a comment explaining it.
In particular:

- **`samples.tsv`**: check every sample is there and correctly paired. `init`
  does not guess: files it cannot place with confidence are written as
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

The report is in a folder named after the thresholds in `config/config.yaml`:

```
my-study/results/report/popani99.999/minpos500000/
├── typing_summary.tsv        # one row per (sample, species group) detected: the
│                             #   status (called, not_called, low_evidence,
│                             #   present_untypeable), the best hit and its strain
├── typing_hits.parquet       # every sample-vs-database-genome comparison, with
│                             #   popANI, shared positions and whether it was called
├── hit_clusters.tsv          # the called genomes grouped into strain clusters:
│                             #   members, whether all their pairs are identical,
│                             #   and database twins that were not called
├── identical_hit_matrix.tsv  # the pairwise popANI behind each cluster
├── sample_summary.tsv        # one row per sample: mapped reads, species detected,
│                             #   how many groups ended in each status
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
  lower case are rejected. A bad name is rejected, never changed.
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
