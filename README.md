# bifido-typer

Identifies commercial *Bifidobacterium* probiotic strains in shotgun
metagenomes, by comparing each sample with a database of probiotic genomes
using [ZipStrain](https://doi.org/10.64898/2026.05.20.726564).

> **Status:** under development.

## Install

conda is required: the workflow uses it to build the environment that holds
ZipStrain, bowtie2 and samtools. Python 3.12 or newer is required.

```console
$ conda create -n bifido-typer -c conda-forge -c bioconda \
      python=3.12 'snakemake>=8' snakemake-executor-plugin-slurm
$ conda activate bifido-typer
$ pip install git+https://github.com/MuellerLab-CU/bifido-typer
```

`snakemake-executor-plugin-slurm` is only needed to run on a Slurm cluster.

## Run

**1. Get the database.**

```console
$ bifido-typer db get bifido --dest db
db/bifido-db-v1.0.2
```

**2. Set up a project** from a folder of FASTQ files:

```console
$ bifido-typer init my-study --fastq-dir /data/fastq --read-type paired \
      --db db/bifido-db-v1.0.2
```

This writes `my-study/config/samples.tsv` (the samples), `config/config.yaml`
(what is computed), and two profiles, `profiles/local/` and `profiles/slurm/`
(how it is run). Review them before running; every setting has a comment.

**3. Run.**

```console
$ bifido-typer run my-study --dry-run           # show what would run
$ bifido-typer run my-study                     # on this computer
$ bifido-typer run my-study --profile slurm     # as Slurm cluster jobs
```

Any other Snakemake option can be added the same way. Where Slurm's `sbatch`
is available, `--profile` must be given.

**4. Results** are in `my-study/results/report/popani99.999/minpos500000/`,
named after the thresholds in `config/config.yaml`.

## Acknowledgement

This software was developed with the assistance of Claude (Anthropic), used
through Claude Code.
