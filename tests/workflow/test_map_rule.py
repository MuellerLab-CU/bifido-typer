"""The workflow's map rule, by Snakemake dry runs: nothing is executed.

A dry run builds the whole job graph and every shell command, so it shows which
jobs a project gets and what each would run, without bowtie2 or samtools.
"""

import re
import subprocess
import sys
from pathlib import Path

from conftest import fastq, pair

from bifido_typer.database.info import describe
from bifido_typer.project.init import config_text

SNAKEFILE = Path(__file__).parents[2] / "workflow" / "Snakefile"
HEADER = "sample\tread_type\tfastq_1\tfastq_2\tfastq_unpaired\n"


def project(tmp_path, database, rows, config_extra=""):
    folder = tmp_path / "project"
    (folder / "config").mkdir(parents=True)
    (folder / "config" / "config.yaml").write_text(
        config_text(describe(database)) + config_extra
    )
    (folder / "config" / "samples.tsv").write_text(
        HEADER + "".join("\t".join(map(str, row)) + "\n" for row in rows)
    )
    return folder


def dry_run(folder, *extra):
    return subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(SNAKEFILE), "-d", str(folder)]
        + ["-n", "-p", "--cores", "4", *extra],
        stdout=subprocess.PIPE,
        # Snakemake prints its own errors to stdout; one stream keeps them in order.
        stderr=subprocess.STDOUT,
        text=True,
    )


def test_one_map_job_per_sample_with_its_own_reads(tmp_path, database):
    reads = tmp_path / "reads"
    p1, p2 = pair(reads, "p_1.fastq.gz", "p_2.fastq.gz")
    lone = fastq(reads / "p.fastq.gz")
    single = fastq(reads / "s.fastq.gz")
    folder = project(
        tmp_path,
        database,
        [("p", "paired", p1, p2, lone), ("s", "single", single, "", "")],
    )
    result = dry_run(folder)
    assert result.returncode == 0, result.stdout
    out = result.stdout
    assert re.search(r"^map\s+2$", out, re.M)
    index = database.resolve() / "reference" / "ref.fna"
    assert f"bowtie2 -x {index} -1 {p1} -2 {p2} --phred33" in out
    assert f"bowtie2 -x {index} -U {single} --phred33" in out
    # The pair's unpaired file is listed in the sheet but never mapped.
    assert str(lone) not in out
    assert "samtools view -b -F 4 -" in out
    assert 'samtools sort -@ 2 -T "$tmp".sort -O bam -o' in out


def test_a_killed_attempts_leftovers_are_cleared_before_mapping(tmp_path, database):
    # samtools sort over a killed sort's chunks exits 0 with reads missing.
    p1, p2 = pair(tmp_path / "reads", "p_1.fastq.gz", "p_2.fastq.gz")
    folder = project(tmp_path, database, [("p", "paired", p1, p2, "")])
    out = dry_run(folder).stdout
    cleared = out.index('rm -f "$tmp" results/bam/p.bam.bai.tmp "$tmp".sort.*.bam')
    assert cleared < out.index("bowtie2 -x")
    # The chunks are named where the cleanup looks for them.
    assert '-T "$tmp".sort ' in out


def test_lanes_go_to_bowtie2_as_one_comma_list(tmp_path, database):
    reads = tmp_path / "reads"
    a1, a2 = pair(reads, "L1_R1.fastq.gz", "L1_R2.fastq.gz")
    b1, b2 = pair(reads, "L2_R1.fastq.gz", "L2_R2.fastq.gz")
    folder = project(
        tmp_path, database, [("x", "paired", f"{a1},{b1}", f"{a2},{b2}", "")]
    )
    result = dry_run(folder)
    assert result.returncode == 0, result.stdout
    assert f"-1 {a1},{b1} -2 {a2},{b2}" in result.stdout


def test_bams_and_indexes_land_under_results(tmp_path, database):
    p1, p2 = pair(tmp_path / "reads", "p_1.fastq.gz", "p_2.fastq.gz")
    folder = project(tmp_path, database, [("p", "paired", p1, p2, "")])
    out = dry_run(folder).stdout
    assert "output: results/bam/p.bam, results/bam/p.bam.bai" in out
    assert "log: results/logs/map/p.log" in out
    assert "benchmark: results/benchmarks/map/p.tsv" in out


def test_a_database_mapped_another_way_stops_before_any_job(tmp_path, database):
    manifest = database / "manifest.tsv"
    manifest.write_text(
        manifest.read_text().replace(
            "bowtie2_extra_args\tnone", "bowtie2_extra_args\t--very-sensitive"
        )
    )
    p1, p2 = pair(tmp_path / "reads", "p_1.fastq.gz", "p_2.fastq.gz")
    folder = project(tmp_path, database, [("p", "paired", p1, p2, "")])
    result = dry_run(folder)
    assert result.returncode != 0
    assert "maps only with bowtie2's defaults" in result.stdout
    assert "map " not in result.stdout


def test_keep_bams_must_be_true_or_false(tmp_path, database):
    p1, p2 = pair(tmp_path / "reads", "p_1.fastq.gz", "p_2.fastq.gz")
    folder = project(tmp_path, database, [("p", "paired", p1, p2, "")])
    result = dry_run(folder, "--config", "keep_bams=yes please")
    assert result.returncode != 0
    assert "keep_bams is 'yes please'; expected true or false" in result.stdout


def test_a_missing_fastq_is_an_error_not_a_skipped_sample(tmp_path, database):
    p1, _ = pair(tmp_path / "reads", "p_1.fastq.gz", "p_2.fastq.gz")
    gone = tmp_path / "reads" / "gone_2.fastq.gz"
    folder = project(tmp_path, database, [("p", "paired", p1, gone, "")])
    result = dry_run(folder)
    assert result.returncode != 0
    assert "gone_2.fastq.gz" in result.stdout


def test_keep_bams_true_on_the_command_line_keeps_them(tmp_path, database):
    p1, p2 = pair(tmp_path / "reads", "p_1.fastq.gz", "p_2.fastq.gz")
    folder = project(tmp_path, database, [("p", "paired", p1, p2, "")])
    kept = dry_run(folder, "--config", "keep_bams=true")
    assert kept.returncode == 0, kept.stdout
