from click.testing import CliRunner
from conftest import fastq, pair

from bifido_typer.cli import main


def run(*arguments):
    return CliRunner().invoke(main, ["init", *map(str, arguments)])


def test_reports_what_it_used_and_wrote(tmp_path, database):
    reads = tmp_path / "fastq"
    pair(reads, "s1_R1.fastq.gz", "s1_R2.fastq.gz")
    fastq(reads / "s2_R2.fastq.gz", mate=2)
    (reads / "notes.txt").write_text("x\n")
    study = tmp_path / "study"
    result = run(study, "--fastq-dir", reads, "--read-type", "paired", "--db", database)
    assert result.exit_code == 0, result.output
    assert result.stdout == ""
    lines = result.stderr.splitlines()
    assert lines[0] == f"using {database.resolve()}"
    assert lines[1] == f"{study}/config/samples.tsv: 1 sample(s); 1 not included"
    assert lines[2].startswith("  s2: ")
    assert lines[3] == "ignored: 1 other file(s), 0 hidden"
    assert lines[-5:] == [
        f"wrote {study}/config/samples.tsv",
        f"wrote {study}/config/config.yaml",
        f"wrote {study}/profiles/local/config.yaml",
        f"wrote {study}/profiles/slurm/config.yaml",
        "review all four before running",
    ]


def test_own_sheet_says_the_copy_is_the_one_to_edit(tmp_path, database):
    r1, r2 = pair(tmp_path / "fastq", "s1_R1.fastq.gz", "s1_R2.fastq.gz")
    sheet = tmp_path / "mine.tsv"
    sheet.write_text(
        "sample\tread_type\tfastq_1\tfastq_2\tfastq_unpaired\n"
        f"s1\tpaired\t{r1}\t{r2}\t\n"
    )
    result = run(tmp_path / "study", "--samples", sheet, "--db", database)
    assert result.exit_code == 0, result.output
    assert "Edit that copy from now on" in result.stderr


def test_no_usable_sample_is_written_with_a_warning(tmp_path, database):
    reads = tmp_path / "fastq"
    fastq(reads / "s2_R2.fastq.gz", mate=2)
    result = run(
        tmp_path / "study",
        "--fastq-dir",
        reads,
        "--read-type",
        "paired",
        "--db",
        database,
    )
    assert result.exit_code == 0, result.output
    assert "warning: no sample can be run yet" in result.stderr


def test_an_error_is_one_message_and_exit_1(tmp_path):
    result = run(
        tmp_path / "study",
        "--samples",
        tmp_path / "x.tsv",
        "--db",
        tmp_path / "nowhere",
    )
    assert result.exit_code == 1
    assert "Error: --db" in result.stderr
    assert "no such folder" in result.stderr
    assert "Traceback" not in result.output
    assert not (tmp_path / "study").exists()


def test_read_type_must_be_paired_or_single(tmp_path):
    result = run(tmp_path, "--fastq-dir", tmp_path, "--read-type", "pair")
    assert result.exit_code == 2
    assert "'pair' is not one of 'paired', 'single'" in result.stderr


def test_force_names_each_backup(tmp_path, database):
    r1, r2 = pair(tmp_path / "fastq", "s1_R1.fastq.gz", "s1_R2.fastq.gz")
    arguments = [
        tmp_path / "study",
        "--fastq-dir",
        tmp_path / "fastq",
        "--read-type",
        "paired",
        "--db",
        database,
    ]
    assert run(*arguments).exit_code == 0
    refused = run(*arguments)
    assert refused.exit_code == 1
    assert "pass --force" in refused.stderr
    forced = run(*arguments, "--force")
    assert forced.exit_code == 0, forced.output
    kept = [line for line in forced.stderr.splitlines() if line.startswith("kept")]
    assert len(kept) == 4
    assert kept[1].startswith("kept the old config/config.yaml as ")


def test_names_the_samples_whose_quality_encoding_was_assumed(tmp_path, database):
    # One constant quality letter, as simulators write: it fits both encodings.
    reads = tmp_path / "fastq"
    pair(reads, "sim1_R1.fastq.gz", "sim1_R2.fastq.gz", quality="IIIIIIIIII")
    pair(reads, "real_R1.fastq.gz", "real_R2.fastq.gz")
    result = run(
        tmp_path / "study",
        "--fastq-dir",
        reads,
        "--read-type",
        "paired",
        "--db",
        database,
    )
    assert result.exit_code == 0, result.output
    assert (
        "note: quality encoding could not be told for 1 sample(s); used phred33: sim1"
        in result.stderr.splitlines()
    )


def test_the_project_folder_must_be_given(tmp_path, database, monkeypatch):
    reads = tmp_path / "fastq"
    pair(reads, "s1_R1.fastq.gz", "s1_R2.fastq.gz")
    here = tmp_path / "here"
    here.mkdir()
    monkeypatch.chdir(here)
    result = run("--fastq-dir", reads, "--read-type", "paired", "--db", database)
    assert result.exit_code == 2  # a usage error, as for any missing argument
    assert "give the project folder, e.g. `bifido-typer init my-project" in (
        result.stderr
    )
    assert "init [OPTIONS] FOLDER\n" in result.stderr  # not [FOLDER]: optional
    assert list(here.iterdir()) == []


def test_dot_still_means_this_folder(tmp_path, database, monkeypatch):
    reads = tmp_path / "fastq"
    pair(reads, "s1_R1.fastq.gz", "s1_R2.fastq.gz")
    here = tmp_path / "here"
    here.mkdir()
    monkeypatch.chdir(here)
    result = run(".", "--fastq-dir", reads, "--read-type", "paired", "--db", database)
    assert result.exit_code == 0, result.output
    assert (here / "config" / "samples.tsv").is_file()
    assert (here / "profiles" / "slurm" / "config.yaml").is_file()
