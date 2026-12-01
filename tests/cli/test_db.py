from click.testing import CliRunner

from bifido_typer.cli import main


def run(*arguments):
    return CliRunner().invoke(main, ["db", *map(str, arguments)])


def test_verify_passes_with_exit_code_0(database):
    result = run("verify", "--db", database)
    assert result.exit_code == 0, result.output
    assert result.output.splitlines() == [
        "ok    manifest",
        "ok    files",
        "note  file contents are not checked here",
    ]


def test_verify_lists_every_problem_and_exits_1(database):
    for gid in ("A", "B"):
        (database / "stores" / gid / "matrix_db.h5").unlink()
    result = run("verify", "--db", database)
    assert result.exit_code == 1
    assert result.output.splitlines() == [
        "ok    manifest",
        "FAIL  files: stores/A/matrix_db.h5 is missing",
        "FAIL  files: stores/B/matrix_db.h5 is missing",
        "note  file contents are not checked here",
    ]


def test_verify_the_wrong_folder_is_one_line_not_a_traceback(database):
    result = run("verify", "--db", database.parent)
    assert result.exit_code == 1
    assert result.output.startswith("Error: no manifest.tsv")
    assert "did you mean" in result.output


def test_db_is_required():
    assert run("verify").exit_code == 2
    assert run("info").exit_code == 2


def test_info(database):
    result = run("info", "--db", database)
    assert result.exit_code == 0, result.output
    for line in (
        "version      1.0.2",
        "groups       3 (2 with a store, 1 without)",
        "calculate    genome_ani+max_identical_stretch",
        "genomes      6",
    ):
        assert line in result.output.splitlines()
    assert "Species A" in result.output


def test_info_error_is_one_line(database):
    (database / "manifest.tsv").write_text("key\tvalue\nn_groups    25\n")
    result = run("info", "--db", database)
    assert result.exit_code == 1
    assert result.output.startswith("Error: manifest.tsv line 2")
