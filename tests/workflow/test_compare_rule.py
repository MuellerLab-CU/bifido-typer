"""compare_store and comparisons, run for real with a stand-in zipstrain.

The stand-in (fake_zipstrain.py) rewrites the store copy in place as the real
one does, so these runs show what matters about the shell: the shipped store is
never written to, the working folder is the one asked for and is removed
however the job ends, and nothing outside it is touched.
"""

import hashlib
import os
import stat
import subprocess
import sys
from pathlib import Path

import pyarrow.parquet as pq
from conftest import presence_file
from conftest import samples as members_of
from test_map_rule import SNAKEFILE
from test_profile_rule import FINISHED, finished, two_samples

FAKE = Path(__file__).with_name("fake_zipstrain.py")


def project_with_plan(tmp_path, database, config_extra="", q_carries=()):
    """Two samples, finished up to presence: p carries refA (a store), q only
    what it is given (refC is the storeless group C)."""
    folder = two_samples(tmp_path, database, config_extra)
    for sample in ("p", "q"):
        finished(folder, sample, "map", "profile", "presence")
    typing = folder / "results" / "typing"
    for path in (
        presence_file(typing, "p", "refA"),
        presence_file(typing, "q", *q_carries),
    ):
        os.utime(path, (FINISHED, FINISHED))
    return folder


def fake_bin(tmp_path):
    folder = tmp_path / "bin"
    folder.mkdir(exist_ok=True)
    script = folder / "zipstrain"
    script.write_text(f"#!{sys.executable}\n" + FAKE.read_text())
    script.chmod(script.stat().st_mode | stat.S_IXUSR)
    return folder


def run(
    folder, tmp_path, *extra, target="results/compare/A/comparisons.parquet", **env
):
    environment = dict(os.environ)
    # The stand-in first, then this Python (for duckdb), then the rest.
    environment["PATH"] = os.pathsep.join(
        [str(fake_bin(tmp_path)), str(Path(sys.executable).parent), os.environ["PATH"]]
    )
    environment["FAKE_MEMBERS"] = ",".join(members_of("A"))
    environment["FAKE_GENOMES"] = "refC,refOther"
    environment["FAKE_DATABASE"] = str(folder.parent / "bifido-db-test")
    environment.update(env)
    return subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(SNAKEFILE), "-d", str(folder)]
        + ["--cores", "2", target, *extra],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        env=environment,
    )


def store_digest(database, folder="stores/A"):
    return {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in sorted((database / folder).iterdir())
    }


def log_of(folder, rule="compare_store", group="A"):
    path = folder / "results" / "logs" / rule / f"{group}.log"
    return path.read_text() if path.exists() else ""


def test_a_group_is_compared_and_the_shipped_store_is_untouched(tmp_path, database):
    folder = project_with_plan(tmp_path, database)
    before = store_digest(database)
    result = run(folder, tmp_path)
    assert result.returncode == 0, result.stdout + log_of(folder)
    assert store_digest(database) == before
    compare = folder / "results" / "compare" / "A"
    assert (compare / "samples.tsv").read_text().splitlines()[
        1
    ] == "A\tp\t3\t3\tcompared"
    table = pq.read_table(compare / "comparisons.parquet")
    assert sorted(table.column("member").to_pylist()) == members_of("A")
    assert set(table.column("sample").to_pylist()) == {"p"}
    assert "p" in (compare / "stored_samples.txt").read_text().split()
    # The working copy and the raw export are gone; the status says what ran.
    assert not list(compare.glob("bifido-typer-*"))
    assert not (compare / "export.parquet").exists()
    assert "samples\t1" in (compare / "compare_status.tsv").read_text()


def test_a_sample_too_thin_to_compare_is_a_result(tmp_path, database):
    folder = project_with_plan(tmp_path, database)
    result = run(folder, tmp_path, FAKE_LOW="p")
    assert result.returncode == 0, result.stdout + log_of(folder)
    samples = (folder / "results" / "compare" / "A" / "samples.tsv").read_text()
    assert samples.splitlines()[1] == "A\tp\t3\t0\tno_comparable_positions"


def test_work_happens_in_a_new_folder_inside_the_one_named(tmp_path, database):
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    (scratch / "keep-me.txt").write_text("not ours\n")
    folder = project_with_plan(
        tmp_path, database, 'compare_workdir: "$FAKE_SCRATCH/"\n'
    )
    result = run(folder, tmp_path, FAKE_SCRATCH=str(scratch))
    assert result.returncode == 0, result.stdout + log_of(folder)
    assert f"working in {scratch.resolve()}/bifido-typer-A." in log_of(folder)
    assert sorted(p.name for p in scratch.iterdir()) == ["keep-me.txt"]


def test_a_failed_job_removes_only_its_own_folder(tmp_path, database):
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    (scratch / "keep-me.txt").write_text("not ours\n")
    folder = project_with_plan(tmp_path, database, f'compare_workdir: "{scratch}"\n')
    before = store_digest(database)
    result = run(folder, tmp_path, "--restart-times", "0", FAKE_FAIL="matrix-compare")
    assert result.returncode != 0
    assert "failing at matrix-compare" in log_of(folder)
    assert sorted(p.name for p in scratch.iterdir()) == ["keep-me.txt"]
    assert store_digest(database) == before


def test_an_unset_variable_is_an_error_not_the_current_folder(tmp_path, database):
    folder = project_with_plan(tmp_path, database, 'compare_workdir: "$NOT_SET_HERE"\n')
    env = {k: v for k, v in os.environ.items() if k != "NOT_SET_HERE"}
    assert "NOT_SET_HERE" not in env
    result = run(folder, tmp_path)
    assert result.returncode != 0
    assert "NOT_SET_HERE, which is not set" in log_of(folder)


def test_working_inside_the_database_is_refused(tmp_path, database):
    folder = project_with_plan(
        tmp_path, database, f'compare_workdir: "{database / "stores"}"\n'
    )
    before = store_digest(database)
    result = run(folder, tmp_path)
    assert result.returncode != 0
    assert "is inside the database" in log_of(folder)
    assert not list((database / "stores").glob("bifido-typer-*"))
    assert store_digest(database) == before


def test_moving_the_working_folder_does_not_redo_a_group(tmp_path, database):
    folder = project_with_plan(tmp_path, database)
    assert run(folder, tmp_path).returncode == 0
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    again = run(folder, tmp_path, "-n", "--config", f"compare_workdir={elsewhere}")
    assert again.returncode == 0, again.stdout
    assert "Nothing to be done" in again.stdout


# ------------------------------------------------- groups without a store


TABLE = "results/compare/C/comparisons.parquet"


def test_a_storeless_group_is_compared_with_a_copy_of_its_member(tmp_path, database):
    folder = project_with_plan(tmp_path, database, q_carries=("refC",))
    before = store_digest(database, "profiles")
    # The stand-in exits 3 if any profile it is given lies in the database.
    result = run(folder, tmp_path, target=TABLE)
    log = log_of(folder, "compare_table", "C")
    assert result.returncode == 0, result.stdout + log
    assert store_digest(database, "profiles") == before
    compare = folder / "results" / "compare" / "C"
    assert (compare / "samples.tsv").read_text().splitlines()[
        1
    ] == "C\tq\t1\t1\tcompared"
    table = pq.read_table(compare / "comparisons.parquet")
    # zipstrain compared every genome; only the group's reference is kept.
    assert table.column("genome").to_pylist() == ["refC"]
    assert table.column("member").to_pylist() == members_of("C")
    assert "route\ttable" in (compare / "compare_status.tsv").read_text()
    assert not list(compare.glob("bifido-typer-*"))


def test_a_storeless_sample_with_nothing_shared_is_a_result(tmp_path, database):
    # The table route writes such pairs with no shared positions.
    folder = project_with_plan(tmp_path, database, q_carries=("refC",))
    result = run(folder, tmp_path, target=TABLE, FAKE_LOW="q")
    assert result.returncode == 0, result.stdout + log_of(folder, "compare_table", "C")
    samples = (folder / "results" / "compare" / "C" / "samples.tsv").read_text()
    assert samples.splitlines()[1] == "C\tq\t1\t0\tno_comparable_positions"


def test_both_routes_run_in_one_workflow(tmp_path, database):
    # p is in group A (a store), q in groups A and C (none): two routes, one run.
    folder = project_with_plan(tmp_path, database, q_carries=("refA", "refC"))
    result = run(folder, tmp_path, target="all")
    assert result.returncode == 0, result.stdout + log_of(folder)
    compare = folder / "results" / "compare"
    assert (compare / "A" / "samples.tsv").read_text().splitlines()[1:] == [
        "A\tp\t3\t3\tcompared",
        "A\tq\t3\t3\tcompared",
    ]
    assert (compare / "C" / "samples.tsv").read_text().splitlines()[1:] == [
        "C\tq\t1\t1\tcompared"
    ]
    # ... and the report, at the default thresholds, from both.
    report = folder / "results" / "report" / "popani99.999" / "minpos500000"
    summary = report / "typing_summary.tsv"
    lines = [line.split("\t") for line in summary.read_text().splitlines()]
    rows = [dict(zip(lines[0], line, strict=True)) for line in lines[1:]]
    # The stand-in reports 1,000 shared positions: below the 500,000 floor.
    assert [(r["sample"], r["group_id"], r["status"]) for r in rows] == [
        ("p", "A", "low_evidence"),
        ("q", "A", "low_evidence"),
        ("q", "C", "low_evidence"),
    ]
    assert pq.read_table(report / "typing_hits.parquet").num_rows == 3 + 3 + 1
    assert "popani\t99.999" in (report / "provenance.tsv").read_text()
    # Nothing was called, so no cluster: the table is there, header alone.
    clusters = (report / "hit_clusters.tsv").read_text().splitlines()
    assert clusters[0].startswith("sample\tsignature") and len(clusters) == 1
    sample_lines = (report / "sample_summary.tsv").read_text().splitlines()
    assert [line.split("\t")[0] for line in sample_lines[1:]] == ["p", "q"]
