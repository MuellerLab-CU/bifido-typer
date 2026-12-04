"""init: the database it uses, the files it writes, and that it writes all or none."""

import os
import re
import shutil
from importlib import resources
from pathlib import Path

import pytest
import yaml
from conftest import fastq, pair

from bifido_typer.database.fetch import DEFAULT_DEST
from bifido_typer.errors import DatabaseError, ProjectError
from bifido_typer.project import init
from bifido_typer.project.init import (
    CONFIG,
    FILES,
    LOCAL,
    SAMPLES,
    SLURM,
    config_text,
    default_database,
    find_database,
    init_project,
    local_text,
    slurm_text,
    write_all,
)
from bifido_typer.project.samplesheet import COLUMNS, read_samplesheet

TEMPLATES = ("config.yaml", "local.yaml", "slurm.yaml")


def template(name):
    folder = resources.files("bifido_typer") / "data" / "templates"
    return (folder / name).read_text(encoding="utf-8")


# --------------------------------------------------------------------- database


def test_given_database_is_used(database):
    found = find_database(database)
    assert found.info.root == database.resolve()
    assert not found.default


def test_given_database_that_does_not_exist_is_an_error(tmp_path):
    with pytest.raises(ProjectError, match="no such folder"):
        find_database(tmp_path / "nowhere")


def test_given_folder_that_is_not_a_database_is_an_error(tmp_path):
    with pytest.raises(DatabaseError, match="no manifest.tsv"):
        find_database(tmp_path)


def test_damaged_database_is_an_error_naming_each_problem(database):
    for gid in ("A", "B"):
        (database / "stores" / gid / "matrix_db.h5").unlink()
    with pytest.raises(ProjectError) as caught:
        find_database(database)
    assert "files: stores/A/matrix_db.h5 is missing" in str(caught.value)
    assert "files: stores/B/matrix_db.h5 is missing" in str(caught.value)


def test_default_is_where_db_get_puts_the_newest_version():
    path = default_database()
    assert path.parent == DEFAULT_DEST
    assert re.fullmatch(r"bifido-db-v[0-9.]+", path.name)


def test_default_database_is_found_relative_to_the_current_folder(
    database, tmp_path, monkeypatch
):
    here = tmp_path / "work"
    shutil.copytree(database, here / default_database())
    monkeypatch.chdir(here)
    found = find_database(None)
    assert found.default
    assert found.info.root == (here / default_database()).resolve()


def test_missing_default_is_an_error_saying_where_it_looked(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ProjectError) as caught:
        find_database(None)
    message = str(caught.value)
    assert str(default_database()) in message
    assert str(tmp_path) in message
    assert "db get bifido --dest db" in message


def test_an_older_version_is_not_taken_as_the_default(database, tmp_path, monkeypatch):
    shutil.copytree(database, tmp_path / "db" / "bifido-db-v0.9")
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ProjectError, match="no database at"):
        find_database(None)


# ------------------------------------------------------------------- templates


def test_every_setting_has_a_comment_above_it(database):
    info = find_database(database).info
    for text in (config_text(info), local_text(), slurm_text()):
        lines = text.splitlines()
        for number, line in enumerate(lines):
            if line and not line.startswith(("#", " ")):
                assert lines[number - 1].startswith("#"), line


@pytest.mark.parametrize("name", TEMPLATES)
def test_templates_ship_with_the_package(name):
    assert template(name).startswith("#")


def test_texts_are_valid_yaml_with_nothing_left_to_fill_in(database):
    info = find_database(database).info
    for text in (config_text(info), local_text(), slurm_text()):
        # The templates' own placeholders are lowercase ($db, $cores); an
        # uppercase one is an environment variable named in a comment.
        assert not re.search(r"\$\{?[a-z_]", text), text
        assert isinstance(yaml.safe_load(text), dict)


def test_config_holds_the_database_the_sheet_and_the_quality(database):
    info = find_database(database).info
    text = config_text(info)
    assert yaml.safe_load(text) == {
        "db": str(database.resolve()),
        "samples": "config/samples.tsv",
        "quality_encoding": "phred33",
        "keep_bams": False,
        "keep_profiles": True,
        "compare_workdir": "",
        "popani": 99.999,
        "min_positions": 500000,
    }
    # The numbers a chunk size is chosen from; the placeholder stores are 4
    # files of 12 bytes each, so the sum rounds to 0 MB.
    assert "# database version 1.0.2; 3 groups, 2 with a store; 0 MB" in text


@pytest.mark.parametrize(
    "name",
    [
        "my db",
        "db #1",
        "db: two",
        'say "db"',
        "back\\slash",
        "é ü 日本",
        "- dash",
        "'quoted'",
    ],
)
def test_odd_folder_names_survive_the_config(database, tmp_path, name):
    moved = tmp_path / name / "bifido-db-test"
    shutil.copytree(database, moved)
    info = find_database(moved).info
    assert yaml.safe_load(config_text(info))["db"] == str(moved.resolve())


def test_local_uses_half_the_cores(monkeypatch):
    monkeypatch.setattr(init, "cores", lambda: (4, 8))
    text = local_text()
    assert yaml.safe_load(text) == {
        "cores": 4,
        "restart-times": 2,
        "keep-going": True,
        "rerun-incomplete": True,
        "software-deployment-method": "conda",
    }
    assert "half of this computer's 8" in text


@pytest.mark.parametrize("available", [1, 2, 3, 64])
def test_half_the_cores_is_at_least_one(monkeypatch, available):
    monkeypatch.setattr(
        os, "sched_getaffinity", lambda _: set(range(available)), raising=False
    )
    assert init.cores() == (max(1, available // 2), available)


def test_slurm_sets_map_from_the_alpine_benchmarks():
    # 46 samples on Alpine: peak 2.4 GiB, longest 69 min, ~11 CPUs busy.
    settings = yaml.safe_load(slurm_text())
    assert settings["set-threads"]["map"] == 12
    assert settings["set-resources"]["map"] == {
        "mem_mb": "4096 * attempt",
        "runtime": "180 * attempt",
    }


def test_slurm_sets_zipstrain_profile_from_the_alpine_benchmarks():
    # 8 threads: 6 chunk workers; 2 leaves one, slower and heavier on Alpine.
    settings = yaml.safe_load(slurm_text())
    assert settings["set-threads"]["zipstrain_profile"] == 8
    assert settings["set-resources"]["zipstrain_profile"] == {
        "mem_mb": "8192 * attempt",
        "runtime": "180 * attempt",
    }


def test_slurm_leaves_the_partition_to_the_user():
    text = slurm_text()
    assert yaml.safe_load(text) == {
        "executor": "slurm",
        "software-deployment-method": "conda",
        "jobs": 100,
        "restart-times": 2,
        "keep-going": True,
        "rerun-incomplete": True,
        "latency-wait": 60,
        "max-jobs-per-second": 5,
        "printshellcmds": True,
        "local-cores": 2,
        "set-threads": {
            "map": 12,
            "zipstrain_profile": 8,
            "compare_store": 4,
            "compare_table": 2,
        },
        "set-resources": {
            "map": {"mem_mb": "4096 * attempt", "runtime": "180 * attempt"},
            "zipstrain_profile": {
                "mem_mb": "8192 * attempt",
                "runtime": "180 * attempt",
            },
            "compare_store": {"mem_mb": "8192 * attempt", "runtime": "120 * attempt"},
            "compare_table": {"mem_mb": "8192 * attempt", "runtime": "60 * attempt"},
            "report": {"mem_mb": "8192 * attempt", "runtime": "120 * attempt"},
        },
    }
    assert 'sinfo -o "%P %l %m %c"' in text
    assert '#   slurm_partition: ""' in text


# ---------------------------------------------------------------------- writing


def contents(tag="new"):
    return {path: f"{tag} {path}\n" for path in FILES}


def test_writes_every_file(tmp_path):
    written, backups = write_all(tmp_path, contents(), force=False)
    assert written == tuple(tmp_path / f for f in FILES)
    assert backups == ()
    for path in FILES:
        assert (tmp_path / path).read_text() == f"new {path}\n"


def leftovers(folder):
    return sorted(p.name for p in folder.rglob(".*.tmp"))


@pytest.mark.parametrize("present", FILES)
def test_one_existing_file_stops_everything(tmp_path, present):
    (tmp_path / present).parent.mkdir(parents=True)
    (tmp_path / present).write_text("mine\n")
    with pytest.raises(ProjectError) as caught:
        write_all(tmp_path, contents(), force=False)
    assert str(tmp_path / present) in str(caught.value)
    assert "--force" in str(caught.value)
    assert (tmp_path / present).read_text() == "mine\n"
    others = [f for f in FILES if f != present]
    assert not any((tmp_path / f).exists() for f in others)


def test_every_existing_file_is_named(tmp_path):
    write_all(tmp_path, contents("old"), force=False)
    with pytest.raises(ProjectError) as caught:
        write_all(tmp_path, contents(), force=False)
    for path in FILES:
        assert str(tmp_path / path) in str(caught.value)


def test_force_replaces_and_keeps_each_old_file(tmp_path, monkeypatch):
    write_all(tmp_path, contents("old"), force=False)
    monkeypatch.setattr(init, "_stamp", lambda: "2026-11-27T142530")
    written, backups = write_all(tmp_path, contents(), force=True)
    assert len(backups) == 4
    for path in FILES:
        target = tmp_path / path
        backup = target.with_name(f"{target.name}.2026-11-27T142530.bak")
        assert (target, backup) in backups
        assert target.read_text() == f"new {path}\n"
        assert backup.read_text() == f"old {path}\n"


def test_a_second_force_does_not_overwrite_the_first_backups(tmp_path, monkeypatch):
    write_all(tmp_path, contents("edited by hand"), force=False)
    monkeypatch.setattr(init, "_stamp", lambda: "2026-11-27T100000")
    write_all(tmp_path, contents("first"), force=True)
    monkeypatch.setattr(init, "_stamp", lambda: "2026-11-27T110000")
    write_all(tmp_path, contents("second"), force=True)
    first = tmp_path / "config" / "config.yaml.2026-11-27T100000.bak"
    assert first.read_text() == f"edited by hand {CONFIG}\n"


def test_a_backup_name_already_taken_stops_before_replacing(tmp_path, monkeypatch):
    write_all(tmp_path, contents("old"), force=False)
    monkeypatch.setattr(init, "_stamp", lambda: "2026-11-27T142530")
    taken = tmp_path / "profiles" / "slurm" / "config.yaml.2026-11-27T142530.bak"
    taken.write_text("an earlier backup\n")
    with pytest.raises(ProjectError, match="already exists"):
        write_all(tmp_path, contents(), force=True)
    assert taken.read_text() == "an earlier backup\n"
    for path in FILES:
        assert (tmp_path / path).read_text() == f"old {path}\n"
    assert leftovers(tmp_path) == []


def test_a_failure_while_writing_leaves_nothing_behind(tmp_path, monkeypatch):
    real = os.fdopen
    calls = []

    def fail_on_the_third(*args, **kwargs):
        calls.append(1)
        if len(calls) == 3:
            raise OSError("disk full")
        return real(*args, **kwargs)

    monkeypatch.setattr(os, "fdopen", fail_on_the_third)
    with pytest.raises(ProjectError, match="disk full"):
        write_all(tmp_path, contents(), force=False)
    assert not any((tmp_path / f).exists() for f in FILES)
    assert leftovers(tmp_path) == []


def test_a_failure_while_writing_leaves_old_files_untouched(tmp_path, monkeypatch):
    write_all(tmp_path, contents("old"), force=False)
    monkeypatch.setattr(
        os, "fdopen", lambda *a, **k: (_ for _ in ()).throw(OSError("disk full"))
    )
    with pytest.raises(ProjectError):
        write_all(tmp_path, contents(), force=True)
    for path in FILES:
        assert (tmp_path / path).read_text() == f"old {path}\n"
    assert list(tmp_path.rglob("*.bak")) == []
    assert leftovers(tmp_path) == []


def test_a_folder_in_place_of_a_file_is_refused(tmp_path):
    (tmp_path / CONFIG).mkdir(parents=True)
    with pytest.raises(ProjectError, match="is a folder"):
        write_all(tmp_path, contents(), force=True)


# ------------------------------------------------------- the two ways in, alike


@pytest.fixture
def reads(tmp_path):
    folder = tmp_path / "fastq"
    pair(folder, "s1_R1.fastq.gz", "s1_R2.fastq.gz")
    pair(folder, "s2_R1.fastq.gz", "s2_R2.fastq.gz")
    return folder


@pytest.fixture
def own_sheet(tmp_path, reads):
    rows = ["# my notes", "\t".join(COLUMNS)]
    for name in ("s1", "s2"):
        r1, r2 = reads / f"{name}_R1.fastq.gz", reads / f"{name}_R2.fastq.gz"
        rows.append("\t".join([name, "paired", str(r1), str(r2), ""]))
    path = tmp_path / "mine.tsv"
    path.write_text("\n".join(rows) + "\n")
    return path


@pytest.fixture(params=["fastq-dir", "samples"])
def way_in(request, reads, own_sheet):
    """The same project, set up either way."""
    if request.param == "fastq-dir":
        return {"fastq_dir": reads, "read_type": "paired"}
    return {"samples": own_sheet}


def test_either_way_writes_the_same_four_files(tmp_path, database, way_in):
    project = init_project(tmp_path / "study", db=database, **way_in)
    assert project.written == tuple(tmp_path / "study" / f for f in FILES)
    assert project.n_samples == 2
    sheet = tmp_path / "study" / SAMPLES
    assert [s.sample for s in read_samplesheet(sheet)] == ["s1", "s2"]
    config = yaml.safe_load((tmp_path / "study" / CONFIG).read_text())
    assert config["db"] == str(database.resolve())
    for profile in (LOCAL, SLURM):
        assert yaml.safe_load((tmp_path / "study" / profile).read_text())


def test_either_way_refuses_an_existing_file(tmp_path, database, way_in):
    target = tmp_path / "study" / LOCAL
    target.parent.mkdir(parents=True)
    target.write_text("cores: 2\n")
    with pytest.raises(ProjectError, match="already exist"):
        init_project(tmp_path / "study", db=database, **way_in)
    assert target.read_text() == "cores: 2\n"
    assert not (tmp_path / "study" / SAMPLES).exists()


def test_either_way_keeps_backups_with_force(tmp_path, database, way_in):
    init_project(tmp_path / "study", db=database, **way_in)
    config = tmp_path / "study" / CONFIG
    config.write_text("edited\n")
    project = init_project(tmp_path / "study", db=database, force=True, **way_in)
    assert len(project.backups) == 4
    kept = dict(project.backups)[config]
    assert kept.read_text() == "edited\n"


def test_either_way_refuses_a_bad_database_before_reading(
    tmp_path, database, way_in, monkeypatch
):
    (database / "manifest.tsv").unlink()
    monkeypatch.setattr(init, "scan", lambda *a: pytest.fail("scanned"))
    monkeypatch.setattr(init, "read_samplesheet", lambda *a: pytest.fail("read"))
    with pytest.raises(DatabaseError):
        init_project(tmp_path / "study", db=database, **way_in)
    assert not (tmp_path / "study").exists()


def test_either_way_checks_existing_files_before_reading(
    tmp_path, database, way_in, monkeypatch
):
    (tmp_path / "study" / "config").mkdir(parents=True)
    (tmp_path / "study" / CONFIG).write_text("mine\n")
    monkeypatch.setattr(init, "scan", lambda *a: pytest.fail("scanned"))
    monkeypatch.setattr(init, "read_samplesheet", lambda *a: pytest.fail("read"))
    with pytest.raises(ProjectError):
        init_project(tmp_path / "study", db=database, **way_in)


# ------------------------------------------------------ the one difference


def test_own_sheet_is_copied_with_its_comments(tmp_path, database, own_sheet):
    project = init_project(tmp_path / "study", samples=own_sheet, db=database)
    copied = (tmp_path / "study" / SAMPLES).read_text()
    assert copied == own_sheet.read_text()
    assert project.own_sheet == own_sheet
    assert project.scan is None


def test_bad_own_sheet_writes_nothing(tmp_path, database, own_sheet):
    text = own_sheet.read_text().replace("s2\tpaired", "s 2\tpaired")
    own_sheet.write_text(text)
    with pytest.raises(Exception, match="not allowed"):
        init_project(tmp_path / "study", samples=own_sheet, db=database)
    assert not (tmp_path / "study").exists()


def test_own_sheet_with_no_samples_is_refused(tmp_path, database):
    sheet = tmp_path / "mine.tsv"
    sheet.write_text("\t".join(COLUMNS) + "\n#s1\tpaired\t\t\t\n")
    with pytest.raises(Exception, match="lists no samples"):
        init_project(tmp_path / "study", samples=sheet, db=database)
    assert not (tmp_path / "study").exists()


def test_scanned_folder_with_no_samples_is_still_written(tmp_path, database):
    folder = tmp_path / "fastq"
    fastq(folder / "lonely_R2.fastq.gz", mate=2)
    project = init_project(
        tmp_path / "study", fastq_dir=folder, read_type="paired", db=database
    )
    assert project.n_samples == 0
    assert len(project.scan.excluded) == 1
    assert "# NOT INCLUDED" in (tmp_path / "study" / SAMPLES).read_text()


@pytest.mark.parametrize(
    "options, message",
    [
        (
            {"fastq_dir": Path("x"), "read_type": "paired", "samples": Path("y")},
            "not both",
        ),
        ({}, "give --fastq-dir"),
        ({"fastq_dir": Path("x")}, "needs --read-type"),
        ({"samples": Path("y"), "read_type": "single"}, "has its own"),
    ],
)
def test_wrong_combinations_are_refused_before_anything(
    tmp_path, options, message, monkeypatch
):
    monkeypatch.setattr(init, "find_database", lambda _: pytest.fail("looked"))
    with pytest.raises(ProjectError, match=message):
        init_project(tmp_path / "study", **options)


def test_fastq_dir_that_does_not_exist(tmp_path, database):
    with pytest.raises(ProjectError, match="no such folder"):
        init_project(
            tmp_path / "study",
            fastq_dir=tmp_path / "nowhere",
            read_type="paired",
            db=database,
        )


def test_project_folder_is_absolute_in_what_is_returned(
    tmp_path, database, reads, monkeypatch
):
    monkeypatch.chdir(tmp_path)
    project = init_project(
        Path("study"), fastq_dir=reads, read_type="paired", db=database
    )
    assert project.folder == tmp_path / "study"
    assert all(p.is_absolute() for p in project.written)
