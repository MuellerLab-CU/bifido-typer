import pytest

from bifido_typer.database.groups import read_groups
from bifido_typer.database.info import describe
from bifido_typer.errors import DatabaseError, ManifestError


def test_info(database):
    info = describe(database)
    assert info.version is None
    assert len(info.groups) == 3
    assert info.contract.min_cov == 5
    assert {s.group.group_id for s in info.stores} == {"A", "B"}


def test_the_size_is_of_the_files_stage_2_copies(database):
    folder = database / "stores" / "A"
    (folder / "matrix_db.h5").write_bytes(b"x" * 1000)
    (folder / "within_group.parquet").write_bytes(b"x" * 5000)    # not copied
    copied = ("matrix_db.h5", "matrix_compare.duckdb", "reference_cleaned.stb")
    expected = sum((folder / name).stat().st_size for name in copied)
    assert describe(database).stores[0].bytes == expected


def test_the_largest_store_is_first(database):
    (database / "stores" / "B" / "matrix_db.h5").write_bytes(b"x" * 1000)
    assert [s.group.group_id for s in describe(database).stores] == ["B", "A"]


def test_a_version_is_shown_when_there_is_one(database):
    with (database / "manifest.tsv").open("a") as handle:
        handle.write("version\t9.9\n")
    assert describe(database).version == "9.9"


def test_a_malformed_manifest_is_refused(database):
    with (database / "manifest.tsv").open("a") as handle:
        handle.write("n_group_stores  19\n")
    with pytest.raises(ManifestError):
        describe(database)


def test_a_size_never_leaves_a_file_out(database):
    (database / "stores" / "B" / "matrix_compare.duckdb").unlink()
    with pytest.raises(DatabaseError, match="B/matrix_compare.duckdb is missing"):
        describe(database)


def test_empty_names_in_a_member_list_are_not_samples(database):
    path = database / "tables" / "species_groups.tsv"
    path.write_text(path.read_text().replace("B0__s1__d100;", "B0__s1__d100;;"))
    groups = {g.group_id: g for g in read_groups(path)}
    assert groups["B"].member_samples == ("B0__s1__d100", "B1__s1__d100")
