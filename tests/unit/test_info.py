import pytest

from bifido_typer.database.groups import read_groups
from bifido_typer.database.info import describe
from bifido_typer.errors import DatabaseError, ManifestError, TableError


def test_info(database):
    info = describe(database)
    assert info.version == "1.0.2"
    assert len(info.groups) == 3
    assert info.contract.min_cov == 5
    assert {s.group.group_id for s in info.stores} == {"A", "B"}


def test_the_size_is_of_the_files_stage_2_copies(database):
    folder = database / "stores" / "A"
    (folder / "matrix_db.h5").write_bytes(b"x" * 1000)
    (folder / "within_group.parquet").write_bytes(b"x" * 5000)  # not copied
    copied = ("matrix_db.h5", "matrix_compare.duckdb", "reference_cleaned.stb")
    expected = sum((folder / name).stat().st_size for name in copied)
    assert describe(database).stores[0].bytes == expected


def test_the_largest_store_is_first(database):
    (database / "stores" / "B" / "matrix_db.h5").write_bytes(b"x" * 1000)
    assert [s.group.group_id for s in describe(database).stores] == ["B", "A"]


def test_no_version_is_none_not_a_guess(database):
    # Databases before 1.0.2 recorded none; info describes them without verifying.
    path = database / "manifest.tsv"
    path.write_text(path.read_text().replace("version\t1.0.2\n", "", 1))
    assert describe(database).version is None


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


def test_each_group_has_its_reference_genome(database):
    groups = read_groups(database / "tables" / "species_groups.tsv")
    assert {g.group_id: g.reference for g in groups} == {
        "A": "refA",
        "B": "refB",
        "C": "refC",
    }


def test_a_reference_that_is_not_an_accession_is_refused(database):
    path = database / "tables" / "species_groups.tsv"
    path.write_text(path.read_text().replace("\trefB\t", "\t../refB\t"))
    with pytest.raises(TableError, match="group 'B': reference is '../refB'"):
        read_groups(path)


def test_members_are_paired_with_their_samples(database):
    groups = {
        g.group_id: g for g in read_groups(database / "tables" / "species_groups.tsv")
    }
    assert groups["B"].members == ("GCF_B0.1", "GCF_B1.1")
    assert groups["B"].member_samples == ("B0__s1__d100", "B1__s1__d100")


def test_members_and_member_samples_must_be_as_many(database):
    path = database / "tables" / "species_groups.tsv"
    path.write_text(path.read_text().replace("GCF_B0.1;GCF_B1.1", "GCF_B0.1"))
    with pytest.raises(TableError, match="1 members but 2 member_samples"):
        read_groups(path)
