import pytest
from conftest import presence_file

from bifido_typer.database.groups import read_groups
from bifido_typer.errors import ProfileError, TableError
from bifido_typer.stages.grouping import (
    PLAN_COLUMNS,
    PRESENCE_HEADER,
    plan,
    write_plan,
)

HEADER = "\t".join(PRESENCE_HEADER) + "\n"


def groups_of(database):
    return read_groups(database / "tables" / "species_groups.tsv")


def pairs(rows):
    return [(row["group_id"], row["sample"]) for row in rows]


def test_a_sample_joins_each_group_whose_reference_it_carries(tmp_path, database):
    presence = {
        "s1": presence_file(tmp_path, "s1", "refA", "refC"),
        "s2": presence_file(tmp_path, "s2", "refA"),
    }
    assert pairs(plan(groups_of(database), presence)) == [
        ("A", "s1"),
        ("A", "s2"),
        ("C", "s1"),
    ]


def test_a_row_says_where_the_comparison_happens(tmp_path, database):
    presence = {"s1": presence_file(tmp_path, "s1", "refA", "refC")}
    rows = plan(groups_of(database), presence)
    assert rows[0] == {
        "group_id": "A",
        "species": "Species A",
        "reference": "refA",
        "has_store": "True",
        "sample": "s1",
    }
    assert rows[1]["has_store"] == "False"


def test_a_genome_that_is_no_groups_reference_joins_nothing(tmp_path, database):
    # A decoy species: present, mapped to, but holding no probiotic genome.
    presence = {"s1": presence_file(tmp_path, "s1", "refDecoy")}
    assert plan(groups_of(database), presence) == []


def test_a_sample_with_nothing_present_joins_nothing(tmp_path, database):
    presence = {"neg": presence_file(tmp_path, "neg")}
    assert plan(groups_of(database), presence) == []


def test_the_plan_file_has_a_header_even_when_empty(tmp_path, database):
    out = tmp_path / "groups" / "plan.tsv"
    write_plan(groups_of(database), {"neg": presence_file(tmp_path, "neg")}, out)
    assert out.read_text() == "\t".join(PLAN_COLUMNS) + "\n"
    assert not out.with_name("plan.tsv.tmp").exists()


def test_the_plan_file_holds_the_rows(tmp_path, database):
    out = tmp_path / "groups" / "plan.tsv"
    write_plan(groups_of(database), {"s1": presence_file(tmp_path, "s1", "refB")}, out)
    assert out.read_text().splitlines()[1] == "B\tSpecies B\trefB\tTrue\ts1"


def test_two_groups_on_one_reference_are_refused(tmp_path, database):
    path = database / "tables" / "species_groups.tsv"
    path.write_text(path.read_text().replace("\trefB\t", "\trefA\t"))
    with pytest.raises(TableError, match="groups A and B both have the reference"):
        plan(groups_of(database), {"s1": presence_file(tmp_path, "s1", "refA")})


def test_a_missing_presence_file_is_refused(tmp_path, database):
    with pytest.raises(ProfileError, match="presence.tsv is missing"):
        plan(groups_of(database), {"s1": tmp_path / "s1" / "presence.tsv"})


def test_a_presence_file_with_another_header_is_refused(tmp_path, database):
    path = presence_file(tmp_path, "s1", "refA")
    path.write_text("run_accession\tgenome\n")
    with pytest.raises(ProfileError, match="does not start with presence.tsv"):
        plan(groups_of(database), {"s1": path})


def test_rows_of_another_sample_are_refused(tmp_path, database):
    path = presence_file(tmp_path, "other", "refA")
    with pytest.raises(ProfileError, match="line 2 is for other"):
        plan(groups_of(database), {"s1": path})


def test_a_short_row_is_refused(tmp_path, database):
    path = presence_file(tmp_path, "s1")
    path.write_text(HEADER + "s1\trefA\n")
    with pytest.raises(ProfileError, match="line 2: 2 fields"):
        plan(groups_of(database), {"s1": path})
