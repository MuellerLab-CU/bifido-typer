import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from conftest import samples as members_of

from bifido_typer.database.groups import read_groups
from bifido_typer.database.layout import open_layout
from bifido_typer.database.manifest import read_manifest
from bifido_typer.errors import DatabaseError, ManifestError, ProfileError, ProjectError
from bifido_typer.stages.comparing import (
    COMPARED,
    NO_COMPARABLE_POSITIONS,
    PARTIAL,
    SAMPLE_COLUMNS,
    check_sample_names,
    compare_settings,
    group_samples,
    groups_to_compare,
    member_profiles,
    read_export,
    sample_rows,
    store_files,
    workdir_setting,
    write_comparisons,
    zipstrain_memory_gb,
)
from bifido_typer.stages.grouping import PLAN_COLUMNS

FOOTER = {
    "zipstrain_compare_ani_method": "popani",
    "zipstrain_compare_min_cov": "5",
    "zipstrain_compare_engine": "matrix",
    "zipstrain_compare_scope": "refA",
}


def groups(database):
    return {
        g.group_id: g for g in read_groups(database / "tables" / "species_groups.tsv")
    }


def settings(database, **changes):
    manifest = read_manifest(open_layout(database).manifest)
    manifest.update(changes)
    for key, value in changes.items():
        if value is None:
            del manifest[key]
    return compare_settings(manifest)


def row(one, two, positions=1000, ani=99.99, genome="refA"):
    return {
        "sample_1": one,
        "sample_2": two,
        "genome": genome,
        "total_positions": positions,
        "share_allele_pos": positions,
        "genome_ani": ani if positions else None,
        "max_identical_stretch": 10,
    }


def export(path, rows, footer=None, drop=()):
    table = pa.Table.from_pylist(
        [{k: v for k, v in r.items() if k not in drop} for r in rows]
    )
    pq.write_table(table.replace_schema_metadata(footer or FOOTER), path)
    return path


# ------------------------------------------------------------------ settings


def test_the_store_settings_come_from_the_manifest(database):
    found = settings(database)
    assert (found.min_cov, found.ani_method, found.compare_kernel) == (
        5,
        "popani",
        "anchor",
    )
    assert found.calculate == "genome_ani+max_identical_stretch"


@pytest.mark.parametrize(
    "change, message",
    [
        ({"compare_backend": "torch"}, "compares only with 'numpy'"),
        ({"compare_backend": None}, "compare_backend is None"),
        ({"store_compare_kernel": None}, "lacks store_compare_kernel"),
    ],
)
def test_a_database_compared_another_way_is_refused(database, change, message):
    with pytest.raises(ManifestError, match=message):
        settings(database, **change)


def test_a_stores_two_files_are_found(database):
    h5, duckdb = store_files(open_layout(database), groups(database)["A"])
    assert (h5.name, duckdb.name) == ("matrix_db.h5", "matrix_compare.duckdb")


def test_a_store_without_its_compare_database_is_refused(database):
    (database / "stores" / "A" / "matrix_compare.duckdb").unlink()
    with pytest.raises(DatabaseError, match="lacks matrix_compare.duckdb"):
        store_files(open_layout(database), groups(database)["A"])


def test_a_sample_named_like_a_member_is_refused(database):
    with pytest.raises(ProjectError, match="A1__s1__d100 have the name of a database"):
        check_sample_names(["SRR1", "A1__s1__d100"], list(groups(database).values()))
    check_sample_names(["SRR1", "SRR2"], list(groups(database).values()))


@pytest.mark.parametrize(
    "value, parts",
    [
        ("", ("", "")),
        (None, ("", "")),
        ("/fast/disk", ("", "/fast/disk")),
        ("$SLURM_SCRATCH", ("SLURM_SCRATCH", "")),
        ("${TMPDIR}/typer", ("TMPDIR", "/typer")),
    ],
)
def test_the_working_folder_setting(value, parts):
    assert workdir_setting(value) == parts


@pytest.mark.parametrize(
    "value", ["relative/path", "$(rm -rf /)", "`whoami`", "$A$B", "/x/$HOME", 5]
)
def test_a_working_folder_with_other_shell_syntax_is_refused(value):
    with pytest.raises(ValueError, match="compare_workdir"):
        workdir_setting(value)


@pytest.mark.parametrize(
    "mem_mb, budget",
    [(None, 16.0), ("<TBD>", 16.0), (16384, 12.8), (6144, 4.8), (512, 1.0)],
)
def test_zipstrain_keeps_within_80_percent_of_the_jobs_memory(mem_mb, budget):
    assert zipstrain_memory_gb(mem_mb) == budget


# ------------------------------------------------------------------ the plan


def test_the_plan_gives_each_groups_samples_and_route(tmp_path):
    plan = tmp_path / "plan.tsv"
    plan.write_text(
        "\t".join(PLAN_COLUMNS)
        + "\n"
        + "A\tSpecies A\trefA\tTrue\ts2\n"
        + "A\tSpecies A\trefA\tTrue\ts1\n"
        + "C\tSpecies C\trefC\tFalse\ts1\n"
    )
    assert group_samples(plan, "A") == ["s1", "s2"]
    assert groups_to_compare(plan, has_store=True) == ["A"]
    assert groups_to_compare(plan, has_store=False) == ["C"]


# ------------------------------------------------------------- the export


def test_the_export_is_read(tmp_path, database):
    path = export(tmp_path / "e.parquet", [row("A0__s1__d100", "s1")])
    rows = read_export(path, "refA", settings(database), "matrix")
    assert rows[0]["sample_2"] == "s1"


@pytest.mark.parametrize(
    "key, value",
    [
        ("zipstrain_compare_ani_method", "conani"),
        ("zipstrain_compare_min_cov", "3"),
        ("zipstrain_compare_engine", "table"),
        ("zipstrain_compare_scope", "refB"),
    ],
)
def test_an_export_made_another_way_is_refused(tmp_path, database, key, value):
    path = export(
        tmp_path / "e.parquet", [row("A0__s1__d100", "s1")], {**FOOTER, key: value}
    )
    with pytest.raises(ProfileError, match=key):
        read_export(path, "refA", settings(database), "matrix")


def test_an_export_missing_a_column_is_refused(tmp_path, database):
    path = export(
        tmp_path / "e.parquet",
        [row("A0__s1__d100", "s1")],
        drop=("max_identical_stretch",),
    )
    with pytest.raises(ProfileError, match="lacks the column"):
        read_export(path, "refA", settings(database), "matrix")


def test_an_unreadable_export_is_refused(tmp_path, database):
    path = export(tmp_path / "e.parquet", [row("A0__s1__d100", "s1")])
    path.write_bytes(path.read_bytes()[:-30])
    with pytest.raises(ProfileError, match="cannot be read as parquet"):
        read_export(path, "refA", settings(database), "matrix")


# ------------------------------------------------- the samples' rows, checked


def stored(*samples):
    return set(members_of("A")) | set(samples)


def test_sample_rows_whichever_order_zipstrain_wrote(database):
    group = groups(database)["A"]
    rows = [
        row("A0__s1__d100", "s1", ani=99.0),
        row("s1", "A1__s1__d100", ani=99.9),
        row("A2__s1__d100", "s1", ani=99.5),
        row("A0__s1__d100", "A1__s1__d100"),  # member pair: shipped already
        row("s1", "s2"),  # sample pair: depends on which ran together
        row("A0__s1__d100", "s2"),
    ]
    kept, summary = sample_rows(rows, group, ["s1", "s2"], stored("s1", "s2"))
    assert [(r["sample"], r["member"]) for r in kept] == [
        ("s1", "A1__s1__d100"),
        ("s1", "A2__s1__d100"),
        ("s1", "A0__s1__d100"),
        ("s2", "A0__s1__d100"),
    ]
    assert kept[0]["group_id"] == "A"
    assert [(s["sample"], s["members_compared"], s["status"]) for s in summary] == [
        ("s1", "3", COMPARED),
        ("s2", "1", PARTIAL),
    ]


def test_a_stored_sample_without_rows_is_a_result(database):
    # zipstrain 2.0.0 writes nothing for a sample too thinly covered to compare.
    group = groups(database)["A"]
    rows = [row("A0__s1__d100", "s1")]
    _, summary = sample_rows(rows, group, ["s1", "low"], stored("s1", "low"))
    assert summary[1] == {
        "group_id": "A",
        "sample": "low",
        "members": "3",
        "members_compared": "0",
        "status": NO_COMPARABLE_POSITIONS,
    }


def test_rows_with_no_shared_positions_do_not_count_as_compared(database):
    # The table route writes such rows instead of leaving them out.
    group = groups(database)["A"]
    rows = [row(m, "s1", positions=0) for m in members_of("A")]
    kept, summary = sample_rows(rows, group, ["s1"], stored("s1"))
    assert len(kept) == 3
    assert summary[0]["status"] == NO_COMPARABLE_POSITIONS


def test_a_planned_sample_never_appended_is_an_error(database):
    group = groups(database)["A"]
    with pytest.raises(
        ProfileError, match="s2 was planned for A, but zipstrain's store"
    ):
        sample_rows([row("A0__s1__d100", "s1")], group, ["s1", "s2"], stored("s1"))


def test_a_stray_sample_in_the_store_is_an_error(database):
    group = groups(database)["A"]
    with pytest.raises(ProfileError, match="holds x9, neither a member"):
        sample_rows([], group, ["s1"], stored("s1", "x9"))


def test_a_store_missing_members_is_an_error(database):
    group = groups(database)["A"]
    with pytest.raises(ProfileError, match="lacks 1 of its members"):
        sample_rows([], group, ["s1"], stored("s1") - {"A2__s1__d100"})


def test_an_unknown_name_in_the_export_is_an_error(database):
    group = groups(database)["A"]
    with pytest.raises(ProfileError, match="names ghost"):
        sample_rows([row("ghost", "s1")], group, ["s1"], stored("s1"))


def test_a_row_for_another_genome_is_an_error(database):
    group = groups(database)["A"]
    with pytest.raises(ProfileError, match="not its reference refA"):
        sample_rows(
            [row("A0__s1__d100", "s1", genome="refB")], group, ["s1"], stored("s1")
        )


def test_a_pair_twice_is_an_error(database):
    group = groups(database)["A"]
    rows = [row("A0__s1__d100", "s1"), row("s1", "A0__s1__d100")]
    with pytest.raises(ProfileError, match="appear twice"):
        sample_rows(rows, group, ["s1"], stored("s1"))


# --------------------------------------------------------------- the outputs


def test_comparisons_and_samples_are_written(tmp_path, database):
    group = groups(database)["A"]
    path = export(tmp_path / "e.parquet", [row(m, "s1") for m in members_of("A")])
    (tmp_path / "stored.txt").write_text("\n".join(sorted(stored("s1", "low"))) + "\n")
    out, table = (
        tmp_path / "out" / "comparisons.parquet",
        tmp_path / "out" / "samples.tsv",
    )
    write_comparisons(
        path, tmp_path / "stored.txt", group, ["low", "s1"], settings(database),
        "matrix", out, table,
    )  # fmt: skip
    written = pq.read_table(out)
    assert written.num_rows == 3
    assert written.schema.names[:3] == ["group_id", "sample", "member"]
    assert table.read_text().splitlines() == [
        "\t".join(SAMPLE_COLUMNS),
        "A\tlow\t3\t0\tno_comparable_positions",
        "A\ts1\t3\t3\tcompared",
    ]
    assert not list(out.parent.glob("*.tmp"))


def test_no_rows_at_all_still_writes_a_table_with_its_columns(tmp_path, database):
    group = groups(database)["A"]
    path = export(tmp_path / "e.parquet", [row("A0__s1__d100", "A1__s1__d100")])
    (tmp_path / "stored.txt").write_text("\n".join(sorted(stored("low"))) + "\n")
    out = tmp_path / "comparisons.parquet"
    write_comparisons(
        path, tmp_path / "stored.txt", group, ["low"], settings(database),
        "matrix", out, tmp_path / "samples.tsv",
    )  # fmt: skip
    written = pq.read_table(out)
    assert written.num_rows == 0
    assert "genome_ani" in written.schema.names


# ------------------------------------------------ groups without a store


TABLE_FOOTER = {
    "zipstrain_compare_ani_method": "popani",
    "zipstrain_compare_min_cov": "5",
    "zipstrain_compare_engine": "table",
    "zipstrain_compare_calculate": "genome_ani+max_identical_stretch",
}


def test_a_storeless_groups_member_profile_is_found(database):
    found = member_profiles(open_layout(database), groups(database)["C"])
    assert found == [("C0__s1__d100", database.resolve() / "profiles" / "C0.parquet")]


def test_a_member_missing_from_profiles_csv_is_refused(database):
    (database / "profiles.csv").write_text("profile_name,profile_location\n")
    with pytest.raises(DatabaseError, match="profiles.csv lacks its member C0"):
        member_profiles(open_layout(database), groups(database)["C"])


def test_a_listed_member_profile_that_is_absent_is_refused(database):
    (database / "profiles" / "C0.parquet").unlink()
    with pytest.raises(DatabaseError, match="C0.parquet is missing"):
        member_profiles(open_layout(database), groups(database)["C"])


def test_the_table_route_must_have_calculated_the_same(tmp_path, database):
    footer = {**TABLE_FOOTER, "zipstrain_compare_calculate": "genome_ani"}
    path = export(tmp_path / "e.parquet", [row("C0__s1__d100", "s1")], footer)
    with pytest.raises(ProfileError, match="zipstrain_compare_calculate"):
        read_export(path, "refC", settings(database), "table")


def test_the_table_route_keeps_only_the_groups_reference(tmp_path, database):
    group = groups(database)["C"]
    rows = [
        row("C0__s1__d100", "s1", genome="refC"),
        row("C0__s1__d100", "s1", genome="refOther", positions=0),
    ]
    path = export(tmp_path / "e.parquet", rows, TABLE_FOOTER)
    (tmp_path / "stored.txt").write_text("C0__s1__d100\ns1\n")
    out = tmp_path / "comparisons.parquet"
    summary = write_comparisons(
        path, tmp_path / "stored.txt", group, ["s1"], settings(database),
        "table", out, tmp_path / "samples.tsv",
    )  # fmt: skip
    assert pq.read_table(out).column("genome").to_pylist() == ["refC"]
    assert summary[0]["status"] == COMPARED
