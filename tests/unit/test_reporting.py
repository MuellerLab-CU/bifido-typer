import pytest

from bifido_typer.database.groups import Group
from bifido_typer.errors import ProfileError, TableError
from bifido_typer.stages.reporting import (
    CALLED,
    LOW_EVIDENCE,
    NOT_CALLED,
    PRESENT_UNTYPEABLE,
    Genome,
    Thresholds,
    hits_of,
    matrix_of,
    read_genome_meta,
    report_folder,
    sample_summary_of,
    summary_of,
    thresholds,
)

SETTINGS = Thresholds(popani=99.999, min_positions=500_000)

# Two groups sharing genome G1, present on both references: a double-mapper.
GROUPS = {
    "X": Group("X", "refX", "Species X", 2, True, ("x1", "x2"), ("G1", "G2")),
    "Y": Group("Y", "refY", "Species Y", 2, True, ("y1", "y3"), ("G1", "G3")),
}
GENOMES = {
    "G1": Genome("G1", "Species X/Y", "DM-1", ("refX", "refY")),
    "G2": Genome("G2", "Species X", "S-2", ("refX",)),
    "G3": Genome("G3", "Species Y", "S-3", ("refY",)),
}


def plan(*pairs):
    return [
        {
            "group_id": g,
            "species": GROUPS[g].species,
            "reference": GROUPS[g].reference,
            "has_store": "True",
            "sample": s,
        }
        for s, g in pairs
    ]


def comparison(sample, group, member, ani, positions=1_000_000):
    return {
        "group_id": group,
        "sample": sample,
        "member": member,
        "genome": GROUPS[group].reference,
        "total_positions": positions,
        "share_allele_pos": positions,
        "genome_ani": ani,
        "max_identical_stretch": 10,
    }


def hits(the_plan, rows):
    by_group = {}
    for row in rows:
        by_group.setdefault(row["group_id"], []).append(row)
    return hits_of(the_plan, by_group, GROUPS, GENOMES, SETTINGS)


def row_for(found, group, accession):
    return next(
        h for h in found if h["group_id"] == group and h["accession"] == accession
    )


# ------------------------------------------------------------- thresholds


def test_the_thresholds_are_read():
    assert thresholds(99.999, 500000) == SETTINGS
    assert thresholds("99.999", "500000") == SETTINGS


def test_a_floor_below_what_popani_can_resolve_is_refused():
    # 99.999 is one difference in 100,000: below that it means "none at all".
    with pytest.raises(ValueError, match="at least 100,000 positions"):
        thresholds(99.999, 50_000)
    assert thresholds(99.999, 100_000).min_positions == 100_000
    assert thresholds(99.9, 1_000).popani == 99.9


@pytest.mark.parametrize(
    "popani, floor", [(100, 500000), (0, 500000), ("high", 5), (99.9, "5e5"), (99.9, 0)]
)
def test_impossible_thresholds_are_refused(popani, floor):
    with pytest.raises(ValueError, match="config.yaml"):
        thresholds(popani, floor)


def test_the_settings_are_the_reports_path():
    assert report_folder(SETTINGS) == "results/report/popani99.999/minpos500000"


# ------------------------------------------------------------- genome names


def test_genome_names_come_from_the_database_table(tmp_path):
    path = tmp_path / "meta.tsv"
    path.write_text(
        "assembly_accession\tspecies_subsp\tstrain_name\tstrain_name_source\t"
        "present_references\tn_present\n"
        "G1\tB. animalis subsp. lactis\tBB-12\tstrain\trefX;refY\t2\n"
    )
    assert read_genome_meta(path)["G1"] == Genome(
        "G1", "B. animalis subsp. lactis", "BB-12", ("refX", "refY")
    )


def test_a_signature_that_disagrees_with_its_count_is_refused(tmp_path):
    path = tmp_path / "meta.tsv"
    path.write_text(
        "assembly_accession\tspecies_subsp\tstrain_name\tstrain_name_source\t"
        "present_references\tn_present\n"
        "G1\tS\tN\tstrain\trefX\t2\n"
    )
    with pytest.raises(TableError, match="n_present 2 but 1 present_references"):
        read_genome_meta(path)


def test_a_genome_table_without_strain_name_is_refused(tmp_path):
    path = tmp_path / "meta.tsv"
    path.write_text("assembly_accession\tstrain\n")
    with pytest.raises(TableError, match="lacks species_subsp, strain_name"):
        read_genome_meta(path)


# ------------------------------------------------------------- the calls


def test_identical_needs_both_popani_and_positions():
    found = hits(
        plan(("s", "X")),
        [
            comparison("s", "X", "x2", 99.9995),
            comparison("s", "X", "x1", 100.0, positions=400_000),
        ],
    )
    g2, g1 = row_for(found, "X", "G2"), row_for(found, "X", "G1")
    assert (g2["identical"], g2["low_evidence"]) == (True, False)
    assert (g1["identical"], g1["low_evidence"]) == (False, True)
    assert g2["strain_name"] == "S-2"
    assert [h["rank"] for h in found] == [1, 2]  # 100.0 first, though not identical


def test_a_double_mapper_identical_on_both_sides_counts():
    found = hits(
        plan(("s", "X"), ("s", "Y")),
        [comparison("s", "X", "x1", 100.0), comparison("s", "Y", "y1", 100.0)],
    )
    assert row_for(found, "X", "G1")["counts"] is True
    assert row_for(found, "Y", "G1")["counts"] is True


def test_a_double_mapper_identical_on_one_side_only_does_not_count():
    found = hits(
        plan(("s", "X"), ("s", "Y")),
        [comparison("s", "X", "x1", 100.0), comparison("s", "Y", "y1", 99.9)],
    )
    x = row_for(found, "X", "G1")
    assert (x["identical"], x["counts"]) == (True, False)
    assert x["not_counted_because"] == "not identical in Y"


def test_a_double_mapper_whose_other_group_the_sample_is_not_in_does_not_count():
    found = hits(plan(("s", "X")), [comparison("s", "X", "x1", 100.0)])
    assert row_for(found, "X", "G1")["not_counted_because"] == "sample not in Y"


def test_a_single_mapper_counts_on_its_own():
    found = hits(plan(("s", "X")), [comparison("s", "X", "x2", 100.0)])
    assert row_for(found, "X", "G2")["counts"] is True


def test_a_comparison_the_plan_did_not_ask_for_is_an_error():
    with pytest.raises(ProfileError, match="which the plan does not put there"):
        hits(plan(("s", "X")), [comparison("t", "X", "x1", 100.0)])


def test_a_member_of_another_group_is_an_error():
    with pytest.raises(ProfileError, match="y3 is not a member of X"):
        hits(plan(("s", "X")), [comparison("s", "X", "y3", 100.0)])


# ---------------------------------------------------------- the statuses


def summary(the_plan, rows, statuses=None):
    found = hits(the_plan, rows)
    statuses = statuses or {(r["sample"], r["group_id"]): "compared" for r in the_plan}
    presence = {r["sample"]: {} for r in the_plan}
    return summary_of(the_plan, found, statuses, presence, GROUPS, SETTINGS)


def test_called():
    [row] = summary(plan(("s", "X")), [comparison("s", "X", "x2", 100.0)])
    assert (row["status"], row["n_called"], row["called_strains"]) == (CALLED, 1, "S-2")


def test_not_called_is_compared_with_enough_positions():
    [row] = summary(plan(("s", "X")), [comparison("s", "X", "x2", 99.9)])
    assert row["status"] == NOT_CALLED


def test_low_evidence_is_never_read_as_no_match():
    rows = [comparison("s", "X", m, 100.0, positions=400_000) for m in ("x1", "x2")]
    [row] = summary(plan(("s", "X")), rows)
    assert (row["status"], row["n_identical"]) == (LOW_EVIDENCE, 0)


def test_present_untypeable_when_nothing_could_be_compared():
    the_plan = plan(("s", "X"))
    [row] = summary(the_plan, [], {("s", "X"): "no_comparable_positions"})
    assert (row["status"], row["members_compared"]) == (PRESENT_UNTYPEABLE, 0)


def test_identical_but_not_counting_is_not_a_call():
    rows = [comparison("s", "X", "x1", 100.0), comparison("s", "Y", "y1", 99.9)]
    x = next(
        r for r in summary(plan(("s", "X"), ("s", "Y")), rows) if r["group_id"] == "X"
    )
    assert x["status"] == NOT_CALLED
    assert (x["n_identical"], x["n_called"], x["identical_not_counted"]) == (1, 0, "G1")


def test_best_runner_up_and_margin():
    rows = [comparison("s", "X", "x1", 99.99), comparison("s", "X", "x2", 99.95)]
    [row] = summary(
        plan(
            ("s", "X"),
        ),
        rows,
    )
    assert (row["best_hit"], row["runner_up_hit"]) == ("G1", "G2")
    assert row["margin"] == pytest.approx(0.04)


# ---------------------------------------------- the identical-hit matrix


def test_the_matrix_holds_the_sample_and_the_hits_among_themselves():
    found = hits(
        plan(("s", "X")),
        [comparison("s", "X", "x1", 100.0), comparison("s", "X", "x2", 99.9999)],
    )
    within = {
        "X": [
            {"sample_1": "x1", "sample_2": "x2", "genome_ani": 99.9998,
             "total_positions": 2_000_000},
        ]
    }  # fmt: skip
    rows = matrix_of(found, within, GROUPS)
    assert [(r["a"], r["b"], r["a_kind"], r["b_kind"]) for r in rows] == [
        ("s", "G1", "sample", "member"),
        ("s", "G2", "sample", "member"),
        ("G1", "G2", "member", "member"),
    ]


def test_one_identical_hit_needs_no_matrix():
    found = hits(plan(("s", "X")), [comparison("s", "X", "x2", 100.0)])
    assert matrix_of(found, {"X": []}, GROUPS) == []


# ------------------------------------------------------ the sample summary


def test_a_sample_with_no_reads_is_a_row_too():
    statuses = {"neg": {"outcome": "no_reads_mapped", "mapped_reads": "0"}}
    [row] = sample_summary_of(["neg"], statuses, {"neg": {}}, [])
    assert row["profile_outcome"] == "no_reads_mapped"
    assert (row["groups"], row[CALLED], row["references_present"]) == (0, 0, "")


def test_a_samples_groups_are_counted_by_status():
    the_plan = plan(("s", "X"), ("s", "Y"))
    rows = summary(
        the_plan, [comparison("s", "X", "x2", 100.0), comparison("s", "Y", "y3", 99.0)]
    )
    statuses = {"s": {"outcome": "profiled", "mapped_reads": "100"}}
    presence = {"s": {"refX": {}, "refY": {}, "refDecoy": {}}}
    [row] = sample_summary_of(["s"], statuses, presence, rows)
    assert (row[CALLED], row[NOT_CALLED], row["groups"]) == (1, 1, 2)
    assert row["references_present"] == "refDecoy;refX;refY"
    assert row["called_strains"] == "Species X: S-2"
