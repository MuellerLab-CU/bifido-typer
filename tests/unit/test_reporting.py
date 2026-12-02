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


# ------------------------------------------------------------- clusters

from bifido_typer.stages.reporting import (  # noqa: E402
    clusters_of,
    database_pairs,
    link,
    matrix_of,
)

# Group Z: five single-mapped members Z1..Z5, for clusters.
Z = Group("Z", "refZ", "Species Z", 5, True, tuple(f"z{i}" for i in range(1, 6)),
          tuple(f"Z{i}" for i in range(1, 6)))  # fmt: skip
ZGENOMES = {
    f"Z{i}": Genome(f"Z{i}", "Species Z", f"S-Z{i}", ("refZ",)) for i in range(1, 6)
}
ALL_GROUPS = {**GROUPS, "Z": Z}
ALL_GENOMES = {**GENOMES, **ZGENOMES}


def within(group, *pairs, complete=True):
    """within_group rows: (member a, member b, popANI[, positions]).

    Every other pair of the group's members is filled in at 99.9, as in a real
    store, which holds every pair; complete=False leaves them out.
    """
    given = {frozenset((a, b)): (a, b, ani, *rest) for a, b, ani, *rest in pairs}
    names = ALL_GROUPS[group].member_samples if group in ALL_GROUPS else ()
    if complete:
        for i, a in enumerate(names):
            for b in names[i + 1 :]:
                given.setdefault(frozenset((a, b)), (a, b, 99.9))
    return {
        group: [
            {"sample_1": a, "sample_2": b, "genome_ani": ani,
             "total_positions": rest[0] if rest else 2_000_000}
            for a, b, ani, *rest in given.values()
        ]
    }  # fmt: skip


def z_hits(sample, called, others=()):
    """Hits of a sample in Z: `called` at 100.0, `others` at 99.9."""

    def row(member, ani):
        return {
            "group_id": "Z",
            "sample": sample,
            "member": member,
            "genome": "refZ",
            "total_positions": 1_000_000,
            "share_allele_pos": 1_000_000,
            "genome_ani": ani,
            "max_identical_stretch": 10,
        }

    rows = [row(m, 100.0) for m in called] + [row(m, 99.9) for m in others]
    by_group = {"Z": rows}
    the_plan = [
        {"group_id": "Z", "species": "Species Z", "reference": "refZ",
         "has_store": "True", "sample": sample}
    ]  # fmt: skip
    return hits_of(the_plan, by_group, ALL_GROUPS, ALL_GENOMES, SETTINGS)


def groups_of():
    found = {}
    for group in ALL_GROUPS.values():
        for accession in group.members:
            found.setdefault(accession, set()).add(group.group_id)
    return found


def test_a_link_needs_popani_and_positions():
    pairs = database_pairs(
        within(
            "Z", ("z1", "z2", 100.0), ("z1", "z3", 100.0, 400_000), ("z2", "z3", 99.99)
        ),
        ALL_GROUPS,
    )
    assert link("Z1", "Z2", groups_of(), pairs, SETTINGS).linked
    assert not link(
        "Z1", "Z3", groups_of(), pairs, SETTINGS
    ).linked  # too few positions
    assert not link("Z2", "Z3", groups_of(), pairs, SETTINGS).linked


def test_a_member_pair_missing_from_the_database_is_an_error():
    # Every store holds every member pair, so a missing one is a broken database,
    # never a gap to be counted in a cluster.
    pairs = database_pairs(within("Z", ("z1", "z2", 100.0), complete=False), ALL_GROUPS)
    with pytest.raises(TableError, match="Z has no popANI for Z1 and Z4"):
        link("Z1", "Z4", groups_of(), pairs, SETTINGS)


def test_a_double_mappers_link_needs_every_group_both_are_in():
    # G1 is in X and Y; so is nobody else here, so test G1 with itself in two
    # groups through a second double-mapper.
    groups = {
        "X": Group("X", "refX", "X", 2, True, ("x1", "x4"), ("G1", "G4")),
        "Y": Group("Y", "refY", "Y", 2, True, ("y1", "y4"), ("G1", "G4")),
    }
    found = {"G1": {"X", "Y"}, "G4": {"X", "Y"}}
    pairs = database_pairs(
        {
            **within("X", ("x1", "x4", 100.0), complete=False),
            **within("Y", ("y1", "y4", 99.99), complete=False),
        },
        groups,
    )
    one_side = link("G1", "G4", found, pairs, SETTINGS)
    assert (one_side.linked, one_side.popani) == (False, 99.99)


def test_a_chain_is_one_cluster_and_says_it_chained():
    # Z1-Z2 and Z2-Z3 linked, Z1-Z3 not: single linkage joins all three.
    pairs = database_pairs(
        within("Z", ("z1", "z2", 100.0), ("z2", "z3", 100.0), ("z1", "z3", 99.99)),
        ALL_GROUPS,
    )
    rows, cluster_of = clusters_of(
        z_hits("s", ["z1", "z2", "z3"]), ALL_GROUPS, ALL_GENOMES, pairs, SETTINGS
    )
    [row] = rows
    assert (row["cluster_id"], row["n_members"], row["members"]) == (
        "Z1",
        3,
        "Z1;Z2;Z3",
    )
    assert row["all_pairs_identical"] is False
    assert row["n_pairs_not_identical"] == 1
    assert row["pair_lowest_popani"] == "Z1;Z3"
    assert row["lowest_pairwise_popani"] == "99.990000"
    assert cluster_of[("s", "Z3")] == "Z1"


def test_unlinked_genomes_are_separate_clusters_ranked_by_popani():
    pairs = database_pairs(
        within("Z", ("z1", "z2", 99.9), ("z3", "z4", 100.0)), ALL_GROUPS
    )
    hits = z_hits("s", ["z1", "z3", "z4"])
    hits = [dict(h, genome_ani=99.9995) if h["accession"] == "Z1" else h for h in hits]
    rows, _ = clusters_of(hits, ALL_GROUPS, ALL_GENOMES, pairs, SETTINGS)
    assert [(r["cluster_rank"], r["cluster_id"], r["n_members"]) for r in rows] == [
        (1, "Z3", 2),
        (2, "Z1", 1),
    ]
    assert all(r["all_pairs_identical"] for r in rows)


def test_a_twin_not_called_is_named_with_the_samples_popani():
    # Z4 is the same genome as Z1 in the database, but the sample is not.
    pairs = database_pairs(within("Z", ("z1", "z4", 100.0)), ALL_GROUPS)
    rows, cluster_of = clusters_of(
        z_hits("s", ["z1"], others=["z4"]), ALL_GROUPS, ALL_GENOMES, pairs, SETTINGS
    )
    [row] = rows
    assert (row["n_members"], row["n_linked_not_called"]) == (1, 1)
    assert row["linked_not_called"] == "Z4 S-Z4 (99.900000)"
    assert ("s", "Z4") not in cluster_of  # a twin is named, never a member


def test_clusters_are_the_same_whatever_order_the_hits_come_in():
    pairs = database_pairs(
        within("Z", ("z1", "z2", 100.0), ("z3", "z4", 100.0)), ALL_GROUPS
    )
    hits = z_hits("s", ["z1", "z2", "z3", "z4"])
    first, _ = clusters_of(hits, ALL_GROUPS, ALL_GENOMES, pairs, SETTINGS)
    again, _ = clusters_of(hits[::-1], ALL_GROUPS, ALL_GENOMES, pairs, SETTINGS)
    assert first == again
    assert [r["cluster_id"] for r in first] == ["Z1", "Z3"]  # ties: by id


def test_the_matrix_holds_called_genomes_their_twins_and_the_edges():
    pairs = database_pairs(
        within("Z", ("z1", "z2", 100.0), ("z1", "z4", 100.0), ("z2", "z4", 99.99)),
        ALL_GROUPS,
    )
    rows = matrix_of(
        z_hits("s", ["z1", "z2"], others=["z4"]), ALL_GROUPS, pairs, SETTINGS
    )
    members = [
        (r["a"], r["b"], r["b_called"], r["edge"])
        for r in rows
        if r["a_kind"] == "member"
    ]
    assert members == [
        ("Z1", "Z2", True, True),
        ("Z1", "Z4", False, True),
        ("Z2", "Z4", False, False),
    ]
    samples = [(r["b"], r["b_called"]) for r in rows if r["a_kind"] == "sample"]
    assert samples == [("Z1", True), ("Z2", True), ("Z4", False)]


def test_our_clusters_are_single_linkage_as_scipy_computes_it():
    # The same answer as scipy's own single linkage, cut at the threshold, on
    # random tables: the clustering is the textbook method, nothing of ours.
    import random

    from scipy.cluster.hierarchy import fcluster, linkage
    from scipy.spatial.distance import squareform

    rng = random.Random(7)
    names = [f"z{i}" for i in range(1, 6)]
    for _ in range(200):
        values = {
            (a, b): rng.choice([100.0, 99.9999, 99.9995, 99.998, 99.99, 99.9])
            for i, a in enumerate(names)
            for b in names[i + 1 :]
        }
        pairs = database_pairs(
            within("Z", *[(a, b, v) for (a, b), v in values.items()]), ALL_GROUPS
        )
        ours, _ = clusters_of(
            z_hits("s", names), ALL_GROUPS, ALL_GENOMES, pairs, SETTINGS
        )
        ours = sorted(sorted(r["members"].split(";")) for r in ours)
        # Distances as 100 - popANI, cut halfway between the two values that
        # straddle the threshold, so floating point cannot decide the answer.
        matrix = [[0.0] * 5 for _ in range(5)]
        for (a, b), v in values.items():
            i, j = names.index(a), names.index(b)
            matrix[i][j] = matrix[j][i] = 100.0 - v
        labels = fcluster(
            linkage(squareform(matrix), "single"), t=0.0015, criterion="distance"
        )
        theirs = {}
        for name, label in zip(names, labels, strict=True):
            theirs.setdefault(label, []).append(name.upper())
        assert ours == sorted(sorted(m) for m in theirs.values())
