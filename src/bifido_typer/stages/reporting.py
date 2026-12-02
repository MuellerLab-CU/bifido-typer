"""Stage 3, the report: every compared group's results, called and summarised.

Thresholds are applied here and nowhere earlier, so that changing one re-runs
the report alone; they are in the report's path (results/report/popani<X>/
minpos<Y>/), so that no file can be mistaken for another setting's.

Words, as in stage 2: a *sample* is the user's metagenome, a *member* a
database genome of a group (named like GCF_000196555_1__s1__d100 there, and by
its accession, GCF_000196555.1, in the database's tables).
"""

import csv
import os
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from bifido_typer.database.groups import Group
from bifido_typer.errors import ProfileError, TableError
from bifido_typer.stages.comparing import NO_COMPARABLE_POSITIONS, SAMPLE_COLUMNS
from bifido_typer.stages.grouping import PLAN_COLUMNS, PRESENCE_HEADER
from bifido_typer.stages.profiling import read_status

# A (sample, group)'s outcome. Only the first two are answers; the other two
# say why there is none, and must never be read as "no match".
CALLED = "called"  # at least one member counts as identical
NOT_CALLED = "not_called"  # compared with enough positions; no member identical
LOW_EVIDENCE = "low_evidence"  # compared, but no pair reached min_positions
PRESENT_UNTYPEABLE = "present_untypeable"  # detected; nothing to compare
STATUSES = (CALLED, NOT_CALLED, LOW_EVIDENCE, PRESENT_UNTYPEABLE)

# tables/typing_genome_meta.tsv: the names and presence signatures, as the
# database wrote them. strain_name is already coalesced (user_strain_name, else
# strain, else the accession); doing it again here was the 33/34 -> 15/34 bug.
META_COLUMNS = (
    "assembly_accession",
    "species_subsp",
    "strain_name",
    "strain_name_source",
    "present_references",
    "n_present",
)

SUMMARY_COLUMNS = (
    "sample",
    "group_id",
    "species",
    "reference",
    "status",
    "coverage",
    "breadth",
    "5x_cov_sites",
    "members",
    "members_compared",
    "n_identical",
    "n_called",
    "best_hit",
    "best_species_subsp",
    "best_strain",
    "best_popani",
    "best_positions",
    "runner_up_hit",
    "runner_up_popani",
    "margin",
    "called_hits",
    "called_strains",
    "identical_not_counted",
)
HIT_COLUMNS = (
    "sample",
    "group_id",
    "rank",
    "accession",
    "member",
    "species_subsp",
    "strain_name",
    "genome",
    "genome_ani",
    "total_positions",
    "share_allele_pos",
    "max_identical_stretch",
    "identical",
    "low_evidence",
    "present_references",
    "n_present",
    "double_mapped",
    "counts",
    "not_counted_because",
    "cluster_id",
)
MATRIX_COLUMNS = (
    "sample",
    "group_id",
    "a",
    "b",
    "a_kind",
    "b_kind",
    "a_called",
    "b_called",
    "genome_ani",
    "total_positions",
    "edge",
)
CLUSTER_COLUMNS = (
    "sample",
    "signature",
    "species",
    "cluster_id",
    "cluster_rank",
    "n_members",
    "members",
    "member_strains",
    "best_popani",
    "all_pairs_identical",
    "lowest_pairwise_popani",
    "n_pairs_not_identical",
    "pair_lowest_popani",
    "n_linked_not_called",
    "linked_not_called",
)
SAMPLE_SUMMARY_COLUMNS = (
    "sample",
    "profile_outcome",
    "mapped_reads",
    "references_present",
    "groups",
    *STATUSES,
    "called_strains",
)


@dataclass(frozen=True)
class Thresholds:
    popani: float
    min_positions: int


def thresholds(popani: object, min_positions: object) -> Thresholds:
    """config.yaml's popani and min_positions, or ValueError.

    popANI moves in steps of 100/N over N shared positions, so a threshold of
    99.999 cannot even be told from 100 below 100,000 positions: there, it would
    silently mean "no difference at all". Refused, not warned about.
    """
    try:
        value, floor = float(popani), int(min_positions)
    except (TypeError, ValueError):
        raise ValueError(
            f"config.yaml: popani is {popani!r} and min_positions is "
            f"{min_positions!r}; expected a number and a whole number"
        ) from None
    if not 0 < value < 100:
        raise ValueError(f"config.yaml: popani is {value}; expected above 0, below 100")
    if str(min_positions) != str(floor) or floor < 1:
        raise ValueError(f"config.yaml: min_positions is {min_positions!r}")
    needed = round(100 / (100 - value))
    if floor < needed:
        raise ValueError(
            f"config.yaml: popani {value} can only be told apart from a single "
            f"difference over at least {needed:,} positions (popANI moves in steps "
            f"of 100/N), but min_positions is {floor:,}"
        )
    return Thresholds(popani=value, min_positions=floor)


def report_folder(settings: Thresholds) -> str:
    """results/report/popani<X>/minpos<Y>: the settings are the path."""
    return f"results/report/popani{settings.popani:g}/minpos{settings.min_positions}"


# ---------------------------------------------------------------- reading


@dataclass(frozen=True)
class Genome:
    accession: str
    species_subsp: str
    strain_name: str
    present_references: tuple[str, ...]


def read_genome_meta(path: Path) -> dict[str, Genome]:
    """typing_genome_meta.tsv by accession, or TableError."""
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [c for c in META_COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            raise TableError(f"{path.name} lacks {', '.join(missing)}")
        genomes = {}
        for row in reader:
            references = tuple(r for r in row["present_references"].split(";") if r)
            if str(len(references)) != row["n_present"]:
                raise TableError(
                    f"{path.name}: {row['assembly_accession']} has n_present "
                    f"{row['n_present']} but {len(references)} present_references"
                )
            genomes[row["assembly_accession"]] = Genome(
                accession=row["assembly_accession"],
                species_subsp=row["species_subsp"],
                strain_name=row["strain_name"],
                present_references=references,
            )
    return genomes


def _tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_plan(path: Path) -> list[dict[str, str]]:
    rows = _tsv(path)
    if rows and tuple(rows[0]) != PLAN_COLUMNS:
        raise ProfileError(f"{path} does not have plan.tsv's columns")
    return rows


def read_presence(path: Path, sample: str) -> dict[str, dict[str, str]]:
    """A sample's presence.tsv, by genome."""
    rows = _tsv(path)
    if rows and tuple(rows[0]) != PRESENCE_HEADER:
        raise ProfileError(f"{path} does not have presence.tsv's columns")
    if any(row["sample"] != sample for row in rows):
        raise ProfileError(f"{path} holds rows of another sample")
    return {row["genome"]: row for row in rows}


def read_sample_statuses(path: Path) -> dict[str, str]:
    """A group's samples.tsv (stage 2), as sample -> status."""
    rows = _tsv(path)
    if rows and tuple(rows[0]) != SAMPLE_COLUMNS:
        raise ProfileError(f"{path} does not have samples.tsv's columns")
    return {row["sample"]: row["status"] for row in rows}


def read_comparisons(path: Path) -> list[dict]:
    import pyarrow.parquet as pq

    return pq.read_table(path).to_pylist()


# ---------------------------------------------------------------- the calls


def hits_of(
    plan: list[dict[str, str]],
    comparisons: dict[str, list[dict]],
    groups: dict[str, Group],
    genomes: dict[str, Genome],
    settings: Thresholds,
) -> list[dict]:
    """Every (sample, group, member) row, with its call and whether it counts.

    A member present on two references is in two groups, and counts only if the
    sample is identical to it in both: one side is a partial signature, not
    evidence (docs/invariants.md, "Double mapping"). Its presence signature is
    attached before anything is filtered, since the rule needs every leg.
    """
    planned = {(row["sample"], row["group_id"]) for row in plan}
    by_reference = {group.reference: group.group_id for group in groups.values()}
    rows = []
    for group_id, found in comparisons.items():
        group = groups[group_id]
        accession_of = dict(zip(group.member_samples, group.members, strict=True))
        for row in found:
            if (row["sample"], group_id) not in planned:
                raise ProfileError(
                    f"{group_id}'s comparisons hold {row['sample']}, which the "
                    f"plan does not put there"
                )
            accession = accession_of.get(row["member"])
            if accession is None:
                raise ProfileError(f"{row['member']} is not a member of {group_id}")
            genome = genomes.get(accession)
            if genome is None:
                raise TableError(f"typing_genome_meta.tsv lacks {accession}")
            positions = row["total_positions"] or 0
            ani = row["genome_ani"]
            low = positions < settings.min_positions
            identical = (not low) and ani is not None and ani >= settings.popani
            rows.append(
                {
                    "sample": row["sample"],
                    "group_id": group_id,
                    "accession": accession,
                    "member": row["member"],
                    "species_subsp": genome.species_subsp,
                    "strain_name": genome.strain_name,
                    "genome": row["genome"],
                    "genome_ani": ani,
                    "total_positions": row["total_positions"],
                    "share_allele_pos": row["share_allele_pos"],
                    "max_identical_stretch": row["max_identical_stretch"],
                    "identical": identical,
                    "low_evidence": low,
                    "present_references": ";".join(genome.present_references),
                    "n_present": len(genome.present_references),
                    "double_mapped": len(genome.present_references) > 1,
                }
            )
    identical_in = {
        (r["sample"], r["group_id"], r["accession"]) for r in rows if r["identical"]
    }
    for row in rows:
        reasons = []
        if not row["identical"]:
            reasons.append("not identical")
        elif row["double_mapped"]:
            for reference in row["present_references"].split(";"):
                other = by_reference.get(reference)
                if other is None or other == row["group_id"]:
                    continue
                if (row["sample"], other) not in planned:
                    reasons.append(f"sample not in {other}")
                elif (row["sample"], other, row["accession"]) not in identical_in:
                    reasons.append(f"not identical in {other}")
        row["counts"] = not reasons
        row["not_counted_because"] = "; ".join(reasons)
    # Ranked within (sample, group), best popANI first; no rank is ever cut.
    rows.sort(
        key=lambda r: (
            r["sample"],
            r["group_id"],
            -(r["genome_ani"] if r["genome_ani"] is not None else -1),
            r["accession"],
        )
    )
    rank: dict[tuple[str, str], int] = defaultdict(int)
    for row in rows:
        key = (row["sample"], row["group_id"])
        rank[key] += 1
        row["rank"] = rank[key]
    return rows


def _distinct(rows: list[dict], key: str) -> list[str]:
    seen: list[str] = []
    for row in rows:
        if row[key] not in seen:
            seen.append(row[key])
    return seen


def summary_of(
    plan: list[dict[str, str]],
    hits: list[dict],
    statuses: dict[tuple[str, str], str],
    presence: dict[str, dict[str, dict[str, str]]],
    groups: dict[str, Group],
    settings: Thresholds,
) -> list[dict]:
    """One row per (sample, group) in the plan, whatever happened to it."""
    by_pair: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for hit in hits:
        by_pair[(hit["sample"], hit["group_id"])].append(hit)
    rows = []
    for entry in plan:
        sample, group_id = entry["sample"], entry["group_id"]
        group = groups[group_id]
        mine = by_pair.get((sample, group_id), [])
        stats = presence[sample].get(group.reference, {})
        compared = [h for h in mine if (h["total_positions"] or 0) > 0]
        # Distinct accessions, never rows (invariants: "Count distinct ...").
        identical = _distinct([h for h in mine if h["identical"]], "accession")
        called = [h for h in mine if h["counts"]]
        called_accessions = _distinct(called, "accession")
        if statuses[(sample, group_id)] == NO_COMPARABLE_POSITIONS:
            status = PRESENT_UNTYPEABLE
        elif called_accessions:
            status = CALLED
        elif any((h["total_positions"] or 0) >= settings.min_positions for h in mine):
            status = NOT_CALLED
        else:
            status = LOW_EVIDENCE
        best = compared[0] if compared else None
        runner = compared[1] if len(compared) > 1 else None
        rows.append(
            {
                "sample": sample,
                "group_id": group_id,
                "species": group.species,
                "reference": group.reference,
                "status": status,
                "coverage": stats.get("coverage", ""),
                "breadth": stats.get("breadth", ""),
                "5x_cov_sites": stats.get("5x_cov_sites", ""),
                "members": len(group.members),
                "members_compared": len(compared),
                "n_identical": len(identical),
                "n_called": len(called_accessions),
                "best_hit": best["accession"] if best else "",
                "best_species_subsp": best["species_subsp"] if best else "",
                "best_strain": best["strain_name"] if best else "",
                "best_popani": best["genome_ani"] if best else "",
                "best_positions": best["total_positions"] if best else "",
                "runner_up_hit": runner["accession"] if runner else "",
                "runner_up_popani": runner["genome_ani"] if runner else "",
                # How far apart the top two are: a call between near-twins
                # is a different answer from a clear one.
                "margin": (
                    best["genome_ani"] - runner["genome_ani"]
                    if best and runner and runner["genome_ani"] is not None
                    else ""
                ),
                "called_hits": ";".join(called_accessions),
                "called_strains": ";".join(_distinct(called, "strain_name")),
                "identical_not_counted": ";".join(
                    _distinct(
                        [h for h in mine if h["identical"] and not h["counts"]],
                        "accession",
                    )
                ),
            }
        )
    return rows


# ------------------------------------------------- clusters and the matrix
#
# "Which of a sample's called genomes are the same genome as each other?"
# Answered from the database's own member-vs-member comparisons
# (within_group.parquet, simulated 100x reads): no new comparison is run, and the
# sample's distances, a different measurement, never decide who clusters with
# whom.
#
# Two genomes are LINKED when, in every group both belong to, popANI >= popani
# and positions >= min_positions: the call's own rule, so "identical" means one
# thing throughout the report. Every member pair of a store is in its
# within_group.parquet (all 19 stores of v1.0.2 checked, 2026-12-02), so a
# missing pair is a broken database, and an error, never a gap in a cluster.
#
# Clusters are the connected components of the links among one sample's called
# genomes of one presence signature: single linkage, which gives one answer
# where "every pair identical" can give several overlapping ones. Its price is
# chaining (A-B and B-C linked, A-C not), so each cluster says whether all its
# pairs are identical. Other linkages are an open question
# (.claude/open-questions.md).


@dataclass(frozen=True)
class Link:
    linked: bool
    popani: float  # the lowest over the groups both genomes are in


def database_pairs(
    within: dict[str, list[dict]], groups: dict[str, Group]
) -> dict[str, dict[frozenset[str], tuple[float | None, int]]]:
    """Each group's member pairs by accession: (popANI, positions)."""
    pairs = {}
    for group_id, rows in within.items():
        accession_of = dict(
            zip(groups[group_id].member_samples, groups[group_id].members, strict=True)
        )
        found = {}
        for row in rows:
            key = frozenset(
                (accession_of[row["sample_1"]], accession_of[row["sample_2"]])
            )
            found[key] = (row["genome_ani"], row["total_positions"] or 0)
        pairs[group_id] = found
    return pairs


def link(
    u: str,
    v: str,
    groups_of: dict[str, set[str]],
    pairs: dict[str, dict[frozenset[str], tuple[float | None, int]]],
    settings: Thresholds,
) -> Link:
    """Whether u and v are the same genome by the database's measurements."""
    values = []
    for group_id in sorted(groups_of[u] & groups_of[v]):
        found = pairs.get(group_id, {}).get(frozenset((u, v)))
        if found is None or found[0] is None:
            raise TableError(
                f"within_group.parquet of {group_id} has no popANI for {u} and "
                f"{v}: the database is incomplete"
            )
        values.append(found)
    linked = all(
        ani >= settings.popani and positions >= settings.min_positions
        for ani, positions in values
    )
    return Link(linked=linked, popani=min(ani for ani, _ in values))


def _components(nodes: list[str], edges: list[tuple[int, int]]) -> list[list[str]]:
    """Connected components, by scipy: single linkage over the links given."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    n = len(nodes)
    rows = [a for a, _ in edges]
    cols = [b for _, b in edges]
    graph = coo_matrix(([1] * len(edges), (rows, cols)), shape=(n, n))
    _, labels = connected_components(graph, directed=False)
    found: dict[int, list[str]] = defaultdict(list)
    for node, label in zip(nodes, labels, strict=True):
        found[int(label)].append(node)
    return [sorted(members) for members in found.values()]


def _fmt(value: float | None) -> str:
    return "NA" if value is None else f"{value:.6f}"


def clusters_of(
    hits: list[dict],
    groups: dict[str, Group],
    genomes: dict[str, Genome],
    pairs: dict[str, dict[frozenset[str], tuple[float | None, int]]],
    settings: Thresholds,
) -> tuple[list[dict], dict[tuple[str, str], str]]:
    """Each sample's clusters of called genomes, and each called genome's cluster.

    cluster_id is the cluster's smallest accession: the same in every run and
    wherever that cluster appears. cluster_rank orders a sample's clusters of
    one signature by their best popANI, ties by cluster_id.
    """
    groups_of: dict[str, set[str]] = defaultdict(set)
    for group in groups.values():
        for accession in group.members:
            groups_of[accession].add(group.group_id)
    # A genome's popANI to the sample is its weakest leg: the call is an AND,
    # and an AND over a threshold is decided by the minimum.
    sample_popani: dict[tuple[str, str], float | None] = {}
    called: dict[str, set[str]] = defaultdict(set)
    for hit in hits:
        key = (hit["sample"], hit["accession"])
        ani = hit["genome_ani"]
        old = sample_popani.get(key, ani)
        sample_popani[key] = None if ani is None or old is None else min(ani, old)
        if hit["counts"]:
            called[hit["sample"]].add(hit["accession"])
    rows: list[dict] = []
    cluster_of: dict[tuple[str, str], str] = {}
    for sample in sorted(called):
        by_signature: dict[tuple[str, ...], list[str]] = defaultdict(list)
        for accession in sorted(called[sample]):
            by_signature[genomes[accession].present_references].append(accession)
        for signature, nodes in sorted(by_signature.items()):
            index = {node: i for i, node in enumerate(nodes)}
            edges = [
                (index[u], index[v])
                for i, u in enumerate(nodes)
                for v in nodes[i + 1 :]
                if link(u, v, groups_of, pairs, settings).linked
            ]
            found = []
            for members in _components(nodes, edges):
                inner = [
                    (a, b, link(a, b, groups_of, pairs, settings))
                    for i, a in enumerate(members)
                    for b in members[i + 1 :]
                ]
                below = [(a, b, x.popani) for a, b, x in inner if not x.linked]
                lowest = min(inner, key=lambda t: t[2].popani) if inner else None
                # Database twins of the cluster the sample was NOT called for:
                # the call cannot really tell them apart from the members.
                twins = sorted(
                    {
                        v
                        for u in members
                        for group_id in groups_of[u]
                        for v in groups[group_id].members
                        if v not in called[sample]
                        and link(u, v, groups_of, pairs, settings).linked
                    }
                )
                best = max(
                    (sample_popani[(sample, m)] or -1.0 for m in members), default=-1.0
                )
                found.append(
                    {
                        "sample": sample,
                        "signature": ";".join(signature),
                        "species": " + ".join(
                            groups[g].species for g in sorted(groups_of[members[0]])
                        ),
                        "cluster_id": members[0],
                        "n_members": len(members),
                        "members": ";".join(members),
                        "member_strains": ";".join(
                            genomes[m].strain_name for m in members
                        ),
                        "best_popani": best,
                        # Single linkage may join A and C through B alone.
                        "all_pairs_identical": not below,
                        "lowest_pairwise_popani": (
                            _fmt(lowest[2].popani) if lowest else "NA"
                        ),
                        "n_pairs_not_identical": len(below),
                        "pair_lowest_popani": (
                            f"{lowest[0]};{lowest[1]}" if below else ""
                        ),
                        "n_linked_not_called": len(twins),
                        "linked_not_called": ";".join(
                            f"{v} {genomes[v].strain_name} "
                            f"({_fmt(sample_popani.get((sample, v)))})"
                            for v in twins
                        ),
                    }
                )
            found.sort(key=lambda r: (-r["best_popani"], r["cluster_id"]))
            for rank, row in enumerate(found, start=1):
                row["cluster_rank"] = rank
                for member in row["members"].split(";"):
                    cluster_of[(sample, member)] = row["cluster_id"]
            rows.extend(found)
    return rows, cluster_of


def matrix_of(
    hits: list[dict],
    groups: dict[str, Group],
    pairs: dict[str, dict[frozenset[str], tuple[float | None, int]]],
    settings: Thresholds,
) -> list[dict]:
    """The evidence behind the clusters, per (sample, group).

    Its genomes are the sample's called ones and their database twins (linked
    but not called), whenever there are two or more: the sample against each,
    then each against each other in this group, with `edge` saying whether that
    pair is a link here. The two halves are measured differently (real reads for
    the sample, simulated 100x reads among members): compare within a half.
    """
    groups_of: dict[str, set[str]] = defaultdict(set)
    for group in groups.values():
        for accession in group.members:
            groups_of[accession].add(group.group_id)
    by_pair: dict[tuple[str, str], dict[str, dict]] = defaultdict(dict)
    for hit in hits:
        by_pair[(hit["sample"], hit["group_id"])][hit["accession"]] = hit
    rows = []
    for (sample, group_id), mine in sorted(by_pair.items()):
        called = sorted(a for a, h in mine.items() if h["counts"])
        if not called:
            continue
        twins = {
            v
            for u in called
            for v in groups[group_id].members
            if v not in called and link(u, v, groups_of, pairs, settings).linked
        }
        nodes = sorted(set(called) | twins)
        if len(nodes) < 2:
            continue
        for node in nodes:
            hit = mine.get(node)
            rows.append(
                {
                    "sample": sample,
                    "group_id": group_id,
                    "a": sample,
                    "b": node,
                    "a_kind": "sample",
                    "b_kind": "member",
                    "a_called": "NA",
                    "b_called": node in called,
                    "genome_ani": hit["genome_ani"] if hit else None,
                    "total_positions": hit["total_positions"] if hit else None,
                    "edge": "NA",
                }
            )
        group_pairs = pairs.get(group_id, {})
        for i, a in enumerate(nodes):
            for b in nodes[i + 1 :]:
                ani, positions = group_pairs.get(frozenset((a, b)), (None, None))
                rows.append(
                    {
                        "sample": sample,
                        "group_id": group_id,
                        "a": a,
                        "b": b,
                        "a_kind": "member",
                        "b_kind": "member",
                        "a_called": a in called,
                        "b_called": b in called,
                        "genome_ani": ani,
                        "total_positions": positions,
                        "edge": ani is not None
                        and ani >= settings.popani
                        and (positions or 0) >= settings.min_positions,
                    }
                )
    return rows


def sample_summary_of(
    samples: list[str],
    statuses: dict[str, dict[str, str]],
    presence: dict[str, dict[str, dict[str, str]]],
    summary: list[dict],
) -> list[dict]:
    """One row per sample: how it was profiled, and how its groups ended."""
    rows = []
    for sample in samples:
        mine = [row for row in summary if row["sample"] == sample]
        counts = {
            status: sum(row["status"] == status for row in mine) for status in STATUSES
        }
        rows.append(
            {
                "sample": sample,
                "profile_outcome": statuses[sample]["outcome"],
                "mapped_reads": statuses[sample]["mapped_reads"],
                # Every reference detected, a group's or not (decoys included).
                "references_present": ";".join(sorted(presence[sample])),
                "groups": len(mine),
                **counts,
                "called_strains": ";".join(
                    f"{row['species']}: {row['called_strains']}"
                    for row in mine
                    if row["status"] == CALLED
                ),
            }
        )
    return rows


# ---------------------------------------------------------------- writing


def _cell(value: object) -> str:
    if value is None:
        return "NA"
    if isinstance(value, bool):
        return str(value).lower()
    return str(value)


def write_tsv(rows: list[dict], columns: tuple[str, ...], path: Path) -> None:
    """A table with its header even when empty, written whole or not at all."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    lines = ["\t".join(columns)]
    lines += ["\t".join(_cell(row[c]) for c in columns) for row in rows]
    tmp.write_text("\n".join(lines) + "\n")
    os.replace(tmp, path)


def write_hits(rows: list[dict], path: Path) -> None:
    """typing_hits.parquet: every row, no cut (a table of tens of thousands)."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    types = {
        "rank": pa.int64(),
        "genome_ani": pa.float64(),
        "total_positions": pa.int64(),
        "share_allele_pos": pa.int64(),
        "max_identical_stretch": pa.int64(),
        "identical": pa.bool_(),
        "low_evidence": pa.bool_(),
        "n_present": pa.int64(),
        "double_mapped": pa.bool_(),
        "counts": pa.bool_(),
    }
    schema = pa.schema([(c, types.get(c, pa.string())) for c in HIT_COLUMNS])
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    table = pa.Table.from_pylist(
        [{c: r[c] for c in HIT_COLUMNS} for r in rows], schema=schema
    )
    pq.write_table(table, tmp)
    os.replace(tmp, path)


def write_report(
    *,
    folder: Path,
    samples: list[str],
    plan_path: Path,
    compare_dir: Path,
    typing_dir: Path,
    profile_dir: Path,
    groups: list[Group],
    meta_path: Path,
    within_paths: dict[str, Path],
    settings: Thresholds,
    provenance: list[tuple[str, str]],
) -> dict[str, int]:
    """Read every input, write the six tables, return the status counts."""
    import pyarrow.parquet as pq

    by_id = {group.group_id: group for group in groups}
    plan = read_plan(plan_path)
    planned_groups = _distinct(plan, "group_id")
    comparisons = {
        g: read_comparisons(compare_dir / g / "comparisons.parquet")
        for g in planned_groups
    }
    statuses = {}
    for g in planned_groups:
        for sample, status in read_sample_statuses(
            compare_dir / g / "samples.tsv"
        ).items():
            statuses[(sample, g)] = status
    missing = [
        (r["sample"], r["group_id"])
        for r in plan
        if (r["sample"], r["group_id"]) not in statuses
    ]
    if missing:
        raise ProfileError(f"no comparison status for {missing[0]}")
    presence = {s: read_presence(typing_dir / s / "presence.tsv", s) for s in samples}
    profiled = {s: read_status(profile_dir / s) for s in samples}
    genomes = read_genome_meta(meta_path)
    hits = hits_of(plan, comparisons, by_id, genomes, settings)
    summary = summary_of(plan, hits, statuses, presence, by_id, settings)
    # Each group's member pairs, read once (not per sample): every distance the
    # clusters need is already in the database.
    within = {}
    for g, path in within_paths.items():
        if g in planned_groups:
            within[g] = pq.read_table(
                path, columns=["sample_1", "sample_2", "genome_ani", "total_positions"]
            ).to_pylist()
    pairs = database_pairs(within, by_id)
    clusters, cluster_of = clusters_of(hits, by_id, genomes, pairs, settings)
    for hit in hits:
        hit["cluster_id"] = cluster_of.get((hit["sample"], hit["accession"]), "")
    matrix = matrix_of(hits, by_id, pairs, settings)
    per_sample = sample_summary_of(samples, profiled, presence, summary)
    write_hits(hits, folder / "typing_hits.parquet")
    write_tsv(summary, SUMMARY_COLUMNS, folder / "typing_summary.tsv")
    write_tsv(clusters, CLUSTER_COLUMNS, folder / "hit_clusters.tsv")
    write_tsv(matrix, MATRIX_COLUMNS, folder / "identical_hit_matrix.tsv")
    write_tsv(per_sample, SAMPLE_SUMMARY_COLUMNS, folder / "sample_summary.tsv")
    write_tsv(
        [{"key": k, "value": v} for k, v in provenance],
        ("key", "value"),
        folder / "provenance.tsv",
    )
    return {status: sum(r["status"] == status for r in summary) for status in STATUSES}


def provenance_of(
    *,
    manifest: dict[str, str],
    database: Path,
    settings: Thresholds,
    workflow_dir: Path,
    profile_dir: Path,
    samples: list[str],
) -> list[tuple[str, str]]:
    """What produced this report: when someone asks in June, this is the answer."""
    import datetime
    import hashlib
    import subprocess

    from bifido_typer import __version__

    def git(*args: str) -> str:
        try:
            done = subprocess.run(
                ["git", "-C", str(workflow_dir), *args],
                capture_output=True,
                text=True,
                check=True,
            )
        except (OSError, subprocess.CalledProcessError):
            return ""
        return done.stdout.strip()

    commit = git("rev-parse", "HEAD") or "not a git checkout"
    if commit != "not a git checkout" and git("status", "--porcelain"):
        commit += " (with uncommitted changes)"
    checksums = database / "CHECKSUMS"
    versions = sorted(
        {read_status(profile_dir / s)["zipstrain_version"] for s in samples}
    )
    rows = [
        ("bifido_typer_version", __version__),
        ("workflow_commit", commit),
        ("database", str(database)),
        ("database_name", manifest.get("database_name", "")),
        ("database_version", manifest.get("version", "")),
        (
            "database_checksums_sha256",
            hashlib.sha256(checksums.read_bytes()).hexdigest()
            if checksums.is_file()
            else "no CHECKSUMS file",
        ),
        ("zipstrain_version_database", manifest.get("zipstrain_version", "")),
        ("zipstrain_version_profiles", ";".join(versions)),
        ("popani", f"{settings.popani:g}"),
        ("min_positions", str(settings.min_positions)),
        ("samples", str(len(samples))),
        ("bams_supplied_by_user", "false"),
    ]
    for key in (
        "profile_filters",
        "presence_ber",
        "presence_fug",
        "presence_min_cov_use_fug",
        "presence_min_coverage",
        "store_min_cov",
        "store_ani_method",
        "store_calculate",
        "store_compare_kernel",
        "bowtie2_version",
        "samtools_version",
    ):
        rows.append((key, manifest.get(key, "")))
    rows.append(
        (
            "written_utc",
            datetime.datetime.now(datetime.UTC).isoformat(timespec="seconds"),
        )
    )
    return rows
