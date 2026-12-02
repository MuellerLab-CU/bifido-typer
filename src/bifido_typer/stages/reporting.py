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
)
MATRIX_COLUMNS = (
    "sample",
    "group_id",
    "a",
    "b",
    "a_kind",
    "b_kind",
    "genome_ani",
    "total_positions",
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


def matrix_of(
    hits: list[dict], within: dict[str, list[dict]], groups: dict[str, Group]
) -> list[dict]:
    """For each (sample, group) with 2+ identical hits: the distances among them.

    The sample against each hit, and each hit against each other from the
    database's own all-vs-all (within_group.parquet). Reported, not clustered:
    single linkage would join A and C when A~B and B~C pass and A~C does not.
    The halves are measured differently (simulated 100x reads for members, real
    reads for the sample): compare within a half.
    """
    by_pair: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for hit in hits:
        if hit["identical"]:
            by_pair[(hit["sample"], hit["group_id"])].append(hit)
    rows = []
    for (sample, group_id), mine in sorted(by_pair.items()):
        if len(_distinct(mine, "accession")) < 2:
            continue
        for hit in mine:
            rows.append(
                {
                    "sample": sample,
                    "group_id": group_id,
                    "a": sample,
                    "b": hit["accession"],
                    "a_kind": "sample",
                    "b_kind": "member",
                    "genome_ani": hit["genome_ani"],
                    "total_positions": hit["total_positions"],
                }
            )
        accession_of = dict(
            zip(groups[group_id].member_samples, groups[group_id].members, strict=True)
        )
        names = {hit["member"] for hit in mine}
        for pair in within.get(group_id, []):
            if pair["sample_1"] in names and pair["sample_2"] in names:
                rows.append(
                    {
                        "sample": sample,
                        "group_id": group_id,
                        "a": accession_of[pair["sample_1"]],
                        "b": accession_of[pair["sample_2"]],
                        "a_kind": "member",
                        "b_kind": "member",
                        "genome_ani": pair["genome_ani"],
                        "total_positions": pair["total_positions"],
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
    """Read every input, write the five tables, return the status counts."""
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
    within = {}
    for g, path in within_paths.items():
        if g in planned_groups:
            within[g] = pq.read_table(
                path, columns=["sample_1", "sample_2", "genome_ani", "total_positions"]
            ).to_pylist()
    matrix = matrix_of(hits, within, by_id)
    per_sample = sample_summary_of(samples, profiled, presence, summary)
    write_hits(hits, folder / "typing_hits.parquet")
    write_tsv(summary, SUMMARY_COLUMNS, folder / "typing_summary.tsv")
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
