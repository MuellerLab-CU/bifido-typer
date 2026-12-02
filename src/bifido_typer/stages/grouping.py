"""Stage 2's plan: which samples are compared within which species group.

A sample joins a group when its presence.tsv lists the group's reference genome
(zipstrain's present/absent call, nothing of our own on top). A sample present
on two references joins both groups. A sample with nothing present joins none;
its presence.tsv still records that it was looked at.

The plan is also what the report keeps to: every (group, sample) pair in it
must end up with a row, compared or not (docs/invariants.md, "Completeness of
outputs"), so a sample that joined a group cannot quietly drop out of it.
"""

import os
from pathlib import Path

from bifido_typer.database.groups import Group
from bifido_typer.errors import ProfileError, TableError
from bifido_typer.stages.profiling import GENOME_STATS_COLUMNS

PLAN_COLUMNS = ("group_id", "species", "reference", "has_store", "sample")
PRESENCE_HEADER = ("sample", *GENOME_STATS_COLUMNS)


def present_genomes(path: Path, sample: str) -> set[str]:
    """The genomes a sample's presence.tsv lists, or ProfileError."""
    if not path.is_file():
        raise ProfileError(f"{path} is missing")
    lines = path.read_text().splitlines()
    if not lines or tuple(lines[0].split("\t")) != PRESENCE_HEADER:
        raise ProfileError(f"{path} does not start with presence.tsv's header")
    genomes = set()
    for number, line in enumerate(lines[1:], start=2):
        cells = line.split("\t")
        if len(cells) != len(PRESENCE_HEADER):
            raise ProfileError(f"{path} line {number}: {len(cells)} fields")
        # A file copied from another sample would put its genomes in this one.
        if cells[0] != sample:
            raise ProfileError(f"{path} line {number} is for {cells[0]}")
        genomes.add(cells[1])
    return genomes


def plan(groups: list[Group], presence: dict[str, Path]) -> list[dict[str, str]]:
    """One row per (group, sample) to compare, in the database's group order."""
    by_reference: dict[str, Group] = {}
    for group in groups:
        # Two groups on one reference would give each sample both, silently.
        if group.reference in by_reference:
            raise TableError(
                f"species_groups.tsv: groups {by_reference[group.reference].group_id}"
                f" and {group.group_id} both have the reference {group.reference}"
            )
        by_reference[group.reference] = group
    found = {sample: present_genomes(path, sample) for sample, path in presence.items()}
    return [
        {
            "group_id": group.group_id,
            "species": group.species,
            "reference": group.reference,
            "has_store": str(group.has_store),
            "sample": sample,
        }
        for group in groups
        for sample in sorted(found)
        if group.reference in found[sample]
    ]


def write_plan(groups: list[Group], presence: dict[str, Path], out: Path) -> None:
    """plan.tsv, written under a temporary name and renamed when complete."""
    rows = plan(groups, presence)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".tmp")
    lines = ["\t".join(PLAN_COLUMNS)]
    lines += ["\t".join(row[name] for name in PLAN_COLUMNS) for row in rows]
    tmp.write_text("\n".join(lines) + "\n")
    os.replace(tmp, out)
