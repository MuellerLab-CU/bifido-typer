"""tables/species_groups.tsv: one row per reference species."""

import re
from dataclasses import dataclass
from pathlib import Path

from bifido_typer.database.tsv import read_tsv
from bifido_typer.errors import TableError

_COLUMNS = (
    "group_id",
    "reference",
    "ref_species",
    "n_members",
    "has_store",
    "member_samples",
)
_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")


@dataclass(frozen=True)
class Group:
    group_id: str
    # The genome the group's members were mapped to. A sample joins the group
    # when its presence.tsv lists this genome.
    reference: str
    species: str
    n_members: int
    has_store: bool
    member_samples: tuple[str, ...]


def read_groups(path: Path) -> list[Group]:
    rows = read_tsv(path, _COLUMNS)
    if not rows:
        raise TableError(f"{path.name} has no rows")
    groups = []
    for row in rows:
        where = f"{path.name} group {row['group_id']!r}"
        # It becomes a folder name, so it must not be able to leave stores/.
        if not _ID.fullmatch(row["group_id"]):
            raise TableError(f"{where}: not a valid group id")
        # Anything that was not "true" used to read as false, which would send a
        # group with a store down the storeless path.
        if row["has_store"] not in ("True", "False"):
            raise TableError(f"{where}: has_store is {row['has_store']!r}")
        if not _ID.fullmatch(row["reference"]):
            raise TableError(f"{where}: reference is {row['reference']!r}")
        if not re.fullmatch(r"[0-9]+", row["n_members"]):
            raise TableError(f"{where}: n_members is {row['n_members']!r}")
        groups.append(
            Group(
                group_id=row["group_id"],
                reference=row["reference"],
                species=row["ref_species"],
                n_members=int(row["n_members"]),
                has_store=row["has_store"] == "True",
                member_samples=tuple(m for m in row["member_samples"].split(";") if m),
            )
        )
    return groups
