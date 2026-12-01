"""A summary of a database, for a person."""

from dataclasses import dataclass
from pathlib import Path

from bifido_typer.database.groups import Group, read_groups
from bifido_typer.database.layout import STORE_FILES, open_layout
from bifido_typer.database.manifest import (
    Contract,
    Presence,
    ProfileFilters,
    contract,
    presence,
    profile_filters,
    read_manifest,
)
from bifido_typer.errors import DatabaseError


@dataclass(frozen=True)
class StoreSize:
    group: Group
    bytes: int    # what stage 2 copies: the number chunk_size depends on


@dataclass(frozen=True)
class DatabaseInfo:
    root: Path
    version: str | None
    manifest: dict[str, str]
    contract: Contract
    presence: Presence
    profile_filters: ProfileFilters
    groups: list[Group]
    stores: list[StoreSize]    # largest first


def describe(root: Path) -> DatabaseInfo:
    layout = open_layout(root)
    manifest = read_manifest(layout.manifest)
    settings = contract(manifest)
    calls = presence(manifest)
    filters = profile_filters(manifest)
    groups = read_groups(layout.tables / "species_groups.tsv")
    sizes = []
    for group in groups:
        if not group.has_store:
            continue
        paths = [layout.store(group.group_id) / name for name in STORE_FILES]
        absent = [str(p.relative_to(layout.root)) for p in paths if not p.is_file()]
        # A size that silently left a file out would be believed.
        if absent:
            raise DatabaseError(f"{absent[0]} is missing; run `bifido-typer db verify`")
        sizes.append(StoreSize(group, sum(p.stat().st_size for p in paths)))
    return DatabaseInfo(
        root=layout.root,
        version=manifest.get("version"),
        manifest=manifest,
        contract=settings,
        presence=calls,
        profile_filters=filters,
        groups=groups,
        stores=sorted(sizes, key=lambda s: (-s.bytes, s.group.group_id)),
    )
