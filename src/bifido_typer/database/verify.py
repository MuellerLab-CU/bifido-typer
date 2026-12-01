"""Can this copy of a database be used, and is it all there?

Deliberately basic. Whether the contents are right is proved once, by the pipeline
that builds the database, and the sha256 of the download shows that this is what it
built. What that cannot show is whether this version of bifido-typer can use it, and
whether files have gone missing since.
"""

import csv
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

from bifido_typer import ZIPSTRAIN_PIN
from bifido_typer.database.groups import Group, read_groups
from bifido_typer.database.layout import (
    INDEX_SUFFIXES,
    LARGE_INDEX_SUFFIXES,
    STORE_FILES,
    WITHIN_GROUP,
    Layout,
    open_layout,
)
from bifido_typer.database.manifest import contract, read_manifest
from bifido_typer.database.registry import load_registry, supported
from bifido_typer.errors import ManifestError, TableError

CHECKS = ("manifest", "files")

# Every manifest from 1.0.2 on names its version (the database pipeline requires
# it), and none before did. So a manifest without one is from a deprecated
# database. Its own zipstrain_version is not quoted: v1.0.1's says 1.3.0, and it
# was built with 1.2.0.
FIRST_VERSIONED = "1.0.2"

TABLES = ("typing_genome_meta.tsv", "double_mapping_report.tsv")
ASSETS = (
    "genomes_bed_file.bed",
    "genome_lengths.parquet",
    "null_model.parquet",
    "profiling_contract.json",
)


@dataclass(frozen=True)
class Problem:
    check: str
    message: str


def verify(root: Path) -> list[Problem]:
    """Every problem found; an empty list means both checks passed."""
    layout = open_layout(root)
    problems = [Problem("manifest", message) for message in _manifest(layout)]
    problems += [Problem("files", message) for message in _files(layout)]
    return problems


def _manifest(layout: Layout) -> Iterator[str]:
    """A database this version cannot use, or one whose settings are unknown."""
    try:
        manifest = read_manifest(layout.manifest)
    except ManifestError as exc:
        yield str(exc)
        return
    try:
        contract(manifest)
    except ManifestError as exc:
        yield str(exc)
    if "version" not in manifest:
        yield (
            f"manifest.tsv names no version: this database predates "
            f"{FIRST_VERSIONED} and is deprecated; {supported(load_registry())}. "
            f"Get it with: bifido-typer db get bifido"
        )
        return
    built_with = manifest.get("zipstrain_version")
    if not built_with:
        yield "manifest.tsv lacks zipstrain_version"
    elif built_with != ZIPSTRAIN_PIN:
        yield (
            f"built with zipstrain {built_with}; this version of bifido-typer "
            f"needs {ZIPSTRAIN_PIN}"
        )


def _files(layout: Layout) -> Iterator[str]:
    """Anything the typer reads that is missing or empty."""
    yield from _absent(layout, [layout.tables / name for name in TABLES])
    yield from _absent(layout, [layout.assets / name for name in ASSETS])
    yield from _reference(layout)
    try:
        groups = read_groups(layout.tables / "species_groups.tsv")
    except TableError as exc:
        yield str(exc)
        return
    for group in groups:
        if group.has_store:
            folder = layout.store(group.group_id)
            names = (*STORE_FILES, WITHIN_GROUP)
            yield from _absent(layout, [folder / name for name in names])
    yield from _profiles(layout, [group for group in groups if not group.has_store])


def _absent(layout: Layout, paths: list[Path]) -> Iterator[str]:
    for path in paths:
        if not path.is_file():
            yield f"{path.relative_to(layout.root)} is missing"
        elif path.stat().st_size == 0:
            yield f"{path.relative_to(layout.root)} is empty"


def _reference(layout: Layout) -> Iterator[str]:
    scaffolds = sorted(layout.reference.glob("*.stb"))
    if not scaffolds:
        yield "reference/ has no .stb"
    yield from _absent(layout, scaffolds)
    try:
        named = read_manifest(layout.manifest).get("reference_fasta")
    except ManifestError:
        named = None
    if not named:
        yield "the FASTA and its index were not checked: manifest.tsv gives no name"
        return
    # Only the name counts, as in the pilot: the folder is always reference/.
    fasta = layout.reference / Path(named).name
    yield from _absent(layout, [fasta, fasta.with_name(fasta.name + ".fai")])
    # bowtie2 writes one set of suffixes or, for a large index, the other. -x takes
    # a name that need not exist as a file, so bowtie2 itself would fail late.
    large = fasta.with_name(fasta.name + LARGE_INDEX_SUFFIXES[0]).exists()
    suffixes = LARGE_INDEX_SUFFIXES if large else INDEX_SUFFIXES
    yield from _absent(layout, [fasta.with_name(fasta.name + s) for s in suffixes])


def _profiles(layout: Layout, storeless: list[Group]) -> Iterator[str]:
    """A group without a store is typed from its members' shipped profiles."""
    if not storeless:
        return
    try:
        with layout.profiles_csv.open(newline="", encoding="utf-8") as handle:
            rows = list(csv.DictReader(handle))
        found = {row["profile_name"]: row["profile_location"] for row in rows}
    except FileNotFoundError:
        yield "profiles.csv is missing"
        return
    except (KeyError, ValueError, csv.Error) as exc:
        yield f"profiles.csv cannot be read: {exc}"
        return
    for group in storeless:
        for sample in group.member_samples:
            if not found.get(sample):
                yield f"group {group.group_id}: profiles.csv does not list {sample}"
                continue
            path = layout.root / found[sample]
            if not path.is_file() or path.stat().st_size == 0:
                yield f"group {group.group_id}: {found[sample]} is missing or empty"
