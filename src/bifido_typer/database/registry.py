"""Which databases exist, where each is downloaded from, and its checksum.

The registry is data/databases.tsv, shipped inside the package so that `db get`
works from a plain `pip install`. A new database build is a new row. A deprecated
database's row is removed, so that it can never be installed, and its version is
listed in DEPRECATED, so that asking for it says why. Zenodo keeps its files.
"""

import re
from dataclasses import dataclass, fields
from importlib import resources
from pathlib import Path
from urllib.parse import urlsplit

from bifido_typer import ZIPSTRAIN_PIN
from bifido_typer.errors import RegistryError, UnknownDatabaseError

_VERSION = re.compile(r"(0|[1-9][0-9]*)(\.(0|[1-9][0-9]*))*")
_SHA256 = re.compile(r"[0-9a-f]{64}")

# Published, then withdrawn: 1.0.0 had a malformed manifest, and both were built
# with zipstrain 1.x, which 2.0 cannot read. Written in full, as the message names
# them; a request is matched as numbers, so "1.0" finds 1.0.0.
DEPRECATED = {"bifido": ("1.0.0", "1.0.1")}


@dataclass(frozen=True)
class Entry:
    """One downloadable database. Fields are the registry's columns, in order."""

    name: str
    version: str
    url: str
    sha256: str
    zipstrain_version: str
    doi: str


_COLUMNS = [f.name for f in fields(Entry)]


def _version_key(text: str) -> tuple[int, ...]:
    """Compare as numbers: as text, "1.9" sorts above "1.10"."""
    parts = [int(p) for p in text.split(".")]
    # 1.0 and 1.0.0 are the same version, so they must compare equal.
    while len(parts) > 1 and parts[-1] == 0:
        parts.pop()
    return tuple(parts)


def _check(entry: Entry, where: str) -> None:
    for column in _COLUMNS:
        value = getattr(entry, column)
        if not value:
            raise RegistryError(f"{where}: {column} is empty")
        if value != value.strip():
            raise RegistryError(f"{where}: {column} has surrounding spaces")
    # fullmatch, not match with "$": "$" also matches before a trailing newline.
    if not _VERSION.fullmatch(entry.version):
        raise RegistryError(f"{where}: {entry.version!r} is not a version like 1.0.1")
    if not _SHA256.fullmatch(entry.sha256):
        raise RegistryError(f"{where}: sha256 is not 64 lowercase hex digits")
    url = urlsplit(entry.url)
    if url.scheme != "https" or not url.hostname:
        raise RegistryError(f"{where}: url must start with https://")
    # Zenodo purges its sandbox, so such a url works until it silently does not.
    if url.hostname == "sandbox.zenodo.org":
        raise RegistryError(f"{where}: url points at the Zenodo sandbox")


def load_registry(path: Path | None = None) -> list[Entry]:
    """Read and validate a registry; the packaged one if no path is given."""
    if path is None:
        source = resources.files("bifido_typer") / "data" / "databases.tsv"
        label = "databases.tsv"
    else:
        source, label = path, str(path)
    lines = source.read_text(encoding="utf-8").splitlines()

    if not lines or lines[0].split("\t") != _COLUMNS:
        raise RegistryError(f"{label}: the header must be exactly {_COLUMNS}")

    entries: list[Entry] = []
    seen: set[tuple[str, tuple[int, ...]]] = set()
    for number, line in enumerate(lines[1:], start=2):
        if not line.strip():
            continue
        where = f"{label} line {number}"
        # Counted strictly because csv.DictReader is not: given spaces for tabs it
        # returns one long key with the value None and raises nothing. Three rows
        # of the v1.0 database manifest were lost exactly that way.
        values = line.split("\t")
        if len(values) != len(_COLUMNS):
            raise RegistryError(
                f"{where}: {len(values)} tab-separated fields, "
                f"expected {len(_COLUMNS)}"
            )
        entry = Entry(*values)
        _check(entry, where)
        key = (entry.name, _version_key(entry.version))
        if key in seen:
            raise RegistryError(
                f"{where}: {entry.name} {entry.version} is listed twice"
            )
        seen.add(key)
        entries.append(entry)

    if not entries:
        raise RegistryError(f"{label}: lists no databases")
    return entries


def supported(entries: list[Entry]) -> str:
    """What to use instead, read from the registry so that it never goes stale."""
    ordered = sorted(entries, key=lambda e: (e.name, _version_key(e.version)))
    listed = ", ".join(f"{e.name} {e.version}" for e in ordered)
    verb = "is" if len(ordered) == 1 else "are"
    return f"only {listed} {verb} supported now, with zipstrain {ZIPSTRAIN_PIN}"


def resolve(entries: list[Entry], name: str, version: str | None = None) -> Entry:
    """The entry for a name: the highest version, or exactly the one asked for."""
    named = [e for e in entries if e.name == name]
    if not named:
        available = ", ".join(sorted({e.name for e in entries}))
        raise UnknownDatabaseError(
            f"no database called {name!r}; available: {available}"
        )
    if version is None:
        return max(named, key=lambda e: _version_key(e.version))
    for entry in named:
        # Compared as text: asking for "1.0" must not quietly return "1.0.0".
        if entry.version == version:
            return entry
    if _VERSION.fullmatch(version):
        for gone in DEPRECATED.get(name, ()):
            if _version_key(version) == _version_key(gone):
                raise UnknownDatabaseError(
                    f"{name} {gone} is deprecated; {supported(named)}"
                )
    ordered = sorted(named, key=lambda e: _version_key(e.version))
    available = ", ".join(e.version for e in ordered)
    raise UnknownDatabaseError(
        f"no version {version!r} of {name!r}; available: {available}"
    )
