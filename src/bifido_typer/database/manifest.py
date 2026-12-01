"""manifest.tsv: what the database says about itself."""

import json
import re
from dataclasses import dataclass, fields
from pathlib import Path

from bifido_typer.database.tsv import read_tsv
from bifido_typer.errors import ManifestError, TableError

_KEY = re.compile(r"[A-Za-z0-9_]+")
# Plain decimals only: float() would also take "nan", "inf" and "1e-3".
_DECIMAL = re.compile(r"[0-9]+(\.[0-9]+)?")
# zipstrain 2.0.0's `profile --read-inclusion` choices.
READ_INCLUSIONS = ("proper-pairs", "paired", "all-mapped")


@dataclass(frozen=True)
class Contract:
    """The settings frozen into every store when it was built."""

    min_cov: int
    ani_method: str
    calculate: str
    compare_kernel: str


@dataclass(frozen=True)
class Presence:
    """zipstrain's present/absent thresholds the database was built with.

    A query's presence call must use the same ones. zipstrain 2.0.0's defaults
    happen to equal v1.0.2's values, which is why a default here would look right
    until either side changed.
    """

    ber: float
    fug: float
    min_cov_use_fug: float
    min_coverage: float


@dataclass(frozen=True)
class ProfileFilters:
    """Which reads, bases and alleles counted when the database was profiled.

    A query must be profiled with the same values, or its alleles differ and so
    does popANI. zipstrain records them in every profile but compares only the
    four profile hashes, so checking them is ours.
    """

    min_mapq: int
    min_baseq: int
    min_read_ani: float
    min_freq: float
    read_inclusion: str


def read_manifest(path: Path) -> dict[str, str]:
    try:
        rows = read_tsv(path, ["key", "value"])
    except TableError as exc:
        raise ManifestError(str(exc)) from None
    manifest: dict[str, str] = {}
    for row in rows:
        key, value = row["key"], row["value"]
        if not _KEY.fullmatch(key):
            raise ManifestError(f"{path.name}: {key!r} is not a valid key")
        # A plain dict would keep the last value and hide the first. v1.0 was
        # built with n_genomes twice, 819 and 808, and only 808 was ever seen.
        if key in manifest:
            raise ManifestError(f"{path.name}: key {key} appears twice")
        if value != value.strip():
            raise ManifestError(f"{path.name}: {key} has surrounding spaces")
        manifest[key] = value
    return manifest


def contract(manifest: dict[str, str]) -> Contract:
    """The store settings. Absence is an error: there are no defaults.

    The pilot warned and fell back to defaults here. A wrong default is a
    plausible wrong popANI, so this refuses instead.
    """
    keys = ("store_min_cov", "store_ani_method", "store_calculate")
    keys += ("store_compare_kernel",)
    missing = [key for key in keys if not manifest.get(key)]
    if missing:
        raise ManifestError(f"manifest.tsv lacks {', '.join(missing)}")
    if not re.fullmatch(r"[0-9]+", manifest["store_min_cov"]):
        raise ManifestError("manifest.tsv: store_min_cov is not a whole number")
    return Contract(
        min_cov=int(manifest["store_min_cov"]),
        ani_method=manifest["store_ani_method"],
        calculate=manifest["store_calculate"],
        compare_kernel=manifest["store_compare_kernel"],
    )


def presence(manifest: dict[str, str]) -> Presence:
    """The presence thresholds. Absence is an error: there are no defaults."""
    keys = [f"presence_{field.name}" for field in fields(Presence)]
    missing = [key for key in keys if not manifest.get(key)]
    if missing:
        raise ManifestError(f"manifest.tsv lacks {', '.join(missing)}")
    for key in keys:
        if not _DECIMAL.fullmatch(manifest[key]):
            raise ManifestError(
                f"manifest.tsv: {key} is {manifest[key]!r}, not a number"
            )
    return Presence(*(float(manifest[key]) for key in keys))


def profile_filters(manifest: dict[str, str]) -> ProfileFilters:
    """The profile filters, exactly the five zipstrain 2.0.0 records, or an error."""
    text = manifest.get("profile_filters")
    if not text:
        raise ManifestError("manifest.tsv lacks profile_filters")
    try:
        found = json.loads(text)
    except json.JSONDecodeError:
        raise ManifestError("manifest.tsv: profile_filters is not JSON") from None
    if not isinstance(found, dict):
        raise ManifestError("manifest.tsv: profile_filters is not a JSON object")
    names = [field.name for field in fields(ProfileFilters)]
    # An unknown name means a zipstrain that filters differently, not one to ignore.
    if sorted(found) != sorted(names):
        raise ManifestError(
            f"manifest.tsv: profile_filters has {', '.join(sorted(found))}; "
            f"expected exactly {', '.join(sorted(names))}"
        )
    for name in ("min_mapq", "min_baseq"):
        value = found[name]
        # bool is an int in Python; true is not a quality score.
        if not isinstance(value, int) or isinstance(value, bool) or value < 0:
            raise ManifestError(
                f"manifest.tsv: profile_filters {name} is {value!r}, not a whole number"
            )
    for name in ("min_read_ani", "min_freq"):
        value = found[name]
        ok = isinstance(value, int | float) and not isinstance(value, bool)
        if not ok or not 0 <= value <= 1:
            raise ManifestError(
                f"manifest.tsv: profile_filters {name} is {value!r}, "
                f"not a fraction from 0 to 1"
            )
    if found["read_inclusion"] not in READ_INCLUSIONS:
        raise ManifestError(
            f"manifest.tsv: profile_filters read_inclusion is "
            f"{found['read_inclusion']!r}; expected one of {', '.join(READ_INCLUSIONS)}"
        )
    return ProfileFilters(**{name: found[name] for name in names})
