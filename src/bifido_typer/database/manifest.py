"""manifest.tsv: what the database says about itself."""

import re
from dataclasses import dataclass
from pathlib import Path

from bifido_typer.database.tsv import read_tsv
from bifido_typer.errors import ManifestError, TableError

_KEY = re.compile(r"[A-Za-z0-9_]+")


@dataclass(frozen=True)
class Contract:
    """The settings frozen into every store when it was built."""

    min_cov: int
    ani_method: str
    calculate: str
    compare_kernel: str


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
