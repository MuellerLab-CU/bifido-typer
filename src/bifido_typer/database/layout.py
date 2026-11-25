"""Where each file of a database is."""

from dataclasses import dataclass
from pathlib import Path

from bifido_typer.errors import DatabaseError

STORE_FILES = ("matrix_db.h5", "matrix_compare.duckdb", "reference_cleaned.stb")
# Read by the report, for how a sample's identical hits relate to each other.
# Without it clusters come out too small.
WITHIN_GROUP = "within_group.parquet"

_INDEX_PARTS = ("1", "2", "3", "4", "rev.1", "rev.2")
INDEX_SUFFIXES = tuple(f".{part}.bt2" for part in _INDEX_PARTS)
LARGE_INDEX_SUFFIXES = tuple(f".{part}.bt2l" for part in _INDEX_PARTS)


@dataclass(frozen=True)
class Layout:
    root: Path

    @property
    def manifest(self) -> Path:
        return self.root / "manifest.tsv"

    @property
    def reference(self) -> Path:
        return self.root / "reference"

    @property
    def assets(self) -> Path:
        return self.root / "assets"

    @property
    def tables(self) -> Path:
        return self.root / "tables"

    @property
    def stores(self) -> Path:
        return self.root / "stores"

    @property
    def profiles_csv(self) -> Path:
        return self.root / "profiles.csv"

    def store(self, group_id: str) -> Path:
        return self.stores / group_id


def open_layout(root: Path) -> Layout:
    """The layout of a database, or a hint about which folder was meant."""
    root = Path(root).expanduser().resolve()
    if not root.is_dir():
        raise DatabaseError(f"{root} is not a folder")
    if (root / "manifest.tsv").is_file():
        return Layout(root)
    below = sorted(p.parent for p in root.glob("*/manifest.tsv"))
    hint = f"; did you mean {below[0]}?" if len(below) == 1 else ""
    raise DatabaseError(f"no manifest.tsv in {root}{hint}")
