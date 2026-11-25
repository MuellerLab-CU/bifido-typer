"""A strict reader for the database's tab-separated files."""

from collections.abc import Sequence
from pathlib import Path

from bifido_typer.errors import TableError


def read_tsv(path: Path, required: Sequence[str]) -> list[dict[str, str]]:
    """Rows as {column: value}. Every value is text; nothing is converted.

    csv.DictReader is not used because it accepts what this refuses: given spaces
    for tabs it returns one long key with the value None and raises nothing. Nor
    is pandas, which turns "001" into 1 and an empty or "NA" cell into NaN.
    """
    try:
        text = path.read_text(encoding="utf-8")
    except FileNotFoundError:
        raise TableError(f"{path.name} is missing") from None
    except (OSError, UnicodeDecodeError) as exc:
        raise TableError(f"{path.name} cannot be read: {exc}") from None

    # Not str.splitlines(): it also breaks on characters that may occur in a cell.
    lines = [line.removesuffix("\r") for line in text.split("\n")]
    if not lines[0]:
        raise TableError(f"{path.name} has no header")
    header = lines[0].split("\t")
    if len(set(header)) != len(header):
        raise TableError(f"{path.name} has a repeated column name")
    missing = [column for column in required if column not in header]
    if missing:
        raise TableError(f"{path.name} lacks column(s): {', '.join(missing)}")

    rows = []
    for number, line in enumerate(lines[1:], start=2):
        if not line:
            continue
        values = line.split("\t")
        where = f"{path.name} line {number}"
        if len(values) != len(header):
            raise TableError(
                f"{where}: {len(values)} tab-separated fields, expected {len(header)}"
            )
        # csv readers, the pilot's among them, treat a leading quote as the start
        # of a quoted cell and this one does not. Refuse what they would disagree
        # on rather than read it differently.
        if any(value.startswith('"') for value in values):
            raise TableError(f"{where}: a cell starts with a double quote")
        rows.append(dict(zip(header, values, strict=True)))
    return rows
