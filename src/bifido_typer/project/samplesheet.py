"""config/samples.tsv: written by init, or the user's own, read the same way."""

import os
from pathlib import Path

from bifido_typer import __version__
from bifido_typer.errors import SampleSheetError
from bifido_typer.project.fastq import Scan
from bifido_typer.project.samples import (
    DEFAULT_QUALITY,
    PAIRED,
    READ_TYPES,
    SINGLE,
    Progress,
    Sample,
    bad_path,
    bad_sample_id,
    problems,
    read_all,
)

COLUMNS = ("sample", "read_type", "fastq_1", "fastq_2", "fastq_unpaired")


# ------------------------------------------------------------------------ write


def _cells(sample: Sample) -> list[str]:
    unpaired = str(sample.fastq_unpaired) if sample.fastq_unpaired else ""
    return [
        sample.sample,
        sample.read_type,
        ",".join(map(str, sample.fastq_1)),
        ",".join(map(str, sample.fastq_2)),
        unpaired,
    ]


def _safe(text: str) -> str:
    """Text for a comment line. A line break in a file name would end the comment
    and turn the rest of the name into a row that is read."""
    return text.replace("\n", "\\n").replace("\r", "\\r")


def render(scan: Scan) -> str:
    lines = [
        f"# bifido-typer {__version__}: from {_safe(str(scan.folder))}, "
        f"--read-type {scan.read_type}",
        f"# {len(scan.samples)} sample(s); {len(scan.excluded)} not included, "
        f"shown commented out with the reason: fix the line and remove the #",
        *(
            [quality_note(scan.quality, scan.quality_assumed)]
            if scan.quality_assumed
            else []
        ),
        "\t".join(COLUMNS),
        *("\t".join(_cells(sample)) for sample in scan.samples),
    ]
    for excluded in scan.excluded:
        lines += [
            "",
            f"# NOT INCLUDED: {_safe(excluded.reason)}",
            "#" + "\t".join(_safe(cell) for cell in _cells(excluded.draft)),
        ]
    return "\n".join(lines) + "\n"


def quality_note(quality: str, samples: tuple[str, ...]) -> str:
    """Not silent: a default that decided is named, with what it decided for."""
    return (
        f"# note: quality encoding could not be told for {len(samples)} sample(s); "
        f"used {quality}, as set in config.yaml: {', '.join(samples)}"
    )


def write_samplesheet(path: Path, scan: Scan) -> None:
    """Written whole or not at all: a sheet cut short would lose samples quietly."""
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(render(scan), encoding="utf-8")
    os.replace(temporary, path)


# ------------------------------------------------------------------------- read


def _paths(text: str, where: str, column: str, errors: list[str]) -> tuple[Path, ...]:
    if not text:
        return ()
    parts = text.split(",")
    if any(not part for part in parts):
        errors.append(f"{where}: {column} has an empty entry in its list")
        return ()
    paths = tuple(Path(part) for part in parts)
    for path in paths:
        why = bad_path(path)
        if why:
            errors.append(f"{where}: {why}")
        elif not path.is_file():
            errors.append(f"{where}: {path} does not exist")
    return paths


def _row(cells: dict[str, str], where: str, errors: list[str]) -> Sample | None:
    before = len(errors)
    name, read_type = cells["sample"], cells["read_type"]
    why = bad_sample_id(name)
    if why:
        errors.append(f"{where}: {why}")
    if read_type not in READ_TYPES:
        errors.append(f"{where}: read_type is {read_type!r}, not paired or single")
    one = _paths(cells["fastq_1"], where, "fastq_1", errors)
    two = _paths(cells["fastq_2"], where, "fastq_2", errors)
    unpaired = _paths(cells["fastq_unpaired"], where, "fastq_unpaired", errors)
    if not cells["fastq_1"]:
        errors.append(f"{where}: fastq_1 is empty")
    if read_type == PAIRED:
        if not cells["fastq_2"]:
            # The failure that matters: an R2 missing, and R1 mapped as single-end.
            errors.append(f"{where}: paired, but fastq_2 is empty")
        elif len(one) != len(two) and one and two:
            errors.append(
                f"{where}: {len(one)} file(s) in fastq_1 but {len(two)} in fastq_2"
            )
    if read_type == SINGLE and (cells["fastq_2"] or cells["fastq_unpaired"]):
        errors.append(f"{where}: single, so fastq_2 and fastq_unpaired must be empty")
    if len(unpaired) > 1:
        errors.append(f"{where}: fastq_unpaired takes one file")
    if len(errors) > before:
        return None
    return Sample(name, read_type, one, two, unpaired[0] if unpaired else None)


def read_samplesheet(
    path: Path,
    check_reads: bool = True,
    progress: Progress | None = None,
    quality: str = DEFAULT_QUALITY,
) -> list[Sample]:
    """Every sample in a sheet, or SampleSheetError listing every problem.

    Values stay text: "001" is not 1, and "NA" is not missing. Only lines that
    start with # are comments; a # inside a path is part of the path.
    """
    try:
        text = path.read_text(encoding="utf-8")
    except FileNotFoundError:
        raise SampleSheetError(f"{path} does not exist") from None
    except (OSError, UnicodeDecodeError) as exc:
        raise SampleSheetError(f"{path} cannot be read: {exc}") from None

    errors: list[str] = []
    header: list[str] | None = None
    rows: list[tuple[str, Sample]] = []
    for number, line in enumerate(text.split("\n"), start=1):
        line = line.removesuffix("\r")
        if not line.strip() or line.startswith("#"):
            continue
        cells = line.split("\t")
        where = f"line {number}"
        if header is None:
            header = cells
            missing = [c for c in COLUMNS if c not in header]
            if missing or len(set(header)) != len(header):
                raise SampleSheetError(
                    f"{path.name}: the header must name the columns "
                    f"{', '.join(COLUMNS)}, each once"
                )
            continue
        if len(cells) != len(header):
            errors.append(
                f"{where}: {len(cells)} tab-separated fields, expected {len(header)}"
            )
            continue
        # Spreadsheets quote some values; this reader does not unquote them.
        if any(cell.startswith('"') for cell in cells):
            errors.append(f"{where}: a value starts with a double quote")
            continue
        # Extra columns, such as the user's own notes, are kept out of the way.
        sample = _row(dict(zip(header, cells, strict=True)), where, errors)
        if sample:
            rows.append((where, sample))
    if header is None:
        raise SampleSheetError(f"{path.name} has no header")
    if not rows and not errors:
        raise SampleSheetError(f"{path.name} lists no samples")

    errors += _across_rows(rows)
    if check_reads and not errors:
        reads = read_all([p for _, s in rows for p in s.files()], progress)
        for where, sample in rows:
            found = problems(sample, reads, quality)
            errors += [f"{where}: {why}" for why in found]
    if errors:
        listed = "\n".join(f"  {error}" for error in errors)
        raise SampleSheetError(f"{path.name} has {len(errors)} problem(s):\n{listed}")
    return [sample for _, sample in rows]


def _across_rows(rows: list[tuple[str, Sample]]) -> list[str]:
    errors = []
    seen: dict[str, str] = {}
    used: dict[Path, str] = {}
    for where, sample in rows:
        # Two names one Mac cannot tell apart would share their output files.
        folded = sample.sample.lower()
        if folded in seen:
            errors.append(
                f"{where}: sample {sample.sample!r} is already on {seen[folded]} "
                f"(names are compared ignoring case)"
            )
        seen.setdefault(folded, where)
        for file in sample.files():
            if file in used:
                errors.append(f"{where}: {file} is already used on {used[file]}")
            used.setdefault(file, where)
    return errors
