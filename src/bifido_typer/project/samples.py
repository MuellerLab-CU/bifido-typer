"""One sample: which files, and whether they can be used together."""

import re
from collections.abc import Callable, Iterable
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

from bifido_typer.project.reads import (
    PHRED33,
    UNKNOWN,
    FirstReads,
    compare_mates,
    first_reads,
)

PAIRED, SINGLE = "paired", "single"
READ_TYPES = (PAIRED, SINGLE)

# The sample name becomes part of every output path, so it is checked, never
# changed: the name in the sheet is the name in the paths.
SAMPLE_ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")

# Reading the start of a file is quick here; on a shared cluster disk it was
# measured at about 0.1 s per file under load, so files are read side by side.
READERS = 16

# config.yaml's quality_encoding. It decides only for files whose qualities
# cannot be told apart, such as simulated reads with one constant quality; clear
# evidence of phred+64 is refused whatever it says. bowtie2 is given it as
# --phred33. phred+64 is not offered: the pilot never mapped such files, and
# they convert to phred+33 with common tools.
QUALITY_SETTINGS = {"phred33": PHRED33}
DEFAULT_QUALITY = "phred33"

Progress = Callable[[int, int], None]


@dataclass(frozen=True)
class Sample:
    sample: str
    read_type: str
    fastq_1: tuple[Path, ...]  # one file per lane or part, in order
    fastq_2: tuple[Path, ...] = ()  # paired: the mates, in the same order
    fastq_unpaired: Path | None = None  # singletons: listed, not mapped

    def files(self) -> list[Path]:
        unpaired = [self.fastq_unpaired] if self.fastq_unpaired else []
        return [*self.fastq_1, *self.fastq_2, *unpaired]


def bad_sample_id(name: str) -> str | None:
    # fullmatch: "$" in a pattern also matches before a final newline.
    if not SAMPLE_ID.fullmatch(name):
        return (
            f"sample name {name!r} is not allowed: start with a letter or digit, "
            f"then only letters, digits, '.', '_' and '-'"
        )
    return None


def bad_path(path: Path) -> str | None:
    text = str(path)
    if not path.is_absolute():
        return f"{text} is not an absolute path"
    # bowtie2 splits a comma into two files; tabs and newlines break the sheet.
    if any(c in text for c in ",\t\n\r"):
        return f"{text!r} contains a comma, tab or line break"
    return None


def read_all(
    paths: Iterable[Path], progress: Progress | None = None
) -> dict[Path, FirstReads]:
    paths = sorted(set(paths))
    found: dict[Path, FirstReads] = {}
    with ThreadPoolExecutor(READERS) as pool:
        for path, result in zip(paths, pool.map(first_reads, paths), strict=True):
            found[path] = result
            if progress:
                progress(len(found), len(paths))
    return found


def assumed_encoding(quality: str) -> str:
    try:
        return QUALITY_SETTINGS[quality]
    except KeyError:
        allowed = ", ".join(QUALITY_SETTINGS)
        raise ValueError(
            f"quality_encoding is {quality!r}; allowed: {allowed}"
        ) from None


def quality_was_assumed(sample: Sample, reads: dict[Path, FirstReads]) -> bool:
    """True if the configured encoding, not the reads, decided for this sample."""
    return any(reads[path].encoding == UNKNOWN for path in sample.files())


def problems(
    sample: Sample, reads: dict[Path, FirstReads], quality: str = DEFAULT_QUALITY
) -> list[str]:
    """Why the files of one sample cannot be used as written; empty if they can."""
    assumed = assumed_encoding(quality)
    by_problem: dict[str, list[str]] = {}
    for path in sample.files():
        result = reads[path]
        problem = result.problem
        found = assumed if result.encoding == UNKNOWN else result.encoding
        if not problem and found != PHRED33:
            problem = (
                f"has quality encoding {result.encoding}; only phred+33 is "
                f"accepted (convert older files first)"
            )
        if problem:
            by_problem.setdefault(problem, []).append(path.name)
    # One line per problem, naming every file that has it.
    found = [
        f"{files[0]} {problem}" if len(files) == 1 else f"{', '.join(files)}: {problem}"
        for problem, files in by_problem.items()
    ]
    if found or sample.read_type == SINGLE:
        return found
    for one, two in zip(sample.fastq_1, sample.fastq_2, strict=True):
        why = compare_mates(reads[one], reads[two])
        if why:
            found.append(f"{one.name} and {two.name} are not mates: {why}")
    return found
