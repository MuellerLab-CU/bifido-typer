"""Find FASTQ files in a folder and work out which belong together.

Nothing is guessed. A file that is not understood, or a group of files that cannot
be proved to belong together, is excluded with the reason and shown commented out
in the sample sheet: never silently left out, and never used as if it were fine.
The failure that matters is an R2 treated as single-end, which gives a plausible
popANI from half the reads.
"""

import os
import re
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from bifido_typer.project.reads import compare_mates
from bifido_typer.project.samples import (
    DEFAULT_QUALITY,
    PAIRED,
    READ_TYPES,
    SINGLE,
    Progress,
    Sample,
    assumed_encoding,
    bad_path,
    bad_sample_id,
    problems,
    quality_was_assumed,
    read_all,
)

EXTENSIONS = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
# Reads in a form bowtie2 is not given here.
OTHER_READS = re.compile(r"\.f(ast)?q\.(bz2|zst|xz|lz4)$", re.IGNORECASE)

_ILLUMINA = re.compile(
    r"(?P<key>.+_S\d+)(?:_L(?P<lane>\d{3}))?_R(?P<mate>[12])_(?P<part>\d{3})"
)
_INDEX = re.compile(r".+_S\d+(?:_L\d{3})?_I[12]_\d{3}")
# Anywhere in the name, as a word of its own: S_paired_R1 as well as S_R1.paired.
_TRIMMED = re.compile(
    r"(?:_val_[12]|[._-](?:un)?paired|[._-]trimmed)(?=[._-]|$)|_[12][PU]$",
    re.IGNORECASE,
)
_R_TOKEN = re.compile(r"(?P<key>.+)[._-][Rr](?P<mate>[12])")
_ENA = re.compile(r"(?P<key>.+)_(?P<mate>[12])")


@dataclass(frozen=True)
class Name:
    path: Path
    key: str  # the sample it belongs to
    mate: int | None  # 1, 2, or None for a file with no mate in its name
    position: tuple[int, int]  # (lane, part); (0, 0) when the name has none
    illumina: bool


@dataclass(frozen=True)
class Excluded:
    reason: str
    draft: Sample  # the files, laid out as a row the user can fix


@dataclass(frozen=True)
class Scan:
    folder: Path
    read_type: str
    samples: list[Sample]
    excluded: list[Excluded]
    other_files: list[Path]  # not FASTQ: counted, never in the sheet
    hidden: list[Path]
    quality: str = DEFAULT_QUALITY
    # Samples whose encoding the reads could not show, so the setting decided.
    quality_assumed: tuple[str, ...] = ()

    def fastq_files(self) -> list[Path]:
        rows = [*self.samples, *(e.draft for e in self.excluded)]
        return sorted(path for row in rows for path in row.files())


def stem(path: Path) -> str | None:
    lower = path.name.lower()
    for extension in EXTENSIONS:
        if lower.endswith(extension):
            return path.name[: -len(extension)]
    return None


def parse(path: Path) -> Name | str:
    """What a file name says, or why it is not used."""
    name = stem(path)
    assert name is not None
    if _INDEX.fullmatch(name):
        return "Illumina index read (barcodes, not sample DNA)"
    if _TRIMMED.search(name):
        # Trim Galore's _val_1 is the trimmed pair itself, not singletons, so
        # these names cannot be read safely.
        return (
            "looks like trimmer output: rename the files, or give your own sheet "
            "with --samples"
        )
    found = _ILLUMINA.fullmatch(name)
    if found:
        lane, part = int(found["lane"] or 0), int(found["part"])
        return Name(path, found["key"], int(found["mate"]), (lane, part), True)
    for pattern in (_R_TOKEN, _ENA):
        found = pattern.fullmatch(name)
        if found:
            return Name(path, found["key"], int(found["mate"]), (0, 0), False)
    return Name(path, name, None, (0, 0), False)


def _absolute(path: Path) -> Path:
    # Not resolve(): a symlink keeps the name the user gave it.
    return Path(os.path.abspath(path))


def find(folder: Path) -> tuple[list[Path], list[Path], list[Path]]:
    """FASTQ files, other files, hidden files: everything below folder."""
    fastq, other, hidden = [], [], []
    for directory, folders, files in os.walk(folder):
        here = Path(directory)
        hidden += [here / f for f in folders if f.startswith(".")]
        folders[:] = sorted(f for f in folders if not f.startswith("."))
        for file in sorted(files):
            path = _absolute(here / file)
            # macOS writes "._name" copies onto some drives; they are not reads.
            if file.startswith("."):
                hidden.append(path)
            elif stem(path) is not None or OTHER_READS.search(file):
                fastq.append(path)
            else:
                other.append(path)
    return fastq, other, hidden


def scan(
    folder: Path,
    read_type: str,
    progress: Progress | None = None,
    quality: str = DEFAULT_QUALITY,
) -> Scan:
    if read_type not in READ_TYPES:
        raise ValueError(f"read_type must be one of {READ_TYPES}")
    assumed_encoding(quality)  # an unknown setting fails before any reading
    folder = _absolute(folder)
    fastq, other, hidden = find(folder)
    excluded: list[Excluded] = []
    names: list[Name] = []
    for path in fastq:
        parsed = (
            "reads in a format not used here; give them as .fastq.gz"
            if stem(path) is None
            else parse(path)
        )
        if isinstance(parsed, str):
            draft = Sample(_draft_id(path), read_type, (path,))
            excluded.append(Excluded(parsed, draft))
        else:
            names.append(parsed)

    group = _group_paired if read_type == PAIRED else _group_single
    candidates, refused = group(names)
    excluded += refused

    reads = read_all([p for c in candidates for p in c.files()], progress)
    samples = []
    for candidate in candidates:
        why = problems(candidate, reads, quality)
        if read_type == SINGLE and not why:
            why = _looks_paired(candidate, names, reads)
        if why:
            excluded.append(Excluded("; ".join(why), candidate))
        else:
            samples.append(candidate)
    samples, more = _unique_ids(samples)
    excluded += more
    return Scan(
        folder,
        read_type,
        sorted(samples, key=lambda s: s.sample),
        sorted(excluded, key=lambda e: (e.draft.sample, e.draft.files())),
        other,
        hidden,
        quality,
        tuple(sorted(s.sample for s in samples if quality_was_assumed(s, reads))),
    )


def _draft_id(path: Path) -> str:
    return stem(path) or path.name


def _group(names: list[Name]) -> dict[str, list[Name]]:
    groups: dict[str, list[Name]] = defaultdict(list)
    for name in names:
        groups[name.key].append(name)
    return groups


def _common_problem(key: str, members: list[Name]) -> str | None:
    folders = {m.path.parent for m in members}
    if len(folders) > 1:
        listed = ", ".join(sorted(str(f) for f in folders))
        return f"the same sample name in {len(folders)} folders: {listed}"
    if len({m.illumina for m in members}) > 1:
        return "Illumina and other naming styles mixed for one sample"
    for path in (m.path for m in members):
        why = bad_path(path)
        if why:
            return why
    return bad_sample_id(key)


def _by_position(members: list[Name]) -> tuple[dict, str | None]:
    """{position: file} for one mate, or why that is not well defined."""
    placed = {}
    for member in members:
        if member.position in placed:
            return placed, "two files for the same read: " + ", ".join(
                sorted(p.name for p in (placed[member.position], member.path))
            )
        placed[member.position] = member.path
    return placed, None


def _all_files(key: str, read_type: str, members: list[Name]) -> Sample:
    """Every file of a group, as a row to fix by hand: none may go missing."""

    def ordered(mate):
        chosen = [m for m in members if m.mate == mate]
        return tuple(m.path for m in sorted(chosen, key=lambda m: (m.position, m.path)))

    loose = ordered(None)
    # A lone file beside mates is a singleton; a lone file alone is not.
    mates = ordered(1) or ordered(2)
    unpaired = loose[0] if len(loose) == 1 and read_type == PAIRED and mates else None
    rest = loose if unpaired is None else ()
    return Sample(key, read_type, ordered(1) + rest, ordered(2), unpaired)


def _group_paired(names: list[Name]) -> tuple[list[Sample], list[Excluded]]:
    samples, excluded = [], []
    for key, members in sorted(_group(names).items()):
        ones, why1 = _by_position([m for m in members if m.mate == 1])
        twos, why2 = _by_position([m for m in members if m.mate == 2])
        loose = [m.path for m in members if m.mate is None]
        why = _common_problem(key, members) or why1 or why2
        if not why and not ones and not twos:
            why = "no R1 or R2 in the name (single-end? then use --read-type single)"
        if not why and not twos:
            why = "R1 with no R2"
        if not why and not ones:
            why = "R2 with no R1"
        if not why and set(ones) != set(twos):
            # The names, not the count: L001+L002 against L001+L003 has equal
            # counts, and bowtie2 would pair the wrong lanes without a word.
            why = "R1 and R2 are not from the same lanes or parts"
        if not why and len(loose) > 1:
            why = f"{len(loose)} files without R1 or R2 in the name"
        if why:
            excluded.append(Excluded(why, _all_files(key, PAIRED, members)))
            continue
        order = sorted(ones)
        samples.append(
            Sample(
                key,
                PAIRED,
                tuple(ones[p] for p in order),
                tuple(twos[p] for p in order),
                loose[0] if loose else None,
            )
        )
    return samples, excluded


def _group_single(names: list[Name]) -> tuple[list[Sample], list[Excluded]]:
    """One sample per file, except Illumina lanes and parts, which are merged."""
    samples, excluded = [], []
    illumina = [n for n in names if n.illumina]
    for name in (n for n in names if not n.illumina):
        key = stem(name.path)
        draft = Sample(key, SINGLE, (name.path,))
        why = bad_path(name.path) or bad_sample_id(key)
        if not why and name.mate == 2:
            why = "named as read 2 of a pair: rename it, or use --read-type paired"
        if why:
            excluded.append(Excluded(why, draft))
        else:
            samples.append(draft)
    for key, members in sorted(_group(illumina).items()):
        ones, why = _by_position([m for m in members if m.mate == 1])
        why = _common_problem(key, members) or why
        if not why and any(m.mate == 2 for m in members):
            why = "has R2 files, so it is paired: use --read-type paired"
        if why:
            every = tuple(sorted(m.path for m in members))
            excluded.append(Excluded(why, Sample(key, SINGLE, every)))
        else:
            samples.append(Sample(key, SINGLE, tuple(ones[p] for p in sorted(ones))))
    return samples, excluded


def _looks_paired(sample: Sample, names: list[Name], reads) -> list[str]:
    """Single-end files that are in fact a pair would be two half samples."""
    by_path = {n.path: n for n in names}
    own = by_path.get(sample.fastq_1[0])
    if own is None or own.illumina:
        return []
    for other in names:
        if other.key == own.key and other.mate == 2 and not other.illumina:
            if other.path not in reads:
                reads |= read_all([other.path])
            if not reads[other.path].problem and not compare_mates(
                reads[own.path], reads[other.path]
            ):
                return [
                    f"{other.path.name} has the same read IDs, so these are a "
                    f"pair: use --read-type paired"
                ]
    return []


def _unique_ids(samples: list[Sample]) -> tuple[list[Sample], list[Excluded]]:
    """Names that differ only in case are one file name on a Mac."""
    folded: dict[str, list[Sample]] = defaultdict(list)
    for sample in samples:
        folded[sample.sample.lower()].append(sample)
    kept, excluded = [], []
    for group in folded.values():
        if len(group) == 1:
            kept += group
            continue
        listed = ", ".join(sorted(s.sample for s in group))
        excluded += [
            Excluded(f"sample names differ only in upper or lower case: {listed}", s)
            for s in group
        ]
    return kept, excluded
