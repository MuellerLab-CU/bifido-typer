"""What the first reads of a FASTQ file say about it.

Only the first min(1000, n) reads are read. A .gz file cannot be read from the
middle without decompressing everything before it (about 13 s for 2 GB), and files
that go out of step usually do so within the first few hundred reads.
"""

import gzip
import re
import zlib
from dataclasses import dataclass
from pathlib import Path

FIRST_READS = 1000
_LONGEST_LINE = 1 << 20  # a line longer than this is not a FASTQ line
_MATE_ENDING = re.compile(rb"/[12]$")

PHRED33 = "phred+33"
PHRED64 = "phred+64"
UNKNOWN = "unknown"


@dataclass(frozen=True)
class FirstReads:
    """What was found, or `problem` if the file cannot be used."""

    ids: tuple[bytes, ...] = ()
    encoding: str = UNKNOWN
    problem: str | None = None


def read_id(header: bytes) -> bytes:
    """The read's name, comparable between R1 and R2.

    "@A00:8:HX:1:1101:9:9 1:N:0:ATCG" -> "A00:8:HX:1:1101:9:9"
    "@SRR1.1 1 length=100"            -> "SRR1.1"
    "@read7/1"                        -> "read7"
    """
    name = header[1:].split(maxsplit=1)[0] if header[1:].strip() else b""
    return _MATE_ENDING.sub(b"", name)


def encoding(low: int, high: int) -> str:
    """Quality letters are the score plus 33, or plus 64 before about 2011.

    Below "@" (64) can only be +33. Above "J" (74) with nothing below "@" is +64.
    In between, both are possible. bowtie2 reads a +64 file as +33 with exit 0 and
    no warning, so a file that cannot be told is not used.
    """
    if low < ord("@"):
        return PHRED33
    if high > ord("J"):
        return PHRED64
    return UNKNOWN


def first_reads(path: Path, limit: int = FIRST_READS) -> FirstReads:
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    ids: list[bytes] = []
    low, high = 255, 0
    try:
        with opener(path, "rb") as handle:
            while len(ids) < limit:
                lines = [handle.readline(_LONGEST_LINE) for _ in range(4)]
                if not lines[0]:
                    break
                problem = _not_a_read(lines)
                if problem:
                    return FirstReads(problem=f"{problem} at read {len(ids) + 1}")
                quality = lines[3].rstrip(b"\r\n")
                if quality:
                    low, high = min(low, min(quality)), max(high, max(quality))
                ids.append(read_id(lines[0]))
    except (OSError, EOFError, zlib.error) as exc:
        # gzip.BadGzipFile is an OSError; a file cut short gives EOFError.
        return FirstReads(problem=f"cannot be read: {exc or type(exc).__name__}")
    if not ids:
        # An empty .gz is 20 bytes, so its size would not have said so.
        return FirstReads(problem="holds no reads")
    return FirstReads(tuple(ids), encoding(low, high))


def _not_a_read(lines: list[bytes]) -> str | None:
    if any(line and not line.endswith(b"\n") for line in lines[:3]):
        return "not FASTQ (a line too long, or the file ends mid-read)"
    header, sequence, plus, quality = (line.rstrip(b"\r\n") for line in lines)
    if not header.startswith(b"@") or not plus.startswith(b"+"):
        return "not FASTQ"
    if not read_id(lines[0]):
        return "a read without a name"
    if len(sequence) != len(quality):
        return "not FASTQ (sequence and quality differ in length)"
    return None


def compare_mates(r1: FirstReads, r2: FirstReads) -> str | None:
    """Why two files are not mates, or None. Both must be readable."""
    for number, (one, two) in enumerate(zip(r1.ids, r2.ids, strict=False), start=1):
        if one != two:
            names = (n.decode(errors="replace") for n in (one, two))
            return f"read IDs differ at read {number}: {' and '.join(names)}"
    if len(r1.ids) != len(r2.ids):
        shorter = "R1" if len(r1.ids) < len(r2.ids) else "R2"
        return f"{shorter} ends first, after {min(len(r1.ids), len(r2.ids))} reads"
    return None
