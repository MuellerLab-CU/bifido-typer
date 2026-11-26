import gzip

import pytest
from conftest import OLD, fastq

from bifido_typer.project.reads import (
    PHRED33,
    PHRED64,
    UNKNOWN,
    compare_mates,
    encoding,
    first_reads,
    read_id,
)


@pytest.mark.parametrize(
    "header, name",
    [
        (b"@A00:8:HX:1:1101:9:9 1:N:0:ATCG\n", b"A00:8:HX:1:1101:9:9"),
        (b"@A00:8:HX:1:1101:9:9 2:N:0:ATCG\n", b"A00:8:HX:1:1101:9:9"),
        (b"@SRR1.1 1 length=100\n", b"SRR1.1"),
        (b"@read7/1\n", b"read7"),
        (b"@read7/2\n", b"read7"),
        (b"@read7/12\n", b"read7/12"),  # not a mate ending
        (b"@read7\tx\n", b"read7"),
        (b"@\n", b""),
    ],
)
def test_read_id(header, name):
    assert read_id(header) == name


@pytest.mark.parametrize(
    "low, high, verdict",
    [
        ("#", "J", PHRED33),
        ("?", "z", PHRED33),  # anything below @ settles it
        ("@", "h", PHRED64),
        ("B", "K", PHRED64),
        ("@", "J", UNKNOWN),
        ("F", "F", UNKNOWN),
    ],
)
def test_encoding(low, high, verdict):
    assert encoding(ord(low), ord(high)) == verdict


@pytest.mark.parametrize("name", ["r.fastq.gz", "r.fastq", "r.FQ.GZ"])
def test_first_reads(tmp_path, name):
    found = first_reads(fastq(tmp_path / name, n=7))
    assert found.problem is None
    assert len(found.ids) == 7
    assert found.encoding == PHRED33


def test_only_the_first_reads_are_read(tmp_path):
    assert len(first_reads(fastq(tmp_path / "r.fq.gz", n=1500)).ids) == 1000
    assert len(first_reads(fastq(tmp_path / "s.fq.gz", n=30), limit=10).ids) == 10


def test_old_encoding_is_recognised(tmp_path):
    assert first_reads(fastq(tmp_path / "r.fq.gz", quality=OLD)).encoding == PHRED64


def test_encoding_uses_all_first_reads(tmp_path):
    path = tmp_path / "r.fq"
    path.write_text("@a\nACGT\n+\nFFFF\n@b\nACGT\n+\nFF#F\n")
    assert first_reads(path).encoding == PHRED33


@pytest.mark.parametrize(
    "data, problem",
    [
        (gzip.compress(b""), "holds no reads"),  # 20 bytes, and empty
        (b"", "not a gzip|holds no reads"),
        (b"plain text\n" * 20, "Not a gzipped file|not a gzip"),
        (gzip.compress(b"@a\nACGT\n+\nFFFF\n" * 50)[:-30], "cannot be read"),
        (gzip.compress(b">a\nACGT\n"), "not FASTQ at read 1"),
        (gzip.compress(b"@a\nACGT\n+\nFFF\n"), "differ in length"),
        (gzip.compress(b"@a\nACGT\n+\nFFFF\n@b\nACGT\n-\nFFFF\n"), "at read 2"),
        (gzip.compress(b"@a\nACGT\n+\nFFFF\n@b\nACGT"), "ends mid-read"),
        (gzip.compress(b"@\nACGT\n+\nFFFF\n"), "without a name"),
        (gzip.compress(b"@" + b"a" * 2_000_000 + b"\n"), "too long"),
    ],
)
def test_unusable_files(tmp_path, data, problem):
    path = tmp_path / "r.fq.gz"
    path.write_bytes(data)
    found = first_reads(path)
    assert found.problem
    assert any(p in found.problem for p in problem.split("|")), found.problem


def test_a_missing_file(tmp_path):
    assert "cannot be read" in first_reads(tmp_path / "gone.fq.gz").problem


def test_windows_line_endings_are_fine(tmp_path):
    path = tmp_path / "r.fq"
    path.write_bytes(b"@a 1\r\nACGT\r\n+\r\nFF#F\r\n")
    found = first_reads(path)
    assert (found.problem, found.ids, found.encoding) == (None, (b"a",), PHRED33)


def test_an_empty_read_is_a_read(tmp_path):
    path = tmp_path / "r.fq"
    path.write_text("@a\n\n+\n\n@b\nAC\n+\n#F\n")
    assert first_reads(path).ids == (b"a", b"b")


# ---------------------------------------------------------------- mate checks


def reads(tmp_path, name, ids):
    return first_reads(fastq(tmp_path / name, ids=ids))


def test_mates(tmp_path):
    ids = [f"r{i}" for i in range(50)]
    one, two = reads(tmp_path, "1.fq", ids), reads(tmp_path, "2.fq", ids)
    assert compare_mates(one, two) is None


def test_mates_that_differ_at_read_400(tmp_path):
    one = [f"r{i}" for i in range(1000)]
    two = one[:399] + ["other"] + one[400:]
    why = compare_mates(reads(tmp_path, "1.fq", one), reads(tmp_path, "2.fq", two))
    assert why == "read IDs differ at read 400: r399 and other"


@pytest.mark.parametrize("short, label", [("1.fq", "R1"), ("2.fq", "R2")])
def test_a_mate_that_ends_first(tmp_path, short, label):
    ids = [f"r{i}" for i in range(500)]
    one = reads(tmp_path, "1.fq", ids[:300] if short == "1.fq" else ids)
    two = reads(tmp_path, "2.fq", ids[:300] if short == "2.fq" else ids)
    assert compare_mates(one, two) == f"{label} ends first, after 300 reads"


def test_long_files_are_compared_on_their_first_1000(tmp_path):
    one = [f"r{i}" for i in range(1500)]
    two = one[:1000] + ["different"] * 500
    first = reads(tmp_path, "1.fq", one), reads(tmp_path, "2.fq", two)
    assert compare_mates(*first) is None
