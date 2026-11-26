"""The sheet init writes, and any sheet a user brings, read the same strict way."""

import pytest
from conftest import OLD, fastq, pair

from bifido_typer.errors import SampleSheetError
from bifido_typer.project.fastq import scan
from bifido_typer.project.samples import PAIRED, SINGLE, Sample
from bifido_typer.project.samplesheet import (
    COLUMNS,
    read_samplesheet,
    render,
    write_samplesheet,
)

HEADER = "\t".join(COLUMNS)


def sheet(tmp_path, *rows, header=HEADER):
    path = tmp_path / "samples.tsv"
    path.write_text("\n".join([header, *rows]) + "\n")
    return path


def row(*cells):
    return "\t".join(str(c) for c in cells)


def errors(path, **options):
    with pytest.raises(SampleSheetError) as caught:
        read_samplesheet(path, **options)
    return str(caught.value)


@pytest.fixture
def reads(tmp_path):
    """Two good pairs and one single-end file, in tmp_path/reads."""
    folder = tmp_path / "reads"
    a = pair(folder, "a_R1.fq.gz", "a_R2.fq.gz")
    b = pair(folder, "b_R1.fq.gz", "b_R2.fq.gz", start=100)
    c = fastq(folder / "c.fq.gz", start=200)
    return {"a": a, "b": b, "c": c}


# ------------------------------------------------------------------ round trip


def test_what_is_written_reads_back_the_same(tmp_path, reads):
    fastq(reads["a"][0].parent / "a.fq.gz", ids=["s1"])  # a singleton
    pair(tmp_path / "reads", "x_R1.fq.gz", "x_R2.fq.gz", quality=OLD)
    result = scan(tmp_path / "reads", PAIRED)
    path = tmp_path / "samples.tsv"
    write_samplesheet(path, result)
    assert read_samplesheet(path) == result.samples
    assert [s.sample for s in result.samples] == ["a", "b"]


def test_lanes_survive_the_round_trip(tmp_path):
    for lane in (1, 2):
        for mate in (1, 2):
            name = f"S_S1_L00{lane}_R{mate}_001.fq.gz"
            fastq(tmp_path / "r" / name, mate=mate, start=lane * 10)
    result = scan(tmp_path / "r", PAIRED)
    path = tmp_path / "samples.tsv"
    write_samplesheet(path, result)
    assert read_samplesheet(path) == result.samples
    assert len(result.samples[0].fastq_1) == 2


def test_what_is_written(tmp_path, reads):
    result = scan(tmp_path / "reads", PAIRED)
    text = render(result)
    lines = text.splitlines()
    assert lines[0].startswith("# bifido-typer ")
    assert "--read-type paired" in lines[0]
    assert lines[2] == HEADER
    assert lines[3] == row("a", "paired", *reads["a"], "")
    assert "# NOT INCLUDED: no R1 or R2 in the name" in text
    assert f"#c\tpaired\t{reads['c']}\t\t\n" in text


def test_an_excluded_row_is_never_read_as_a_sample(tmp_path, reads):
    path = tmp_path / "samples.tsv"
    write_samplesheet(path, scan(tmp_path / "reads", PAIRED))
    assert [s.sample for s in read_samplesheet(path)] == ["a", "b"]


def test_a_line_break_in_a_file_name_cannot_become_a_row(tmp_path, reads):
    sneaky = tmp_path / "reads" / "z\nc\tsingle\t/etc/passwd_R1.fq.gz"
    fastq(sneaky)
    result = scan(tmp_path / "reads", PAIRED)
    text = render(result)
    rows = [x for x in text.splitlines() if x and not x.startswith("#")]
    assert rows == [HEADER] + [
        row("a", "paired", *reads["a"], ""),
        row("b", "paired", *reads["b"], ""),
    ]


def test_reasons_with_line_breaks_stay_on_one_line(tmp_path, reads):
    result = scan(tmp_path / "reads", PAIRED)
    excluded = result.excluded[0]
    odd = type(excluded)("first\rsecond\nthird", excluded.draft)
    text = render(type(result)(**{**result.__dict__, "excluded": [odd]}))
    assert "# NOT INCLUDED: first\\rsecond\\nthird\n" in text


def test_the_sheet_names_samples_whose_quality_was_assumed(tmp_path, reads):
    pair(tmp_path / "reads", "sim_R1.fq.gz", "sim_R2.fq.gz", quality="IIIIIIIIII")
    text = render(scan(tmp_path / "reads", PAIRED))
    note = (
        "# note: quality encoding could not be told for 1 sample(s); "
        "used phred33, as set in config.yaml: sim"
    )
    assert note in text.splitlines()


def test_no_note_when_every_sample_showed_its_encoding(tmp_path, reads):
    assert "# note:" not in render(scan(tmp_path / "reads", PAIRED))


def test_a_users_sheet_accepts_quality_that_cannot_be_told(tmp_path):
    one, two = pair(tmp_path / "r", "s_R1.fq.gz", "s_R2.fq.gz", quality="IIIIIIIIII")
    assert len(read_samplesheet(sheet(tmp_path, row("s", PAIRED, one, two, "")))) == 1


def test_a_users_sheet_rejects_an_unknown_setting(tmp_path, reads):
    a1, a2 = reads["a"]
    with pytest.raises(ValueError, match="quality_encoding"):
        read_samplesheet(sheet(tmp_path, row("a", PAIRED, a1, a2, "")), quality="auto")


def test_writing_leaves_no_temporary_file(tmp_path, reads):
    write_samplesheet(tmp_path / "samples.tsv", scan(tmp_path / "reads", PAIRED))
    assert sorted(p.name for p in tmp_path.iterdir()) == ["reads", "samples.tsv"]


# ------------------------------------------------------------------- a user's own


def test_a_good_sheet(tmp_path, reads):
    (a1, a2), c = reads["a"], reads["c"]
    path = sheet(tmp_path, row("a", PAIRED, a1, a2, ""), row("c", SINGLE, c, "", ""))
    assert read_samplesheet(path) == [
        Sample("a", PAIRED, (a1,), (a2,)),
        Sample("c", SINGLE, (c,)),
    ]


def test_values_stay_text(tmp_path, reads):
    (a1, a2), (b1, b2) = reads["a"], reads["b"]
    path = sheet(
        tmp_path, row("001", PAIRED, a1, a2, ""), row("NA", PAIRED, b1, b2, "")
    )
    assert [s.sample for s in read_samplesheet(path)] == ["001", "NA"]


def test_comments_blank_lines_and_extra_columns(tmp_path, reads):
    a1, a2 = reads["a"]
    path = sheet(
        tmp_path,
        "# a note",
        "",
        row("a", PAIRED, a1, a2, "", "infant, visit 2"),
        "#b\tpaired\tx\ty\t\tz",
        header=HEADER + "\tnotes",
    )
    assert [s.sample for s in read_samplesheet(path)] == ["a"]


def test_a_hash_inside_a_path_is_part_of_the_path(tmp_path):
    folder = tmp_path / "run#2"
    a1, a2 = pair(folder, "a_R1.fq.gz", "a_R2.fq.gz")
    [sample] = read_samplesheet(sheet(tmp_path, row("a", PAIRED, a1, a2, "")))
    assert sample.fastq_1 == (a1,)


def test_windows_line_endings(tmp_path, reads):
    a1, a2 = reads["a"]
    path = tmp_path / "samples.tsv"
    path.write_bytes(f"{HEADER}\r\n{row('a', PAIRED, a1, a2, '')}\r\n".encode())
    assert len(read_samplesheet(path)) == 1


def test_a_list_of_lanes(tmp_path):
    folder = tmp_path / "r"
    one = [fastq(folder / f"L{i}_R1.fq.gz", start=i * 10) for i in (1, 2)]
    two = [fastq(folder / f"L{i}_R2.fq.gz", start=i * 10, mate=2) for i in (1, 2)]
    path = sheet(
        tmp_path, row("s", PAIRED, ",".join(map(str, one)), ",".join(map(str, two)), "")
    )
    assert read_samplesheet(path)[0].fastq_2 == tuple(two)


def test_lanes_in_the_wrong_order_are_caught_by_their_reads(tmp_path):
    folder = tmp_path / "r"
    one = [fastq(folder / f"L{i}_R1.fq.gz", start=i * 10) for i in (1, 2)]
    two = [fastq(folder / f"L{i}_R2.fq.gz", start=i * 10, mate=2) for i in (2, 1)]
    path = sheet(
        tmp_path, row("s", PAIRED, ",".join(map(str, one)), ",".join(map(str, two)), "")
    )
    assert "are not mates: read IDs differ at read 1" in errors(path)


# ---------------------------------------------------------------- every problem


@pytest.mark.parametrize(
    "cells, message",
    [
        (("a b", PAIRED, "{a1}", "{a2}", ""), "sample name 'a b' is not allowed"),
        (("-a", PAIRED, "{a1}", "{a2}", ""), "is not allowed"),
        (("a", "pair", "{a1}", "{a2}", ""), "read_type is 'pair'"),
        (("a", "Paired", "{a1}", "{a2}", ""), "read_type is 'Paired'"),
        (("a", PAIRED, "{a1}", "", ""), "paired, but fastq_2 is empty"),
        (("a", PAIRED, "", "{a2}", ""), "fastq_1 is empty"),
        (("a", SINGLE, "{a1}", "{a2}", ""), "single, so fastq_2"),
        (("a", SINGLE, "{c}", "", "{a1}"), "single, so fastq_2"),
        (("a", PAIRED, "{a1},{b1}", "{a2}", ""), "2 file(s) in fastq_1 but 1"),
        (("a", PAIRED, "{a1},", "{a2},", ""), "empty entry"),
        (("a", PAIRED, "reads/a_R1.fq.gz", "{a2}", ""), "not an absolute path"),
        (("a", PAIRED, "{a1}.gone", "{a2}", ""), "does not exist"),
        (("a", PAIRED, "{a1}", "{a2}", "{c},{c}"), "takes one file"),
        (("a", PAIRED, '"{a1}"', "{a2}", ""), "a value starts with a double quote"),
        (("a", PAIRED, "{a1}", "{a2}"), "4 tab-separated fields, expected 5"),
        (("a", PAIRED, "{a1}", "{b2}", ""), "not mates: read IDs differ"),
        (("a", PAIRED, "{a2}", "{a1}", ""), None),  # IDs match: allowed
    ],
)
def test_a_bad_row(tmp_path, reads, cells, message):
    (a1, a2), (b1, b2), c = reads["a"], reads["b"], reads["c"]
    filled = [x.format(a1=a1, a2=a2, b1=b1, b2=b2, c=c) for x in cells]
    path = sheet(tmp_path, row(*filled))
    if message is None:
        assert len(read_samplesheet(path)) == 1
    else:
        assert message in errors(path)


def test_every_problem_is_listed_at_once(tmp_path, reads):
    (a1, a2), (b1, b2) = reads["a"], reads["b"]
    path = sheet(
        tmp_path,
        row("a b", PAIRED, a1, a2, ""),
        row("x", "both", b1, b2, ""),
        row("y", PAIRED, "/nowhere/y_R1.fq.gz", b2, ""),
    )
    message = errors(path)
    assert message.startswith("samples.tsv has 3 problem(s):")
    assert "line 2:" in message and "line 3:" in message and "line 4:" in message


@pytest.mark.parametrize(
    "first, second, message",
    [
        ("a", "a", "sample 'a' is already on line 2"),
        ("Baby", "baby", "sample 'baby' is already on line 2"),
    ],
)
def test_repeated_names(tmp_path, reads, first, second, message):
    (a1, a2), (b1, b2) = reads["a"], reads["b"]
    path = sheet(
        tmp_path, row(first, PAIRED, a1, a2, ""), row(second, PAIRED, b1, b2, "")
    )
    assert message in errors(path)


def test_a_file_used_twice(tmp_path, reads):
    a1, a2 = reads["a"]
    path = sheet(tmp_path, row("a", PAIRED, a1, a2, ""), row("c", SINGLE, a1, "", ""))
    assert "is already used on line 2" in errors(path)


def test_the_files_are_checked_too(tmp_path):
    fastq(tmp_path / "old.fq.gz", quality=OLD)
    path = sheet(tmp_path, row("o", SINGLE, tmp_path / "old.fq.gz", "", ""))
    assert "phred+64" in errors(path)
    assert len(read_samplesheet(path, check_reads=False)) == 1


def test_a_broken_symlink_does_not_exist(tmp_path):
    link = tmp_path / "gone.fq.gz"
    link.symlink_to(tmp_path / "nowhere.fq.gz")
    path = sheet(tmp_path, row("g", SINGLE, link, "", ""))
    assert "does not exist" in errors(path)


@pytest.mark.parametrize(
    "header, message",
    [
        ("sample\tread_type\tfastq_1\tfastq_2", "the header must name"),
        (HEADER + "\tsample", "each once"),
        ("Sample\tread_type\tfastq_1\tfastq_2\tfastq_unpaired", "the header must name"),
    ],
)
def test_a_bad_header(tmp_path, header, message):
    assert message in errors(sheet(tmp_path, header=header))


@pytest.mark.parametrize("text", ["", "# only a comment\n", "\n\n"])
def test_no_header(tmp_path, text):
    path = tmp_path / "samples.tsv"
    path.write_text(text)
    assert "has no header" in errors(path)


def test_no_samples(tmp_path):
    assert "lists no samples" in errors(sheet(tmp_path))


def test_a_missing_sheet(tmp_path):
    assert "does not exist" in errors(tmp_path / "samples.tsv")


def test_a_sheet_that_is_not_text(tmp_path):
    path = tmp_path / "samples.tsv"
    path.write_bytes(b"\xff\xfe\x00")
    assert "cannot be read" in errors(path)
