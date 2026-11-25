import pytest

from bifido_typer.database.tsv import read_tsv
from bifido_typer.errors import TableError


def write(tmp_path, data):
    path = tmp_path / "t.tsv"
    path.write_bytes(data.encode() if isinstance(data, str) else data)
    return path


def test_every_value_stays_text(tmp_path):
    # pandas would give 1, NaN, NaN and 5.0.
    path = write(tmp_path, "a\tb\tc\td\n001\tNA\t\t5.0\n")
    assert read_tsv(path, []) == [{"a": "001", "b": "NA", "c": "", "d": "5.0"}]


def test_blank_lines_and_windows_endings(tmp_path):
    path = write(tmp_path, "a\tb\r\n\r\n1\t2\r\n")
    assert read_tsv(path, ["a", "b"]) == [{"a": "1", "b": "2"}]


def test_no_final_newline(tmp_path):
    assert read_tsv(write(tmp_path, "a\n1"), []) == [{"a": "1"}]


def test_unusual_line_characters_stay_inside_a_cell(tmp_path):
    # str.splitlines() would cut this row in two.
    path = write(tmp_path, "a\tb\nx y\t2\n")
    assert read_tsv(path, []) == [{"a": "x y", "b": "2"}]


def test_a_row_of_empty_cells_is_a_row(tmp_path):
    assert read_tsv(write(tmp_path, "a\tb\n\t\n"), []) == [{"a": "", "b": ""}]


def test_a_quote_inside_a_cell_is_kept(tmp_path):
    assert read_tsv(write(tmp_path, 'a\n5" x\n'), []) == [{"a": '5" x'}]


@pytest.mark.parametrize(
    "data, message",
    [
        ("", "no header"),
        ("a\ta\n1\t2\n", "repeated column"),
        ("a\n1\n", "lacks column.*b"),
        ("a\tb\n1\n", "line 2: 1 tab-separated fields, expected 2"),
        ("a\tb\n1\t2\n1\t2\t3\n", "line 3: 3 tab-separated"),
        ("a\tb\n1    2\n", "line 2: 1 tab-separated"),
        ('a\tb\n"1\t2\n', "line 2: a cell starts with a double quote"),
        (b"a\tb\n\xff\t2\n", "cannot be read"),
    ],
)
def test_refused(tmp_path, data, message):
    with pytest.raises(TableError, match=message):
        read_tsv(write(tmp_path, data), ["b"])


def test_a_missing_file_is_named(tmp_path):
    with pytest.raises(TableError, match="gone.tsv is missing"):
        read_tsv(tmp_path / "gone.tsv", [])
