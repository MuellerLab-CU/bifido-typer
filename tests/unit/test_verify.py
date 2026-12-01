"""Break a good database one way at a time; the right check must report it."""

import hashlib

import pytest
from conftest import FASTA, write_checksums

from bifido_typer.database.layout import open_layout
from bifido_typer.database.verify import verify
from bifido_typer.errors import DatabaseError

MANIFEST = "manifest.tsv"
GROUPS = "tables/species_groups.tsv"
PROFILES = "profiles.csv"


def problems(root):
    return [(p.check, p.message) for p in verify(root)]


def failing(root):
    return {check for check, _ in problems(root)}


def edit(root, name, old, new):
    path = root / name
    text = path.read_text()
    assert old in text, f"{old!r} is not in {name}"
    path.write_text(text.replace(old, new, 1))


def needed(root):
    """Every file of the fake database, which holds nothing unneeded."""
    files = sorted(p for p in root.rglob("*") if p.is_file())
    return [p for p in files if p.name != MANIFEST]


def test_a_good_database_passes(database):
    assert problems(database) == []


def test_verifying_changes_nothing(database):
    def snapshot():
        files = (p for p in database.rglob("*") if p.is_file())
        return {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in files}

    before = snapshot()
    verify(database)
    assert snapshot() == before


# --------------------------------------------------------------------- manifest


@pytest.mark.parametrize(
    "old, new, message",
    [
        # zipstrain 2.0 rejects 1.x inputs, so this database cannot be used at all.
        ("zipstrain_version\t2.0.0", "zipstrain_version\t2.1.0", "needs 2.0.0"),
        ("zipstrain_version\t2.0.0\n", "", "lacks zipstrain_version"),
        ("zipstrain_version\t2.0.0", "zipstrain_version\t", "lacks zipstrain_version"),
        # Never a default: a wrong one is a plausible wrong popANI.
        ("store_min_cov\t5\n", "", "lacks store_min_cov"),
        ("store_ani_method\tpopani\n", "", "lacks store_ani_method"),
        (
            "store_calculate\tgenome_ani+max_identical_stretch\n",
            "",
            "lacks store_calculate",
        ),
        ("store_compare_kernel\tanchor", "store_compare_kernel\t", "compare_kernel"),
        ("store_min_cov\t5", "store_min_cov\tfive", "not a whole number"),
    ],
)
def test_an_unusable_manifest(database, old, new, message):
    edit(database, MANIFEST, old, new)
    assert failing(database) == {"manifest"}
    assert message in problems(database)[0][1]


def test_the_v1_0_manifest_defect(database):
    edit(database, MANIFEST, "n_groups\t3", "n_groups    3")
    assert ("manifest", "manifest.tsv line 7: 1 tab-separated fields, expected 2") in (
        problems(database)
    )
    # What could not be looked at is said, not passed over.
    assert "were not checked" in dict(problems(database))["files"]


def test_a_database_from_before_1_0_2_is_deprecated(database):
    # Shaped like v1.0.1's: no version, and a zipstrain_version that was wrong.
    edit(database, MANIFEST, "version\t1.0.2\n", "")
    edit(database, MANIFEST, "zipstrain_version\t2.0.0", "zipstrain_version\t1.3.0")
    assert problems(database) == [
        (
            "manifest",
            "manifest.tsv names no version: this database predates 1.0.2 and is "
            "deprecated; only bifido 1.0.2 is supported now, with zipstrain 2.0.0. "
            "Get it with: bifido-typer db get bifido",
        )
    ]


def test_a_versioned_database_for_another_zipstrain_is_not_called_deprecated(database):
    edit(database, MANIFEST, "version\t1.0.2", "version\t1.0.3")
    edit(database, MANIFEST, "zipstrain_version\t2.0.0", "zipstrain_version\t2.1.0")
    [(check, message)] = problems(database)
    assert check == "manifest"
    assert message == (
        "built with zipstrain 2.1.0; this version of bifido-typer needs 2.0.0"
    )


# ------------------------------------------------------------------------ files


@pytest.mark.parametrize("how", ["missing", "empty"])
def test_every_file_is_noticed(database, how):
    paths = needed(database)
    assert len(paths) == 26
    for path in paths:
        data = path.read_bytes()
        if how == "missing":
            path.unlink()
        else:
            path.write_bytes(b"")
        assert failing(database) == {"files"}, f"{path.name} {how}"
        # If the only .stb is gone, nothing says what it was called.
        name = ".stb" if path.name == "ref.stb" else path.name
        named = [m for _, m in problems(database) if name in m]
        assert named, f"{path.name} {how}, but not named"
        path.write_bytes(data)
    assert problems(database) == []


def test_a_missing_file_is_one_problem(database):
    (database / "stores" / "A" / "matrix_db.h5").unlink()
    assert problems(database) == [("files", "stores/A/matrix_db.h5 is missing")]


def test_every_missing_file_is_listed(database):
    for gid in ("A", "B"):
        (database / "stores" / gid / "within_group.parquet").unlink()
    assert [m for _, m in problems(database)] == [
        "stores/A/within_group.parquet is missing",
        "stores/B/within_group.parquet is missing",
    ]


def test_a_manifest_that_names_no_reference(database):
    edit(database, MANIFEST, f"reference_fasta\treference/{FASTA}\n", "")
    assert failing(database) == {"files"}
    assert "gives no name" in problems(database)[0][1]


def test_only_the_name_of_the_reference_counts(database):
    # v1.0 as built held the build machine's absolute path here.
    edit(database, MANIFEST, f"reference/{FASTA}", f"/scratch/elsewhere/{FASTA}")
    assert problems(database) == []


def test_an_index_under_another_name_is_noticed(database):
    for path in (database / "reference").glob("*.bt2"):
        path.rename(path.with_name(path.name.replace("ref", "other")))
    assert len(problems(database)) == 6


def test_a_large_index_is_accepted(database):
    for path in (database / "reference").glob("*.bt2"):
        path.rename(path.with_name(path.name + "l"))
    assert problems(database) == []


def test_no_scaffold_table(database):
    (database / "reference" / "ref.stb").unlink()
    assert problems(database) == [("files", "reference/ has no .stb")]


@pytest.mark.parametrize(
    "old, new, message",
    [
        ("C0__s1__d100", "other", "does not list C0__s1__d100"),
        ("profiles/C0.parquet", "", "does not list C0__s1__d100"),
        ("profiles/C0.parquet", "profiles/gone.parquet", "gone.parquet is missing"),
        ("profile_name", "name", "cannot be read"),
    ],
)
def test_a_storeless_group_without_its_profile(database, old, new, message):
    edit(database, PROFILES, old, new)
    assert failing(database) == {"files"}
    assert message in problems(database)[0][1]


def test_profiles_are_not_needed_when_every_group_has_a_store(database):
    path = database / GROUPS
    lines = [x for x in path.read_text().splitlines() if not x.startswith("C")]
    path.write_text("\n".join(lines) + "\n")
    (database / PROFILES).unlink()
    assert problems(database) == []


def test_a_group_with_a_store_needs_no_profile(database):
    # A and B are not in profiles.csv, and must not be asked for.
    assert "A0" not in (database / PROFILES).read_text()
    assert problems(database) == []


@pytest.mark.parametrize(
    "old, new, message",
    [
        ("\tTrue\t", "\ttrue\t", "has_store is 'true'"),
        ("\tTrue\t", "\tyes\t", "has_store is 'yes'"),
        ("\t3\t", "\tthree\t", "n_members is 'three'"),
        ("\nA\t", "\n../A\t", "not a valid group id"),
    ],
)
def test_an_unclear_group_table_is_refused(database, old, new, message):
    edit(database, GROUPS, old, new)
    assert failing(database) == {"files"}
    assert message in problems(database)[0][1]


def test_a_group_table_with_no_rows_is_refused(database):
    path = database / GROUPS
    path.write_text(path.read_text().splitlines()[0] + "\n")
    assert problems(database) == [("files", "species_groups.tsv has no rows")]


def test_files_that_are_not_text_are_reported_not_a_crash(database):
    (database / GROUPS).write_bytes(b"\xff\xfe\x00")
    (database / MANIFEST).write_bytes(b"\xff\xfe\x00")
    assert failing(database) == {"manifest", "files"}


def test_profiles_that_are_not_text_are_reported_not_a_crash(database):
    (database / PROFILES).write_bytes(b"\xff\xfe\x00")
    assert failing(database) == {"files"}


# ------------------------------------------------------------- finding the root


def test_the_folder_above_gives_a_hint(database):
    with pytest.raises(DatabaseError, match="did you mean .*bifido-db-test"):
        open_layout(database.parent)


def test_two_candidates_give_no_hint(database):
    other = database.parent / "second"
    other.mkdir()
    (other / "manifest.tsv").write_text("")
    with pytest.raises(DatabaseError) as caught:
        open_layout(database.parent)
    assert "did you mean" not in str(caught.value)


def test_not_a_folder(tmp_path):
    with pytest.raises(DatabaseError, match="not a folder"):
        open_layout(tmp_path / "nothing")


# ----------------------------------------------- what a query is profiled with


@pytest.mark.parametrize(
    "old, new, message",
    [
        ("presence_fug\t1.0\n", "", "lacks presence_fug"),
        ("presence_ber\t0.5", "presence_ber\thalf", "presence_ber is 'half'"),
        ('"read_inclusion": "paired"', '"read_inclusion": "both"', "read_inclusion"),
    ],
)
def test_presence_and_filters_are_required(database, old, new, message):
    edit(database, MANIFEST, old, new)
    [(check, found)] = problems(database)
    assert check == "manifest"
    assert message in found


def test_a_manifest_without_filters_is_refused(database):
    path = database / MANIFEST
    lines = path.read_text().splitlines(keepends=True)
    path.write_text("".join(x for x in lines if not x.startswith("profile_filters")))
    assert problems(database) == [("manifest", "manifest.tsv lacks profile_filters")]


def test_a_deprecated_database_gets_one_message_not_a_list(database):
    # v1.0.1 has neither a version nor any of these keys.
    for key in ("version\t1.0.2\n", "presence_ber\t0.5\n", "presence_fug\t1.0\n"):
        edit(database, MANIFEST, key, "")
    [(check, message)] = problems(database)
    assert "deprecated" in message


# --------------------------------------------------------------------- contents


def contents(root):
    return [m for c, m in problems_with_contents(root) if c == "contents"]


def problems_with_contents(root):
    return [(p.check, p.message) for p in verify(root, contents=True)]


def test_a_good_copy_passes_contents(database):
    write_checksums(database)
    assert problems_with_contents(database) == []


def test_plain_verify_never_reads_checksums(database):
    # Absent, or nonsense: neither matters unless --contents is asked for.
    assert problems(database) == []
    (database / "CHECKSUMS").write_text("not a checksum\n")
    assert problems(database) == []


def test_checksums_missing(database):
    assert contents(database) == ["CHECKSUMS is missing"]


def test_a_changed_byte_is_named(database):
    write_checksums(database)
    path = database / "stores" / "B" / "matrix_db.h5"
    path.write_bytes(path.read_bytes().replace(b"p", b"q", 1))
    assert problems_with_contents(database) == [
        (
            "contents",
            "stores/B/matrix_db.h5 has changed: its sha256 is not the one in CHECKSUMS",
        )
    ]


def test_a_listed_file_that_is_gone(database):
    write_checksums(database)
    (database / "tables" / "presence_exclusions.tsv").write_text("x\n")
    write_checksums(database)
    # A file plain verify does not look at, so only contents can notice.
    (database / "tables" / "presence_exclusions.tsv").unlink()
    assert problems_with_contents(database) == [
        ("contents", "tables/presence_exclusions.tsv is missing")
    ]


def test_a_file_not_listed(database):
    write_checksums(database)
    (database / "stores" / "A" / "notes.txt").write_text("added later\n")
    assert contents(database) == ["stores/A/notes.txt is not listed in CHECKSUMS"]


@pytest.mark.parametrize(
    "line, message",
    [
        ("abc  ref.fna", "line 1: not '<sha256>  <path>'"),
        (f"{'a' * 64} reference/ref.fna", "line 1: not '<sha256>  <path>'"),
        (f"{'a' * 64}  /etc/passwd", "'/etc/passwd' is not a plain path"),
        (f"{'a' * 64}  ../outside", "'../outside' is not a plain path"),
        (f"{'a' * 64}  reference/../../outside", "is not a plain path"),
        (f"{'a' * 64}  ./manifest.tsv", "'./manifest.tsv' is not a plain path"),
    ],
)
def test_a_bad_line_is_refused_before_anything_is_read(database, line, message):
    write_checksums(database)
    path = database / "CHECKSUMS"
    path.write_text(line + "\n" + path.read_text())
    found = contents(database)
    assert any(message in m for m in found), found
    # Nothing was opened outside the database, and nothing else went wrong.
    assert len(found) == 1


def test_a_file_listed_twice(database):
    write_checksums(database)
    path = database / "CHECKSUMS"
    first = path.read_text().splitlines()[0]
    path.write_text(path.read_text() + first + "\n")
    assert contents(database) == [f"CHECKSUMS lists {first.split('  ')[1]} twice"]


def test_a_symbolic_link_is_not_followed(database, tmp_path):
    outside = tmp_path / "outside.txt"
    outside.write_text("not part of the database\n")
    write_checksums(database)
    (database / "tables" / "linked.tsv").symlink_to(outside)
    path = database / "CHECKSUMS"
    digest = hashlib.sha256(outside.read_bytes()).hexdigest()
    path.write_text(path.read_text() + f"{digest}  tables/linked.tsv\n")
    assert contents(database) == ["tables/linked.tsv is, or is inside, a symbolic link"]


def test_a_linked_folder_is_listed_not_entered(database, tmp_path):
    (tmp_path / "elsewhere").mkdir()
    (tmp_path / "elsewhere" / "big.bin").write_text("x\n")
    write_checksums(database)
    (database / "stores" / "Z").symlink_to(tmp_path / "elsewhere")
    assert contents(database) == ["stores/Z is not listed in CHECKSUMS"]


def test_a_file_reached_through_a_linked_folder_is_not_read(database, tmp_path):
    (tmp_path / "elsewhere").mkdir()
    secret = tmp_path / "elsewhere" / "big.bin"
    secret.write_text("outside the database\n")
    write_checksums(database)
    (database / "stores" / "Z").symlink_to(tmp_path / "elsewhere")
    digest = hashlib.sha256(secret.read_bytes()).hexdigest()
    path = database / "CHECKSUMS"
    path.write_text(path.read_text() + f"{digest}  stores/Z/big.bin\n")
    # Its sha256 is right, so only the link check can stop it.
    assert contents(database) == [
        "stores/Z is not listed in CHECKSUMS",
        "stores/Z/big.bin is, or is inside, a symbolic link",
    ]
