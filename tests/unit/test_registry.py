"""The registry decides which bytes become "the database"."""

import pytest

from bifido_typer import ZIPSTRAIN_PIN
from bifido_typer.database.registry import DEPRECATED, Entry, load_registry, resolve
from bifido_typer.errors import RegistryError, UnknownDatabaseError

HEADER = "name\tversion\turl\tsha256\tzipstrain_version\tdoi"
GOOD = {
    "name": "bifido",
    "version": "1.0.1",
    "url": "https://example.org/db.tar.zst",
    "sha256": "a" * 64,
    "zipstrain_version": "1.3.0",
    "doi": "10.5281/zenodo.1",
}


def row(**changes):
    return "\t".join({**GOOD, **changes}.values())


def write(tmp_path, *lines, header=HEADER):
    path = tmp_path / "databases.tsv"
    path.write_text("\n".join([header, *lines]) + "\n")
    return path


def entry(**changes):
    return Entry(**{**GOOD, **changes})


# --------------------------------------------------------- the packaged registry


def test_packaged_registry_is_valid_and_lists_only_1_0_2():
    # 1.0.0 and 1.0.1 are deprecated: built with zipstrain 1.x.
    assert [(e.name, e.version) for e in load_registry()] == [("bifido", "1.0.2")]


def test_packaged_row_is_the_published_archive():
    # Pinned in full. A changed digit here is a different database.
    assert resolve(load_registry(), "bifido") == Entry(
        name="bifido",
        version="1.0.2",
        url="https://zenodo.org/records/24698051/files/bifido-db-v1.0.2.tar.zst",
        sha256="a6220123f4cf2625300f9912b37306226bb0e636bb316a986cd7976f1d72817d",
        zipstrain_version="2.0.0",
        doi="10.5281/zenodo.24698051",
    )


def test_packaged_databases_match_the_zipstrain_pin():
    assert {e.zipstrain_version for e in load_registry()} == {ZIPSTRAIN_PIN}


def test_no_deprecated_version_is_in_the_registry():
    listed = {(e.name, e.version) for e in load_registry()}
    for name, versions in DEPRECATED.items():
        for version in versions:
            assert (name, version) not in listed
            with pytest.raises(UnknownDatabaseError, match="deprecated"):
                resolve(load_registry(), name, version)


# ---------------------------------------------------------------------- loading


def test_a_valid_file_loads(tmp_path):
    assert load_registry(write(tmp_path, row())) == [entry()]


def test_blank_lines_are_ignored(tmp_path):
    assert len(load_registry(write(tmp_path, "", row(), ""))) == 1


@pytest.mark.parametrize(
    "changes, message",
    [
        ({"sha256": "a" * 63}, "sha256"),
        ({"sha256": "a" * 65}, "sha256"),
        ({"sha256": "g" * 64}, "sha256"),
        ({"sha256": "A" * 64}, "sha256"),
        ({"sha256": ""}, "sha256 is empty"),
        ({"doi": ""}, "doi is empty"),
        ({"name": " bifido"}, "surrounding spaces"),
        ({"version": "v1.0"}, "not a version"),
        ({"version": "1.0-beta"}, "not a version"),
        ({"version": "1..0"}, "not a version"),
        ({"version": "01.0"}, "not a version"),
        ({"url": "http://example.org/db"}, "https"),
        ({"url": "file:///db.tar.zst"}, "https"),
        ({"url": "https://sandbox.zenodo.org/records/1/files/x"}, "sandbox"),
        ({"url": "https://SANDBOX.zenodo.org/records/1/files/x"}, "sandbox"),
    ],
)
def test_a_bad_value_is_refused(tmp_path, changes, message):
    with pytest.raises(RegistryError, match=message):
        load_registry(write(tmp_path, row(**changes)))


def test_spaces_instead_of_tabs_are_refused(tmp_path):
    # The defect in the published v1.0 manifest.
    with pytest.raises(RegistryError, match="line 2: 1 tab-separated"):
        load_registry(write(tmp_path, row().replace("\t", "    ")))


def test_an_extra_field_is_refused(tmp_path):
    with pytest.raises(RegistryError, match="7 tab-separated"):
        load_registry(write(tmp_path, row() + "\textra"))


def test_the_error_names_the_line(tmp_path):
    bad = row(version="1.1", sha256="x")
    with pytest.raises(RegistryError, match="line 3"):
        load_registry(write(tmp_path, row(), bad))


def test_a_changed_header_is_refused(tmp_path):
    with pytest.raises(RegistryError, match="header"):
        load_registry(write(tmp_path, row(), header=HEADER.replace("sha256", "md5")))


def test_an_empty_file_is_refused(tmp_path):
    path = tmp_path / "databases.tsv"
    path.write_text("")
    with pytest.raises(RegistryError, match="header"):
        load_registry(path)


def test_a_header_with_no_rows_is_refused(tmp_path):
    with pytest.raises(RegistryError, match="no databases"):
        load_registry(write(tmp_path))


@pytest.mark.parametrize("again", ["1.0", "1.0.0", "1"])
def test_the_same_version_twice_is_refused(tmp_path, again):
    path = write(tmp_path, row(version="1.0"), row(version=again))
    with pytest.raises(RegistryError, match="twice"):
        load_registry(path)


def test_the_same_version_of_two_databases_is_fine(tmp_path):
    assert len(load_registry(write(tmp_path, row(), row(name="other")))) == 2


# -------------------------------------------------------------------- resolving


@pytest.mark.parametrize(
    "versions, newest",
    [
        (["1.9", "1.10"], "1.10"),  # as text, 1.9 would win
        (["1.10", "1.9"], "1.10"),  # file order must not matter
        (["2.0", "1.99.99"], "2.0"),
        (["1.0", "1.0.1"], "1.0.1"),
    ],
)
def test_no_version_means_the_highest(versions, newest):
    entries = [entry(version=v) for v in versions]
    assert resolve(entries, "bifido").version == newest


def test_highest_is_within_the_named_database_only():
    entries = [entry(version="1.0"), entry(name="other", version="9.0")]
    assert resolve(entries, "bifido").version == "1.0"


def test_an_older_version_can_be_pinned():
    entries = [entry(version="1.0.1"), entry(version="2.0")]
    assert resolve(entries, "bifido", "1.0.1").version == "1.0.1"


def test_a_pin_is_exact():
    with pytest.raises(UnknownDatabaseError):
        resolve([entry(version="1.0.0")], "bifido", "1.0")


def test_an_unknown_name_lists_what_exists():
    with pytest.raises(UnknownDatabaseError, match="available: bifido, other"):
        resolve([entry(name="other"), entry()], "lacto")


def test_an_unknown_version_lists_what_exists_in_order():
    entries = [entry(version="1.10"), entry(version="1.9")]
    with pytest.raises(UnknownDatabaseError, match="available: 1.9, 1.10"):
        resolve(entries, "bifido", "3.0")


# ------------------------------------------------------------------- deprecated


@pytest.mark.parametrize(
    "asked, named",
    [("1.0", "1.0.0"), ("1.0.0", "1.0.0"), ("1.0.1", "1.0.1")],
)
def test_a_deprecated_version_is_named_with_what_to_use(asked, named):
    with pytest.raises(UnknownDatabaseError) as raised:
        resolve(load_registry(), "bifido", asked)
    assert str(raised.value) == (
        f"bifido {named} is deprecated; "
        f"only bifido 1.0.2 is supported now, with zipstrain {ZIPSTRAIN_PIN}"
    )


@pytest.mark.parametrize("asked", ["1.0.3", "2.0", "0.9"])
def test_a_version_never_published_does_not_exist(asked):
    with pytest.raises(UnknownDatabaseError) as raised:
        resolve(load_registry(), "bifido", asked)
    assert str(raised.value) == f"no version {asked!r} of 'bifido'; available: 1.0.2"


def test_a_listed_version_wins_over_the_deprecation_list():
    # Rows are what is installable; the list only explains an absence.
    assert resolve([entry(version="1.0.1")], "bifido", "1.0.1").version == "1.0.1"


def test_a_version_that_is_not_a_number_is_not_deprecated():
    with pytest.raises(UnknownDatabaseError, match="no version 'v1.0.1'"):
        resolve(load_registry(), "bifido", "v1.0.1")
