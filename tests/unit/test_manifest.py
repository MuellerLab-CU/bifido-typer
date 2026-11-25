import pytest

from bifido_typer.database.manifest import Contract, contract, read_manifest
from bifido_typer.errors import ManifestError

STORE = {
    "store_min_cov": "5",
    "store_ani_method": "popani",
    "store_calculate": "all",
    "store_compare_kernel": "anchor",
}

# The three rows, exactly as published in v1.0.
V1_0_ROWS = "n_groups    25\nn_group_stores  19\nn_groups_storeless  6\n"


def write(tmp_path, body):
    path = tmp_path / "manifest.tsv"
    path.write_text("key\tvalue\n" + body)
    return path


def test_reads_keys_and_values(tmp_path):
    path = write(tmp_path, "a\t1\n\nb\tsome prose / more\nc\t\n")
    assert read_manifest(path) == {"a": "1", "b": "some prose / more", "c": ""}


@pytest.mark.parametrize(
    "body, message",
    [
        (V1_0_ROWS, "line 2: 1 tab-separated"),
        ("n_genomes\t819\nn_genomes\t808\n", "n_genomes appears twice"),
        ("\tvalue\n", "not a valid key"),
        ("a key\t1\n", "not a valid key"),
        ("a\t 1\n", "a has surrounding spaces"),
        ("a\t1\tx\n", "3 tab-separated"),
    ],
)
def test_refused(tmp_path, body, message):
    with pytest.raises(ManifestError, match=message):
        read_manifest(write(tmp_path, body))


def test_a_missing_manifest(tmp_path):
    with pytest.raises(ManifestError, match="missing"):
        read_manifest(tmp_path / "manifest.tsv")


def test_contract():
    assert contract(STORE) == Contract(5, "popani", "all", "anchor")


@pytest.mark.parametrize("key", STORE)
@pytest.mark.parametrize("how", ["absent", "empty"])
def test_contract_has_no_defaults(key, how):
    # The pilot fell back to 5 / popani / all / anchor, the very values above.
    broken = {k: v for k, v in STORE.items() if k != key}
    if how == "empty":
        broken[key] = ""
    with pytest.raises(ManifestError, match=key):
        contract(broken)


@pytest.mark.parametrize("value", ["five", "5.0", "-5", "5 "])
def test_contract_min_cov_must_be_a_whole_number(value):
    with pytest.raises(ManifestError, match="store_min_cov"):
        contract({**STORE, "store_min_cov": value})
