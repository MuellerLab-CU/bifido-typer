import json
import re

import pytest

from bifido_typer.database.manifest import (
    Contract,
    Presence,
    ProfileFilters,
    contract,
    presence,
    profile_filters,
    read_manifest,
)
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


# --------------------------------------------------------------------- presence

PRESENCE = {
    "presence_ber": "0.5",
    "presence_fug": "1.0",
    "presence_min_cov_use_fug": "2.0",
    "presence_min_coverage": "0.1",
}


def test_presence():
    assert presence(PRESENCE) == Presence(0.5, 1.0, 2.0, 0.1)


@pytest.mark.parametrize("key", PRESENCE)
@pytest.mark.parametrize("how", ["absent", "empty"])
def test_presence_has_no_defaults(key, how):
    # zipstrain 2.0.0's defaults are these very values: a default would look right.
    broken = {k: v for k, v in PRESENCE.items() if k != key}
    if how == "empty":
        broken[key] = ""
    with pytest.raises(ManifestError, match=f"lacks {key}"):
        presence(broken)


@pytest.mark.parametrize("value", ["nan", "inf", "-0.5", "1e-3", "half", "0,5"])
def test_presence_must_be_a_plain_number(value):
    with pytest.raises(ManifestError, match="presence_ber is .* not a number"):
        presence({**PRESENCE, "presence_ber": value})


# --------------------------------------------------------------- profile filters

FILTERS = {
    "min_baseq": 13,
    "min_freq": 0.01,
    "min_mapq": 0,
    "min_read_ani": 0.95,
    "read_inclusion": "paired",
}


def filters(**changes):
    return {"profile_filters": json.dumps({**FILTERS, **changes})}


def test_profile_filters_as_v1_0_2_writes_them():
    text = (
        '{"min_baseq": 13, "min_freq": 0.01, "min_mapq": 0, '
        '"min_read_ani": 0.95, "read_inclusion": "paired"}'
    )
    assert profile_filters({"profile_filters": text}) == ProfileFilters(
        min_mapq=0,
        min_baseq=13,
        min_read_ani=0.95,
        min_freq=0.01,
        read_inclusion="paired",
    )


@pytest.mark.parametrize(
    "manifest, message",
    [
        ({}, "lacks profile_filters"),
        ({"profile_filters": ""}, "lacks profile_filters"),
        ({"profile_filters": "min_mapq=0"}, "not JSON"),
        ({"profile_filters": "[0, 13]"}, "not a JSON object"),
        # A name this version does not know is a zipstrain that filters differently.
        (filters(min_depth=5), "expected exactly"),
        ({"profile_filters": json.dumps({"min_mapq": 0})}, "expected exactly"),
        (filters(min_mapq=-1), "min_mapq is -1, not a whole number"),
        (filters(min_baseq=13.5), "min_baseq is 13.5, not a whole number"),
        (filters(min_baseq=True), "min_baseq is True, not a whole number"),
        (filters(min_baseq="13"), "min_baseq is '13', not a whole number"),
        (filters(min_read_ani=95), "min_read_ani is 95, not a fraction"),
        (filters(min_freq=-0.01), "min_freq is -0.01, not a fraction"),
        (filters(min_freq=None), "min_freq is None, not a fraction"),
        (filters(read_inclusion="proper_pairs"), "read_inclusion is 'proper_pairs'"),
    ],
)
def test_profile_filters_refused(manifest, message):
    with pytest.raises(ManifestError, match=re.escape(message)):
        profile_filters(manifest)


@pytest.mark.parametrize("choice", ["proper-pairs", "paired", "all-mapped"])
def test_every_zipstrain_read_inclusion_is_accepted(choice):
    assert profile_filters(filters(read_inclusion=choice)).read_inclusion == choice
