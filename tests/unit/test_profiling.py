import json

import pyarrow as pa
import pyarrow.parquet as pq
import pytest
from conftest import CONTRACT, FILTERS

from bifido_typer.database.layout import open_layout
from bifido_typer.database.manifest import read_manifest
from bifido_typer.errors import ManifestError, ProfileError
from bifido_typer.stages.profiling import (
    GENOME_STATS_COLUMNS,
    NO_READS_MAPPED,
    PROFILED,
    profile_settings,
    read_status,
    write_presence,
)

HEADER = "\t".join(("sample", *GENOME_STATS_COLUMNS))


def manifest_of(database, **changes):
    manifest = read_manifest(open_layout(database).manifest)
    manifest.update(changes)
    for key, value in changes.items():
        if value is None:
            del manifest[key]
    return manifest


def footer(**changes):
    """A footer as zipstrain 2.0.0 writes it, for the fixture database."""
    found = {f"zipstrain_{name}": value for name, value in CONTRACT.items()}
    found["zipstrain_profile_filters"] = FILTERS
    found["zipstrain_profile_schema"] = "2"
    found.update(changes)
    return {key: value for key, value in found.items() if value is not None}


def stats_row(genome, breadth, presence="present"):
    row = {name: 1.0 for name in GENOME_STATS_COLUMNS}
    row.update(genome=genome, breadth=breadth, presence=presence, reads_mapped=7)
    return row


def write_parquet(path, rows, metadata):
    table = pa.Table.from_pylist(rows)
    table = table.replace_schema_metadata(metadata)
    pq.write_table(table, path)


def profiled(
    tmp_path,
    rows,
    sample="S",
    profile_footer=None,
    stats_footer=None,
    version="2.0.0",
    outcome=PROFILED,
    reads=100,
):
    """A results/profile/<sample>/ folder as zipstrain_profile leaves it."""
    folder = tmp_path / "profile" / sample
    folder.mkdir(parents=True)
    (folder / "status.tsv").write_text(
        f"key\tvalue\nsample\t{sample}\nzipstrain_version\t{version}\n"
        f"mapped_reads\t{reads}\noutcome\t{outcome}\n"
    )
    if outcome == PROFILED:
        write_parquet(
            folder / f"{sample}_profile.parquet",
            [{"chrom": "c1", "pos": 1}],
            profile_footer or footer(),
        )
        write_parquet(
            folder / f"{sample}_genome_stats.parquet", rows, stats_footer or footer()
        )
    return folder


def presence_of(database, folder, sample="S", **changes):
    out = folder.parent.parent / "typing" / sample / "presence.tsv"
    write_presence(
        folder, sample, open_layout(database), manifest_of(database, **changes), out
    )
    return out


# ------------------------------------------------------------- the settings


def test_zipstrain_is_given_every_setting_from_the_manifest(database):
    found = profile_settings(open_layout(database), manifest_of(database))
    flags = " ".join(found.flags)
    assert flags == (
        "--backend python --no-snvs --min-mapq 0 --min-baseq 13 "
        "--min-read-ani 0.95 --min-freq 0.01 --read-inclusion paired "
        "--presence-ber 0.5 --presence-fug 1.0 --presence-min-cov-use-fug 2.0 "
        "--presence-min-coverage 0.1"
    )
    assert "gene" not in flags


def test_the_assets_are_the_databases(database):
    found = profile_settings(open_layout(database), manifest_of(database))
    root = database.resolve()
    assert found.fasta == root / "reference" / "ref.fna"
    assert found.stb == root / "reference" / "ref.stb"
    assert found.bed == root / "assets" / "genomes_bed_file.bed"
    assert found.genome_lengths == root / "assets" / "genome_lengths.parquet"
    assert found.null_model == root / "assets" / "null_model.parquet"
    assert found.contract == root / "assets" / "profiling_contract.json"


@pytest.mark.parametrize(
    "change, message",
    [
        ({"profiler_backend": "rust"}, "profiles only with 'python'"),
        ({"profile_snvs": "true"}, "profiles only without SNVs"),
        ({"reference_stb": None}, "lacks reference_stb"),
        ({"presence_ber": None}, "lacks presence_ber"),
        ({"profile_filters": None}, "lacks profile_filters"),
    ],
)
def test_a_database_profiled_another_way_is_refused(database, change, message):
    with pytest.raises(ManifestError, match=message):
        profile_settings(open_layout(database), manifest_of(database, **change))


# ------------------------------------------------------------------ status.tsv


def test_status_is_read(tmp_path):
    folder = profiled(tmp_path, [stats_row("G1", 0.9)])
    assert read_status(folder) == {
        "sample": "S",
        "zipstrain_version": "2.0.0",
        "mapped_reads": "100",
        "outcome": PROFILED,
    }


@pytest.mark.parametrize(
    "text, message",
    [
        ("", "not a key/value table"),
        ("key\tvalue\nsample\tS\n", "expected"),
        (
            "key\tvalue\nsample\tS\nzipstrain_version\t2.0.0\nmapped_reads\t0\n"
            "outcome\tprofiled\n",
            "outcome profiled with 0 mapped reads",
        ),
        (
            "key\tvalue\nsample\tS\nzipstrain_version\t2.0.0\nmapped_reads\t5\n"
            "outcome\tno_reads_mapped\n",
            "outcome no_reads_mapped with 5 mapped reads",
        ),
        (
            "key\tvalue\nsample\tS\nzipstrain_version\t2.0.0\nmapped_reads\t5\n"
            "outcome\tdone\n",
            "unknown outcome",
        ),
    ],
)
def test_a_bad_status_is_refused(tmp_path, text, message):
    (tmp_path / "status.tsv").write_text(text)
    with pytest.raises(ProfileError, match=message):
        read_status(tmp_path)


def test_a_missing_status_is_refused(tmp_path):
    with pytest.raises(ProfileError, match="status.tsv is missing"):
        read_status(tmp_path)


# --------------------------------------------------------------- presence.tsv


def test_presence_holds_the_present_rows_most_breadth_first(tmp_path, database):
    rows = [
        stats_row("G1", 0.2),
        stats_row("G2", 0.1, presence="absent"),
        stats_row("G3", 0.9),
    ]
    out = presence_of(database, profiled(tmp_path, rows))
    lines = out.read_text().splitlines()
    assert lines[0] == HEADER
    assert [line.split("\t")[:2] for line in lines[1:]] == [["S", "G3"], ["S", "G1"]]
    assert lines[1].split("\t")[GENOME_STATS_COLUMNS.index("reads_mapped") + 1] == "7"
    assert not out.with_name("presence.tsv.tmp").exists()


def test_nothing_present_is_a_header_alone(tmp_path, database):
    rows = [stats_row("G1", 0.2, presence="absent")]
    out = presence_of(database, profiled(tmp_path, rows))
    assert out.read_text() == HEADER + "\n"


def test_no_reads_mapped_is_a_header_alone_without_profiling(tmp_path, database):
    folder = profiled(tmp_path, [], outcome=NO_READS_MAPPED, reads=0)
    assert not list(folder.glob("*.parquet"))
    out = presence_of(database, folder)
    assert out.read_text() == HEADER + "\n"


def test_another_zipstrain_version_is_refused(tmp_path, database):
    folder = profiled(tmp_path, [stats_row("G1", 0.9)], version="2.1.0")
    with pytest.raises(ProfileError, match="profiled with zipstrain 2.1.0"):
        presence_of(database, folder)


def test_even_an_unprofiled_sample_needs_the_right_version(tmp_path, database):
    folder = profiled(tmp_path, [], version="2.1.0", outcome=NO_READS_MAPPED, reads=0)
    with pytest.raises(ProfileError, match="profiled with zipstrain 2.1.0"):
        presence_of(database, folder)


@pytest.mark.parametrize("which", ["profile", "stats"])
@pytest.mark.parametrize(
    "key", ["reference_hash", "stb_hash", "null_model_hash", "gene_hash"]
)
def test_any_hash_differing_in_either_file_is_refused(tmp_path, database, which, key):
    changed = footer(**{f"zipstrain_{key}": "0ther"})
    other = {f"{which}_footer": changed}
    folder = profiled(tmp_path, [stats_row("G1", 0.9)], **other)
    with pytest.raises(ProfileError, match=f"zipstrain_{key} is '0ther'"):
        presence_of(database, folder)
    assert not (tmp_path / "typing" / "S" / "presence.tsv").exists()


def test_a_missing_hash_is_refused(tmp_path, database):
    folder = profiled(
        tmp_path,
        [stats_row("G1", 0.9)],
        stats_footer=footer(zipstrain_gene_hash=None),
    )
    with pytest.raises(ProfileError, match="zipstrain_gene_hash is None"):
        presence_of(database, folder)


def test_other_filters_are_refused(tmp_path, database):
    other = FILTERS.replace('"min_mapq": 0', '"min_mapq": 2')
    folder = profiled(
        tmp_path,
        [stats_row("G1", 0.9)],
        profile_footer=footer(zipstrain_profile_filters=other),
    )
    with pytest.raises(ProfileError, match="profiled with filters"):
        presence_of(database, folder)


def test_filters_are_compared_as_values_not_text(tmp_path, database):
    reordered = json.dumps(dict(reversed(json.loads(FILTERS).items())))
    assert reordered != FILTERS
    folder = profiled(
        tmp_path,
        [stats_row("G1", 0.9)],
        stats_footer=footer(zipstrain_profile_filters=reordered),
    )
    assert presence_of(database, folder).read_text().count("\n") == 2


def test_another_profile_schema_is_refused(tmp_path, database):
    folder = profiled(
        tmp_path,
        [stats_row("G1", 0.9)],
        stats_footer=footer(zipstrain_profile_schema="3"),
    )
    with pytest.raises(ProfileError, match="zipstrain_profile_schema is '3'"):
        presence_of(database, folder)


@pytest.mark.parametrize("name", ["profile", "genome_stats"])
def test_a_missing_parquet_is_refused(tmp_path, database, name):
    folder = profiled(tmp_path, [stats_row("G1", 0.9)])
    (folder / f"S_{name}.parquet").unlink()
    with pytest.raises(ProfileError, match=f"S_{name}.parquet is missing"):
        presence_of(database, folder)


@pytest.mark.parametrize("name", ["profile", "genome_stats"])
def test_a_truncated_parquet_is_refused(tmp_path, database, name):
    folder = profiled(tmp_path, [stats_row("G1", 0.9)])
    path = folder / f"S_{name}.parquet"
    path.write_bytes(path.read_bytes()[:-20])
    with pytest.raises(ProfileError, match="cannot be read as parquet"):
        presence_of(database, folder)


def test_a_missing_column_is_refused(tmp_path, database):
    row = stats_row("G1", 0.9)
    del row["5x_cov_sites"]
    folder = profiled(tmp_path, [row])
    with pytest.raises(ProfileError, match="lacks the column"):
        presence_of(database, folder)


def test_a_presence_call_other_than_present_or_absent_is_refused(tmp_path, database):
    folder = profiled(tmp_path, [stats_row("G1", 0.9, presence="maybe")])
    with pytest.raises(ProfileError, match=r"presence holds \['maybe'\]"):
        presence_of(database, folder)


def test_a_folder_for_another_sample_is_refused(tmp_path, database):
    folder = profiled(tmp_path, [stats_row("G1", 0.9)], sample="S")
    with pytest.raises(ProfileError, match="status.tsv is for S"):
        presence_of(database, folder, sample="T")
