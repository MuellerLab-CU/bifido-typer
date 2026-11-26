"""Which files pair with which. Every test also checks every file is accounted for."""

import gzip
import os

import pytest
from conftest import OLD, fastq, pair

from bifido_typer.project.fastq import find, parse, scan
from bifido_typer.project.samples import PAIRED, SINGLE, Sample


def run(folder, read_type=PAIRED):
    """scan, plus the rule that every FASTQ file is in one row or one comment."""
    result = scan(folder, read_type)
    found, _, _ = find(folder)
    listed = result.fastq_files()
    assert sorted(listed) == sorted(found), "a file is missing or listed twice"
    return result


def ids(result):
    return [s.sample for s in result.samples]


def reasons(result):
    return {e.draft.sample: e.reason for e in result.excluded}


def names(paths):
    return [p.name for p in paths]


# ------------------------------------------------------------------- naming styles


@pytest.mark.parametrize(
    "r1, r2, sample",
    [
        ("baby01_R1.fastq.gz", "baby01_R2.fastq.gz", "baby01"),
        ("baby01.R1.fq.gz", "baby01.R2.fq.gz", "baby01"),
        ("baby01-r1.fastq", "baby01-r2.fastq", "baby01"),
        ("SRR123_1.fastq.gz", "SRR123_2.fastq.gz", "SRR123"),
        ("S12_S3_L001_R1_001.fastq.gz", "S12_S3_L001_R2_001.fastq.gz", "S12_S3"),
        ("S12_S3_R1_001.fastq.gz", "S12_S3_R2_001.fastq.gz", "S12_S3"),
    ],
)
def test_naming_styles(tmp_path, r1, r2, sample):
    pair(tmp_path, r1, r2)
    result = run(tmp_path)
    assert result.samples == [
        Sample(sample, PAIRED, (tmp_path / r1,), (tmp_path / r2,))
    ]
    assert result.excluded == []


def test_singletons_are_recorded(tmp_path):
    pair(tmp_path, "SRR1_1.fastq.gz", "SRR1_2.fastq.gz")
    fastq(tmp_path / "SRR1.fastq.gz", ids=["other"])
    [sample] = run(tmp_path).samples
    assert sample.fastq_unpaired == tmp_path / "SRR1.fastq.gz"


def test_several_samples_and_subfolders(tmp_path):
    pair(tmp_path / "run1", "a_R1.fq.gz", "a_R2.fq.gz")
    pair(tmp_path / "run2" / "deep", "b_R1.fq.gz", "b_R2.fq.gz")
    assert ids(run(tmp_path)) == ["a", "b"]


def test_paths_are_absolute_and_keep_symlink_names(tmp_path):
    real = tmp_path / "store"
    pair(real, "x_R1.fq.gz", "x_R2.fq.gz")
    links = tmp_path / "links"
    links.mkdir()
    for name in ("x_R1.fq.gz", "x_R2.fq.gz"):
        (links / name).symlink_to(real / name)
    os.chdir(tmp_path)
    [sample] = run(links.relative_to(tmp_path)).samples
    assert sample.fastq_1 == (links / "x_R1.fq.gz",)


# -------------------------------------------------------------------------- lanes


def lanes(folder, key, r1_lanes, r2_lanes, part="001", **options):
    for lane in r1_lanes:
        fastq(
            folder / f"{key}_L00{lane}_R1_{part}.fastq.gz",
            mate=1,
            start=lane * 100,
            **options,
        )
    for lane in r2_lanes:
        fastq(
            folder / f"{key}_L00{lane}_R2_{part}.fastq.gz",
            mate=2,
            start=lane * 100,
            **options,
        )


def test_lanes_are_merged_in_order(tmp_path):
    lanes(tmp_path, "S12_S3", [2, 1, 3], [3, 1, 2])
    [sample] = run(tmp_path).samples
    assert names(sample.fastq_1) == [
        f"S12_S3_L00{i}_R1_001.fastq.gz" for i in (1, 2, 3)
    ]
    assert names(sample.fastq_2) == [
        f"S12_S3_L00{i}_R2_001.fastq.gz" for i in (1, 2, 3)
    ]


def test_lane_numbers_sort_as_numbers(tmp_path):
    for lane in (9, 10):
        for mate in (1, 2):
            fastq(
                tmp_path / f"S_S1_L{lane:03d}_R{mate}_001.fq.gz", mate=mate, start=lane
            )
    [sample] = run(tmp_path).samples
    assert names(sample.fastq_1) == ["S_S1_L009_R1_001.fq.gz", "S_S1_L010_R1_001.fq.gz"]


def test_parts_are_merged_like_lanes(tmp_path):
    for lane in (1, 2):
        for part in (1, 2):
            for mate in (1, 2):
                name = f"S_S1_L00{lane}_R{mate}_00{part}.fastq.gz"
                fastq(tmp_path / name, mate=mate, start=lane * 10 + part)
    [sample] = run(tmp_path).samples
    assert names(sample.fastq_2) == [
        "S_S1_L001_R2_001.fastq.gz",
        "S_S1_L001_R2_002.fastq.gz",
        "S_S1_L002_R2_001.fastq.gz",
        "S_S1_L002_R2_002.fastq.gz",
    ]
    assert [n.replace("R1", "R2") for n in names(sample.fastq_1)] == names(
        sample.fastq_2
    )


def test_lanes_with_equal_counts_but_different_numbers(tmp_path):
    lanes(tmp_path, "S_S1", [1, 2], [1, 3])
    result = run(tmp_path)
    assert result.samples == []
    assert reasons(result) == {"S_S1": "R1 and R2 are not from the same lanes or parts"}


@pytest.mark.parametrize("r1, r2", [([1, 2], [1]), ([1], [1, 2])])
def test_a_missing_lane(tmp_path, r1, r2):
    lanes(tmp_path, "S_S1", r1, r2)
    assert (
        reasons(run(tmp_path))["S_S1"]
        == "R1 and R2 are not from the same lanes or parts"
    )


def test_an_empty_lane(tmp_path):
    lanes(tmp_path, "S_S1", [1], [1])
    for mate in (1, 2):
        path = tmp_path / f"S_S1_L002_R{mate}_001.fastq.gz"
        path.write_bytes(gzip.compress(b""))
    assert reasons(run(tmp_path))["S_S1"] == (
        "S_S1_L002_R1_001.fastq.gz, S_S1_L002_R2_001.fastq.gz: holds no reads"
    )


def test_lanes_whose_reads_do_not_match(tmp_path):
    lanes(tmp_path, "S_S1", [1], [1])
    fastq(tmp_path / "S_S1_L002_R1_001.fastq.gz", ids=["a", "b"])
    fastq(tmp_path / "S_S1_L002_R2_001.fastq.gz", ids=["a", "c"])
    assert "read IDs differ at read 2" in reasons(run(tmp_path))["S_S1"]


def test_lanes_in_two_folders(tmp_path):
    lanes(tmp_path / "x", "S_S1", [1], [1])
    lanes(tmp_path / "y", "S_S1", [2], [2])
    assert "the same sample name in 2 folders" in reasons(run(tmp_path))["S_S1"]


def test_index_reads_are_not_samples(tmp_path):
    lanes(tmp_path, "S_S1", [1], [1])
    fastq(tmp_path / "S_S1_L001_I1_001.fastq.gz")
    result = run(tmp_path)
    assert ids(result) == ["S_S1"]
    assert reasons(result) == {
        "S_S1_L001_I1_001": "Illumina index read (barcodes, not sample DNA)"
    }


# -------------------------------------------------------------- what is refused


@pytest.mark.parametrize(
    "files, reason",
    [
        (["a_R1.fq.gz"], "R1 with no R2"),
        (["a_R2.fq.gz"], "R2 with no R1"),
        (["a.fq.gz"], "no R1 or R2 in the name"),
        (["a_R1.fq.gz", "a_R1.fastq.gz", "a_R2.fq.gz"], "two files for the same read"),
        (["a_R1.fq.gz", "a.R2.fq.gz", "a-R2.fq.gz"], "two files for the same read"),
    ],
)
def test_refused_groups(tmp_path, files, reason):
    for name in files:
        fastq(tmp_path / name, mate=2 if "2." in name else 1)
    result = run(tmp_path)
    assert result.samples == []
    assert list(reasons(result).values()) == [reason] or reason in str(reasons(result))


@pytest.mark.parametrize(
    "name",
    [
        "S_R1_val_1.fq.gz",
        "S_R2_val_2.fq.gz",
        "S_R1_unpaired_1.fq.gz",
        "S_unpaired.fq.gz",
        "S_1P.fq.gz",
        "S_2U.fastq.gz",
        "S_R1.trimmed.fq.gz",
        "S_paired_R1.fq.gz",
        "S.unpaired.fastq.gz",
    ],
)
def test_trimmer_output_is_not_guessed(tmp_path, name):
    fastq(tmp_path / name)
    [excluded] = run(tmp_path).excluded
    assert excluded.reason.startswith("looks like trimmer output")


@pytest.mark.parametrize("name", ["S_R1.fastq.bz2", "S_R1.fq.zst", "S_R1.FASTQ.XZ"])
def test_other_compressions_are_listed_not_dropped(tmp_path, name):
    (tmp_path / name).write_bytes(b"x")
    [excluded] = run(tmp_path).excluded
    assert "format not used here" in excluded.reason


def test_unrelated_files_with_mate_like_names(tmp_path):
    # Two visits of one infant: the names say pair, the reads say no.
    fastq(tmp_path / "visit_1.fq.gz", ids=["x1", "x2"])
    fastq(tmp_path / "visit_2.fq.gz", ids=["y1", "y2"])
    assert "read IDs differ at read 1" in reasons(run(tmp_path))["visit"]


def test_files_trimmed_separately(tmp_path):
    one = [f"r{i}" for i in range(600)]
    fastq(tmp_path / "s_R1.fq.gz", ids=one)
    fastq(tmp_path / "s_R2.fq.gz", ids=one[:399] + one[400:])
    assert "differ at read 400" in reasons(run(tmp_path))["s"]


def test_one_mate_ends_first(tmp_path):
    one = [f"r{i}" for i in range(500)]
    fastq(tmp_path / "s_R1.fq.gz", ids=one)
    fastq(tmp_path / "s_R2.fq.gz", ids=one[:300])
    assert "R2 ends first, after 300 reads" in reasons(run(tmp_path))["s"]


def test_old_quality_encoding(tmp_path):
    pair(tmp_path, "s_R1.fq.gz", "s_R2.fq.gz", quality=OLD)
    assert "phred+64; only phred+33 is accepted" in reasons(run(tmp_path))["s"]


def test_quality_that_cannot_be_told_follows_the_setting_and_is_named(tmp_path):
    # Simulated reads often have one constant quality, which fits both encodings.
    pair(tmp_path, "sim_R1.fq.gz", "sim_R2.fq.gz", quality="IIIIIIIIII")
    pair(tmp_path, "real_R1.fq.gz", "real_R2.fq.gz", start=50)
    result = run(tmp_path)
    assert ids(result) == ["real", "sim"]
    assert result.quality_assumed == ("sim",)
    assert result.quality == "phred33"


def test_clear_evidence_wins_over_the_setting(tmp_path):
    pair(tmp_path, "s_R1.fq.gz", "s_R2.fq.gz", quality=OLD)
    result = run(tmp_path)
    assert result.samples == []
    assert result.quality_assumed == ()


def test_one_file_that_cannot_be_told_is_enough_to_be_named(tmp_path):
    fastq(tmp_path / "s_R1.fq.gz", quality="IIIIIIIIII")
    fastq(tmp_path / "s_R2.fq.gz", mate=2)
    assert run(tmp_path).quality_assumed == ("s",)


def test_only_phred33_can_be_assumed(tmp_path):
    with pytest.raises(ValueError, match="quality_encoding is 'phred64'"):
        scan(tmp_path, PAIRED, quality="phred64")


def test_a_broken_singleton_is_reported_not_dropped(tmp_path):
    pair(tmp_path, "s_1.fq.gz", "s_2.fq.gz")
    (tmp_path / "s.fq.gz").write_bytes(b"broken")
    assert "s.fq.gz cannot be read" in reasons(run(tmp_path))["s"]


@pytest.mark.parametrize(
    "good", ["S_pairedend_R1", "unpaired_study_R1", "trimmedia_1", "S_1P0_R1"]
)
def test_words_that_only_contain_trimmer_words_are_fine(tmp_path, good):
    pair(tmp_path, f"{good}.fq.gz", f"{good[:-1]}2.fq.gz")
    assert len(run(tmp_path).samples) == 1


@pytest.mark.parametrize("bad", ["a,b", "a b", "-a", "a#b"])
def test_names_that_are_not_allowed(tmp_path, bad):
    pair(tmp_path, f"{bad}_R1.fq.gz", f"{bad}_R2.fq.gz")
    result = run(tmp_path)
    assert result.samples == []


def test_a_name_that_differs_only_in_case(tmp_path):
    pair(tmp_path / "x", "Baby_R1.fq.gz", "Baby_R2.fq.gz")
    pair(tmp_path / "y", "baby_R1.fq.gz", "baby_R2.fq.gz", start=50)
    result = run(tmp_path)
    assert result.samples == []
    assert all("only in upper or lower case" in r for r in reasons(result).values())


def test_a_path_with_a_comma_in_a_folder(tmp_path):
    pair(tmp_path / "a,b", "s_R1.fq.gz", "s_R2.fq.gz")
    assert "comma" in reasons(run(tmp_path))["s"]


# ----------------------------------------------------------- what is not a sample


def test_hidden_and_other_files(tmp_path):
    pair(tmp_path, "s_R1.fq.gz", "s_R2.fq.gz")
    (tmp_path / "._s_R1.fq.gz").write_bytes(b"\x00macOS")
    (tmp_path / ".snakemake").mkdir()
    (tmp_path / "visible").mkdir()
    fastq(tmp_path / ".snakemake" / "x_R1.fq.gz")
    (tmp_path / "md5sum.txt").write_text("x")
    result = run(tmp_path)
    assert ids(result) == ["s"]
    assert result.excluded == []
    assert names(result.other_files) == ["md5sum.txt"]
    assert set(names(result.hidden)) == {".snakemake", "._s_R1.fq.gz"}


def test_a_draft_keeps_its_singleton_apart(tmp_path):
    fastq(tmp_path / "a_R1.fq.gz")
    fastq(tmp_path / "a.fq.gz")
    [excluded] = run(tmp_path).excluded
    assert excluded.reason == "R1 with no R2"
    assert names(excluded.draft.fastq_1) == ["a_R1.fq.gz"]
    assert excluded.draft.fastq_unpaired.name == "a.fq.gz"


def test_two_singletons(tmp_path):
    pair(tmp_path, "a_1.fq.gz", "a_2.fq.gz")
    fastq(tmp_path / "a.fq.gz")
    fastq(tmp_path / "a.fastq.gz")
    [excluded] = run(tmp_path).excluded
    assert excluded.reason == "2 files without R1 or R2 in the name"


def test_illumina_and_other_names_for_one_sample(tmp_path):
    pair(tmp_path, "S_S1_L001_R1_001.fq.gz", "S_S1_L001_R2_001.fq.gz")
    fastq(tmp_path / "S_S1.fq.gz")
    reason = reasons(run(tmp_path))["S_S1"]
    assert reason == "Illumina and other naming styles mixed for one sample"


def test_progress_is_reported(tmp_path):
    pair(tmp_path, "a_R1.fq.gz", "a_R2.fq.gz")
    seen = []
    scan(tmp_path, PAIRED, progress=lambda *done: seen.append(done))
    assert seen == [(1, 2), (2, 2)]


def test_single_end_refuses_a_file_and_its_unnamed_mate(tmp_path):
    fastq(tmp_path / "s.fq.gz")
    fastq(tmp_path / "s_2.fq.gz", mate=2)
    result = run(tmp_path, SINGLE)
    assert result.samples == []
    assert "same read IDs" in reasons(result)["s"]


def test_an_empty_folder(tmp_path):
    result = run(tmp_path)
    assert (result.samples, result.excluded) == ([], [])


# -------------------------------------------------------------------- single-end


def test_single_end(tmp_path):
    fastq(tmp_path / "SRR1.fastq.gz")
    fastq(tmp_path / "baby_R1.fq.gz")
    assert ids(run(tmp_path, SINGLE)) == ["SRR1", "baby_R1"]


def test_single_end_illumina_lanes_are_merged(tmp_path):
    lanes(tmp_path, "S_S1", [2, 1], [])
    [sample] = run(tmp_path, SINGLE).samples
    assert sample.sample == "S_S1"
    assert names(sample.fastq_1) == [
        "S_S1_L001_R1_001.fastq.gz",
        "S_S1_L002_R1_001.fastq.gz",
    ]


def test_single_end_refuses_a_real_pair(tmp_path):
    pair(tmp_path, "s_1.fq.gz", "s_2.fq.gz")
    result = run(tmp_path, SINGLE)
    assert result.samples == []
    assert "same read IDs, so these are a pair" in reasons(result)["s_1"]


def test_single_end_refuses_illumina_r2(tmp_path):
    lanes(tmp_path, "S_S1", [1], [1])
    assert "has R2 files, so it is paired" in reasons(run(tmp_path, SINGLE))["S_S1"]


def test_single_end_keeps_unrelated_mate_like_names_apart(tmp_path):
    fastq(tmp_path / "visit_1.fq.gz", ids=["x"])
    fastq(tmp_path / "visit_2.fq.gz", ids=["y"])
    result = run(tmp_path, SINGLE)
    assert ids(result) == ["visit_1"]
    assert "named as read 2" in reasons(result)["visit_2"]


def test_single_end_still_checks_encoding(tmp_path):
    fastq(tmp_path / "s.fq.gz", quality=OLD)
    assert "phred+64" in reasons(run(tmp_path, SINGLE))["s"]


def test_an_unknown_read_type():
    with pytest.raises(ValueError):
        scan(".", "both")


@pytest.mark.parametrize(
    "name, key, mate, position",
    [
        ("S12_S3_L004_R2_002.fastq.gz", "S12_S3", 2, (4, 2)),
        ("my_sample_S12_L001_R1_001.fq.gz", "my_sample_S12", 1, (1, 1)),
        ("S12_S3_R1_001.fastq.gz", "S12_S3", 1, (0, 1)),
        ("x_R2.fq", "x", 2, (0, 0)),
        ("x_2.fq", "x", 2, (0, 0)),
        ("x.fq", "x", None, (0, 0)),
    ],
)
def test_parse(tmp_path, name, key, mate, position):
    parsed = parse(tmp_path / name)
    assert (parsed.key, parsed.mate, parsed.position) == (key, mate, position)
