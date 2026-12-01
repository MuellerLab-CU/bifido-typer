from pathlib import Path

import pytest

from bifido_typer.database.layout import open_layout
from bifido_typer.database.manifest import read_manifest
from bifido_typer.errors import ManifestError
from bifido_typer.project.samples import Sample
from bifido_typer.stages.mapping import (
    bowtie2_reads,
    keep_bams_setting,
    mapping_settings,
    quality_flag,
)


def settings(database, **changes):
    layout = open_layout(database)
    manifest = read_manifest(layout.manifest)
    manifest.update(changes)
    for key, value in changes.items():
        if value is None:
            del manifest[key]
    return mapping_settings(layout, manifest)


# ---------------------------------------------------------------- the settings


def test_maps_against_the_fasta_in_reference(database):
    found = settings(database)
    assert found.index == database.resolve() / "reference" / "ref.fna"
    assert found.view_flags == ("-F", "4")


def test_only_the_fasta_name_counts(database):
    # As in db verify: the folder is always reference/, whatever the path says.
    found = settings(database, reference_fasta="elsewhere/ref.fna")
    assert found.index == database.resolve() / "reference" / "ref.fna"


@pytest.mark.parametrize(
    "key", ["reference_fasta", "bowtie2_extra_args", "samtools_view_flags"]
)
def test_a_missing_setting_is_refused(database, key):
    with pytest.raises(ManifestError, match=f"manifest.tsv lacks {key}"):
        settings(database, **{key: None})


@pytest.mark.parametrize("extra", ["--very-sensitive", "--local", "None", " none"])
def test_bowtie2_settings_other_than_the_defaults_are_refused(database, extra):
    with pytest.raises(ManifestError, match="maps only with bowtie2's defaults"):
        settings(database, bowtie2_extra_args=extra)


@pytest.mark.parametrize("flags", ["-F 4 -q 10", "-F4", "-F 0x904", "-q 10"])
def test_samtools_filters_other_than_mapped_reads_are_refused(database, flags):
    with pytest.raises(ManifestError, match="filters only with '-F 4'"):
        settings(database, samtools_view_flags=flags)


# ------------------------------------------------------------------- the reads


def test_a_pair_is_given_as_mates():
    sample = Sample("s", "paired", (Path("/r/a_1.fq.gz"),), (Path("/r/a_2.fq.gz"),))
    assert bowtie2_reads(sample) == ["-1", "/r/a_1.fq.gz", "-2", "/r/a_2.fq.gz"]


def test_lanes_are_joined_with_commas_in_the_same_order():
    sample = Sample(
        "s",
        "paired",
        (Path("/r/L1_R1.fq.gz"), Path("/r/L2_R1.fq.gz")),
        (Path("/r/L1_R2.fq.gz"), Path("/r/L2_R2.fq.gz")),
    )
    assert bowtie2_reads(sample) == [
        "-1",
        "/r/L1_R1.fq.gz,/r/L2_R1.fq.gz",
        "-2",
        "/r/L1_R2.fq.gz,/r/L2_R2.fq.gz",
    ]


def test_a_pairs_unpaired_file_is_not_mapped():
    sample = Sample(
        "s",
        "paired",
        (Path("/r/a_1.fq.gz"),),
        (Path("/r/a_2.fq.gz"),),
        fastq_unpaired=Path("/r/a.fq.gz"),
    )
    assert "/r/a.fq.gz" not in " ".join(bowtie2_reads(sample))
    assert "-U" not in bowtie2_reads(sample)


def test_single_end_reads_are_unpaired():
    sample = Sample("s", "single", (Path("/r/a.fq.gz"), Path("/r/b.fq.gz")))
    assert bowtie2_reads(sample) == ["-U", "/r/a.fq.gz,/r/b.fq.gz"]


# ----------------------------------------------------------------- the quality


def test_quality_encoding_becomes_bowtie2s_flag():
    assert quality_flag("phred33") == "--phred33"


@pytest.mark.parametrize("encoding", ["phred64", "Phred33", "solexa", ""])
def test_other_quality_encodings_are_refused(encoding):
    with pytest.raises(ValueError, match="quality_encoding"):
        quality_flag(encoding)


# ------------------------------------------------------------------- keep_bams


@pytest.mark.parametrize(
    "value, kept", [(True, True), (False, False), ("true", True), ("false", False)]
)
def test_keep_bams_from_the_config_file_or_the_command_line(value, kept):
    assert keep_bams_setting(value) is kept


@pytest.mark.parametrize("value", ["yes", "True", "1", 1, 0, None, ""])
def test_keep_bams_refuses_anything_that_might_mean_either(value):
    with pytest.raises(ValueError, match="expected true or false"):
        keep_bams_setting(value)
