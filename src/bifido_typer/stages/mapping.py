"""Stage 1, mapping: the arguments the `map` rule gives bowtie2 and samtools.

A query must be mapped exactly as the database's own reads were, or its
alleles, and so its popANI, differ. The manifest says how that was; this
version knows how to reproduce only one way, so anything else is refused
before a single job starts, not mapped approximately.
"""

from dataclasses import dataclass
from pathlib import Path

from bifido_typer.database.layout import Layout
from bifido_typer.errors import ManifestError
from bifido_typer.project.samples import PAIRED, QUALITY_SETTINGS, Sample

# Database v1.0.2's mapping: bowtie2 with its defaults (end-to-end,
# --sensitive, best alignment per read), then only mapped reads kept.
BOWTIE2_EXTRA_ARGS = "none"
SAMTOOLS_VIEW_FLAGS = ("-F", "4")


@dataclass(frozen=True)
class Mapping:
    index: Path  # what bowtie2 -x takes: the FASTA's path, without .1.bt2
    view_flags: tuple[str, ...]  # for samtools view


def mapping_settings(layout: Layout, manifest: dict[str, str]) -> Mapping:
    """How to map for this database, or ManifestError if this version cannot."""
    keys = ("reference_fasta", "bowtie2_extra_args", "samtools_view_flags")
    missing = [key for key in keys if not manifest.get(key)]
    if missing:
        raise ManifestError(f"manifest.tsv lacks {', '.join(missing)}")
    extra = manifest["bowtie2_extra_args"]
    if extra != BOWTIE2_EXTRA_ARGS:
        raise ManifestError(
            f"manifest.tsv: bowtie2_extra_args is {extra!r}; this version of "
            f"bifido-typer maps only with bowtie2's defaults "
            f"({BOWTIE2_EXTRA_ARGS!r})"
        )
    flags = manifest["samtools_view_flags"]
    if flags != " ".join(SAMTOOLS_VIEW_FLAGS):
        raise ManifestError(
            f"manifest.tsv: samtools_view_flags is {flags!r}; this version of "
            f"bifido-typer filters only with {' '.join(SAMTOOLS_VIEW_FLAGS)!r}"
        )
    # Only the name counts, as in `db verify`: the folder is always reference/.
    index = layout.reference / Path(manifest["reference_fasta"]).name
    return Mapping(index=index, view_flags=SAMTOOLS_VIEW_FLAGS)


def bowtie2_reads(sample: Sample) -> list[str]:
    """bowtie2's read arguments: -1/-2 for pairs, -U for single-end.

    Lanes are joined with commas, which bowtie2 reads as one input (measured
    on 2.5.5: the same alignments as concatenating the files). A paired
    sample's fastq_unpaired is deliberately not mapped, as decided at init.
    """
    if sample.read_type == PAIRED:
        return [
            "-1",
            ",".join(map(str, sample.fastq_1)),
            "-2",
            ",".join(map(str, sample.fastq_2)),
        ]
    return ["-U", ",".join(map(str, sample.fastq_1))]


def quality_flag(encoding: str) -> str:
    """config.yaml's quality_encoding as bowtie2's flag."""
    if encoding not in QUALITY_SETTINGS:
        raise ValueError(
            f"config.yaml: quality_encoding is {encoding!r}; expected one of "
            f"{', '.join(QUALITY_SETTINGS)}"
        )
    return f"--{encoding}"


def keep_bams_setting(value: object) -> bool:
    """config's keep_bams: true or false.

    YAML gives a bool; `snakemake --config keep_bams=true` gives the text
    "true" (Snakemake 9.24.0), so both spellings are taken, and nothing else:
    "yes" or 1 might be meant either way.
    """
    if isinstance(value, bool):
        return value
    if value in ("true", "false"):
        return value == "true"
    raise ValueError(f"config.yaml: keep_bams is {value!r}; expected true or false")
