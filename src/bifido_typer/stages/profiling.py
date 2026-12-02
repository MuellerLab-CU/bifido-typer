"""Stage 1, profiling: zipstrain's arguments, and the checks on what it wrote.

A query must be profiled exactly as the database was, and zipstrain 2.0.0 checks
neither half of that: it accepts a profile with other hashes or other filters
and compares it without a word (docs/invariants.md). So the settings come from
the manifest, never from zipstrain's defaults, and `presence` checks the result
before anything reads it.

zipstrain_profile writes one folder per sample, results/profile/<sample>/:
  status.tsv                       always: what was done, and why
  <sample>_profile.parquet         only when profiled
  <sample>_genome_stats.parquet    only when profiled
"""

import json
import os
from dataclasses import dataclass, fields
from pathlib import Path

from bifido_typer.database.layout import Layout
from bifido_typer.database.manifest import Presence, presence, profile_filters
from bifido_typer.errors import ManifestError, ProfileError

# Database v1.0.2's profiling. The manifest records both; this version knows
# how to reproduce only these.
PROFILER_BACKEND = "python"
PROFILE_SNVS = "false"

# zipstrain 2.0.0's genome_stats columns, read by name: 2.0 renamed columns
# without documenting it, so a missing one is an error, not a quiet NaN.
GENOME_STATS_COLUMNS = (
    "genome",
    "coverage",
    "coverage_median",
    "coverage_std",
    "breadth",
    "genome_length",
    "gap_mean",
    "gap_std",
    "5x_cov_sites",
    "heterogeneity",
    "ber",
    "fug",
    "reads_mapped",
    "ref_ani",
    "conANI_reference",
    "SNS_count",
    "SNV_count",
    "presence",
)
PRESENT, ABSENT = "present", "absent"

# The parquet footer key of each hash, and its key in profiling_contract.json.
HASHES = {
    "zipstrain_reference_hash": "reference_hash",
    "zipstrain_stb_hash": "stb_hash",
    "zipstrain_null_model_hash": "null_model_hash",
    "zipstrain_gene_hash": "gene_hash",
}
FILTERS_KEY = "zipstrain_profile_filters"
SCHEMA_KEY = "zipstrain_profile_schema"

# status.tsv's outcomes.
PROFILED = "profiled"
# zipstrain 2.0.0 cannot profile a BAM with no reads: it fails, writes no
# genome_stats, and still exits 0 (measured 2026-12-02). Nothing mapped is a
# result, a negative control's, so zipstrain is not run and this is recorded.
NO_READS_MAPPED = "no_reads_mapped"
STATUS_KEYS = ("sample", "zipstrain_version", "mapped_reads", "outcome")


@dataclass(frozen=True)
class Profiling:
    fasta: Path
    stb: Path
    bed: Path
    genome_lengths: Path
    null_model: Path
    contract: Path  # profiling_contract.json
    flags: tuple[str, ...]  # the filters and presence thresholds, as zipstrain's


def profile_settings(layout: Layout, manifest: dict[str, str]) -> Profiling:
    """How to profile for this database, or ManifestError if this version cannot."""
    keys = ("reference_fasta", "reference_stb", "profiler_backend", "profile_snvs")
    missing = [key for key in keys if not manifest.get(key)]
    if missing:
        raise ManifestError(f"manifest.tsv lacks {', '.join(missing)}")
    if manifest["profiler_backend"] != PROFILER_BACKEND:
        raise ManifestError(
            f"manifest.tsv: profiler_backend is {manifest['profiler_backend']!r}; "
            f"this version of bifido-typer profiles only with {PROFILER_BACKEND!r}"
        )
    if manifest["profile_snvs"] != PROFILE_SNVS:
        raise ManifestError(
            f"manifest.tsv: profile_snvs is {manifest['profile_snvs']!r}; this "
            f"version of bifido-typer profiles only without SNVs ({PROFILE_SNVS!r})"
        )
    filters = profile_filters(manifest)
    thresholds = presence(manifest)
    flags = [
        "--backend", PROFILER_BACKEND,
        "--no-snvs",
        "--min-mapq", str(filters.min_mapq),
        "--min-baseq", str(filters.min_baseq),
        "--min-read-ani", str(filters.min_read_ani),
        "--min-freq", str(filters.min_freq),
        "--read-inclusion", filters.read_inclusion,
    ]  # fmt: skip
    for field in fields(Presence):
        flag = "--presence-" + field.name.replace("_", "-")
        flags += [flag, str(getattr(thresholds, field.name))]
    # Not --gene-info-table: the database was profiled without one (gene_hash
    # NA, store_has_gene_ranges false), and the stores compute whole-genome
    # metrics only, so it could only make the query's gene_hash differ.
    return Profiling(
        # Only the names count, as in `db verify`: the folder is always reference/.
        fasta=layout.reference / Path(manifest["reference_fasta"]).name,
        stb=layout.reference / Path(manifest["reference_stb"]).name,
        bed=layout.assets / "genomes_bed_file.bed",
        genome_lengths=layout.assets / "genome_lengths.parquet",
        null_model=layout.assets / "null_model.parquet",
        contract=layout.assets / "profiling_contract.json",
        flags=tuple(flags),
    )


# ------------------------------------------------------------------ the checks


def read_status(folder: Path) -> dict[str, str]:
    """status.tsv, as zipstrain_profile writes it, or ProfileError."""
    path = folder / "status.tsv"
    if not path.is_file():
        raise ProfileError(f"{path} is missing")
    lines = path.read_text().splitlines()
    rows = [line.split("\t") for line in lines[1:]]
    if lines[:1] != ["key\tvalue"] or any(len(row) != 2 for row in rows):
        raise ProfileError(f"{path} is not a key/value table")
    status = dict(rows)
    if sorted(status) != sorted(STATUS_KEYS) or len(rows) != len(STATUS_KEYS):
        raise ProfileError(f"{path} has {', '.join(status)}; expected {STATUS_KEYS}")
    if status["outcome"] not in (PROFILED, NO_READS_MAPPED):
        raise ProfileError(f"{path}: unknown outcome {status['outcome']!r}")
    if not status["mapped_reads"].isdigit():
        raise ProfileError(f"{path}: mapped_reads is {status['mapped_reads']!r}")
    # The two must agree, or one of them is wrong.
    if (status["mapped_reads"] == "0") != (status["outcome"] == NO_READS_MAPPED):
        raise ProfileError(
            f"{path}: outcome {status['outcome']} with "
            f"{status['mapped_reads']} mapped reads"
        )
    return status


def _footer(path: Path) -> dict[str, str]:
    """A parquet's key/value metadata, or ProfileError if it cannot be read.

    Not pq.read_schema(path).metadata, which is empty for zipstrain's files: a
    check using it reports every hash as different (measured 2026-11-30).
    """
    import pyarrow.parquet as pq

    if not path.is_file():
        raise ProfileError(f"{path} is missing")
    try:
        metadata = pq.ParquetFile(path).metadata.metadata or {}
    except Exception as exc:  # pyarrow raises several kinds for a bad file
        # A parquet truncated by a kill exists but has no valid footer.
        raise ProfileError(f"{path} cannot be read as parquet: {exc}") from None
    return {key.decode(): value.decode() for key, value in metadata.items()}


def check_footer(
    path: Path, contract: dict[str, str], manifest: dict[str, str]
) -> None:
    """The profile was made as the database's were, or ProfileError.

    Two things must match and zipstrain checks neither: the four hashes, and the
    filters, which change popANI yet are covered by no hash.
    """
    footer = _footer(path)
    for key, name in HASHES.items():
        if name not in contract:
            raise ProfileError(f"profiling_contract.json lacks {name}")
        if footer.get(key) != contract[name]:
            raise ProfileError(
                f"{path.name}: {key} is {footer.get(key)!r}, but the database's "
                f"is {contract[name]!r}. It was not profiled against this "
                f"database's reference and assets, so it cannot be compared."
            )
    try:
        found = json.loads(footer.get(FILTERS_KEY, ""))
    except json.JSONDecodeError:
        raise ProfileError(
            f"{path.name}: {FILTERS_KEY} is missing or not JSON"
        ) from None
    # Parsed values, not text: the same filters may be written in another order.
    wanted = json.loads(manifest["profile_filters"])
    if found != wanted:
        raise ProfileError(
            f"{path.name}: profiled with filters {found}, but the database with "
            f"{wanted}. Its alleles were counted differently, so popANI would be."
        )
    schema = manifest.get("profile_schema")
    if schema and footer.get(SCHEMA_KEY) != schema:
        raise ProfileError(
            f"{path.name}: {SCHEMA_KEY} is {footer.get(SCHEMA_KEY)!r}; the "
            f"database's is {schema!r}"
        )


def present_rows(path: Path) -> list[dict]:
    """genome_stats' rows called present, most breadth first."""
    import pyarrow.parquet as pq

    table = pq.read_table(path)
    missing = [name for name in GENOME_STATS_COLUMNS if name not in table.column_names]
    if missing:
        raise ProfileError(f"{path.name} lacks the column(s) {', '.join(missing)}")
    rows = table.select(list(GENOME_STATS_COLUMNS)).to_pylist()
    # Anything else is a zipstrain whose call means something else, not "absent".
    calls = {row["presence"] for row in rows}
    if not calls <= {PRESENT, ABSENT}:
        raise ProfileError(
            f"{path.name}: presence holds {sorted(map(str, calls - {PRESENT, ABSENT}))}"
            f"; expected only {PRESENT} or {ABSENT}"
        )
    found = [row for row in rows if row["presence"] == PRESENT]
    return sorted(found, key=lambda row: (-row["breadth"], row["genome"]))


def _cell(value: object) -> str:
    if value is None:
        return "NA"
    return str(value)


def write_presence(
    folder: Path, sample: str, layout: Layout, manifest: dict[str, str], out: Path
) -> list[dict]:
    """Check one sample's profiling and write its presence.tsv.

    The references the sample was found to carry: zipstrain's genome_stats rows
    called present, with the sample's name in front. A sample in which nothing
    was found, or nothing mapped, gets the header alone: that is a result (a
    negative control's), unlike a missing or unreadable file, which is a failure.
    Written under a temporary name and renamed, so it exists only when complete.
    """
    status = read_status(folder)
    if status["sample"] != sample:
        raise ProfileError(f"{folder}/status.tsv is for {status['sample']}")
    wanted = manifest.get("zipstrain_version")
    if status["zipstrain_version"] != wanted:
        raise ProfileError(
            f"{sample} was profiled with zipstrain {status['zipstrain_version']}, "
            f"but the database was built with {wanted}. Profiles from another "
            f"version are not known to be comparable."
        )
    rows: list[dict] = []
    if status["outcome"] == PROFILED:
        contract = json.loads(
            layout.assets.joinpath("profiling_contract.json").read_text()
        )
        stats = folder / f"{sample}_genome_stats.parquet"
        # Both files: the pilot checked only the first, and a task killed
        # between the two writes left a sample that could never recover.
        for path in (folder / f"{sample}_profile.parquet", stats):
            check_footer(path, contract, manifest)
        rows = present_rows(stats)
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".tmp")
    lines = ["\t".join(("sample", *GENOME_STATS_COLUMNS))]
    lines += [
        "\t".join((sample, *(_cell(row[name]) for name in GENOME_STATS_COLUMNS)))
        for row in rows
    ]
    tmp.write_text("\n".join(lines) + "\n")
    os.replace(tmp, out)
    return rows
