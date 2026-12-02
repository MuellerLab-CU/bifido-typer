"""A tiny database, built fresh in a temporary folder for each test.

Two groups with a store, A and B, and a storeless one, C. Only names, presence and
the manifest matter to bifido-typer, so the stores are placeholders.
"""

import json

import pytest

GROUPS = {
    # group: (has_store, number of members)
    "A": (True, 3),
    "B": (True, 2),
    "C": (False, 1),
}
FASTA = "ref.fna"
# As in database v1.0.2's manifest.
PRESENCE = {
    "presence_ber": "0.5",
    "presence_fug": "1.0",
    "presence_min_cov_use_fug": "2.0",
    "presence_min_coverage": "0.1",
}
# As in database v1.0.2's profiling_contract.json.
CONTRACT = {
    "gene_hash": "NA",
    "null_model_hash": "935b18",
    "reference_hash": "8daca2",
    "stb_hash": "bf880a",
}
FILTERS = (
    '{"min_baseq": 13, "min_freq": 0.01, "min_mapq": 0, '
    '"min_read_ani": 0.95, "read_inclusion": "paired"}'
)


def samples(gid):
    return [f"{gid}{i}__s1__d100" for i in range(GROUPS[gid][1])]


def within_group(path, gid, ani=99.0):
    """The build's member-vs-member table: every pair of the group, at one ani."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    names = samples(gid)
    rows = [
        {
            "sample_1": one,
            "sample_2": two,
            "genome": f"ref{gid}",
            "total_positions": 1_000_000,
            "share_allele_pos": 990_000,
            "genome_ani": ani,
            "max_identical_stretch": 100,
        }
        for i, one in enumerate(names)
        for two in names[i + 1 :]
    ]
    pq.write_table(pa.Table.from_pylist(rows), path)


def accessions(gid):
    """The members' accessions, in the order of samples(gid)."""
    return [f"GCF_{gid}{i}.1" for i in range(GROUPS[gid][1])]


def tsv(*rows):
    return "".join("\t".join(str(cell) for cell in row) + "\n" for row in rows)


@pytest.fixture
def database(tmp_path):
    root = tmp_path / "bifido-db-test"
    for folder in ("reference", "assets", "tables", "stores", "profiles"):
        (root / folder).mkdir(parents=True)

    names = [FASTA, f"{FASTA}.fai", "ref.stb"]
    names += [f"{FASTA}.{n}.bt2" for n in ("1", "2", "3", "4", "rev.1", "rev.2")]
    for name in names:
        (root / "reference" / name).write_text("placeholder\n")
    for name in (
        "genomes_bed_file.bed",
        "genome_lengths.parquet",
        "null_model.parquet",
    ):
        (root / "assets" / name).write_text("placeholder\n")
    (root / "assets" / "profiling_contract.json").write_text(json.dumps(CONTRACT))
    (root / "tables" / "double_mapping_report.tsv").write_text("placeholder\n")
    # Each genome named and present on its own group's reference only.
    (root / "tables" / "typing_genome_meta.tsv").write_text(
        tsv(
            (
                "assembly_accession",
                "species_subsp",
                "strain_name",
                "strain_name_source",
                "present_references",
                "n_present",
            ),
            *[
                (acc, f"Species {gid}", f"strain-{acc}", "strain", f"ref{gid}", 1)
                for gid in GROUPS
                for acc in accessions(gid)
            ],
        )
    )

    for gid, (has_store, _) in GROUPS.items():
        if has_store:
            (root / "stores" / gid).mkdir()
            for name in (
                "matrix_db.h5",
                "matrix_compare.duckdb",
                "reference_cleaned.stb",
            ):
                (root / "stores" / gid / name).write_text("placeholder\n")
            within_group(root / "stores" / gid / "within_group.parquet", gid)

    (root / "tables" / "species_groups.tsv").write_text(
        tsv(
            (
                "group_id",
                "reference",
                "ref_species",
                "n_members",
                "has_store",
                "members",
                "member_samples",
            ),
            *[
                (
                    gid,
                    f"ref{gid}",
                    f"Species {gid}",
                    n,
                    store,
                    ";".join(accessions(gid)),
                    ";".join(samples(gid)),
                )
                for gid, (store, n) in GROUPS.items()
            ],
        )
    )
    (root / "profiles" / "C0.parquet").write_text("placeholder\n")
    (root / "profiles.csv").write_text(
        f"profile_name,profile_location\n{samples('C')[0]},profiles/C0.parquet\n"
    )
    (root / "manifest.tsv").write_text(
        tsv(
            ("key", "value"),
            ("database_name", "bifido-db"),
            ("version", "1.0.2"),
            ("zipstrain_version", "2.0.0"),
            ("reference_fasta", f"reference/{FASTA}"),
            ("n_genomes", 6),
            ("n_groups", 3),
            ("bowtie2_extra_args", "none"),
            ("samtools_view_flags", "-F 4"),
            ("store_min_cov", "5"),
            ("store_ani_method", "popani"),
            ("store_calculate", "genome_ani+max_identical_stretch"),
            ("store_compare_kernel", "anchor"),
            *PRESENCE.items(),
            ("profile_filters", FILTERS),
            ("reference_stb", "reference/ref.stb"),
            ("profiler_backend", "python"),
            ("profile_snvs", "false"),
            ("profile_schema", "2"),
            ("compare_backend", "numpy"),
        )
    )
    return root


def write_checksums(root):
    """CHECKSUMS for the database as it is now, as the database pipeline writes it.

    Not part of the fixture: plain `db verify` does not need it, and the fixture
    holds nothing that it does not need.
    """
    import hashlib

    files = sorted(p for p in root.rglob("*") if p.is_file() and p.name != "CHECKSUMS")
    (root / "CHECKSUMS").write_text(
        "".join(
            f"{hashlib.sha256(p.read_bytes()).hexdigest()}  "
            f"{p.relative_to(root).as_posix()}\n"
            for p in files
        )
    )


# ------------------------------------------------------------------- FASTQ files

MODERN = "FF:F,FFF#F"  # phred+33, as Illumina writes it today
OLD = "hhhfhhdhhB"  # the same scores in phred+64, from before about 2011


def fastq(path, n=5, ids=None, quality=MODERN, mate=1, start=0):
    """A small FASTQ file, gzipped if its name ends in .gz. Returns its path."""
    import gzip

    if ids is None:
        ids = [f"A00123:8:HXX:1:1101:{i}:9" for i in range(start, start + n)]
    names = ids
    text = "".join(
        f"@{name} {mate}:N:0:ACGT\nACGTACGTAC\n+\n{quality}\n" for name in names
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.name.lower().endswith(".gz"):
        with gzip.open(path, "wt") as handle:
            handle.write(text)
    else:
        path.write_text(text)
    return path


def pair(folder, r1, r2, **options):
    """R1 and R2 files with the same read IDs."""
    return fastq(folder / r1, mate=1, **options), fastq(folder / r2, mate=2, **options)


# ---------------------------------------------------------------- presence.tsv


def presence_file(folder, sample, *genomes):
    """A sample's presence.tsv listing these genomes as present."""
    from bifido_typer.stages.grouping import PRESENCE_HEADER

    path = folder / sample / "presence.tsv"
    path.parent.mkdir(parents=True, exist_ok=True)
    filler = "\t".join(["1.0"] * (len(PRESENCE_HEADER) - 3))
    rows = "".join(f"{sample}\t{g}\t{filler}\tpresent\n" for g in genomes)
    path.write_text("\t".join(PRESENCE_HEADER) + "\n" + rows)
    return path
