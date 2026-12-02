"""Stage 2, comparison: each species group's samples against its members.

Groups with a store go through zipstrain's three steps on a private copy of
the store (rules/compare.smk). This module holds what is decided before that,
and the checks on what zipstrain wrote after it.

Words: a *sample* is one of the user's metagenomes; a *member* is a database
genome of the group, named like GCF_000196555_1__s1__d100 in the store.
"""

import os
import re
from dataclasses import dataclass
from pathlib import Path

from bifido_typer.database.groups import Group
from bifido_typer.database.layout import Layout
from bifido_typer.database.manifest import contract
from bifido_typer.errors import (
    DatabaseError,
    ManifestError,
    ProfileError,
    ProjectError,
)

# The only backend the stores were built and checked with (manifest
# compare_backend); torch would need its own validation.
COMPARE_BACKEND = "numpy"

# zipstrain 2.0.0's export, read by name: 1.x called the last column
# max_consecutive_length, and nothing announced the rename.
EXPORT_COLUMNS = (
    "sample_1",
    "sample_2",
    "genome",
    "total_positions",
    "share_allele_pos",
    "genome_ani",
    "max_identical_stretch",
)
COMPARISON_COLUMNS = (
    "group_id",
    "sample",
    "member",
    "genome",
    "total_positions",
    "share_allele_pos",
    "genome_ani",
    "max_identical_stretch",
)
SAMPLE_COLUMNS = ("group_id", "sample", "members", "members_compared", "status")

# A sample's outcome within one group. zipstrain 2.0.0 writes no row at all for
# a sample whose coverage leaves nothing to compare (measured 2026-12-02: the
# first 1,000 reads of a sample, appended to the B. longum store, got 0 of 305),
# so "no rows" is a result. It is told apart from "never appended", an error,
# by the store's own list of samples.
COMPARED = "compared"
PARTIAL = "partial"
NO_COMPARABLE_POSITIONS = "no_comparable_positions"

# compare_workdir: empty, a path, or an environment variable with an optional
# path under it. Nothing else, so that no other shell syntax reaches the job.
_WORKDIR = re.compile(
    r"(\$[A-Za-z_][A-Za-z0-9_]*|\$\{[A-Za-z_][A-Za-z0-9_]*\})?(/[^$`\\\"'\n]*)?"
)


@dataclass(frozen=True)
class CompareSettings:
    min_cov: int
    ani_method: str
    calculate: str
    compare_kernel: str  # zipstrain does not check it against the store: we must


def compare_settings(manifest: dict[str, str]) -> CompareSettings:
    """The settings frozen into the stores, or ManifestError."""
    found = contract(manifest)
    backend = manifest.get("compare_backend")
    if backend != COMPARE_BACKEND:
        raise ManifestError(
            f"manifest.tsv: compare_backend is {backend!r}; this version of "
            f"bifido-typer compares only with {COMPARE_BACKEND!r}"
        )
    return CompareSettings(
        min_cov=found.min_cov,
        ani_method=found.ani_method,
        calculate=found.calculate,
        compare_kernel=found.compare_kernel,
    )


def store_files(layout: Layout, group: Group) -> tuple[Path, Path]:
    """The group's matrix_db.h5 and matrix_compare.duckdb, or DatabaseError.

    Both are required. Without matrix_compare.duckdb zipstrain still runs, but
    recomputes every member pair (46,360 for B. longum instead of a few hundred);
    the pilot warned and carried on, this refuses.
    """
    folder = layout.store(group.group_id)
    files = (folder / "matrix_db.h5", folder / "matrix_compare.duckdb")
    missing = [path.name for path in files if not path.is_file()]
    if missing:
        raise DatabaseError(
            f"group {group.group_id} has a store, but {folder} lacks "
            f"{', '.join(missing)}"
        )
    return files


def member_profiles(layout: Layout, group: Group) -> list[tuple[str, Path]]:
    """A storeless group's member profiles, shipped in profiles/, by name.

    zipstrain compares them with the samples directly (--method table); the
    route works on copies, as the store route does.
    """
    import csv

    if not layout.profiles_csv.is_file():
        raise DatabaseError(f"{layout.profiles_csv} is missing")
    with layout.profiles_csv.open(newline="") as handle:
        shipped = {
            row["profile_name"]: layout.root / row["profile_location"]
            for row in csv.DictReader(handle)
        }
    found = []
    for name in group.member_samples:
        if name not in shipped:
            raise DatabaseError(
                f"group {group.group_id} has no store, and profiles.csv lacks its "
                f"member {name}"
            )
        if not shipped[name].is_file():
            raise DatabaseError(f"{shipped[name]} is missing")
        found.append((name, shipped[name]))
    return found


def check_sample_names(samples, groups: list[Group]) -> None:
    """Refuse a sample named like a database member.

    append-matrix-db refuses one too, but only once the group is reached; the
    wrapper `compare --method matrix` would silently skip it and compare the
    member with itself. Stopping at the start is clearer than either.
    """
    members = {name for group in groups for name in group.member_samples}
    clash = sorted(set(samples) & members)
    if clash:
        raise ProjectError(
            f"sample(s) {', '.join(clash)} have the name of a database genome; "
            f"rename them in the sample sheet"
        )


def workdir_setting(value: object) -> tuple[str, str]:
    """config.yaml's compare_workdir, as (environment variable, path).

    "" -> ("", ""): inside the project. "/fast/disk" -> ("", "/fast/disk").
    "$SLURM_SCRATCH" -> ("SLURM_SCRATCH", ""); "${TMPDIR}/x" -> ("TMPDIR", "/x").
    The variable is expanded by the job, on the node that runs it.
    """
    if value is None or value == "":
        return "", ""
    match = isinstance(value, str) and _WORKDIR.fullmatch(value)
    if not match:
        raise ValueError(
            f'config.yaml: compare_workdir is {value!r}; expected "" (inside the '
            f"project), a folder, or an environment variable such as "
            f'"$SLURM_SCRATCH" or "$TMPDIR"'
        )
    variable = (match.group(1) or "").strip("${}")
    return variable, match.group(2) or ""


# zipstrain's own memory budget when the job states none: its default.
ZIPSTRAIN_DEFAULT_MEMORY_GB = 16.0


def zipstrain_memory_gb(mem_mb: object) -> float:
    """zipstrain's --memory-limit-gb for a job given mem_mb (MiB) of memory.

    80% of it, leaving room for Python itself, as the database pipeline did;
    zipstrain's default when the job states no memory (a laptop run). Without a
    profile, Snakemake's own default memory is not yet a number when parameters
    are worked out (a placeholder it fills in later), which counts as none.
    """
    try:
        return max(1.0, round(int(mem_mb) * 0.8 / 1024, 1))
    except (TypeError, ValueError):
        return ZIPSTRAIN_DEFAULT_MEMORY_GB


# ------------------------------------------------------------------ the plan


def _plan_rows(plan: Path) -> list[dict[str, str]]:
    lines = plan.read_text().splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


def group_samples(plan: Path, group_id: str) -> list[str]:
    """The samples the plan puts in this group, sorted."""
    return sorted(
        row["sample"] for row in _plan_rows(plan) if row["group_id"] == group_id
    )


def groups_to_compare(plan: Path, has_store: bool) -> list[str]:
    """The groups with at least one sample, of one route, in plan order."""
    wanted = str(has_store)
    found: list[str] = []
    for row in _plan_rows(plan):
        if row["has_store"] == wanted and row["group_id"] not in found:
            found.append(row["group_id"])
    return found


# -------------------------------------------------------- what zipstrain wrote


def read_export(
    path: Path, reference: str, settings: CompareSettings, engine: str
) -> list[dict]:
    """zipstrain's export, checked against the settings, or ProfileError.

    The matrix route's footer holds ani_method, min_cov, scope and engine (not
    calculate: matrix-compare itself refuses a compare database made with other
    metrics, and the columns below must be there). The table route's holds
    calculate but no scope.
    """
    import pyarrow.parquet as pq

    if not path.is_file():
        raise ProfileError(f"{path} is missing")
    try:
        parquet = pq.ParquetFile(path)
    except Exception as exc:  # pyarrow raises several kinds for a bad file
        raise ProfileError(f"{path} cannot be read as parquet: {exc}") from None
    footer = {
        key.decode(): value.decode()
        for key, value in (parquet.metadata.metadata or {}).items()
    }
    expected = {
        "zipstrain_compare_ani_method": settings.ani_method,
        "zipstrain_compare_min_cov": str(settings.min_cov),
        "zipstrain_compare_engine": engine,
    }
    if engine == "matrix":
        expected["zipstrain_compare_scope"] = reference
    else:
        # The table route cannot be limited to one genome (it refuses --scope
        # with version 2 profiles), but does record what it calculated.
        expected["zipstrain_compare_calculate"] = settings.calculate
    for key, value in expected.items():
        if footer.get(key) != value:
            raise ProfileError(
                f"{path.name}: {key} is {footer.get(key)!r}; expected {value!r}"
            )
    names = parquet.schema_arrow.names
    missing = [name for name in EXPORT_COLUMNS if name not in names]
    if missing:
        raise ProfileError(f"{path.name} lacks the column(s) {', '.join(missing)}")
    return parquet.read(columns=list(EXPORT_COLUMNS)).to_pylist()


def sample_rows(
    rows: list[dict],
    group: Group,
    samples: list[str],
    stored: set[str],
) -> tuple[list[dict], list[dict]]:
    """Each sample's rows with the members, and one summary line per sample.

    `stored` is the store's own list of samples after the append. A planned
    sample missing from it was never appended: an error, since its missing rows
    would otherwise read as too little coverage. A stored sample with few or no
    rows is a result.
    """
    members = set(group.member_samples)
    planned = set(samples)
    never_appended = sorted(planned - stored)
    if never_appended:
        raise ProfileError(
            f"{', '.join(never_appended)} was planned for {group.group_id}, but "
            f"zipstrain's store does not contain it: it was never compared"
        )
    stray = sorted(stored - members - planned)
    if stray:
        raise ProfileError(
            f"zipstrain's store for {group.group_id} holds {', '.join(stray)}, "
            f"neither a member nor a sample planned for it"
        )
    absent_members = sorted(members - stored)
    if absent_members:
        raise ProfileError(
            f"the store of {group.group_id} lacks {len(absent_members)} of its "
            f"members, e.g. {absent_members[0]}: the database is inconsistent"
        )
    kept: list[dict] = []
    seen: set[tuple[str, str]] = set()
    for row in rows:
        one, two = row["sample_1"], row["sample_2"]
        for name in (one, two):
            if name not in members and name not in planned:
                raise ProfileError(f"the export of {group.group_id} names {name}")
        if row["genome"] != group.reference:
            raise ProfileError(
                f"the export of {group.group_id} has a row for {row['genome']}, "
                f"not its reference {group.reference}"
            )
        # Kept: a sample against a member, whichever order zipstrain wrote.
        # Dropped: member against member (shipped already) and sample against
        # sample (its row set depends on which samples ran together).
        if (one in planned) == (two in planned):
            continue
        sample, member = (one, two) if one in planned else (two, one)
        if (sample, member) in seen:
            raise ProfileError(f"{sample} and {member} appear twice")
        seen.add((sample, member))
        kept.append(
            {
                "group_id": group.group_id,
                "sample": sample,
                "member": member,
                **{name: row[name] for name in EXPORT_COLUMNS[2:]},
            }
        )
    kept.sort(key=lambda r: (r["sample"], -(r["genome_ani"] or -1), r["member"]))
    summary = []
    for sample in samples:
        compared = sum(
            1 for r in kept if r["sample"] == sample and (r["total_positions"] or 0) > 0
        )
        if compared == len(members):
            status = COMPARED
        elif compared == 0:
            status = NO_COMPARABLE_POSITIONS
        else:
            status = PARTIAL
        summary.append(
            {
                "group_id": group.group_id,
                "sample": sample,
                "members": str(len(members)),
                "members_compared": str(compared),
                "status": status,
            }
        )
    return kept, summary


def read_stored(path: Path) -> set[str]:
    """The store's list of samples, as compare_store wrote it."""
    if not path.is_file():
        raise ProfileError(f"{path} is missing")
    names = {line for line in path.read_text().splitlines() if line}
    if not names:
        raise ProfileError(f"{path} lists no samples")
    return names


def write_comparisons(
    export: Path,
    stored: Path,
    group: Group,
    samples: list[str],
    settings: CompareSettings,
    engine: str,
    out_parquet: Path,
    out_samples: Path,
) -> list[dict]:
    """Check one group's comparison and write comparisons.parquet and samples.tsv.

    Raw values only: no threshold is applied here, so that changing one later
    re-runs the report alone.
    """
    import pyarrow as pa
    import pyarrow.parquet as pq

    rows = read_export(export, group.reference, settings, engine)
    if engine == "table":
        # It compared every genome; only the group's reference is this group's.
        rows = [row for row in rows if row["genome"] == group.reference]
    kept, summary = sample_rows(rows, group, samples, read_stored(stored))
    schema = pa.schema(
        [
            ("group_id", pa.string()),
            ("sample", pa.string()),
            ("member", pa.string()),
            ("genome", pa.string()),
            ("total_positions", pa.int64()),
            ("share_allele_pos", pa.int64()),
            ("genome_ani", pa.float64()),
            ("max_identical_stretch", pa.int64()),
        ]
    )
    out_parquet.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_parquet.with_name(out_parquet.name + ".tmp")
    pq.write_table(pa.Table.from_pylist(kept, schema=schema), tmp)
    os.replace(tmp, out_parquet)
    tmp = out_samples.with_name(out_samples.name + ".tmp")
    lines = ["\t".join(SAMPLE_COLUMNS)]
    lines += ["\t".join(line[name] for name in SAMPLE_COLUMNS) for line in summary]
    tmp.write_text("\n".join(lines) + "\n")
    os.replace(tmp, out_samples)
    return summary
