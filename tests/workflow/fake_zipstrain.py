"""A stand-in for zipstrain's three matrix steps, for running compare_store in CI.

It does what the real one does to the files that matter here: appends the
staged samples to the store copy (rewriting it in place), writes the compare
database's sample list, and exports a parquet with zipstrain 2.0.0's columns and
footer. FAKE_MEMBERS lists the store's members; FAKE_LOW the samples to give no
rows, as zipstrain does for a sample too thinly covered; FAKE_FAIL the step to
fail at. `compare --method table` writes a row for every pair, with no shared
positions for FAKE_LOW, as the real one does, over FAKE_GENOMES; and refuses any
profile inside FAKE_DATABASE, which only a copy may stand in for.
"""

import os
import sys
from pathlib import Path


def option(name):
    return sys.argv[sys.argv.index(name) + 1]


def main():
    if sys.argv[1:] == ["--version"]:
        print("zipstrain, version 2.0.0")
        return 0
    step = sys.argv[2] if sys.argv[1] == "utilities" else sys.argv[1]
    if os.environ.get("FAKE_FAIL") == step:
        print(f"fake zipstrain: failing at {step}", file=sys.stderr)
        return 1
    if step == "append-matrix-db":
        names = sorted(p.stem for p in Path(option("-p")).glob("*.parquet"))
        with open(option("-m"), "a") as store:  # in place, as zipstrain does
            store.write("".join(f"appended {n}\n" for n in names))
    elif step == "matrix-compare":
        import duckdb

        store = Path(option("-m")).read_text().splitlines()
        samples = [line.split()[1] for line in store if line.startswith("appended ")]
        names = os.environ["FAKE_MEMBERS"].split(",") + samples
        out = Path(option("-o"))
        out.unlink()  # the fixture's placeholder is not a duckdb file
        connection = duckdb.connect(str(out))
        connection.execute(
            "CREATE TABLE matrix_compare_samples "
            "(sample_idx INTEGER, sample_name VARCHAR)"
        )
        connection.executemany(
            "INSERT INTO matrix_compare_samples VALUES (?, ?)", list(enumerate(names))
        )
        connection.close()
        Path(str(out) + ".scope").write_text(option("-g"))
    elif step == "matrix-compare-export":
        import duckdb
        import pyarrow as pa
        import pyarrow.parquet as pq

        db = option("-m")
        names = [
            n
            for (n,) in duckdb.connect(db, read_only=True)
            .execute("SELECT sample_name FROM matrix_compare_samples")
            .fetchall()
        ]
        members = os.environ["FAKE_MEMBERS"].split(",")
        low = set(os.environ.get("FAKE_LOW", "").split(","))
        scope = Path(db + ".scope").read_text()
        rows = [
            {
                "sample_1": member,
                "sample_2": sample,
                "genome": scope,
                "total_positions": 1000,
                "share_allele_pos": 999,
                "genome_ani": 99.9,
                "max_identical_stretch": 50,
            }
            for sample in names
            if sample not in members and sample not in low
            for member in members
        ]
        table = pa.Table.from_pylist(
            rows,
            schema=pa.schema(
                [
                    ("sample_1", pa.large_string()),
                    ("sample_2", pa.large_string()),
                    ("genome", pa.large_string()),
                    ("total_positions", pa.int64()),
                    ("share_allele_pos", pa.int64()),
                    ("genome_ani", pa.float64()),
                    ("max_identical_stretch", pa.int64()),
                ]
            ),
        )
        footer = {
            "zipstrain_compare_ani_method": "popani",
            "zipstrain_compare_min_cov": "5",
            "zipstrain_compare_engine": "matrix",
            "zipstrain_compare_scope": scope,
        }
        pq.write_table(table.replace_schema_metadata(footer), option("-o"))
    elif step == "compare":
        table_compare()
    return 0


def table_compare():
    import csv

    import pyarrow as pa
    import pyarrow.parquet as pq

    assert option("--method") == "table"
    assert "--allow-mismatch" not in sys.argv and "--scope" not in sys.argv
    with open(option("--profile-db"), newline="") as handle:
        profiles = list(csv.DictReader(handle))
    database = Path(os.environ["FAKE_DATABASE"]).resolve()
    for row in profiles:
        location = Path(row["profile_location"]).resolve()
        if location.is_relative_to(database):
            print(f"fake zipstrain: given {location}, in the database", file=sys.stderr)
            sys.exit(3)
    names = [row["profile_name"] for row in profiles]
    low = set(os.environ.get("FAKE_LOW", "").split(","))
    rows = [
        {
            "sample_1": one,
            "sample_2": two,
            "genome": genome,
            "total_positions": 0 if {one, two} & low else 1000,
            "share_allele_pos": 0 if {one, two} & low else 999,
            "genome_ani": None if {one, two} & low else 99.9,
            "max_identical_stretch": 0 if {one, two} & low else 50,
        }
        for i, one in enumerate(names)
        for two in names[i + 1 :]
        for genome in os.environ["FAKE_GENOMES"].split(",")
    ]
    run = Path(option("--run-dir"))
    run.mkdir(parents=True)
    footer = {
        "zipstrain_compare_ani_method": option("--ani-method"),
        "zipstrain_compare_min_cov": option("--min-cov"),
        "zipstrain_compare_engine": "table",
        "zipstrain_compare_calculate": option("--calculate"),
    }
    pq.write_table(
        pa.Table.from_pylist(rows).replace_schema_metadata(footer),
        run / "all_comparisons.parquet",
    )


if __name__ == "__main__":
    sys.exit(main())
