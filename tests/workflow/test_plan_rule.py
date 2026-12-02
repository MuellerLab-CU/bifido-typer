"""The group plan, run for real: it is plain Python, so no tools are needed.

Every sample's upstream outputs are written by hand as a finished run leaves
them, so the only job left is group_plan; a dry run checks that first. Not
--allowed-rules: with a checkpoint, Snakemake 9.24.0 then says "Nothing to be
done" and runs nothing, though the plan is missing (measured 2026-12-02).
"""

import os
import subprocess
import sys

from conftest import presence_file
from test_map_rule import SNAKEFILE, dry_run
from test_profile_rule import FINISHED, finished, jobs, two_samples

from bifido_typer.stages.grouping import PLAN_COLUMNS


def run_plan(folder):
    return subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(SNAKEFILE), "-d", str(folder)]
        + ["--cores", "1", "results/groups/plan.tsv"],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )


def test_the_plan_is_made_from_every_samples_presence(tmp_path, database):
    folder = two_samples(tmp_path, database)
    for sample in ("p", "q"):
        finished(folder, sample, "map", "profile", "presence")
    typing = folder / "results" / "typing"
    for path in (
        presence_file(typing, "p", "refA", "refC"),
        presence_file(typing, "q"),  # nothing present
    ):
        os.utime(path, (FINISHED, FINISHED))  # as finished() left them
    planned = dry_run(folder)
    assert jobs(planned.stdout) == {"group_plan": 1, "report": 1, "all": 1}, (
        planned.stdout
    )
    result = run_plan(folder)
    assert result.returncode == 0, result.stdout
    assert "group_plan" in result.stdout
    lines = (folder / "results" / "groups" / "plan.tsv").read_text().splitlines()
    assert lines == [
        "\t".join(PLAN_COLUMNS),
        "A\tSpecies A\trefA\tTrue\tp",
        "C\tSpecies C\trefC\tFalse\tp",
    ]


def test_the_plan_waits_for_every_sample(tmp_path, database):
    result = dry_run(two_samples(tmp_path, database))
    assert result.returncode == 0, result.stdout
    assert "group_plan" in result.stdout
    assert "input: results/typing/p/presence.tsv, results/typing/q/presence.tsv" in (
        result.stdout
    )
