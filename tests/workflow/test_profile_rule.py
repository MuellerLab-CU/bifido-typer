"""The profile rules and how a run picks up after a failure, by dry runs."""

import os
import re
import time

from conftest import pair
from test_map_rule import dry_run, project


def jobs(out):
    """The dry run's job counts, by rule."""
    table = out.split("Job stats:")[1].split("total")[0]
    return {
        rule: int(count)
        for rule, count in re.findall(r"^(\w+)\s+(\d+)$", table, re.M)
        if rule != "job"
    }


# When finished() says a run ended: in the past, since a real run refuses an
# input dated in the future (clock skew).
FINISHED = int(time.time()) - 3600


def two_samples(tmp_path, database, config_extra=""):
    reads = tmp_path / "reads"
    rows = []
    for name in ("p", "q"):
        r1, r2 = pair(reads, f"{name}_1.fastq.gz", f"{name}_2.fastq.gz")
        rows.append((name, "paired", r1, r2, ""))
        for path in (r1, r2):  # older than anything finished() writes
            os.utime(path, (FINISHED - 86_400, FINISHED - 86_400))
    return project(tmp_path, database, rows, config_extra)


def finished(folder, sample, *parts):
    """Write a sample's outputs as a finished run leaves them, newer than its reads."""
    made = {
        "map": ["results/bam/{s}.bam", "results/bam/{s}.bam.bai"],
        "profile": ["results/profile/{s}/status.tsv"],
        "presence": ["results/typing/{s}/presence.tsv"],
    }
    for part in parts:
        for path in made[part]:
            target = folder / path.format(s=sample)
            target.parent.mkdir(parents=True, exist_ok=True)
            if part == "profile":  # read by the report: a real one
                target.write_text(
                    f"key\tvalue\nsample\t{sample}\nzipstrain_version\t2.0.0\n"
                    "mapped_reads\t100\noutcome\tprofiled\n"
                )
            else:
                target.write_text("done\n")
    # Each step's outputs later than the last's, as a real run leaves them.
    for age, part in enumerate(reversed(parts)):
        for path in made[part]:
            target = folder / path.format(s=sample)
            stamp = FINISHED - age * 60
            os.utime(target, (stamp, stamp))
            if part == "profile":
                os.utime(target.parent, (stamp, stamp))


def test_each_sample_is_profiled_and_checked(tmp_path, database):
    result = dry_run(two_samples(tmp_path, database))
    assert result.returncode == 0, result.stdout
    assert jobs(result.stdout) == {
        "map": 2,
        "zipstrain_profile": 2,
        "presence": 2,
        "group_plan": 1,
        "report": 1,
        "all": 1,
    }
    assert "output: results/profile/p" in result.stdout
    assert "output: results/typing/p/presence.tsv" in result.stdout
    assert "log: results/logs/zipstrain_profile/p.log" in result.stdout
    assert "benchmark: results/benchmarks/zipstrain_profile/p.tsv" in result.stdout


def test_zipstrain_gets_the_databases_settings_and_its_threads(tmp_path, database):
    out = dry_run(two_samples(tmp_path, database)).stdout
    root = database.resolve()
    assert f"--reference-fasta {root}/reference/ref.fna" in out
    assert f"--stb-file {root}/reference/ref.stb" in out
    assert f"--profiling-contract {root}/assets/profiling_contract.json" in out
    assert "--backend python --no-snvs --min-mapq 0 --min-baseq 13" in out
    # The rule's 8 threads, capped at the dry run's --cores 4: what it may use.
    assert "--presence-min-coverage 0.1 --threads 4" in out
    assert "gene-info" not in out


def test_a_database_profiled_another_way_stops_before_any_job(tmp_path, database):
    manifest = database / "manifest.tsv"
    manifest.write_text(
        manifest.read_text().replace("profile_snvs\tfalse", "profile_snvs\ttrue")
    )
    result = dry_run(two_samples(tmp_path, database))
    assert result.returncode != 0
    assert "profiles only without SNVs" in result.stdout
    assert "Job stats" not in result.stdout


def test_keep_profiles_must_be_true_or_false(tmp_path, database):
    folder = two_samples(tmp_path, database)
    result = dry_run(folder, "--config", "keep_profiles=maybe")
    assert result.returncode != 0
    assert "keep_profiles is 'maybe'; expected true or false" in result.stdout


# ------------------------------------------- a rerun does only what is missing


def test_a_finished_sample_is_not_run_again(tmp_path, database):
    folder = two_samples(tmp_path, database)
    finished(folder, "p", "map", "profile", "presence")
    result = dry_run(folder)
    assert result.returncode == 0, result.stdout
    assert jobs(result.stdout) == {
        "map": 1,
        "zipstrain_profile": 1,
        "presence": 1,
        "group_plan": 1,
        "report": 1,
        "all": 1,
    }
    assert "wildcards: sample=p" not in result.stdout


def test_a_sample_that_failed_in_profiling_is_not_mapped_again(tmp_path, database):
    # p's BAM is there; its profiling failed, so nothing after it exists.
    folder = two_samples(tmp_path, database)
    finished(folder, "p", "map")
    finished(folder, "q", "map", "profile", "presence")
    result = dry_run(folder)
    assert result.returncode == 0, result.stdout
    assert jobs(result.stdout) == {
        "zipstrain_profile": 1,
        "presence": 1,
        "group_plan": 1,
        "report": 1,
        "all": 1,
    }
    assert "wildcards: sample=q" not in result.stdout


def test_a_sample_whose_mapping_failed_is_the_only_one_mapped(tmp_path, database):
    folder = two_samples(tmp_path, database)
    finished(folder, "q", "map", "profile", "presence")
    result = dry_run(folder)
    assert jobs(result.stdout) == {
        "map": 1,
        "zipstrain_profile": 1,
        "presence": 1,
        "group_plan": 1,
        "report": 1,
        "all": 1,
    }
    assert "wildcards: sample=q" not in result.stdout
