import sys
from pathlib import Path

import pytest
from click.testing import CliRunner
from conftest import pair

import bifido_typer
from bifido_typer import cli
from bifido_typer.database.info import describe
from bifido_typer.project.init import config_text, local_text, slurm_text
from bifido_typer.project.run import snakefile

HEADER = "sample\tread_type\tfastq_1\tfastq_2\tfastq_unpaired\n"


@pytest.fixture
def project(tmp_path, database):
    """A project as init leaves it: config, sample sheet, both profiles."""
    folder = tmp_path / "project"
    (folder / "config").mkdir(parents=True)
    (folder / "config" / "config.yaml").write_text(config_text(describe(database)))
    r1, r2 = pair(tmp_path / "reads", "p_1.fastq.gz", "p_2.fastq.gz")
    (folder / "config" / "samples.tsv").write_text(
        HEADER + f"p\tpaired\t{r1}\t{r2}\t\n"
    )
    for name, text in (("local", local_text()), ("slurm", slurm_text())):
        (folder / "profiles" / name).mkdir(parents=True)
        (folder / "profiles" / name / "config.yaml").write_text(text)
    return folder


def invoke(monkeypatch, *args, sbatch=None, conda="/usr/bin/conda", code=0):
    """run, with Snakemake replaced by a recorder; sbatch and conda as given."""
    started = []

    class Done:
        returncode = code

    def record(command):
        started.append(command)
        return Done()

    found = {"sbatch": sbatch, "conda": conda}
    monkeypatch.setattr(cli.shutil, "which", lambda name: found.get(name))
    monkeypatch.setattr(cli.subprocess, "run", record)
    result = CliRunner().invoke(cli.main, ["run", *map(str, args)])
    return result, started[0] if started else None


def test_the_command_is_snakemake_on_the_project_with_absolute_paths(
    monkeypatch, project
):
    result, command = invoke(monkeypatch, project)
    assert result.exit_code == 0, result.output
    assert command == [
        sys.executable, "-m", "snakemake",
        "--snakefile", str(snakefile()),
        "--directory", str(project.resolve()),
        "--profile", str((project / "profiles" / "local").resolve()),
        "--configfile", str((project / "config" / "config.yaml").resolve()),
    ]  # fmt: skip
    assert Path(command[4]).is_absolute()
    assert "running: " in result.output


def test_snakemakes_own_options_pass_through_as_typed(monkeypatch, project):
    result, command = invoke(
        monkeypatch, project, "--dry-run", "--forcerun", "report", "--jobs", "50"
    )
    assert result.exit_code == 0, result.output
    assert command[-5:] == ["--dry-run", "--forcerun", "report", "--jobs", "50"]


def test_a_file_to_make_passes_through(monkeypatch, project):
    target = "results/report/popani99.99/minpos300000/typing_summary.tsv"
    _, command = invoke(monkeypatch, project, target)
    assert command[-1] == target


def test_a_double_dash_is_accepted_but_not_needed(monkeypatch, project):
    _, command = invoke(monkeypatch, project, "--", "-n")
    assert command[-1] == "-n" and "--" not in command[-2:]


def test_snakemakes_exit_code_is_runs(monkeypatch, project):
    result, _ = invoke(monkeypatch, project, code=3)
    assert result.exit_code == 3


def test_the_project_folder_must_be_given(monkeypatch):
    result, command = invoke(monkeypatch)
    assert result.exit_code == 2
    assert "give the project folder first" in result.output
    assert command is None


def test_options_before_the_project_are_refused(monkeypatch, project):
    result, command = invoke(monkeypatch, "--dry-run", project)
    assert result.exit_code == 2
    assert "give the project folder first" in result.output and command is None


def test_a_folder_that_is_not_a_project_is_refused(monkeypatch, tmp_path):
    result, command = invoke(monkeypatch, tmp_path)
    assert result.exit_code == 1
    assert "a project made by bifido-typer init" in result.output
    assert command is None


@pytest.mark.parametrize("option", ["-s", "--snakefile", "-d", "--directory=elsewhere"])
def test_what_run_sets_itself_cannot_be_given_again(monkeypatch, project, option):
    result, command = invoke(monkeypatch, project, option)
    assert result.exit_code == 1
    assert "is set by bifido-typer run itself" in result.output
    assert command is None


def test_with_sbatch_here_the_profile_must_be_chosen(monkeypatch, project):
    result, command = invoke(monkeypatch, project, sbatch="/usr/bin/sbatch")
    assert result.exit_code == 1
    assert "use --profile slurm to submit" in result.output
    assert command is None


def test_with_sbatch_here_local_can_still_be_chosen(monkeypatch, project):
    result, command = invoke(
        monkeypatch, project, "--profile", "local", sbatch="/usr/bin/sbatch"
    )
    assert result.exit_code == 0, result.output
    assert command[command.index("--profile") + 1].endswith("profiles/local")


def test_the_slurm_profile_needs_its_plugin(monkeypatch, project):
    import importlib.util

    real = importlib.util.find_spec
    monkeypatch.setattr(
        importlib.util,
        "find_spec",
        lambda name: None if name == "snakemake_executor_plugin_slurm" else real(name),
    )
    result, command = invoke(monkeypatch, project, "--profile", "slurm")
    assert result.exit_code == 1
    assert "snakemake-executor-plugin-slurm is not installed" in result.output


def test_a_profile_can_be_a_folder(monkeypatch, project, tmp_path):
    own = tmp_path / "my-profile"
    own.mkdir()
    (own / "config.yaml").write_text("cores: 2\n")
    _, command = invoke(monkeypatch, project, "--profile", own)
    assert command[command.index("--profile") + 1] == str(own.resolve())


def test_a_missing_profile_is_refused(monkeypatch, project):
    result, _ = invoke(monkeypatch, project, "--profile", "elsewhere")
    assert result.exit_code == 1
    assert "no profile at elsewhere/config.yaml" in result.output


def test_another_config_file(monkeypatch, project, tmp_path):
    other = tmp_path / "other.yaml"
    other.write_text((project / "config" / "config.yaml").read_text())
    _, command = invoke(monkeypatch, project, "--configfile", other)
    assert command[command.index("--configfile") + 1] == str(other.resolve())


def test_a_real_dry_run(monkeypatch, project):
    # Snakemake itself, planning the whole workflow for the project. Without
    # the profile's conda line: with it Snakemake asks conda for its details
    # even in a dry run, and CI has no conda. What is tested is that run starts
    # Snakemake on the project, not conda.
    profile = project / "profiles" / "local" / "config.yaml"
    text = profile.read_text()
    assert "software-deployment-method: conda\n" in text
    profile.write_text(text.replace("software-deployment-method: conda\n", ""))
    monkeypatch.setattr(cli.shutil, "which", lambda name: None)
    result = CliRunner().invoke(cli.main, ["run", str(project), "--dry-run"])
    assert result.exit_code == 0, result.output


def test_the_workflow_is_found_with_its_rules():
    found = snakefile()
    assert found.is_absolute() and found.is_file()
    assert (found.parent / "rules" / "compare.smk").is_file()
    assert (found.parent / "envs" / "zipstrain.yaml").is_file()
    assert (found.parent / "scripts" / "compare_workdir.sh").is_file()
    # An ordinary install (CI's) must carry the workflow inside the package.
    package = Path(bifido_typer.__file__).parent
    if "site-packages" in str(package):
        assert found.is_relative_to(package)


def test_a_conda_profile_without_conda_says_what_to_do(monkeypatch, project):
    result, command = invoke(monkeypatch, project, conda=None)
    assert result.exit_code == 1
    assert "builds the tools' environment with conda" in result.output
    assert "conda is not on your PATH" in result.output
    assert command is None


def test_a_profile_without_conda_needs_none(monkeypatch, project, tmp_path):
    own = tmp_path / "no-conda"
    own.mkdir()
    (own / "config.yaml").write_text("cores: 2\n")
    result, command = invoke(monkeypatch, project, "--profile", own, conda=None)
    assert result.exit_code == 0, result.output
    assert command is not None


@pytest.mark.parametrize(
    "text, wanted",
    [
        ("software-deployment-method: conda\n", True),
        ("software-deployment-method:\n  - conda\n  - apptainer\n", True),
        ("software-deployment-method: apptainer\n", False),
        ("cores: 2\n", False),
        ("# software-deployment-method: conda\n", False),
    ],
)
def test_which_profiles_use_conda(tmp_path, text, wanted):
    from bifido_typer.project.run import uses_conda

    (tmp_path / "config.yaml").write_text(text)
    assert uses_conda(tmp_path) is wanted
