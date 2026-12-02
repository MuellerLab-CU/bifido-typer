"""`bifido-typer run`: the Snakemake command for a project, and its checks.

run is a thin wrapper by decision: it builds the command a user could type,
prints it, and runs it. Every Snakemake option it does not set itself passes
through unchanged, so nothing Snakemake can do is lost by going through it.
"""

import importlib.util
import re
import sys
from importlib import resources
from pathlib import Path

from bifido_typer.errors import ProjectError

PROFILES = ("local", "slurm")
# Set by run itself: given again, they would contradict it.
OWN_OPTIONS = ("-s", "--snakefile", "-d", "--directory", "--profile", "--configfile")


def snakefile() -> Path:
    """The workflow's Snakefile, as an absolute path.

    Inside the installed package (the wheel carries workflow/ as
    bifido_typer/workflow), else in the repository for an editable install,
    which links to the source and never builds that copy.
    """
    packaged = Path(str(resources.files("bifido_typer"))) / "workflow" / "Snakefile"
    if packaged.is_file():
        return packaged.resolve()
    repository = Path(__file__).resolve().parents[3] / "workflow" / "Snakefile"
    if repository.is_file():
        return repository
    raise ProjectError(
        "the workflow is missing from this installation of bifido-typer; reinstall it"
    )


def choose_profile(given: str | None, sbatch: str | None) -> str:
    """The profile to use: the one given, or local where no Slurm is in sight.

    On a machine with sbatch, which is likely a cluster's login node, nothing is
    started until the user says where: running there by default would put the
    whole workflow on a shared machine.
    """
    if given:
        return given
    if sbatch:
        raise ProjectError(
            "sbatch is available here: use --profile slurm to submit the work as "
            "cluster jobs, or --profile local to run it on this machine"
        )
    return "local"


def profile_folder(project: Path, profile: str) -> Path:
    """A profile by name (local, slurm: the project's own) or by path."""
    folder = project / "profiles" / profile if profile in PROFILES else Path(profile)
    if not (folder / "config.yaml").is_file():
        raise ProjectError(
            f"no profile at {folder}/config.yaml"
            + (" (made by bifido-typer init)" if profile in PROFILES else "")
        )
    return folder.resolve()


def uses_conda(profile: Path) -> bool:
    """Whether the profile builds the tools' environment with conda."""
    text = (profile / "config.yaml").read_text()
    found = re.search(
        r"^software-deployment-method:[ \t]*(.*(?:\n[ \t]+-.*)*)", text, re.MULTILINE
    )
    return found is not None and re.search(r"\bconda\b", found.group(1)) is not None


def uses_slurm(profile: Path) -> bool:
    text = (profile / "config.yaml").read_text()
    return re.search(r"^executor:\s*slurm\s*$", text, re.MULTILINE) is not None


def snakemake_command(
    project: Path,
    profile: str | None,
    configfile: Path | None,
    passed: list[str],
    sbatch: str | None,
    conda: str | None = None,
) -> list[str]:
    """The command run will start, or ProjectError saying what is wrong."""
    project = project.expanduser()
    if not project.is_dir():
        raise ProjectError(f"{project} is not a folder")
    project = project.resolve()
    config = (configfile or project / "config" / "config.yaml").expanduser()
    if not config.is_file():
        raise ProjectError(
            f"no {config}: is {project} a project made by bifido-typer init?"
        )
    clash = [arg for arg in passed if arg.split("=")[0] in OWN_OPTIONS]
    if clash:
        raise ProjectError(
            f"{clash[0].split('=')[0]} is set by bifido-typer run itself; use its "
            f"--profile or --configfile, or run snakemake directly"
        )
    folder = profile_folder(project, choose_profile(profile, sbatch))
    # Snakemake asks conda for its details even in a dry run, and its own error
    # (exit status 127 from "conda info") does not say what to do.
    if uses_conda(folder) and not conda:
        raise ProjectError(
            f"the profile {folder} builds the tools' environment with conda, but "
            f"conda is not on your PATH; install conda (for example Miniforge) or "
            f"make it available, then run again"
        )
    if importlib.util.find_spec("snakemake") is None:
        raise ProjectError("snakemake is not installed in this environment")
    if (
        uses_slurm(folder)
        and importlib.util.find_spec("snakemake_executor_plugin_slurm") is None
    ):
        raise ProjectError(
            f"the profile {folder} submits to Slurm, but "
            f"snakemake-executor-plugin-slurm is not installed in this environment"
        )
    return [
        sys.executable,
        "-m",
        "snakemake",
        "--snakefile",
        str(snakefile()),
        "--directory",
        str(project),
        "--profile",
        str(folder),
        "--configfile",
        str(config.resolve()),
        *passed,
    ]
