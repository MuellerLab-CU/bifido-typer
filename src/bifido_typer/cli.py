"""Command line interface: parse arguments, call the library, print the result."""

import shlex
import shutil
import subprocess
import sys
from collections.abc import Iterator
from contextlib import contextmanager
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import click

from bifido_typer import ZIPSTRAIN_PIN, __version__
from bifido_typer.database.fetch import DEFAULT_DEST, install
from bifido_typer.database.info import describe
from bifido_typer.database.registry import load_registry, resolve
from bifido_typer.database.verify import CHECKS, CHECKSUMS, CONTENTS, verify
from bifido_typer.errors import BifidoTyperError
from bifido_typer.project.init import init_project, report
from bifido_typer.project.run import snakemake_command


def _installed_zipstrain() -> str:
    try:
        return version("zipstrain")
    except PackageNotFoundError:
        return "none"


def _print_version(ctx: click.Context, _param: click.Parameter, value: bool) -> None:
    if not value or ctx.resilient_parsing:
        return
    click.echo(f"bifido-typer {__version__}")
    # Both, always. zipstrain normally lives in the workflow's own environment,
    # not this one. Printing only the pin would claim a version that may not be
    # what runs; printing only what is installed here would usually say nothing.
    click.echo(
        f"zipstrain    pinned {ZIPSTRAIN_PIN}; "
        f"installed in this environment: {_installed_zipstrain()}"
    )
    ctx.exit()


@click.group(context_settings={"help_option_names": ["-h", "--help"]})
@click.option(
    "--version",
    is_flag=True,
    is_eager=True,
    expose_value=False,
    callback=_print_version,
    help="Show the tool and zipstrain versions, and exit.",
)
def main() -> None:
    """Identify commercial Bifidobacterium probiotic strains in metagenomes."""


@contextmanager
def _reported() -> Iterator[None]:
    """Our own errors become one line and exit code 1; others keep a traceback."""
    try:
        yield
    except BifidoTyperError as exc:
        raise click.ClickException(str(exc)) from None


_db_option = click.option(
    "--db",
    "root",
    required=True,
    type=click.Path(path_type=Path),
    help="The database folder: the one that holds manifest.tsv.",
)


@main.group()
def db() -> None:
    """Get and inspect reference databases."""


def _say(message: str) -> None:
    # To stderr, so that stdout holds the path alone: DB=$(bifido-typer db get ...)
    click.echo(message, err=True)


def _show_progress(received: int, total: int | None) -> None:
    if not sys.stderr.isatty():
        return
    share = f" ({received / total:.0%})" if total else ""
    end = "\n" if received == total else ""
    click.echo(f"\r{received / 1e6:,.0f} MB{share}   {end}", nl=False, err=True)


@db.command("get")
@click.argument("name")
@click.option("--version", "wanted", help="Which version; the newest if not given.")
@click.option(
    "--dest",
    default=DEFAULT_DEST,
    show_default=True,
    type=click.Path(path_type=Path),
    help="The folder to put the database folder in.",
)
@click.option(
    "--force",
    is_flag=True,
    help="Replace an installed copy, once the new one has been verified. Do not use "
    "it while a run is using that database.",
)
def db_get(name: str, wanted: str | None, dest: Path, force: bool) -> None:
    """Download the database called NAME and verify it."""
    with _reported():
        entry = resolve(load_registry(), name, wanted)
        folder = install(
            entry, dest, force=force, progress=_show_progress, say=_say
        )
    click.echo(folder)


def _show_hashing(done: int, total: int) -> None:
    if not sys.stderr.isatty():
        return
    end = "\n" if done == total else ""
    click.echo(
        f"\rchecking contents: {done / 1e6:,.0f} of {total / 1e6:,.0f} MB{end}",
        nl=False,
        err=True,
    )


@db.command("verify")
@_db_option
@click.option(
    "--contents",
    is_flag=True,
    help=f"Also compare every file with the database's {CHECKSUMS} file. Reads "
    "every byte, so it takes a while; for a copy that was moved, copied by hand or "
    "has sat for a long time. A fresh `db get` is already checked as a whole.",
)
@click.pass_context
def db_verify(ctx: click.Context, root: Path, contents: bool) -> None:
    """Check that a database can be used and has all its files. Exits 1 if not."""
    with _reported():
        problems = verify(root, contents=contents, progress=_show_hashing)
    for check in (*CHECKS, CONTENTS) if contents else CHECKS:
        found = [problem for problem in problems if problem.check == check]
        if not found:
            click.echo(f"ok    {check}")
        for problem in found:
            click.echo(f"FAIL  {check}: {problem.message}")
    # "ok" must not be read as more than was looked at.
    if not contents:
        click.echo("note  file contents are not checked here; see --contents")
    if problems:
        ctx.exit(1)


@db.command("info")
@_db_option
def db_info(root: Path) -> None:
    """Show what a database contains. Does not check it: see `db verify`."""
    with _reported():
        info = describe(root)
    stored = len(info.stores)
    settings = info.contract
    total = sum(store.bytes for store in info.stores)
    for label, value in (
        ("database", info.root),
        ("version", info.version or "not recorded"),
        ("built with", f"zipstrain {info.manifest.get('zipstrain_version', '?')}"),
        ("genomes", info.manifest.get("n_genomes", "?")),
        (
            "groups",
            f"{len(info.groups)} ({stored} with a store, "
            f"{len(info.groups) - stored} without)",
        ),
        ("min_cov", settings.min_cov),
        ("ani_method", settings.ani_method),
        ("calculate", settings.calculate),
        ("kernel", settings.compare_kernel),
        (
            "presence",
            f"ber {info.presence.ber}, fug {info.presence.fug}, "
            f"min_cov_use_fug {info.presence.min_cov_use_fug}, "
            f"min_coverage {info.presence.min_coverage}",
        ),
        (
            "filters",
            ", ".join(
                f"{name} {value}" for name, value in vars(info.profile_filters).items()
            ),
        ),
        ("store size", f"{total / 1e6:,.0f} MB in total"),
    ):
        click.echo(f"{label:<12} {value}")
    click.echo()
    for store in info.stores:
        click.echo(
            f"{store.bytes / 1e6:>8,.0f} MB  {store.group.n_members:>4} members  "
            f"{store.group.group_id}  {store.group.species}"
        )


def _show_reading(done: int, total: int) -> None:
    if not sys.stderr.isatty():
        return
    end = "\n" if done == total else ""
    click.echo(
        f"\rreading the first reads of each file: {done}/{total}{end}",
        nl=False,
        err=True,
    )


@main.command()
# Required: a default of "here" put projects wherever the command happened to run,
# such as inside the code's own folder. Not required by Click itself, so that
# leaving it out can show an example instead of Click's bare "Missing argument".
@click.argument(
    "folder",
    required=False,
    metavar="FOLDER",  # shown without [ ], which would mean optional
    type=click.Path(file_okay=False, path_type=Path),
)
@click.option(
    "--fastq-dir",
    type=click.Path(path_type=Path),
    help="A folder of FASTQ files, searched with its subfolders.",
)
@click.option(
    "--read-type",
    type=click.Choice(["paired", "single"]),
    help="Needed with --fastq-dir: file names alone cannot tell.",
)
@click.option(
    "--samples",
    type=click.Path(path_type=Path),
    help="Your own sample sheet, instead of --fastq-dir. Checked, then copied.",
)
@click.option(
    "--db",
    type=click.Path(path_type=Path),
    help="The database folder. Default: where `db get` puts it, "
    "db/<name> under the current folder.",
)
@click.option(
    "--force",
    is_flag=True,
    help="Replace files that already exist, keeping each old one as a .bak copy.",
)
def init(
    folder: Path | None,
    fastq_dir: Path | None,
    read_type: str | None,
    samples: Path | None,
    db: Path | None,
    force: bool,
) -> None:
    """Set up a project in FOLDER: samples, config, profiles."""
    if folder is None:
        raise click.UsageError(
            "give the project folder, e.g. "
            "`bifido-typer init my-project --fastq-dir FASTQ --read-type paired`"
        )
    with _reported():
        project = init_project(
            folder,
            fastq_dir=fastq_dir,
            read_type=read_type,
            samples=samples,
            db=db,
            force=force,
            progress=_show_reading,
        )
    report(project, _say)


@main.command(
    # Every option run does not know is Snakemake's, passed on as typed: no "--"
    # needed, and nothing Snakemake can do is lost by going through run.
    context_settings={"ignore_unknown_options": True},
)
@click.argument(
    "project",
    required=False,
    metavar="PROJECT",  # required; see the message below
    type=click.Path(file_okay=False, path_type=Path),
)
@click.option(
    "--profile",
    help="How to run: local (this computer), slurm (cluster jobs), or a profile "
    "folder. Default local, except where sbatch exists: there it must be chosen.",
)
@click.option(
    "--configfile",
    type=click.Path(dir_okay=False, path_type=Path),
    help="Another config file instead of PROJECT/config/config.yaml.",
)
@click.argument(
    "snakemake_args", nargs=-1, type=click.UNPROCESSED, metavar="[SNAKEMAKE OPTIONS]"
)
@click.pass_context
def run(
    ctx: click.Context,
    project: Path | None,
    profile: str | None,
    configfile: Path | None,
    snakemake_args: tuple[str, ...],
) -> None:
    """Run the workflow on the project in PROJECT.

    Any other option goes to Snakemake as typed, for example --dry-run,
    --forcerun report, --jobs 50, --unlock, or a file to make
    (see snakemake --help). The command is printed before it starts.
    """
    if project is None or str(project).startswith("-"):
        raise click.UsageError(
            "give the project folder first, e.g. "
            "`bifido-typer run my-project --profile slurm`"
        )
    passed = [arg for arg in snakemake_args if arg != "--"]
    with _reported():
        command = snakemake_command(
            project,
            profile,
            configfile,
            passed,
            shutil.which("sbatch"),
            shutil.which("conda"),
        )
    _say("running: " + shlex.join(command))
    ctx.exit(subprocess.run(command).returncode)
