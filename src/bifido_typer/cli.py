"""Command line interface: parse arguments, call the library, print the result."""

from importlib.metadata import PackageNotFoundError, version

import click

from bifido_typer import ZIPSTRAIN_PIN, __version__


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
