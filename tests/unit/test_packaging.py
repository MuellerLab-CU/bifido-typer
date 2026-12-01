"""What a user gets after installing, and facts that are written in two places."""

import re
from importlib import resources
from importlib.metadata import PackageNotFoundError
from pathlib import Path

from click.testing import CliRunner

import bifido_typer
from bifido_typer import cli

REPO = Path(__file__).resolve().parents[2]


def test_registry_is_installed_with_the_package():
    data = resources.files("bifido_typer") / "data" / "databases.tsv"
    assert data.is_file()


def test_citation_has_the_package_version():
    text = (REPO / "CITATION.cff").read_text()
    found = re.findall(r'^version:\s*"?([^"\s]+)"?\s*$', text, re.MULTILINE)
    assert found == [bifido_typer.__version__]


def test_zipstrain_pin_matches_the_workflow_environment():
    text = (REPO / "workflow" / "envs" / "zipstrain.yaml").read_text()
    found = re.findall(r"^\s*-\s*zipstrain\s*=+\s*([0-9.]+)", text, re.MULTILINE)
    assert found == [bifido_typer.ZIPSTRAIN_PIN]


def run_version(monkeypatch, zipstrain):
    def fake(name):
        assert name == "zipstrain"
        if zipstrain is None:
            raise PackageNotFoundError(name)
        return zipstrain

    monkeypatch.setattr(cli, "version", fake)
    result = CliRunner().invoke(cli.main, ["--version"])
    assert result.exit_code == 0
    return result.output


def test_version_without_zipstrain_does_not_claim_the_pin_is_installed(monkeypatch):
    output = run_version(monkeypatch, None)
    assert f"bifido-typer {bifido_typer.__version__}\n" in output
    assert "pinned 2.0.0; installed in this environment: none" in output


def test_version_reports_a_zipstrain_that_is_not_the_pin(monkeypatch):
    output = run_version(monkeypatch, "1.3.0")
    assert "pinned 2.0.0; installed in this environment: 1.3.0" in output
