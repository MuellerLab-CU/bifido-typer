import pytest
from click.testing import CliRunner

from bifido_typer import cli
from bifido_typer.database.registry import Entry
from bifido_typer.errors import DownloadError


def entry(version="1.0.1", name="bifido"):
    url = f"https://x.org/{name}-db-v{version}.tar.zst"
    return Entry(name, version, url, "a" * 64, "1.3.0", "doi")


@pytest.fixture
def calls(monkeypatch):
    """Replace the installation; record what it was asked for."""
    recorded = []

    def install(entry, dest, *, force, progress, say):
        recorded.append((entry.version, str(dest), force))
        say("downloading")
        progress(1, 2)
        return dest / "bifido-db"

    monkeypatch.setattr(cli, "install", install)
    entries = [entry("1.9"), entry("1.10"), entry("3.0", "other")]
    monkeypatch.setattr(cli, "load_registry", lambda: entries)
    return recorded


def run(*arguments):
    return CliRunner().invoke(cli.main, ["db", "get", *arguments])


def test_stdout_holds_the_path_alone(calls):
    result = run("bifido", "--dest", "here")
    assert result.exit_code == 0, result.output
    assert result.stdout == "here/bifido-db\n"
    assert result.stderr == "downloading\n"    # and no progress: not a terminal


def test_the_newest_version_into_db_without_force(calls):
    run("bifido")
    assert calls == [("1.10", "db", False)]


def test_a_version_can_be_pinned(calls):
    run("bifido", "--version", "1.9")
    assert calls == [("1.9", "db", False)]


def test_force(calls):
    run("bifido", "--force")
    assert calls == [("1.10", "db", True)]


def test_an_unknown_name_lists_what_there_is(calls):
    result = run("lacto")
    assert result.exit_code == 1
    assert "available: bifido, other" in result.stderr
    assert calls == []


def test_an_unknown_version_lists_what_there_is(calls):
    result = run("bifido", "--version", "1.0")
    assert result.exit_code == 1
    assert "available: 1.9, 1.10" in result.stderr


def test_a_name_is_required(calls):
    assert run().exit_code == 2


def test_an_error_is_shown_without_a_traceback(calls, monkeypatch):
    def fail(*_, **__):
        raise DownloadError("wrong sha256")

    monkeypatch.setattr(cli, "install", fail)
    result = run("bifido")
    assert result.exit_code == 1
    assert result.stderr == "Error: wrong sha256\n"
    assert result.stdout == ""


@pytest.mark.parametrize("option", ["--no-verify", "--skip-checksum", "--insecure"])
def test_verification_cannot_be_turned_off(calls, option):
    assert run("bifido", option).exit_code == 2
    assert calls == []


class Terminal:
    def isatty(self):
        return True


@pytest.mark.parametrize(
    "received, total, shown",
    [
        (500_000_000, 1_000_000_000, "\r500 MB (50%)   "),
        (1_000_000_000, 1_000_000_000, "\r1,000 MB (100%)   \n"),
        (5_000_000, None, "\r5 MB   "),
    ],
)
def test_progress_on_a_terminal(monkeypatch, received, total, shown):
    printed = []
    monkeypatch.setattr(cli.sys, "stderr", Terminal())
    monkeypatch.setattr(cli.click, "echo", lambda text, **_: printed.append(text))
    cli._show_progress(received, total)
    assert printed == [shown]
