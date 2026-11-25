"""Nothing may ever look like a database unless it is the published one, whole."""

import hashlib
import io
import os
import shutil
import tarfile
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import pytest
import zstandard

from bifido_typer.database import fetch
from bifido_typer.database.fetch import download, extract, folder_name, install
from bifido_typer.database.registry import Entry
from bifido_typer.database.verify import verify
from bifido_typer.errors import DatabaseError, DownloadError, RegistryError

NAME = "bifido-db-v9.9"


# ------------------------------------------------------------ archives and server


def pack(*members, frames=1):
    """A .tar.zst of (name, bytes) files or ready-made TarInfo objects."""
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w") as tar:
        for member in members:
            if isinstance(member, tarfile.TarInfo):
                tar.addfile(member)
            else:
                name, data = member
                info = tarfile.TarInfo(name)
                info.size = len(data)
                tar.addfile(info, io.BytesIO(data))
    raw = buffer.getvalue()
    size = len(raw) // frames + 1
    parts = [raw[i : i + size] for i in range(0, len(raw), size)]
    compressor = zstandard.ZstdCompressor(level=1)
    return b"".join(compressor.compress(part) for part in parts)


def pack_database(root, name=NAME):
    files = sorted(p for p in root.rglob("*") if p.is_file())
    return pack(*[(f"{name}/{p.relative_to(root)}", p.read_bytes()) for p in files])


class Server:
    """Serves `data`. `plan` holds one step per request; then it just works."""

    def __init__(self):
        self.data = b""
        self.plan = []
        self.requests = []

    def step(self):
        return self.plan.pop(0) if self.plan else {}


@pytest.fixture
def server():
    state = Server()

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *_):
            pass

        def do_GET(self):
            wanted = self.headers.get("Range")
            state.requests.append(wanted)
            step = state.step()
            data = step.get("data", state.data)
            if "status" in step:
                self.send_response(step["status"])
                for item in step.get("headers", {}).items():
                    self.send_header(*item)
                self.end_headers()
                return
            start = 0
            if wanted and not step.get("ignore_range"):
                start = int(wanted.removeprefix("bytes=").removesuffix("-"))
                self.send_response(206)
                shown = step.get("claim_start", start)
                total = step.get("claim_total", len(data))
                self.send_header(
                    "Content-Range", f"bytes {shown}-{len(data) - 1}/{total}"
                )
            else:
                self.send_response(200)
            body = data[start:]
            if not step.get("no_length"):
                self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body[: step.get("cut", len(body))])

    httpd = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    serve = {"poll_interval": 0.005}    # otherwise each test takes half a second
    threading.Thread(target=httpd.serve_forever, kwargs=serve, daemon=True).start()
    state.url = f"http://127.0.0.1:{httpd.server_port}/files/{NAME}.tar.zst"
    yield state
    httpd.shutdown()
    httpd.server_close()


@pytest.fixture(autouse=True)
def waits(monkeypatch):
    """No test waits; what would have been waited is recorded."""
    recorded = []
    monkeypatch.setattr(fetch.time, "sleep", recorded.append)
    return recorded


def sha(data):
    return hashlib.sha256(data).hexdigest()


def entry_for(server, **changes):
    values = {
        "name": "bifido",
        "version": "9.9",
        "url": server.url,
        "sha256": sha(server.data),
        "zipstrain_version": "1.3.0",
        "doi": "x",
    }
    return Entry(**{**values, **changes})


@pytest.fixture
def dest(tmp_path):
    return tmp_path / "dest"


@pytest.fixture
def published(server, database):
    """The server offers a good database; its registry entry is returned."""
    server.data = pack_database(database)
    return entry_for(server)


def snapshot(folder):
    """Every path below a folder, with its contents."""
    return {
        str(p.relative_to(folder)): p.read_bytes() if p.is_file() else None
        for p in sorted(folder.rglob("*"))
    }


def names(folder):
    return sorted(p.name for p in folder.iterdir()) if folder.exists() else []


# --------------------------------------------------------------------- download


def get(server, tmp_path, sha256=None, **options):
    path = tmp_path / "file"
    download(server.url, path, sha256 or sha(server.data), **options)
    return path.read_bytes()


def test_download(server, tmp_path):
    server.data = os.urandom(3_000_000)
    assert get(server, tmp_path) == server.data
    assert server.requests == [None]


def test_progress_reaches_the_total(server, tmp_path):
    server.data = os.urandom(2_500_000)
    seen = []
    get(server, tmp_path, progress=lambda *values: seen.append(values))
    assert seen[-1] == (2_500_000, 2_500_000)
    assert seen == sorted(seen)


def test_a_wrong_sha256_stops_at_once(server, tmp_path, waits):
    server.data = b"not the database"
    with pytest.raises(DownloadError) as caught:
        get(server, tmp_path, sha256="0" * 64)
    message = str(caught.value)
    assert "0" * 64 in message
    assert sha(server.data) in message
    assert "16 bytes" in message
    assert server.requests == [None]    # never tried again
    assert waits == []


def test_a_lost_connection_is_continued(server, tmp_path, waits):
    server.data = os.urandom(3_000_000)
    server.plan = [{"cut": 1_000_000}]
    said = []
    assert get(server, tmp_path, say=said.append) == server.data
    assert server.requests == [None, "bytes=1000000-"]    # the rest only
    assert waits == [2]
    assert said == [
        "the connection was closed early; continuing in 2 s (try 2 of 3)"
    ]


def test_two_lost_connections_are_continued(server, tmp_path, waits):
    server.data = os.urandom(3_000_000)
    server.plan = [{"cut": 1_000_000}, {"cut": 500_000}]
    assert get(server, tmp_path) == server.data
    assert server.requests == [None, "bytes=1000000-", "bytes=1500000-"]
    assert waits == [2, 10]


def test_three_lost_connections_are_an_error(server, tmp_path):
    server.data = os.urandom(3_000_000)
    server.plan = [{"cut": 500_000}] * 3
    with pytest.raises(DownloadError, match="incomplete after 3 tries") as caught:
        get(server, tmp_path)
    assert "1500000 of 3000000 bytes" in str(caught.value)
    assert "sha256" not in str(caught.value)    # not called a wrong checksum
    assert len(server.requests) == 3


def test_how_much_arrived_is_in_the_error(server, tmp_path):
    server.data = os.urandom(300)
    server.plan = [{"cut": 100}, {"cut": 50}, {"cut": 10}]
    with pytest.raises(DownloadError, match="160 of 300 bytes"):
        get(server, tmp_path)


def test_a_server_that_ignores_the_range_is_started_over(server, tmp_path):
    server.data = os.urandom(3_000_000)
    server.plan = [{"cut": 2_000_000}, {"ignore_range": True}]
    assert get(server, tmp_path) == server.data
    assert len(server.requests) == 2    # what it sent was used, not asked for again


def test_starting_over_leaves_nothing_of_the_longer_first_part(server, tmp_path):
    first, second = os.urandom(3000), os.urandom(1000)
    server.data = second
    server.plan = [{"data": first, "cut": 2000}, {"ignore_range": True}]
    assert get(server, tmp_path) == second


def test_a_server_that_sends_the_wrong_part_is_started_over(server, tmp_path):
    server.data = os.urandom(3000)
    server.plan = [{"cut": 2000}, {"claim_start": 500}]
    assert get(server, tmp_path) == server.data
    assert server.requests == [None, "bytes=2000-", None]


def test_a_file_that_changes_between_the_parts_is_refused(server, tmp_path):
    # Same length, so only the sha256 can tell.
    old, new = os.urandom(3000), os.urandom(3000)
    server.data = new
    server.plan = [{"data": old, "cut": 1000}]
    with pytest.raises(DownloadError, match="wrong sha256"):
        get(server, tmp_path)


def test_a_continued_file_of_unknown_size_works(server, tmp_path):
    # "*" is how a server says it does not know.
    server.data = os.urandom(3000)
    server.plan = [{"cut": 1000}, {"claim_total": "*"}]
    assert get(server, tmp_path) == server.data


def test_a_break_is_noticed_even_when_the_size_is_unknown(
    server, tmp_path, monkeypatch
):
    # Otherwise it would end the file and be called a wrong sha256.
    server.data = os.urandom(3000)
    server.plan = [{"no_length": True}]
    real, calls = fetch.http.client.HTTPResponse.read, []

    def read(self, *arguments):
        calls.append(1)
        if len(calls) == 1:
            raise ConnectionResetError("reset")
        return real(self, *arguments)

    monkeypatch.setattr(fetch.http.client.HTTPResponse, "read", read)
    said = []
    assert get(server, tmp_path, say=said.append) == server.data
    assert said == ["reset; continuing in 2 s (try 2 of 3)"]


def test_a_server_that_gives_no_size_works(server, tmp_path):
    server.data = os.urandom(3000)
    server.plan = [{"no_length": True}]
    assert get(server, tmp_path) == server.data


@pytest.mark.parametrize("status", [429, 500, 502, 503])
def test_a_busy_server_is_tried_again(server, tmp_path, status, waits):
    server.data = b"data"
    server.plan = [{"status": status}]
    assert get(server, tmp_path) == b"data"
    assert waits == [2]


def test_a_server_that_stays_busy_is_an_error(server, tmp_path):
    server.plan = [{"status": 503}] * 3
    with pytest.raises(DownloadError, match="the server answered 503"):
        get(server, tmp_path)
    assert len(server.requests) == 3


@pytest.mark.parametrize(
    "asked, waited", [("7", 7), ("99999", 120), ("soon", 2), ("0", 2)]
)
def test_how_long_the_server_asks_to_wait(server, tmp_path, waits, asked, waited):
    server.data = b"data"
    server.plan = [{"status": 429, "headers": {"Retry-After": asked}}]
    get(server, tmp_path)
    assert waits == [waited]


@pytest.mark.parametrize("status", [400, 401, 403, 404, 410, 416])
def test_other_refusals_are_not_tried_again(server, tmp_path, status, waits):
    server.plan = [{"status": status}]
    with pytest.raises(DownloadError, match=f"answered {status} .*{NAME}"):
        get(server, tmp_path)
    assert len(server.requests) == 1
    assert waits == []


def test_no_server(tmp_path, waits):
    with pytest.raises(DownloadError, match="incomplete after 3 tries: 0 bytes"):
        download("http://127.0.0.1:1/x.tar.zst", tmp_path / "f", "0" * 64)
    assert waits == [2, 10]


def test_an_untrusted_certificate_is_not_tried_again(tmp_path, monkeypatch, waits):
    def urlopen(*_, **__):
        raise fetch.urllib.error.URLError(
            fetch.ssl.SSLCertVerificationError("self-signed")
        )

    monkeypatch.setattr(fetch.urllib.request, "urlopen", urlopen)
    with pytest.raises(DownloadError, match="self-signed"):
        download("https://x.org/x.tar.zst", tmp_path / "f", "0" * 64)
    assert waits == []


@pytest.mark.parametrize(
    "error", [TimeoutError("timed out"), ConnectionResetError(), OSError("boom")]
)
def test_a_connection_that_breaks_mid_read_is_tried_again(
    server, tmp_path, monkeypatch, error
):
    server.data = b"data"
    real, calls = fetch.http.client.HTTPResponse.read, []

    def read(self, *arguments):
        calls.append(1)
        if len(calls) == 1:
            raise error
        return real(self, *arguments)

    monkeypatch.setattr(fetch.http.client.HTTPResponse, "read", read)
    assert get(server, tmp_path) == b"data"


def test_a_connection_that_breaks_before_the_answer_is_tried_again(
    server, tmp_path, monkeypatch
):
    server.data = b"data"
    real, calls = fetch.urllib.request.urlopen, []

    def urlopen(*arguments, **options):
        calls.append(options)
        if len(calls) == 1:
            raise fetch.http.client.RemoteDisconnected("closed")
        return real(*arguments, **options)

    monkeypatch.setattr(fetch.urllib.request, "urlopen", urlopen)
    assert get(server, tmp_path) == b"data"
    # Without a timeout a silent server would be waited for forever.
    assert calls[0]["timeout"] == 60


def test_a_disk_error_is_not_mistaken_for_the_network(server, tmp_path, waits):
    server.data = b"data"

    def full(*_):
        raise OSError(28, "No space left on device")

    with pytest.raises(DownloadError, match="cannot write .*No space left"):
        download(server.url, tmp_path / "f", sha(b"data"), progress=full)
    assert waits == []
    assert len(server.requests) == 1


# ---------------------------------------------------------------------- extract


def unpack(tmp_path, data, name=NAME):
    archive, folder = tmp_path / "a.tar.zst", tmp_path / "out"
    archive.write_bytes(data)
    folder.mkdir()
    return extract(archive, folder, name)


def test_extract(tmp_path):
    folder = unpack(tmp_path, pack((f"{NAME}/a/b", b"x"), (f"{NAME}/c", b"y")))
    assert snapshot(folder) == {"a": None, "a/b": b"x", "c": b"y"}


def test_an_archive_in_several_frames_is_read_to_the_end(tmp_path):
    members = [(f"{NAME}/f{i}", os.urandom(5000)) for i in range(20)]
    folder = unpack(tmp_path, pack(*members, frames=7))
    assert len(names(folder)) == 20


def link(name, target, kind=tarfile.SYMTYPE):
    info = tarfile.TarInfo(name)
    info.type, info.linkname = kind, target
    return info


def device(name):
    info = tarfile.TarInfo(name)
    info.type = tarfile.CHRTYPE
    return info


@pytest.mark.parametrize(
    "member",
    [
        ("../escaped", b"x"),
        (f"{NAME}/../../escaped", b"x"),
        link(f"{NAME}/l", "../../escaped"),
        link(f"{NAME}/l", "/etc/passwd"),
        link(f"{NAME}/l", "../../escaped", tarfile.LNKTYPE),
        device(f"{NAME}/d"),
    ],
)
def test_an_archive_cannot_reach_outside(tmp_path, member):
    with pytest.raises(DownloadError, match="cannot extract"):
        unpack(tmp_path, pack((f"{NAME}/ok", b"x"), member))
    assert names(tmp_path) == ["a.tar.zst", "out"]


@pytest.mark.parametrize(
    "members",
    [
        [],
        [("other/a", b"x")],
        [(f"{NAME}/a", b"x"), ("other/a", b"x")],
        [(f"{NAME}/a", b"x"), ("stray", b"x")],
        [(NAME, b"a file, not a folder")],
    ],
)
def test_the_archive_must_hold_exactly_the_named_folder(tmp_path, members):
    with pytest.raises(DownloadError, match="expected one folder"):
        unpack(tmp_path, pack(*members))


@pytest.mark.parametrize("data", [b"", b"plain text", b"PK\x03\x04" * 100])
def test_something_that_is_not_zstd_is_refused(tmp_path, data):
    with pytest.raises(DownloadError, match="cannot extract"):
        unpack(tmp_path, data)


def test_zstd_that_is_not_tar_is_refused(tmp_path):
    with pytest.raises(DownloadError, match="cannot extract"):
        unpack(tmp_path, zstandard.compress(b"text" * 1000))


def test_half_an_archive_is_refused(tmp_path):
    data = pack(*[(f"{NAME}/f{i}", os.urandom(5000)) for i in range(20)])
    with pytest.raises(DownloadError, match="cannot extract"):
        unpack(tmp_path, data[: len(data) // 2])


# ------------------------------------------------------------------ folder name


@pytest.mark.parametrize(
    "url, name",
    [
        ("https://x.org/records/1/files/bifido-db-v1.0.1.tar.zst", "bifido-db-v1.0.1"),
        ("https://x.org/a.tar.zst?download=1", "a"),
    ],
)
def test_folder_name(server, url, name):
    assert folder_name(entry_for(server, url=url)) == name


@pytest.mark.parametrize(
    "end", ["", "x.zip", ".tar.zst", "...tar.zst", "x.tar.zst/", "x.tar.gz"]
)
def test_an_address_without_a_name_is_refused(server, end):
    url = f"https://x.org/files/{end}"
    if end == "x.tar.zst/":
        assert folder_name(entry_for(server, url=url)) == "x"
        return
    with pytest.raises(RegistryError, match="does not end in"):
        folder_name(entry_for(server, url=url))


# ---------------------------------------------------------------------- install


def test_install(published, dest, database):
    folder = install(published, dest)
    assert folder == dest / NAME
    assert snapshot(folder) == snapshot(database)
    assert names(dest) == [NAME]    # no partial folder, no archive
    assert verify(folder) == []


def test_install_makes_the_folder_it_needs(published, tmp_path):
    assert install(published, tmp_path / "a" / "b").is_dir()


def test_an_installed_folder_is_open_to_others(published, dest):
    # The temporary folder around it is private; the database must not be.
    assert install(published, dest).stat().st_mode & 0o055 == 0o055


def test_a_wrong_sha256_never_reaches_the_extractor(published, dest, monkeypatch):
    monkeypatch.setattr(fetch, "extract", lambda *_: pytest.fail("extracted"))
    wrong = Entry(**{**published.__dict__, "sha256": "0" * 64})
    with pytest.raises(DownloadError, match="wrong sha256"):
        install(wrong, dest)
    assert names(dest) == []


def test_a_failed_download_leaves_nothing(published, server, dest):
    server.plan = [{"cut": 10}] * 3
    with pytest.raises(DownloadError, match="incomplete"):
        install(published, dest)
    assert names(dest) == []


def test_a_database_with_a_missing_file_is_not_installed(server, database, dest):
    (database / "stores" / "A" / "matrix_db.h5").unlink()
    server.data = pack_database(database)
    with pytest.raises(DownloadError, match="stores/A/matrix_db.h5 is missing"):
        install(entry_for(server), dest)
    assert names(dest) == []


def test_an_archive_that_is_not_a_database_is_not_installed(server, dest):
    server.data = pack((f"{NAME}/readme", b"x"))
    with pytest.raises(DownloadError, match="not a database"):
        install(entry_for(server), dest)
    assert names(dest) == []


def test_ctrl_c_while_downloading_leaves_nothing(published, dest):
    def stop(*_):
        raise KeyboardInterrupt

    with pytest.raises(KeyboardInterrupt):
        install(published, dest, progress=stop)
    assert names(dest) == []


def test_ctrl_c_while_extracting_leaves_nothing(published, dest, monkeypatch):
    def stop(archive, folder, name):
        (folder / name).mkdir()
        (folder / name / "half").write_text("x")
        raise KeyboardInterrupt

    monkeypatch.setattr(fetch, "extract", stop)
    with pytest.raises(KeyboardInterrupt):
        install(published, dest)
    assert names(dest) == []


def test_the_final_name_does_not_exist_until_the_end(published, dest, monkeypatch):
    seen = []
    real = fetch._require_sound

    def look(new):
        seen.append(os.path.lexists(dest / NAME))
        real(new)

    monkeypatch.setattr(fetch, "_require_sound", look)
    install(published, dest)
    assert seen == [False]


def test_a_place_that_cannot_be_written(published, tmp_path):
    (tmp_path / "file").write_text("x")
    with pytest.raises(DownloadError, match="cannot write in"):
        install(published, tmp_path / "file" / "inside")


# ------------------------------------------------------------ already installed


def test_installed_and_fine_is_success_without_a_download(published, server, dest):
    install(published, dest)
    server.requests.clear()
    before, said = snapshot(dest), []
    assert install(published, dest, say=said.append) == dest / NAME
    assert server.requests == []
    assert snapshot(dest) == before
    # It claims no more than was looked at.
    assert "contents not compared" in said[0]


def test_installed_but_damaged_is_an_error_that_changes_nothing(
    published, server, dest
):
    install(published, dest)
    (dest / NAME / "stores" / "A" / "matrix_db.h5").unlink()
    server.requests.clear()
    before = snapshot(dest)
    with pytest.raises(DatabaseError) as caught:
        install(published, dest)
    assert "files: stores/A/matrix_db.h5 is missing" in str(caught.value)
    assert "--force" in str(caught.value)
    assert server.requests == []
    assert snapshot(dest) == before


@pytest.mark.parametrize("force", [False, True])
@pytest.mark.parametrize("what", ["empty", "other folder", "file", "broken link"])
def test_something_else_under_the_name_is_never_touched(
    published, server, dest, force, what
):
    dest.mkdir()
    target = dest / NAME
    if what == "file":
        target.write_text("mine")
    elif what == "broken link":
        target.symlink_to(dest / "nowhere")
    else:
        target.mkdir()
        if what == "other folder":
            (target / "thesis.txt").write_text("mine")
    before = snapshot(dest)
    with pytest.raises(DatabaseError, match="not a database"):
        install(published, dest, force=force)
    assert server.requests == []
    assert snapshot(dest) == before


def test_a_link_to_a_shared_copy_is_used(published, server, dest, database):
    dest.mkdir()
    (dest / NAME).symlink_to(database)
    assert install(published, dest) == dest / NAME
    assert server.requests == []


# ------------------------------------------------------------------------ force


@pytest.fixture
def installed(published, dest, server):
    folder = install(published, dest)
    (folder / "stores" / "A" / "matrix_db.h5").write_bytes(b"old")
    server.requests.clear()
    return folder


def test_force_replaces(published, installed, dest, database):
    (installed / "stores" / "B" / "matrix_db.h5").unlink()    # damaged
    assert install(published, dest, force=True) == installed
    assert snapshot(installed) == snapshot(database)
    assert names(dest) == [NAME]


def test_force_replaces_a_good_copy_too(published, installed, dest, server):
    install(published, dest, force=True)
    assert len(server.requests) == 1
    assert (installed / "stores" / "A" / "matrix_db.h5").read_bytes() != b"old"


def test_force_with_nothing_installed_just_installs(published, dest):
    assert install(published, dest, force=True).is_dir()
    assert names(dest) == [NAME]


@pytest.mark.parametrize("how", ["sha256", "lost", "missing file", "not zstd"])
def test_force_keeps_the_old_copy_when_the_new_one_is_bad(
    published, installed, dest, server, database, how
):
    entry = published
    if how == "sha256":
        entry = Entry(**{**published.__dict__, "sha256": "0" * 64})
    elif how == "lost":
        server.plan = [{"cut": 10}] * 3
    elif how == "missing file":
        (database / "profiles.csv").unlink()
        server.data = pack_database(database)
        entry = entry_for(server)
    else:
        server.data = b"not zstd"
        entry = entry_for(server)
    before = snapshot(dest)
    with pytest.raises(DownloadError):
        install(entry, dest, force=True)
    assert snapshot(dest) == before


@pytest.mark.parametrize("error", [OSError(5, "I/O error"), KeyboardInterrupt()])
@pytest.mark.parametrize("failing", [1, 2])
def test_force_restores_the_old_copy_when_the_swap_fails(
    published, installed, dest, monkeypatch, error, failing
):
    before = snapshot(dest)
    real, calls = os.rename, []

    def rename(source, target):
        calls.append(source)
        if len(calls) == failing:
            raise error
        real(source, target)

    monkeypatch.setattr(fetch.os, "rename", rename)
    with pytest.raises((DownloadError, KeyboardInterrupt)):
        install(published, dest, force=True)
    assert snapshot(dest) == before


def test_force_refuses_a_link_so_the_shared_copy_survives(
    published, dest, database, server
):
    dest.mkdir()
    (dest / NAME).symlink_to(database)
    before = snapshot(database)
    with pytest.raises(DatabaseError, match="--force will not replace"):
        install(published, dest, force=True)
    assert snapshot(database) == before
    assert server.requests == []


def test_force_looks_again_after_the_download(published, installed, dest):
    # While it downloads, the database is swapped for something else.
    def swap(*_):
        if (installed / "manifest.tsv").exists():
            shutil.rmtree(installed)
            installed.mkdir()
            (installed / "thesis.txt").write_text("mine")

    with pytest.raises(DatabaseError, match="--force will not replace"):
        install(published, dest, force=True, progress=swap)
    assert snapshot(installed) == {"thesis.txt": b"mine"}
    assert names(dest) == [NAME]


def test_force_says_so_when_the_old_copy_cannot_be_deleted(
    published, installed, dest, monkeypatch
):
    real, said = shutil.rmtree, []

    def rmtree(path, ignore_errors=False):
        if ".replaced-" in str(path):
            raise OSError(13, "Permission denied")
        real(path, ignore_errors=ignore_errors)

    monkeypatch.setattr(fetch.shutil, "rmtree", rmtree)
    assert install(published, dest, force=True, say=said.append) == installed
    assert "could not be deleted" in said[-1]
    assert verify(installed) == []


# -------------------------------------------------------------------- leftovers


@pytest.mark.parametrize("kind", ["partial", "replaced"])
def test_leftovers_are_mentioned_and_never_touched(published, dest, kind):
    left = dest / f"{NAME}.{kind}-abc"
    left.mkdir(parents=True)
    (left / "archive.tar.zst").write_bytes(b"half")
    said = []
    install(published, dest, say=said.append)
    assert snapshot(left) == {"archive.tar.zst": b"half"}
    assert [m for m in said if str(left) in m and "note:" in m]
    assert names(dest) == [NAME, left.name]


def test_leftovers_are_mentioned_for_an_installed_copy_too(published, dest):
    install(published, dest)
    (dest / f"{NAME}.partial-abc").mkdir()
    said = []
    install(published, dest, say=said.append)
    assert "partial-abc" in said[0]


def test_other_folders_are_not_called_leftovers(published, dest):
    for name in ("bifido-db-v8.8.partial-x", f"{NAME}-copy", f"{NAME}.partial"):
        (dest / name).mkdir(parents=True)
    said = []
    install(published, dest, say=said.append)
    assert not [m for m in said if "note:" in m]


def test_two_runs_at_once_do_not_disturb_each_other(published, dest, server):
    # The second runs, start to finish, while the first is downloading.
    done, inside = [], []

    def other(*_):
        if not done:
            done.append(1)
            inside.extend(names(dest))
            install(published, dest)
            (dest / NAME / "mark").write_text("second")

    said = []
    folder = install(published, dest, progress=other, say=said.append)
    assert (folder / "mark").read_text() == "second"    # not overwritten
    assert "already installed" in said[-1]
    assert names(dest) == [NAME]
    assert len(server.requests) == 2
    assert inside[0].startswith(f"{NAME}.partial-")
