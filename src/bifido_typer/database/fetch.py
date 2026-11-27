"""Download a database, prove it is the published one, and install it.

The final folder name appears only by renaming, as the last step. A download or an
extraction that stops halfway leaves most of a database behind, and under its final
name that would look like a whole one.
"""

import contextlib
import hashlib
import http.client
import os
import shutil
import ssl
import tarfile
import tempfile
import time
import urllib.error
import urllib.request
from collections.abc import Callable
from pathlib import Path, PurePosixPath
from typing import BinaryIO
from urllib.parse import urlsplit

import zstandard

from bifido_typer import __version__
from bifido_typer.database.registry import Entry
from bifido_typer.database.verify import verify
from bifido_typer.errors import DatabaseError, DownloadError, RegistryError

TRIES = 3
TIMEOUT = 60    # seconds without a byte before a connection counts as lost
_WAITS = (2, 10)    # seconds before the second and the third try
_LONGEST_WAIT = 120    # whatever a server asks for
_CHUNK = 1 << 20

# Where db get puts a database, and so where init looks for one by default.
DEFAULT_DEST = Path("db")

Progress = Callable[[int, int | None], None]
Say = Callable[[str], None]


def _quiet(*_: object) -> None:
    pass


def _why(exc: OSError) -> str:
    return exc.strerror or str(exc)


# --------------------------------------------------------------------- download


class _Lost(Exception):
    """The transfer stopped for a reason that another try may not meet."""

    def __init__(self, reason: str, wait: float | None = None):
        super().__init__(reason)
        self.wait = wait


class _Transfer:
    """One file being received, over as many connections as it takes."""

    def __init__(self, handle: BinaryIO, progress: Progress):
        self.handle = handle
        self.progress = progress
        self.received = 0
        self.total: int | None = None
        self.digest = hashlib.sha256()

    def restart(self) -> None:
        self.handle.seek(0)
        self.handle.truncate()
        self.received = 0
        self.digest = hashlib.sha256()

    def run(self, url: str) -> None:
        headers = {"User-Agent": f"bifido-typer/{__version__}"}
        if self.received:
            headers["Range"] = f"bytes={self.received}-"
        with _connect(urllib.request.Request(url, headers=headers)) as response:
            self._note_size(response)
            while chunk := _read(response):
                # Outside the network errors: a full disk is not a lost connection.
                self.handle.write(chunk)
                self.digest.update(chunk)
                self.received += len(chunk)
                self.progress(self.received, self.total)
        # A closed connection ends a read without an error.
        if self.total is not None and self.received < self.total:
            raise _Lost("the connection was closed early")

    def _note_size(self, response: http.client.HTTPResponse) -> None:
        if self.received:
            start, total = _content_range(response)
            if response.status == 206 and start == self.received:
                self.total = total
                return
            # It sent something other than the rest, normally the whole file.
            self.restart()
            if response.status == 206:
                raise _Lost("the server sent the wrong part")
        length = response.headers.get("Content-Length", "")
        self.total = int(length) if length.isdigit() else None


def _content_range(response: http.client.HTTPResponse) -> tuple[int | None, int | None]:
    """"bytes 100-999/1000" -> (100, 1000)."""
    unit, _, rest = response.headers.get("Content-Range", "").partition(" ")
    span, _, total = rest.partition("/")
    start = span.partition("-")[0]
    if unit != "bytes" or not start.isdigit():
        return None, None
    return int(start), int(total) if total.isdigit() else None


def _connect(request: urllib.request.Request) -> http.client.HTTPResponse:
    try:
        return urllib.request.urlopen(request, timeout=TIMEOUT)
    except urllib.error.HTTPError as exc:
        with exc:
            if exc.code == 429 or exc.code >= 500:
                asked = exc.headers.get("Retry-After", "")
                wait = float(asked) if asked.isdigit() else None
                raise _Lost(f"the server answered {exc.code}", wait) from None
            raise DownloadError(
                f"the server answered {exc.code} {exc.reason} for {request.full_url}"
            ) from None
    except urllib.error.URLError as exc:
        # Not a lost connection: the server could not prove who it is.
        if isinstance(exc.reason, ssl.SSLCertVerificationError):
            raise DownloadError(f"{request.full_url}: {exc.reason}") from None
        raise _Lost(str(exc.reason)) from None
    except (http.client.HTTPException, OSError) as exc:
        raise _Lost(str(exc) or type(exc).__name__) from None


def _read(response: http.client.HTTPResponse) -> bytes:
    try:
        return response.read(_CHUNK)
    except (http.client.HTTPException, OSError) as exc:
        raise _Lost(str(exc) or type(exc).__name__) from None


def download(
    url: str,
    path: Path,
    sha256: str,
    progress: Progress = _quiet,
    say: Say = _quiet,
) -> None:
    """Receive a file, continuing over lost connections, and check its sha256.

    Continuing is safe because of that check alone. The server offers nothing to
    tell that the file is still the same one, so the pieces prove nothing until
    the whole has been compared. A wrong sha256 is never tried again.
    """
    try:
        with path.open("wb") as handle:
            transfer = _Transfer(handle, progress)
            for tried in range(1, TRIES + 1):
                try:
                    transfer.run(url)
                    break
                except _Lost as exc:
                    if tried == TRIES:
                        of = f" of {transfer.total}" if transfer.total else ""
                        raise DownloadError(
                            f"incomplete after {TRIES} tries: {transfer.received}{of} "
                            f"bytes of {url} ({exc})"
                        ) from None
                    wait = min(exc.wait or _WAITS[tried - 1], _LONGEST_WAIT)
                    say(
                        f"{exc}; continuing in {wait:g} s "
                        f"(try {tried + 1} of {TRIES})"
                    )
                    time.sleep(wait)
    except OSError as exc:
        raise DownloadError(f"cannot write {path}: {_why(exc)}") from None
    actual = transfer.digest.hexdigest()
    if actual != sha256:
        raise DownloadError(
            f"wrong sha256 for {url}\n"
            f"  expected {sha256}\n"
            f"  received {actual} ({transfer.received} bytes)\n"
            f"Nothing was installed."
        )


# ---------------------------------------------------------------------- extract


def extract(archive: Path, folder: Path, name: str) -> Path:
    """Unpack an archive whose only top-level entry must be a folder called name."""
    try:
        with (
            archive.open("rb") as handle,
            zstandard.ZstdDecompressor().stream_reader(
                handle,
                # Multi-threaded tools write several frames into one file.
                read_across_frames=True,
            ) as stream,
            tarfile.open(fileobj=stream, mode="r|") as tar,
        ):
            # "data" refuses paths and links that leave the folder, and devices.
            tar.extractall(folder, filter="data")
    except (zstandard.ZstdError, tarfile.TarError, EOFError, OSError) as exc:
        raise DownloadError(f"cannot extract the archive: {exc}") from None
    found = sorted(path.name for path in folder.iterdir())
    if found != [name] or not (folder / name).is_dir():
        raise DownloadError(f"the archive holds {found}, expected one folder, {name}")
    return folder / name


# ---------------------------------------------------------------------- install


def folder_name(entry: Entry) -> str:
    """Known before downloading, so an existing copy is found before downloading."""
    file = PurePosixPath(urlsplit(entry.url).path).name
    name = file.removesuffix(".tar.zst")
    if name == file or not name.strip("."):
        raise RegistryError(f"{entry.url} does not end in NAME.tar.zst")
    return name


def install(
    entry: Entry,
    dest: Path,
    *,
    force: bool = False,
    progress: Progress = _quiet,
    say: Say = _quiet,
) -> Path:
    """Put a verified copy of a database in dest, and return its folder."""
    name = folder_name(entry)
    folder = Path(dest).expanduser() / name
    _mention_leftovers(folder, say)
    if os.path.lexists(folder):
        if not force:
            return _use_existing(folder, say)
        _require_replaceable(folder)
    try:
        folder.parent.mkdir(parents=True, exist_ok=True)
        partial = Path(tempfile.mkdtemp(prefix=f"{name}.partial-", dir=folder.parent))
    except OSError as exc:
        raise DownloadError(f"cannot write in {folder.parent}: {_why(exc)}") from None
    try:
        say(f"downloading {entry.name} {entry.version}")
        archive = partial / "archive.tar.zst"
        download(entry.url, archive, entry.sha256, progress, say)
        say("sha256 is correct; extracting")
        unpacked = partial / "unpacked"
        unpacked.mkdir()
        new = extract(archive, unpacked, name)
        _require_sound(new)
        return _put_in_place(new, folder, force, say)
    finally:
        # Also on Ctrl-C. Only this run's own folder: another one may be in use.
        shutil.rmtree(partial, ignore_errors=True)


def _mention_leftovers(folder: Path, say: Say) -> None:
    for kind, what in (
        ("partial", "an interrupted download, or one still running"),
        ("replaced", "an interrupted --force: the previous copy"),
    ):
        for path in sorted(folder.parent.glob(f"{folder.name}.{kind}-*")):
            say(f"note: {path} is from {what}; delete it if not needed")


def _problems(folder: Path) -> list[str]:
    return [f"  {p.check}: {p.message}" for p in verify(folder)]


def _use_existing(folder: Path, say: Say) -> Path:
    try:
        problems = _problems(folder)
    except DatabaseError:
        raise DatabaseError(
            f"{folder} exists and is not a database; "
            f"move it away or choose another --dest"
        ) from None
    if problems:
        listed = "\n".join(problems)
        raise DatabaseError(
            f"{folder} is already there, with problems:\n{listed}\n"
            f"Use --force to replace it."
        )
    say(
        "already installed: manifest and files are fine "
        "(contents not compared with the download)"
    )
    return folder


def _require_replaceable(folder: Path) -> None:
    """--force deletes what it replaces, so it must be a database."""
    if folder.is_symlink() or not (folder / "manifest.tsv").is_file():
        raise DatabaseError(
            f"--force will not replace {folder}: it is not a database folder"
        )


def _require_sound(new: Path) -> None:
    try:
        problems = _problems(new)
    except DatabaseError as exc:
        raise DownloadError(f"the archive is not a database: {exc}") from None
    if problems:
        listed = "\n".join(problems)
        raise DownloadError(f"the downloaded database has problems:\n{listed}")


def _put_in_place(new: Path, folder: Path, force: bool, say: Say) -> Path:
    if not os.path.lexists(folder):
        _rename(new, folder)
        return folder
    if not force:
        # Another run finished while this one was downloading.
        return _use_existing(folder, say)
    # Checked again: it may have changed during the download.
    _require_replaceable(folder)
    holder = Path(
        tempfile.mkdtemp(prefix=f"{folder.name}.replaced-", dir=folder.parent)
    )
    old = holder / folder.name
    try:
        _rename(folder, old)
        try:
            _rename(new, folder)
        except BaseException:
            os.rename(old, folder)
            raise
    except BaseException:
        with contextlib.suppress(OSError):
            holder.rmdir()    # refuses while the old copy is still inside
        raise
    try:
        shutil.rmtree(holder)
    except OSError as exc:
        say(f"note: the previous copy could not be deleted: {holder} ({_why(exc)})")
    return folder


def _rename(source: Path, target: Path) -> None:
    try:
        os.rename(source, target)
    except OSError as exc:
        raise DownloadError(
            f"cannot rename {source} to {target}: {_why(exc)}"
        ) from None
