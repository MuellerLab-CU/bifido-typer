"""bifido-typer init: a project folder with its sample sheet, config and profiles.

The two ways in, a folder of FASTQ files or the user's own sheet, differ only in
how config/samples.tsv is produced. Everything else, from the database check to
the writing, is the same code, so that the two cannot drift apart.
"""

import json
import os
import shutil
import tempfile
from collections.abc import Callable
from dataclasses import dataclass
from datetime import datetime
from importlib import resources
from pathlib import Path
from string import Template

from bifido_typer import __version__
from bifido_typer.database.fetch import DEFAULT_DEST, folder_name
from bifido_typer.database.info import DatabaseInfo, describe
from bifido_typer.database.registry import load_registry, resolve
from bifido_typer.database.verify import verify
from bifido_typer.errors import ProjectError
from bifido_typer.project.fastq import Scan, scan
from bifido_typer.project.samples import DEFAULT_QUALITY, Progress
from bifido_typer.project.samplesheet import read_samplesheet, render

# The database `db get` installs when given no version: what README's quickstart
# downloads.
DEFAULT_DATABASE = "bifido"

SAMPLES = Path("config/samples.tsv")
CONFIG = Path("config/config.yaml")
LOCAL = Path("profiles/local/config.yaml")
SLURM = Path("profiles/slurm/config.yaml")
FILES = (SAMPLES, CONFIG, LOCAL, SLURM)

# The reported text lists at most this many samples that were left out; the
# sheet itself lists them all.
SHOWN = 10


@dataclass(frozen=True)
class Database:
    info: DatabaseInfo
    default: bool  # found where db get puts it, not given with --db


@dataclass(frozen=True)
class Project:
    folder: Path
    database: Database
    scan: Scan | None  # None when the user gave their own sheet
    own_sheet: Path | None
    n_samples: int
    written: tuple[Path, ...]
    backups: tuple[tuple[Path, Path], ...]  # (file, its backup)


# --------------------------------------------------------------------- database


def default_database() -> Path:
    """Where `db get` puts the newest database, relative to where it is run."""
    entry = resolve(load_registry(), DEFAULT_DATABASE)
    return DEFAULT_DEST / folder_name(entry)


def find_database(given: Path | None) -> Database:
    """The database to use, which must exist and pass `db verify`.

    Never falls back to another folder: a different database version gives
    different results, so which one is used must be visible.
    """
    if given is None:
        path = default_database()
        if not path.exists():
            raise ProjectError(
                f"no --db given, and no database at {path} (looked in "
                f"{Path.cwd()}): get it with `bifido-typer db get "
                f"{DEFAULT_DATABASE} --dest {DEFAULT_DEST}`, or pass --db"
            )
    else:
        path = Path(given).expanduser()
        if not path.exists():
            raise ProjectError(f"--db {given}: no such folder")
    problems = verify(path)
    if problems:
        listed = "\n".join(f"  {p.check}: {p.message}" for p in problems)
        raise ProjectError(
            f"the database at {path} cannot be used:\n{listed}\n"
            f"run `bifido-typer db verify --db {path}` once it is fixed"
        )
    return Database(describe(path), default=given is None)


# --------------------------------------------------------------------- contents


def _yaml_string(text: str) -> str:
    """A double-quoted YAML string. JSON's escapes are valid YAML, so a folder
    name with spaces, '#', ':' or quotes cannot end the value early."""
    return json.dumps(text, ensure_ascii=False)


def _template(name: str) -> Template:
    source = resources.files("bifido_typer") / "data" / "templates" / name
    return Template(source.read_text(encoding="utf-8"))


def _db_summary(info: DatabaseInfo) -> str:
    stored = len(info.stores)
    total = sum(store.bytes for store in info.stores)
    version = f"version {info.version}" if info.version else "version not recorded"
    # The numbers a chunk size is later chosen from: stage 2 copies the stores.
    return (
        f"# database {version}; {len(info.groups)} groups, {stored} with a store; "
        f"{total / 1e6:,.0f} MB of stores,\n# which is what stage 2 copies."
    )


def cores() -> tuple[int, int]:
    """(half, all) of the cores this process may use."""
    try:
        available = len(os.sched_getaffinity(0))  # Linux: honours a cpuset
    except AttributeError:
        available = os.cpu_count() or 1
    return max(1, available // 2), available


def config_text(info: DatabaseInfo) -> str:
    return _template("config.yaml").substitute(
        version=__version__,
        db_summary=_db_summary(info),
        db=_yaml_string(str(info.root)),
        quality=DEFAULT_QUALITY,
    )


def local_text() -> str:
    half, available = cores()
    return _template("local.yaml").substitute(
        version=__version__, cores=half, all_cores=available
    )


def slurm_text() -> str:
    return _template("slurm.yaml").substitute(version=__version__)


# ---------------------------------------------------------------------- writing


def existing(folder: Path) -> list[Path]:
    return [folder / f for f in FILES if os.path.lexists(folder / f)]


def _stamp() -> str:
    # No colons: they are not allowed in file names on every system.
    return datetime.now().strftime("%Y-%m-%dT%H%M%S")


def _back_up(path: Path, stamp: str) -> Path:
    backup = path.with_name(f"{path.name}.{stamp}.bak")
    # "x": a backup is never overwritten, which is the point of keeping one.
    try:
        with open(path, "rb") as old, open(backup, "xb") as copy:
            shutil.copyfileobj(old, copy)
    except FileExistsError:
        raise ProjectError(f"{backup} already exists; try again") from None
    shutil.copystat(path, backup)
    return backup


def write_all(
    folder: Path, contents: dict[Path, str], force: bool
) -> tuple[tuple[Path, ...], tuple[tuple[Path, Path], ...]]:
    """Write every file, or none. Returns (written, (file, backup) pairs).

    Each file is first written under a temporary name next to its target, and
    the targets are replaced only once all of them are written and backed up, so
    a failure while writing leaves the folder as it was. What remains is the
    instant of the renames themselves, four quick steps that are not one.
    """
    found = existing(folder)
    if found and not force:
        raise ProjectError(_already(found))
    for path in found:
        if path.is_dir():
            raise ProjectError(f"{path} is a folder, not a file")

    temporary: dict[Path, Path] = {}
    try:
        for relative, text in contents.items():
            target = folder / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            handle, name = tempfile.mkstemp(
                dir=target.parent, prefix=f".{target.name}.", suffix=".tmp"
            )
            temporary[target] = Path(name)
            with os.fdopen(handle, "w", encoding="utf-8") as out:
                out.write(text)
        stamp = _stamp()
        backups = tuple((path, _back_up(path, stamp)) for path in found)
        for target, source in temporary.items():
            os.replace(source, target)
    except OSError as exc:
        raise ProjectError(f"cannot write in {folder}: {exc}") from None
    finally:
        for source in temporary.values():
            source.unlink(missing_ok=True)  # already gone once renamed
    return tuple(temporary), backups


def _already(found: list[Path]) -> str:
    listed = "\n".join(f"  {path}" for path in found)
    return (
        f"these already exist:\n{listed}\nnothing was written; pass --force to "
        f"replace them (the old ones are kept as .bak copies)"
    )


# ----------------------------------------------------------------------- init


def init_project(
    folder: Path,
    *,
    fastq_dir: Path | None = None,
    read_type: str | None = None,
    samples: Path | None = None,
    db: Path | None = None,
    force: bool = False,
    progress: Progress | None = None,
) -> Project:
    if fastq_dir is not None and samples is not None:
        raise ProjectError("give either --fastq-dir or --samples, not both")
    if fastq_dir is None and samples is None:
        raise ProjectError("give --fastq-dir (with --read-type) or --samples")
    if fastq_dir is not None and read_type is None:
        raise ProjectError("--fastq-dir needs --read-type paired or single")
    if samples is not None and read_type is not None:
        raise ProjectError("--read-type goes with --fastq-dir; a sheet has its own")

    folder = Path(os.path.abspath(Path(folder).expanduser()))
    # Cheap checks first: reading the FASTQ files can take minutes.
    database = find_database(db)
    found = existing(folder)
    if found and not force:
        raise ProjectError(_already(found))

    # The only difference between the two ways in.
    found_scan = None
    if fastq_dir is not None:
        if not Path(fastq_dir).is_dir():
            raise ProjectError(f"--fastq-dir {fastq_dir}: no such folder")
        found_scan = scan(Path(fastq_dir), read_type, progress, DEFAULT_QUALITY)
        sheet = render(found_scan)
        n_samples = len(found_scan.samples)
    else:
        # Checked whole, then copied with the user's comments and extra columns;
        # only Windows line endings become plain ones.
        n_samples = len(read_samplesheet(Path(samples), True, progress))
        sheet = Path(samples).read_text(encoding="utf-8")

    written, backups = write_all(
        folder,
        {
            SAMPLES: sheet,
            CONFIG: config_text(database.info),
            LOCAL: local_text(),
            SLURM: slurm_text(),
        },
        force,
    )
    return Project(
        folder,
        database,
        found_scan,
        Path(os.path.abspath(samples)) if samples is not None else None,
        n_samples,
        written,
        backups,
    )


Say = Callable[[str], None]


def report(project: Project, say: Say) -> None:
    """What init did, for a person. Nothing it decided goes unmentioned."""
    db = project.database
    if db.default:
        say(f"using {db.info.root} (the default; pass --db to choose another)")
    else:
        say(f"using {db.info.root}")
    sheet = project.folder / SAMPLES
    found = project.scan
    if found is None:
        say(
            f"checked {project.own_sheet}: {project.n_samples} sample(s); copied "
            f"to {sheet}. Edit that copy from now on: the original is not read again."
        )
    else:
        say(
            f"{sheet}: {len(found.samples)} sample(s); "
            f"{len(found.excluded)} not included"
        )
        for excluded in found.excluded[:SHOWN]:
            say(f"  {excluded.draft.sample}: {excluded.reason}")
        if len(found.excluded) > SHOWN:
            say(f"  and {len(found.excluded) - SHOWN} more, as # lines in the sheet")
        if found.quality_assumed:
            say(
                f"note: quality encoding could not be told for "
                f"{len(found.quality_assumed)} sample(s); used {found.quality}: "
                f"{', '.join(found.quality_assumed)}"
            )
        if found.other_files or found.hidden:
            say(
                f"ignored: {len(found.other_files)} other file(s), "
                f"{len(found.hidden)} hidden"
            )
        if not found.samples:
            say(
                f"warning: no sample can be run yet; fix the # lines in {sheet}, "
                f"or start again with --samples"
            )
    for path, backup in project.backups:
        say(f"kept the old {path.relative_to(project.folder)} as {backup}")
    for path in project.written:
        say(f"wrote {path}")
    say("review all four before running")
