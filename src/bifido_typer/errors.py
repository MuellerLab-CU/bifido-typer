"""Exceptions raised by the library.

Library code raises these and never calls sys.exit, so that it can be tested and
so that the CLI alone decides what the user sees and what the exit code is.
"""


class BifidoTyperError(Exception):
    """Base class: anything the user can be told about without a traceback."""


class RegistryError(BifidoTyperError):
    """The database registry is malformed."""


class UnknownDatabaseError(BifidoTyperError):
    """The requested database name or version is not in the registry."""


class DatabaseError(BifidoTyperError):
    """The path given is not a database, or not one that can be used."""


class DownloadError(BifidoTyperError):
    """A database could not be downloaded or installed."""


class TableError(BifidoTyperError):
    """A tab-separated file is missing or malformed."""


class ManifestError(BifidoTyperError):
    """manifest.tsv is malformed or lacks something required."""


class SampleSheetError(BifidoTyperError):
    """A sample sheet is malformed or names files that cannot be used."""


class ProjectError(BifidoTyperError):
    """A project folder cannot be set up as asked."""


class ProfileError(BifidoTyperError):
    """A sample's profile is missing, unreadable, or not made as the database's."""
