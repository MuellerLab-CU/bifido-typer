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
