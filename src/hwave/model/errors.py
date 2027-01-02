"""Errors raised by :mod:`hwave.model`.

Every error is a :class:`ModelError` (a :class:`ValueError`) and carries
``path`` (the file or directory concerned, or ``None``), ``hint`` (how to
correct the input, for example the exact row to add, or ``None``) and
``meta`` (a dict of details, empty unless stated). ``str(error)`` gives the
message followed by the hint.
"""
from pathlib import Path

__all__ = ["ModelError", "TableError", "WrapError", "UnsupportedModeError",
           "OutputExistsError", "ReadBackError"]


class ModelError(ValueError):
    """Base class of the :mod:`hwave.model` errors; raised itself for a bad
    argument that is not a table entry."""

    def __init__(self, message, *, path=None, hint=None, meta=None):
        self.message = message
        self.path = None if path is None else Path(path)
        self.hint = hint
        self.meta = dict(meta or {})
        super().__init__(message if hint is None else "{} ({})".format(message, hint))


class TableError(ModelError):
    """A hopping or interaction table has a malformed key, a value that is
    not finite or not allowed, or a row whose reverse is missing or
    different."""


class WrapError(ModelError):
    """A table reaches further than the lattice is wide, so that different
    bonds would fall on the same pair of cells. ``meta["minimum_size"]`` is
    the smallest lattice that holds every table."""


class UnsupportedModeError(ModelError):
    """The model cannot be written for the requested mode.
    ``meta["reasons"]`` is the tuple of all reasons, as given by
    :func:`hwave.model.supported_modes`."""


class OutputExistsError(ModelError):
    """The output directory is not empty, or is not a directory."""


class ReadBackError(ModelError):
    """The files written do not reproduce the model when they are read
    again. The output directory was left unchanged."""
