"""Checks of the input files of H-wave, and information about them.

:func:`validate` checks an input file, and the files it names, without a
calculation (GitHub issue #359; the command is ``hwave_check``)::

    from hwave.check import validate
    report = validate("input.toml")
    for finding in report.findings:
        print(finding.level, finding.line, finding.message)

:func:`key_schema` returns the keys a program reads, with type, accepted
values and default (GitHub issue #376)::

    from hwave.check import key_schema
    key_schema("FLEX")["mode.param"]["Mix"].default    # 0.2
"""
import importlib
from collections.abc import Mapping
from dataclasses import dataclass
from types import MappingProxyType
from typing import Any, Optional

from hwave import input_spec

__all__ = ["CheckReport", "Finding", "KeyInfo", "key_schema", "validate"]

#: loaded when they are used: the solvers import this package's key list
_LAZY = {"CheckReport": "_report", "Finding": "_report", "validate": "_validate"}

_MODES = input_spec.SOLVER_MODES + ("hwave_sc",)


def __getattr__(name):
    if name not in _LAZY:
        raise AttributeError("module {!r} has no attribute {!r}".format(__name__, name))
    value = getattr(importlib.import_module("hwave.check." + _LAZY[name]), name)
    globals()[name] = value
    return value


@dataclass(frozen=True)
class KeyInfo:
    """One key as a single program reads it."""
    #: canonical spelling
    name: str
    #: the table, e.g. ``"mode.param"``
    table: str
    #: ``"bool"``, ``"int"``, ``"float"``, ``"str"``, ``"path"``,
    #: ``"int_list"``, ``"float_list"`` or ``"table"``; alternatives are
    #: joined with ``|``
    kind: str
    #: one English sentence
    doc: str
    #: the accepted strings; empty when there is no such list
    choices: tuple
    #: whether ``choices`` are accepted in any case
    any_case: bool
    #: inclusive and exclusive bounds of a number, or None
    minimum: Any
    maximum: Any
    open_minimum: Any
    open_maximum: Any
    #: whether the key must be given
    required: bool
    #: the value of an absent key; None when it is simply not set
    default: Any
    unit: str
    #: the key this one is another name of, or None
    alias_of: Optional[str]


def _key_info(spec):
    required = spec.default is input_spec.REQUIRED
    return KeyInfo(
        name=spec.name, table=spec.table, kind=spec.kind, doc=spec.doc,
        choices=spec.choices, any_case=spec.any_case, minimum=spec.minimum,
        maximum=spec.maximum, open_minimum=spec.open_minimum,
        open_maximum=spec.open_maximum, required=required,
        default=None if required else spec.default, unit=spec.unit,
        alias_of=spec.alias_of)


def key_schema(mode) -> Mapping:
    """The input keys of ``mode``: a read-only mapping from the table name
    (``"mode.param"``, ``"file.output"``, ...) to a mapping from the key to
    its :class:`KeyInfo`. Only keys with an effect in ``mode`` are listed.

    ``mode`` is ``"UHFr"``, ``"UHFk"``, ``"RPA"``, ``"FLEX"`` or
    ``"hwave_sc"``; anything else raises ValueError."""
    if mode not in _MODES:
        raise ValueError("mode must be one of {}, got {!r}".format(
            ", ".join(repr(name) for name in _MODES), mode))
    schema = {}
    for table in input_spec.TABLES:
        keys = {spec.name: _key_info(spec) for spec in input_spec.specs(table, mode)}
        if keys:
            schema[table] = MappingProxyType(keys)
    return MappingProxyType(schema)
