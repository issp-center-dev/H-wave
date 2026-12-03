"""Observables of many runs in one table.

A :class:`ScanTable` has one row per run and one column per parameter or
observable; :class:`Problem` records why a cell is missing, or what a
reader noted about a value.

Column types (:data:`COLUMN_TYPES`): ``"str"``, ``"int"``, ``"float"``,
``"bool"``, ``"q"`` (a wave vector, three floats in units of the
reciprocal lattice vectors) and ``"object"`` (a parameter whose values are
of no single simpler type). A float column is a float64 array with NaN for
a missing value; every other column is an object array with ``None`` for a
missing value. An object cell holds only ``None``, ``bool``, ``int``,
``float``, ``str``, ``fractions.Fraction``, ``datetime.date``,
``datetime.time``, ``datetime.datetime`` and tuples of these (lists are
stored as tuples); anything else cannot be stored frozen.
"""
import datetime
import html
import math
import numbers
from collections.abc import Mapping
from dataclasses import dataclass, field
from fractions import Fraction
from types import MappingProxyType
from typing import Optional

import numpy as np

from hwave.results._frozen import _freeze, _read_only

__all__ = ["COLUMN_TYPES", "PROBLEM_KINDS", "Problem", "ScanTable"]

#: the types of a column
COLUMN_TYPES = ("str", "int", "float", "bool", "q", "object")

#: the kinds of a :class:`Problem`
PROBLEM_KINDS = ("needs_option", "needs_input", "missing_output", "error",
                 "not_converged", "instability", "legacy", "su2_broken",
                 "no_q_in_cell", "multi_valued", "unavailable")

#: the severities of a :class:`Problem`
SEVERITIES = ("error", "warning", "info")

#: rows shown by ``ScanTable._repr_html_``
_HTML_MAX_ROWS = 500

#: a run of consecutive rows longer than this is written as a range
_RANGE_MIN = 10

_SCALARS = (str, Fraction, datetime.date, datetime.time)   # datetime is a date


class _TypeMismatch(Exception):
    """A value that cannot be stored in a column of the given type."""


def _describe(value):
    text = repr(value)
    if len(text) > 60:
        text = text[:57] + "..."
    return "{} {}".format(type(value).__name__, text)


def _is_bool(value):
    return isinstance(value, (bool, np.bool_))


def _is_real(value):
    return isinstance(value, numbers.Real) and not _is_bool(value)


def _freeze_object(value):
    if value is None or isinstance(value, (bool, float, int, *_SCALARS)):
        if isinstance(value, bool) or value is None:
            return value
        if isinstance(value, int):
            return int(value)
        if isinstance(value, float):
            return float(value)
        if isinstance(value, str):
            return str(value)
        return value
    if isinstance(value, np.generic):
        item = value.item()
        if isinstance(item, np.generic):
            raise _TypeMismatch("{} cannot be stored frozen".format(_describe(value)))
        return _freeze_object(item)
    if isinstance(value, (list, tuple)):
        return tuple(_freeze_object(item) for item in value)
    raise _TypeMismatch("{} cannot be stored frozen".format(_describe(value)))


def _check_value(type_, value):
    """The form in which ``value`` is stored in a column of type ``type_``;
    raises :class:`_TypeMismatch` when it does not fit. ``None`` (a missing
    value) fits every type."""
    if type_ not in COLUMN_TYPES:
        raise ValueError("unknown column type {!r} (one of {})".format(
            type_, ", ".join(COLUMN_TYPES)))
    if value is None:
        return None
    if type_ == "object":
        return _freeze_object(value)
    if type_ == "bool":
        if _is_bool(value):
            return bool(value)
    elif type_ == "int":
        if isinstance(value, numbers.Integral) and not _is_bool(value):
            return int(value)
    elif type_ == "float":
        if _is_real(value):
            return float(value)
    elif type_ == "str":
        if isinstance(value, str):
            return str(value)
    else:                                   # "q"
        if (isinstance(value, (tuple, list)) and len(value) == 3
                and all(_is_real(x) and math.isfinite(x) for x in value)):
            return tuple(float(x) for x in value)
        raise _TypeMismatch(
            "expected a q value (three finite real numbers, none a bool), got {}"
            .format(_describe(value)))
    raise _TypeMismatch("expected {}, got {}".format(type_, _describe(value)))


def _is_row_index(value):
    return isinstance(value, int) and not isinstance(value, bool) and value >= 0


@dataclass(frozen=True)
class Problem:
    """Why a cell of a :class:`ScanTable` is missing, or what a reader noted
    about its value.

    Attributes
    ----------
    row : int or None
        The row, or None for a problem of the whole table.
    column : str or None
        ``columns[0]``, or None when the problem concerns no column (a run
        that cannot be opened).
    columns : tuple of str
        Every requested column the problem affects (one failed read can
        leave several cells missing).
    kind : str
        One of :data:`PROBLEM_KINDS`.
    severity : str
        ``"error"``, ``"warning"`` or ``"info"``.
    message : str
        What happened, naming the file concerned.
    exception : str or None
        ``"<module>.<class>"`` of the exception that was caught, or None.
    """
    row: Optional[int]
    column: Optional[str]
    columns: tuple
    kind: str
    severity: str
    message: str
    exception: Optional[str]

    def __post_init__(self):
        if self.row is not None and not _is_row_index(self.row):
            raise ValueError("Problem.row must be None or an int >= 0, got {!r}"
                             .format(self.row))
        if not isinstance(self.columns, tuple) or not all(
                isinstance(c, str) for c in self.columns):
            raise ValueError("Problem.columns must be a tuple of str, got {!r}"
                             .format(self.columns))
        if self.column is not None and not isinstance(self.column, str):
            raise ValueError("Problem.column must be None or a str, got {!r}"
                             .format(self.column))
        expected = self.columns[0] if self.columns else None
        if self.column != expected:
            raise ValueError("Problem.column must be columns[0] ({!r}), got {!r}"
                             .format(expected, self.column))
        for name in ("kind", "severity", "message"):
            if not isinstance(getattr(self, name), str):
                raise ValueError("Problem.{} must be a str, got {!r}".format(
                    name, getattr(self, name)))
        if self.kind not in PROBLEM_KINDS:
            raise ValueError("Problem.kind must be one of {}, got {!r}".format(
                ", ".join(PROBLEM_KINDS), self.kind))
        if self.severity not in SEVERITIES:
            raise ValueError("Problem.severity must be one of {}, got {!r}".format(
                ", ".join(SEVERITIES), self.severity))
        if self.exception is not None and not isinstance(self.exception, str):
            raise ValueError("Problem.exception must be None or a str, got {!r}"
                             .format(self.exception))


def _rows_text(rows):
    """``rows`` (sorted, unique) as text: runs of more than ten consecutive
    rows as ``a–b``, the others listed."""
    parts = []
    i = 0
    while i < len(rows):
        j = i
        while j + 1 < len(rows) and rows[j + 1] == rows[j] + 1:
            j += 1
        if j - i + 1 > _RANGE_MIN:
            parts.append("{}–{}".format(rows[i], rows[j]))
        else:
            parts.extend(str(r) for r in rows[i:j + 1])
        i = j + 1
    return ", ".join(parts)


def _rows_label(rows):
    return "{} {}".format("row" if len(rows) == 1 else "rows", _rows_text(rows))


@dataclass(frozen=True, eq=False)
class ScanTable:
    """Observables of many runs: one row per run, one column per name.

    Read-only: the arrays cannot be written and the mappings cannot be
    changed. Compare tables through :meth:`to_records`.

    Attributes
    ----------
    names : tuple of str
        The column names, in order.
    columns : Mapping[str, numpy.ndarray]
        One 1-d array per name: float64 with NaN for a missing value for a
        ``"float"`` column, an object array with None for a missing value
        otherwise.
    types : Mapping[str, str]
        The type of each column (:data:`COLUMN_TYPES`).
    problems : tuple of Problem
        Ordered by row (None first), then by column position (None first),
        then in the order they were recorded.
    undefined : Mapping[str, tuple of int]
        Per column, the rows where the observable is not defined for the
        run (its mode or input); those cells are missing without a problem.
    meta : Mapping[str, object]
        How the table was made.
    """
    names: tuple
    columns: Mapping
    types: Mapping
    problems: tuple
    undefined: Mapping
    meta: Mapping = field(default_factory=lambda: MappingProxyType({}))

    def __post_init__(self):
        names = self.names
        if not isinstance(names, tuple) or not all(isinstance(n, str) for n in names):
            raise ValueError("ScanTable.names must be a tuple of str, got {!r}"
                             .format(names))
        if len(set(names)) != len(names):
            raise ValueError("ScanTable.names has duplicate names: {!r}".format(names))
        for what in ("columns", "types", "undefined", "meta"):
            if not isinstance(getattr(self, what), Mapping):
                raise ValueError("ScanTable.{} must be a mapping".format(what))
        for what in ("columns", "types"):
            keys = set(getattr(self, what))
            if keys != set(names):
                raise ValueError("ScanTable.{} must have exactly the keys of names "
                                 "(missing {}, extra {})".format(
                                     what, sorted(set(names) - keys),
                                     sorted(keys - set(names), key=repr)))
        types = {}
        for name in names:
            type_ = self.types[name]
            if type_ not in COLUMN_TYPES:
                raise ValueError("column {!r}: type {!r} is not one of {}".format(
                    name, type_, ", ".join(COLUMN_TYPES)))
            types[name] = type_
        columns = {}
        length = None
        for name in names:
            array = self.columns[name]
            if not isinstance(array, np.ndarray) or array.ndim != 1:
                raise ValueError("column {!r} must be a 1-d numpy array".format(name))
            if length is None:
                length = len(array)
            elif len(array) != length:
                raise ValueError("column {!r} has {} rows, column {!r} has {}".format(
                    name, len(array), names[0], length))
            if types[name] == "float":
                if array.dtype != np.float64:
                    raise ValueError("float column {!r} must be float64, got {}".format(
                        name, array.dtype))
                stored = np.array(array, dtype=np.float64, copy=True)
            else:
                if array.dtype != object:
                    raise ValueError("{} column {!r} must be an object array, got {}"
                                     .format(types[name], name, array.dtype))
                stored = np.empty(len(array), dtype=object)
                for i, value in enumerate(array):
                    try:
                        stored[i] = _check_value(types[name], value)
                    except _TypeMismatch as exc:
                        raise ValueError("column {!r}, row {}: {}".format(
                            name, i, exc)) from None
            stored.flags.writeable = False
            columns[name] = stored
        length = length or 0
        problems = self.problems
        if not isinstance(problems, tuple) or not all(
                isinstance(p, Problem) for p in problems):
            raise ValueError("ScanTable.problems must be a tuple of Problem")
        position = {name: i for i, name in enumerate(names)}
        for p in problems:
            if p.row is not None and p.row >= length:
                raise ValueError("problem row {} is out of range ({} rows)".format(
                    p.row, length))
            for name in p.columns:
                if name not in position:
                    raise ValueError("problem column {!r} is not a column of the "
                                     "table".format(name))
        order = sorted(range(len(problems)), key=lambda k: (
            problems[k].row is not None, problems[k].row or 0,
            problems[k].column is not None, position.get(problems[k].column, 0), k))
        undefined = {}
        for name, rows in self.undefined.items():
            if name not in position:
                raise ValueError("undefined: {!r} is not a column of the table"
                                 .format(name))
            if (not isinstance(rows, tuple) or not all(_is_row_index(r) for r in rows)
                    or any(b <= a for a, b in zip(rows, rows[1:]))
                    or any(r >= length for r in rows)):
                raise ValueError("undefined[{!r}] must be a tuple of increasing row "
                                 "indices below {}, got {!r}".format(name, length, rows))
            undefined[name] = rows
        set_ = object.__setattr__
        set_(self, "columns", MappingProxyType(columns))
        set_(self, "types", MappingProxyType(types))
        set_(self, "problems", tuple(problems[k] for k in order))
        set_(self, "undefined", MappingProxyType(undefined))
        set_(self, "meta", _read_only(_freeze(dict(self.meta))))

    def __len__(self):
        if not self.names:
            return 0
        return len(self.columns[self.names[0]])

    def __repr__(self):
        counts = {s: 0 for s in SEVERITIES}
        for p in self.problems:
            counts[p.severity] += 1
        return ("ScanTable({} rows × {} columns; problems: {} error, {} warning, "
                "{} info)".format(len(self), len(self.names), counts["error"],
                                  counts["warning"], counts["info"]))

    def _cell(self, name, i):
        value = self.columns[name][i]
        if self.types[name] == "float":
            return float(value)
        return value

    def row(self, i):
        """Row ``i`` as ``{name: value}`` in column order: a float column
        gives a ``float`` (NaN when missing), any other column its stored
        value (None when missing)."""
        n = len(self)
        if not isinstance(i, numbers.Integral) or isinstance(i, bool):
            raise TypeError("row index must be an int, got {!r}".format(i))
        if not -n <= i < n:
            raise IndexError("row {} out of range ({} rows)".format(i, n))
        i = int(i) % n
        return {name: self._cell(name, i) for name in self.names}

    def to_records(self):
        """Every row as in :meth:`row`, in order."""
        return [self.row(i) for i in range(len(self))]

    def _repr_html_(self):
        esc = html.escape
        out = ["<table>", "<tr>" + "".join(
            "<th>{} ({})</th>".format(esc(n), esc(self.types[n])) for n in self.names)
            + "</tr>"]
        n = len(self)
        for i in range(min(n, _HTML_MAX_ROWS)):
            cells = []
            for name in self.names:
                value = self.columns[name][i]
                if self.types[name] == "float":
                    missing = math.isnan(value)
                    text = "" if missing else "{:.6g}".format(value)
                else:
                    missing = value is None
                    text = "" if missing else str(value)
                cells.append('<td class="missing"></td>' if missing
                             else "<td>{}</td>".format(esc(text)))
            out.append("<tr>" + "".join(cells) + "</tr>")
        out.append("</table>")
        if n == 0:
            out.append("<p>no rows</p>")
        elif n > _HTML_MAX_ROWS:
            more = n - _HTML_MAX_ROWS
            out.append("<p>… {} more {}</p>".format(more, "row" if more == 1 else "rows"))
        groups = {}
        for p in self.problems:
            if p.severity in ("error", "warning"):
                key = (p.kind, p.severity, p.message, p.columns)
                groups.setdefault(key, []).append(p.row)
        lines = []
        for (kind, severity, message, columns), rows in groups.items():
            text = message
            listed = sorted({r for r in rows if r is not None})
            if listed:
                text += " — " + _rows_label(listed)
            if columns:
                text += " ({} {})".format("column" if len(columns) == 1 else "columns",
                                          ", ".join(columns))
            lines.append("<li>{}: {}</li>".format(esc(severity), esc(text)))
        modes = self.columns.get("mode") if "mode" in self.types else None
        for name in self.names:
            rows = self.undefined.get(name, ())
            if not rows:
                continue
            by_mode = {}
            for r in rows:
                by_mode.setdefault(None if modes is None else modes[r], []).append(r)
            for mode, listed in by_mode.items():
                text = "{}: undefined for {}".format(name, _rows_label(listed))
                if mode is not None:
                    text += " (mode {})".format(mode)
                lines.append("<li>{}</li>".format(esc(text)))
        if lines:
            out.append("<ul>" + "".join(lines) + "</ul>")
        return "\n".join(out)


def _build_table(names, types, cells, problems, undefined, meta):
    """A :class:`ScanTable` from per-column lists of stored values (None for
    a missing value)."""
    columns = {}
    for name in names:
        values = cells[name]
        if types[name] == "float":
            columns[name] = np.array([np.nan if v is None else v for v in values],
                                     dtype=np.float64).reshape(len(values))
        else:
            array = np.empty(len(values), dtype=object)
            for i, value in enumerate(values):
                array[i] = value
            columns[name] = array
    return ScanTable(names=tuple(names), columns=columns, types=dict(types),
                     problems=tuple(problems),
                     undefined={k: tuple(v) for k, v in undefined.items()},
                     meta=dict(meta))
