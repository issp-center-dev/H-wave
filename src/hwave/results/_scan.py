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
stored as tuples); anything else cannot be stored frozen. A ``Fraction`` or
a date or time value must be of exactly that class (a subclass is
refused), and a time value may carry only a ``datetime.timezone`` (or no
tzinfo): these are immutable, so the cell stays frozen.
"""
import dataclasses
import datetime
import html
import math
import numbers
import os
import zipfile
from collections.abc import Mapping
from dataclasses import dataclass, field
from fractions import Fraction
from types import MappingProxyType
from typing import Optional

import numpy as np

from hwave.results._frozen import _freeze, _read_only
from hwave.results import _io
from hwave.results.axes import config_lattice
from hwave.results.chi import chi_peak, read_spin_charge
from hwave.results.order import ORDER_FLOOR, ORDER_FLOOR_SAFETY
from hwave.results.pairing import read_pairing_eigenvalues
from hwave.results.status import read_scf_status
from hwave.results.symmetry import (
    POINT_GROUPS, _DEFAULT_LATTICE_TOL, _check_tol, gap_symmetry)
from hwave.results.uhf import (
    _site_of_orbital, read_energy, read_uhfk_order_parameters,
    read_uhfr_order_parameters)
from hwave.solver.spin_orbital import physical_norb

__all__ = ["COLUMN_TYPES", "PROBLEM_KINDS", "SEVERITIES", "ORDER_OPTION_KEYS",
           "OBSERVABLES", "DEFAULT_OBSERVABLES", "Problem", "ScanTable", "scan"]

#: the built-in observables :func:`scan` reads when none are given
DEFAULT_OBSERVABLES = (
    "scf_status", "scf_converged", "scf_residual", "scf_iterations", "energy_total",
    "ncond", "mu", "m_uniform", "m_staggered", "m_ordering_q", "mean_local_moment",
    "charge_order", "charge_order_q", "lambda", "chi_s_max", "chi_s_max_q",
    "chi_s_min_static", "chi_c_max", "chi_c_max_q", "chi_c_min_static")

#: the types of a column
COLUMN_TYPES = ("str", "int", "float", "bool", "q", "object")

#: the kinds of a :class:`Problem`
PROBLEM_KINDS = ("needs_option", "needs_input", "missing_output", "error",
                 "not_converged", "instability", "legacy", "su2_broken",
                 "no_q_in_cell", "multi_valued", "unavailable", "order_floor")

#: the severities of a :class:`Problem`
SEVERITIES = ("error", "warning", "info")

#: rows shown by ``ScanTable._repr_html_``
_HTML_MAX_ROWS = 500
#: the error and warning lines the HTML view shows before "… and N more"
_HTML_MAX_PROBLEMS = 50

#: a run of consecutive rows longer than this is written as a range
_RANGE_MIN = 10

_SCALARS = (str, Fraction, datetime.date, datetime.time)   # datetime is a date

#: the classes stored as they are in an object cell (immutable; exact class)
_EXACT_SCALARS = (Fraction, datetime.date, datetime.time, datetime.datetime)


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
        if type(value) not in _EXACT_SCALARS:
            raise _TypeMismatch("{} cannot be stored frozen: a subclass of {} is "
                                "refused".format(_describe(value), next(
                                    c.__name__ for c in _EXACT_SCALARS[::-1]
                                    if isinstance(value, c))))
        tzinfo = getattr(value, "tzinfo", None)
        if tzinfo is not None and type(tzinfo) is not datetime.timezone:
            raise _TypeMismatch("{} cannot be stored frozen: its tzinfo is a {}, not "
                                "a datetime.timezone".format(
                                    _describe(value), type(tzinfo).__name__))
        return value
    if isinstance(value, np.generic):
        item = value.item()
        if isinstance(item, np.generic):
            raise _TypeMismatch("{} cannot be stored frozen".format(_describe(value)))
        return _freeze_object(item)
    if isinstance(value, (list, tuple)):
        return tuple(_freeze_object(item) for item in value)
    raise _TypeMismatch("{} cannot be stored frozen".format(_describe(value)))


def _to_float(value):
    """``float(value)``; an int too large for a float is a mismatch."""
    try:
        return float(value)
    except OverflowError:
        raise _TypeMismatch("{} does not fit in a float".format(
            _describe(value))) from None


def _frozen_sets(obj):
    """``obj`` (from ``_read_only``) with every set made a frozenset."""
    if isinstance(obj, (set, frozenset)):
        return frozenset(_frozen_sets(v) for v in obj)
    if isinstance(obj, Mapping):
        return MappingProxyType({k: _frozen_sets(v) for k, v in obj.items()})
    if isinstance(obj, tuple) and not hasattr(obj, "_fields"):
        return tuple(_frozen_sets(v) for v in obj)
    return obj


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
            return _to_float(value)
    elif type_ == "str":
        if isinstance(value, str):
            return str(value)
    else:                                   # "q"
        if isinstance(value, (tuple, list)) and len(value) == 3 and all(
                _is_real(x) for x in value):
            q = tuple(_to_float(x) for x in value)
            if all(math.isfinite(x) for x in q):
                return q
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
        leave several cells missing), each once, in table order.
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
        then in the order they were recorded. The ``columns`` of each must
        be distinct columns of the table, in table order.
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
            places = [position[name] for name in p.columns]
            if any(b <= a for a, b in zip(places, places[1:])):
                raise ValueError("problem columns {!r} must be distinct and in table "
                                 "order".format(p.columns))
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
        set_(self, "meta", _frozen_sets(_read_only(_freeze(dict(self.meta)))))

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
        if len(lines) > _HTML_MAX_PROBLEMS:
            more = len(lines) - _HTML_MAX_PROBLEMS
            lines = lines[:_HTML_MAX_PROBLEMS] + ["<li>… and {} more</li>".format(more)]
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


# --------------------------------------------------------------------------
# scan()

#: the keys of ``order_options``
ORDER_OPTION_KEYS = ("site_of_orbital", "site_positions", "lattice_shape",
                     "order_floor")

#: the ``order_options`` keys the readers of each mode take
_ORDER_OPTIONS_TAKEN = {
    "UHFr": ("site_positions", "lattice_shape", "order_floor"),
    "UHFk": ("site_of_orbital", "site_positions", "order_floor"),
    "FLEX": ("site_of_orbital",),
}


@dataclass(frozen=True)
class _Cell:
    """What a built-in observable gives for one row: the value (None when
    missing) and the problems it notes (``row`` None; the driver sets it).
    ``undefined`` marks a column found not to apply after its read (the
    total energy of a FLEX energy file opened without its input file)."""
    value: object = None
    problems: tuple = ()
    undefined: bool = False


@dataclass(frozen=True)
class _BuiltIn:
    """A built-in observable.

    ``keys`` are the reader-cache keys the column reads: a tuple for every
    mode, or a mapping from a mode to its tuple (``None`` for the other
    modes). ``config_free_ok`` columns are read for runs opened without
    their input file; ``defined(run)`` decides, from the input alone,
    whether the column applies to a run; ``read(row)`` returns a
    :class:`_Cell`, reading through ``row.get``/``row.peek``."""
    name: str
    type: str
    group: str
    keys: object
    config_free_ok: bool
    defined: object
    read: object

    def keys_for(self, mode):
        if isinstance(self.keys, Mapping):
            return tuple(self.keys.get(mode, self.keys.get(None, ())))
        return tuple(self.keys)


#: the built-in observables by name, in table order
_BUILTINS = {}


class _ReadFailed(Exception):
    """A reader call of the row failed; its problem is recorded."""


def _exception_name(exc):
    cls = type(exc)
    return "{}.{}".format(cls.__module__, cls.__qualname__)


#: what a damaged file can raise inside a built-in reader (recorded as an
#: ``error`` for the built-in observables only; LinAlgError is a ValueError)
_FILE_ERRORS = (OSError, EOFError, zipfile.BadZipFile)


def _classify(exc, builtin=False):
    """``(kind, severity)`` of a caught exception, or None when it must
    propagate. ``builtin``: raised by a built-in reader, where a damaged
    file (:data:`_FILE_ERRORS`) is also an ``error``."""
    from hwave.results.errors import (
        MissingConfigError, MissingOutputError, ResultsError)
    if isinstance(exc, MissingOutputError):
        return "missing_output", "warning"
    if isinstance(exc, MissingConfigError):
        return "needs_input", "info"
    if isinstance(exc, (ResultsError, ValueError)):
        return "error", "error"
    if builtin and isinstance(exc, _FILE_ERRORS):
        return "error", "error"
    return None


class _Row:
    """The reads of one row: every reader call is made once per row (its
    result or its exception is cached under a key), and a failure is
    recorded once, listing every requested column that depends on it."""

    def __init__(self, index, run, legacy, order_options, requested, strict,
                 point_group=None, lattice_tol=None):
        self.index = index
        self.run = run
        self.legacy = legacy
        self.order_options = order_options
        self.point_group = point_group
        self.lattice_tol = lattice_tol
        self.requested = tuple(requested)
        self.strict = strict
        self.problems = []
        self._cache = {}
        self._recorded = set()
        self._noted = set()
        #: the requested built-in columns found undefined for this row
        self.undefined = set()
        #: the exception ``fail`` re-raises in strict mode (already recorded)
        self.raising = None

    def _load(self, key, fn):
        if key not in self._cache:
            try:
                self._cache[key] = (fn(), None)
            except Exception as exc:
                if _classify(exc, builtin=True) is None:
                    raise
                self._cache[key] = (None, exc)
        return self._cache[key]

    def dependents(self, key):
        """The requested built-in columns that read ``key`` for this run, in
        table order: for a run opened without its input file the columns
        read for such runs, otherwise the columns defined for the run's
        mode."""
        run = self.run
        builtins = [_BUILTINS[name] for name in self.requested]
        if run.config_free:
            return tuple(b.name for b in builtins
                         if b.config_free_ok and key in b.keys_for(None))
        return tuple(b.name for b in builtins
                     if key in b.keys_for(run.mode) and b.defined(run))

    def get(self, key, fn, columns=None):
        """The result of ``fn()``, called once per row under ``key``. A
        failure is recorded once (for ``columns``, default the requested
        dependents of ``key``) and raises :class:`_ReadFailed`."""
        value, exc = self._load(key, fn)
        if exc is None:
            return value
        if key not in self._recorded:
            self._recorded.add(key)
            self.fail(exc, columns if columns is not None else self.dependents(key),
                      builtin=True)
        raise _ReadFailed(key)

    def peek(self, key, fn):
        """``(result, None)`` or ``(None, exception)`` of the cached call
        ``fn()`` under ``key``, recording nothing; a later :meth:`get` of
        ``key`` records the failure."""
        return self._load(key, fn)

    def fail(self, exc, columns, builtin=False):
        """Record the caught exception ``exc`` for ``columns``; with
        ``strict`` an error or warning re-raises ``exc`` itself."""
        kind, severity = _classify(exc, builtin)
        self.problems.append(_problem_for(self.index, columns, kind, severity,
                                          "{}: {}".format(type(exc).__name__, exc),
                                          _exception_name(exc)))
        if self.strict and severity in ("error", "warning"):
            self.raising = exc
            raise exc

    def note(self, kind, severity, message, columns):
        """Record a problem that comes from no exception."""
        self.problems.append(_problem_for(self.index, columns, kind, severity,
                                          message, None))

    def note_once(self, token, kind, severity, message, columns):
        """:meth:`note`, once per row for ``token`` (a finding shared by
        several columns), listing the requested ones among ``columns`` in
        table order."""
        if token in self._noted:
            return
        self._noted.add(token)
        columns = set(columns)
        self.note(kind, severity, message,
                  tuple(c for c in self.requested if c in columns))


def _problem_for(row, columns, kind, severity, message, exception):
    columns = tuple(columns)
    return Problem(row=row, column=columns[0] if columns else None, columns=columns,
                   kind=kind, severity=severity, message=message, exception=exception)


def _refuse_single(what, value):
    from hwave.results.run import Run
    if isinstance(value, (str, bytes, os.PathLike, Run)):
        raise TypeError("{} must be a list (or another iterable), got {}; wrap a "
                        "single target in a list".format(what, type(value).__name__)
                        if what == "targets" else
                        "{} must be a list (or another iterable) of items, got {}; "
                        "wrap a single item in a list".format(what, type(value).__name__))


#: the built-in observables that need ``point_group``
_GAP_COLUMNS = ("gap_symmetry", "gap_symmetry_weight")


def _check_point_group(point_group, observables, lattice_tol=None):
    """Refuse a ``point_group`` that is not in :data:`POINT_GROUPS`, one given
    without a point-group column, a point-group column requested without
    it, and a ``lattice_tol`` given without a point-group column or not
    accepted by :func:`hwave.results.gap_symmetry`. Returns the tolerance
    the columns use (None without them)."""
    requested = [name for name, _, fn in observables
                 if fn is None and name in _GAP_COLUMNS]
    if point_group is not None and (not isinstance(point_group, str)
                                    or point_group not in POINT_GROUPS):
        raise ValueError("point_group must be None or one of {}, got {!r}".format(
            ", ".join(POINT_GROUPS), point_group))
    if point_group is None and requested:
        raise ValueError("the observables {} need point_group= (one of {}): the "
                         "point group is the caller's choice".format(
                             ", ".join(requested), ", ".join(POINT_GROUPS)))
    if point_group is not None and not requested:
        raise ValueError("point_group={!r} is used only by the observables {}; "
                         "request at least one of them".format(
                             point_group, ", ".join(_GAP_COLUMNS)))
    if lattice_tol is not None and not requested:
        raise ValueError("lattice_tol={!r} is used only by the observables {}; "
                         "request at least one of them".format(
                             lattice_tol, ", ".join(_GAP_COLUMNS)))
    if not requested:
        return None
    return _check_tol(_DEFAULT_LATTICE_TOL if lattice_tol is None else lattice_tol)


def _check_arguments(targets, observables, params, legacy, order_options, strict):
    from hwave.results.run import Run
    for what, value in (("targets", targets), ("observables", observables),
                        ("params", params)):
        _refuse_single(what, value)
    if isinstance(params, Mapping):
        raise TypeError("params must be a list of names or (name, type) pairs, not a "
                        "mapping")
    targets, observables, params = list(targets), list(observables), list(params)
    for what, value in (("legacy", legacy), ("strict", strict)):
        if not isinstance(value, bool):
            raise TypeError("{} must be True or False, got {!r}".format(what, value))
    for i, item in enumerate(targets):
        if not isinstance(item, (Run, str, os.PathLike)):
            raise TypeError("targets[{}] must be a Run, a path to an input TOML file "
                            "or a run directory, got {}".format(i, type(item).__name__))
    custom_types = tuple(t for t in COLUMN_TYPES if t != "object")
    obs = []
    for i, item in enumerate(observables):
        if isinstance(item, str):
            if item not in _BUILTINS:
                raise ValueError("observables[{}]: unknown observable {!r} (built-in "
                                 "observables: {})".format(
                                     i, item, ", ".join(_BUILTINS) or "none"))
            obs.append((item, _BUILTINS[item].type, None))
        elif (isinstance(item, tuple) and len(item) == 3 and isinstance(item[0], str)
              and isinstance(item[1], str) and item[1] in custom_types
              and callable(item[2])):
            obs.append(item)
        else:
            raise TypeError(
                "observables[{}] must be the name of a built-in observable or a "
                "(name, type, callable) tuple with type one of {}, got {!r}".format(
                    i, ", ".join(custom_types), item))
    pars = []
    for i, item in enumerate(params):
        if isinstance(item, str):
            pars.append((item, None))
        elif (isinstance(item, tuple) and len(item) == 2 and isinstance(item[0], str)
              and isinstance(item[1], str) and item[1] in COLUMN_TYPES):
            pars.append(item)
        else:
            raise TypeError("params[{}] must be a name or a (name, type) tuple with "
                            "type one of {}, got {!r}".format(
                                i, ", ".join(COLUMN_TYPES), item))
    if order_options is not None:
        if not isinstance(order_options, Mapping):
            raise TypeError("order_options must be None or a mapping, got {}".format(
                type(order_options).__name__))
        for key in order_options:
            if key not in ORDER_OPTION_KEYS:
                raise ValueError("order_options: unknown key {!r} (keys: {})".format(
                    key, ", ".join(ORDER_OPTION_KEYS)))
        order_options = dict(order_options)
    names = ["path", "mode"] + [p[0] for p in pars] + [o[0] for o in obs]
    seen = set()
    param_names = {p[0] for p in pars}
    obs_names = {o[0] for o in obs}
    for name in names:
        if name in seen:
            message = "duplicate column name {!r}".format(name)
            if name in param_names and name in obs_names:
                message += (
                    "; the parameter and the observable cannot share a column: "
                    "expose the parameter through a custom observable such as "
                    "(\"{0}_param\", \"float\", lambda run: run.param(\"{0}\"))"
                    .format(name))
            raise ValueError(message)
        seen.add(name)
    return targets, obs, pars, order_options


def _open(item):
    """The Run of a target: a Run as is, a directory through
    :func:`discover_run`, anything else through :func:`open_run`."""
    from hwave.results.discovery import discover_run
    from hwave.results.run import Run, open_run
    if isinstance(item, Run):
        return item
    # bytes targets are refused by _check_arguments; an os.PathLike may
    # still give bytes from __fspath__, so decode it (as the path column does)
    path = os.fsdecode(item)
    if os.path.isdir(path):
        return discover_run(path)
    return open_run(path)


def _path_text(item):
    """The path column of a target that could not be opened: never raises
    (its ``__fspath__`` may be what failed)."""
    try:
        return os.fsdecode(item)
    except Exception:
        return repr(item)


def _infer_type(values):
    present = [v for v in values if v is not None]
    if not present:
        return "object"
    if all(_is_bool(v) for v in present):
        return "bool"
    if all(isinstance(v, numbers.Integral) and not _is_bool(v) for v in present):
        return "int"
    if all(_is_real(v) for v in present):
        return "float"
    if all(isinstance(v, str) for v in present):
        return "str"
    return "object"


def scan(targets, *, observables=DEFAULT_OBSERVABLES, params=(), legacy=False,
         order_options=None, point_group=None, lattice_tol=None, strict=False):
    """Observables of many runs, one row per target, as a :class:`ScanTable`.

    Parameters
    ----------
    targets : iterable
        Runs, paths to input TOML files and run directories
        (:func:`hwave.results.discover_run`), in row order;
        :func:`hwave.results.find_runs` lists them. A single path or Run is
        refused: wrap it in a list.
    observables : iterable
        Names of built-in observables (:data:`OBSERVABLES`; default
        :data:`DEFAULT_OBSERVABLES`), or ``(name, type, callable)``
        tuples: ``callable(run)`` gives the value of column ``name`` of
        type ``type`` (``"str"``, ``"int"``, ``"float"``, ``"bool"`` or
        ``"q"``, not ``"object"``; ``bool`` is not an int, an int is
        accepted as a float, a ``q`` is a tuple or list of three finite real
        numbers (a numpy array is refused); None is a missing value).
        The columns read by built-in observables are recorded, in table
        order, in ``meta["builtin_columns"]`` (a tuple).
    params : iterable
        ``[mode.param]`` names, read with :meth:`hwave.results.Run.param`
        (the solver's case rule and defaults), or ``(name, type)`` tuples.
        A bare name gets the type of its values (``"object"`` when they
        have no single simpler type, or when there is no value).
    legacy : bool
        Passed to the readers that take it.
    order_options : Mapping or None
        ``site_of_orbital``, ``site_positions``, ``lattice_shape``,
        ``order_floor``: passed to the order-parameter readers of the modes that take them; the
        keys a mode does not take are listed in
        ``meta["order_options_ignored"]``.
    point_group : str or None
        ``"C4v"`` or ``"C6v"`` (:data:`hwave.results.POINT_GROUPS`):
        the group of the columns ``gap_symmetry`` and
        ``gap_symmetry_weight`` (:func:`hwave.results.gap_symmetry`), which
        are not read by default. It must be given when either column is
        requested, and only then; it is recorded in
        ``meta["point_group"]``.
    lattice_tol : float or None
        Passed to :func:`hwave.results.gap_symmetry` by the same two
        columns (None: its default, 1e-6; at most 1e-3). It may be given
        only together with one of them; the tolerance used is recorded in
        ``meta["lattice_tol"]`` (None without the columns).
    strict : bool
        Re-raise the first caught exception whose problem is an error or a
        warning, as the same object, instead of recording it (see below).
        Infos (``needs_input``) and problems that come from no exception
        never raise: a value of the wrong type, the ``not_converged`` and
        ``instability`` warnings, ``unavailable``, ``legacy``,
        ``su2_broken`` and the other notes of the readers.

    Columns are ``path``, ``mode``, the parameters and the observables, in
    that order; a name used twice raises ValueError before any target is
    opened.

    Exceptions. A target that cannot be opened (a
    :class:`hwave.results.ResultsError`, ``OSError`` or ``ValueError``)
    gives a row with its path, every other cell missing, and an ``error``
    problem. Whatever raises -- :meth:`hwave.results.Run.param`, a built-in
    reader or a custom callable -- MissingOutputError gives a
    ``missing_output`` warning, MissingConfigError a ``needs_input`` info,
    any other ResultsError or ValueError (``numpy.linalg.LinAlgError``
    included) an ``error``. A built-in reader that meets a damaged file
    (``OSError``, ``EOFError``, ``zipfile.BadZipFile``) also gives an
    ``error``, with the exception's class in ``Problem.exception``. Every
    other exception propagates: from a custom callable that includes
    ``OSError``, ``KeyError`` and ``TypeError`` (raise ValueError to have a
    failure recorded). A value that does not fit its column's type is
    missing with an ``error`` problem. A run opened without its input file
    has no parameters (``needs_input``). A parameter the input does not set
    and the solver has no default for is None (a misspelled name gives a
    column of None, with no problem).
    """
    targets, observables, params, order_options = _check_arguments(
        targets, observables, params, legacy, order_options, strict)
    lattice_tol = _check_point_group(point_group, observables, lattice_tol)
    from hwave.results import READER_VERSION
    from hwave.results.errors import ResultsError

    param_names = [p[0] for p in params]
    obs_names = [o[0] for o in observables]
    names = ["path", "mode"] + param_names + obs_names
    types = {"path": "str", "mode": "str"}
    types.update({o[0]: o[1] for o in observables})
    builtin_requested = [name for name, _, fn in observables if fn is None]
    cells = {name: [] for name in names}
    raw_params = {name: [] for name in param_names}
    problems = []
    undefined = {}
    modes = []

    for index, item in enumerate(targets):
        try:
            run = _open(item)
        except (ResultsError, OSError, ValueError) as exc:
            if strict:
                raise
            cells["path"].append(_path_text(item))
            for name in ["mode"] + obs_names:
                cells[name].append(None)
            for name in param_names:
                raw_params[name].append(None)
            problems.append(_problem_for(
                index, (), "error", "error", "{}: {}".format(type(exc).__name__, exc),
                _exception_name(exc)))
            continue
        row = _Row(index, run, legacy, order_options, builtin_requested, strict,
                   point_group, lattice_tol)
        cells["path"].append(str(run.root if run.config_free else run.input_path))
        cells["mode"].append(None if run.config_free else run.mode)
        if not run.config_free and run.mode not in modes:
            modes.append(run.mode)
        if run.config_free:
            needs = param_names + [n for n in builtin_requested
                                   if not _BUILTINS[n].config_free_ok]
            if needs:
                row.note("needs_input", "info",
                         "the run at {} was opened without its input file; these "
                         "columns come from it".format(run.root), needs)
            for name in param_names:
                raw_params[name].append(None)
        else:
            for name in param_names:
                try:
                    value = run.param(name)
                except Exception as exc:
                    if _classify(exc) is None:
                        raise
                    row.fail(exc, (name,))
                    value = None
                raw_params[name].append(value)
        for name, type_, fn in observables:
            value = None
            if fn is None:
                value = _read_builtin(row, _BUILTINS[name], undefined)
            else:
                try:
                    value = fn(run)
                except Exception as exc:
                    if _classify(exc) is None:
                        raise
                    row.fail(exc, (name,))
                    value = None
            try:
                value = _check_value(type_, value)
            except _TypeMismatch as exc:
                row.note("error", "error", "column {!r}: {}".format(name, exc), (name,))
                value = None
            cells[name].append(value)
        _scf_row_warning(row)
        problems.extend(row.problems)

    for name, type_ in params:
        values = raw_params[name]
        if type_ is None:
            type_ = _infer_type(values)
        types[name] = type_
        for index, value in enumerate(values):
            try:
                cells[name].append(_check_value(type_, value))
            except _TypeMismatch as exc:
                message = "parameter {!r}: {}".format(name, exc)
                if type_ == "object":
                    message += "; read it with a custom observable"
                problems.append(_problem_for(index, (name,), "error", "error",
                                             message, None))
                cells[name].append(None)

    ignored = {}
    if order_options:
        for mode in modes:
            taken = _ORDER_OPTIONS_TAKEN.get(mode, ())
            keys = tuple(k for k in ORDER_OPTION_KEYS
                         if k in order_options and k not in taken)
            if keys:
                ignored[mode] = keys
    meta = {"legacy": legacy, "order_options": order_options,
            "order_options_ignored": ignored, "point_group": point_group,
            "lattice_tol": lattice_tol,
            "reader_version": READER_VERSION,
            "builtin_columns": tuple(builtin_requested)}
    return _build_table(names, types, cells, problems,
                        {k: tuple(v) for k, v in undefined.items()}, meta)


def _read_builtin(row, builtin, undefined):
    """The value of a built-in observable for ``row`` (None when missing),
    in the order: run without input file, ``defined(run)``, the read."""
    run = row.run
    if run.config_free:
        if not builtin.config_free_ok:
            return None
    elif not builtin.defined(run):
        undefined.setdefault(builtin.name, []).append(row.index)
        row.undefined.add(builtin.name)
        return None
    try:
        cell = builtin.read(row)
    except _ReadFailed:
        return None
    except Exception as exc:
        # strict mode: row.fail recorded it and re-raised it; do not record twice
        if exc is row.raising or _classify(exc, builtin=True) is None:
            raise
        row.fail(exc, (builtin.name,), builtin=True)
        return None
    for p in cell.problems:
        row.problems.append(dataclasses.replace(p, row=row.index))
    if cell.undefined:
        undefined.setdefault(builtin.name, []).append(row.index)
        row.undefined.add(builtin.name)
        return None
    return cell.value


# --------------------------------------------------------------------------
# Built-in observables

#: the modes whose values come from a self-consistent loop
_SCF_MODES = ("UHFr", "UHFk", "FLEX")

#: the groups of columns whose values are those of the SCF's last iterate
_SCF_GROUPS = ("scf", "energy", "order")

#: the groups that are SCF-derived for FLEX runs only: the susceptibilities
#: (those of RPA come from no loop) and the pairing eigenvalue and gap, which
#: hwave_sc solves on the FLEX run's last iterate. An RPA-mode hwave_sc input
#: that loads the archive of another FLEX run is not covered: its
#: convergence is not that of the scanned run
_FLEX_SCF_GROUPS = ("lambda", "gap", "chi_s", "chi_c")


def _register(name, type_, group, keys, defined, read, config_free_ok=False):
    _BUILTINS[name] = _BuiltIn(name=name, type=type_, group=group, keys=keys,
                               config_free_ok=config_free_ok, defined=defined,
                               read=read)


def _mode_in(*modes):
    def defined(run):
        return run.mode in modes
    return defined


def _scf_derived(builtin, run):
    if builtin.group in _SCF_GROUPS:
        return True
    return builtin.group in _FLEX_SCF_GROUPS and run.mode == "FLEX"


def _scf_row_warning(row):
    """The ``not_converged`` warning of a row whose SCF did not converge: on
    the first requested SCF-derived column, listing all of them in table
    order (the order of every ``Problem.columns``). The status is read
    through ``peek``: a failed read records nothing here (the ``scf_*``
    columns report it)."""
    run = row.run
    if not run.config_free and run.mode not in _SCF_MODES:
        return
    columns = []
    for name in row.requested:
        builtin = _BUILTINS[name]
        if run.config_free and not builtin.config_free_ok:
            continue
        if name in row.undefined or not _scf_derived(builtin, run):
            continue
        columns.append(name)
    if not columns:
        return
    status, exc = row.peek("scf", lambda: read_scf_status(run))
    if exc is not None or status.status not in ("not_converged", "failed"):
        return
    if status.iterations is None:
        head = "SCF {} (number of steps unknown)".format(status.status)
    else:
        head = "SCF {} after {} steps".format(status.status, status.iterations)
    if all(_BUILTINS[name].group == "scf" for name in columns):
        message = head     # only scf_* columns: they describe the SCF itself
    else:
        message = head + ": the other values of this row are of the last iterate"
    row.note("not_converged", "warning", message, columns)


def _scf(row):
    run = row.run
    return row.get("scf", lambda: read_scf_status(run))


def _energy(row):
    run = row.run
    return row.get("energy", lambda: read_energy(run))


def _read_scf_residual(row):
    status = _scf(row)
    if status.residual is not None:
        return _Cell(status.residual)
    if status.meta.get("residual_not_finite"):
        return _Cell(math.nan, (_problem_for(
            None, ("scf_residual",), "not_converged", "info",
            "residual not finite: the last SCF step of {} gave a residual that "
            "is NaN or infinite".format(status.source), None),))
    return _Cell(None)


def _read_energy_total(row):
    energy = _energy(row)
    if energy.solver == "FLEX":
        # a FLEX energy file opened without its input: FLEX writes no total
        return _Cell(undefined=True)
    return _Cell(energy.total)


def _read_mu(row):
    mu = _energy(row).mu
    if isinstance(mu, Mapping):
        names = ", ".join("ChemicalPotential_{}".format(k) for k in mu)
        return _Cell(None, (_problem_for(
            None, ("mu",), "multi_valued", "info",
            "several chemical potentials ({}): no single mu".format(names), None),))
    return _Cell(mu)


_SCF_DEFINED = _mode_in("UHFr", "UHFk", "FLEX")

_register("scf_status", "str", "scf", ("scf",), _SCF_DEFINED,
          lambda row: _Cell(_scf(row).status), config_free_ok=True)
_register("scf_converged", "bool", "scf", ("scf",), _SCF_DEFINED,
          lambda row: _Cell(_scf(row).converged), config_free_ok=True)
_register("scf_residual", "float", "scf", ("scf",), _SCF_DEFINED,
          _read_scf_residual, config_free_ok=True)
_register("scf_iterations", "int", "scf", ("scf",), _SCF_DEFINED,
          lambda row: _Cell(_scf(row).iterations), config_free_ok=True)
_register("energy_total", "float", "energy", ("energy",), _mode_in("UHFr", "UHFk"),
          _read_energy_total, config_free_ok=True)
_register("ncond", "float", "energy", ("energy",), _SCF_DEFINED,
          lambda row: _Cell(_energy(row).ncond), config_free_ok=True)
_register("mu", "float", "energy", ("energy",), _SCF_DEFINED, _read_mu,
          config_free_ok=True)


#: the order columns that need the wave vectors of the cell
_FOURIER_COLUMNS = ("m_staggered", "m_ordering_q", "charge_order", "charge_order_q")


def _order_options(row):
    """The ``order_options`` the reader of the row's mode takes."""
    options = row.order_options or {}
    return {k: options[k] for k in _ORDER_OPTIONS_TAKEN.get(row.run.mode, ())
            if k in options}


def _order(row):
    """The order parameters of a UHFr or UHFk run, read once per row."""
    run = row.run
    options = _order_options(row)
    if run.mode == "UHFr":
        return row.get("order", lambda: read_uhfr_order_parameters(run, **options))
    return row.get("order", lambda: read_uhfk_order_parameters(
        run, legacy=row.legacy, **options))


def _with_q(row):
    """The order parameters when their wave-vector quantities exist, else
    None (one ``needs_option`` info per row)."""
    order = _order(row)
    if "fourier_unavailable" not in order.meta:
        return order
    given = row.order_options or {}
    absent = [k for k in _ORDER_OPTIONS_TAKEN.get(row.run.mode, ())
              if k in ("site_positions", "lattice_shape") and k not in given]
    message = "the wave-vector quantities are not available ({})".format(
        order.meta["fourier_unavailable"])
    if absent:
        message += "; pass order_options={{{}}}".format(", ".join(
            "{!r}: ...".format(k) for k in absent))
    row.note_once("fourier", "needs_option", "info", message, _FOURIER_COLUMNS)
    return None


def _staggered_severity(cell_shape, lattice_shape):
    """``"info"`` when the cell has one site along every extended axis of
    the lattice (or no axis is extended): no staggered field can exist;
    ``"warning"`` for an odd cell along an extended axis."""
    extended = [a for a in range(3) if lattice_shape[a] > 1]
    if all(cell_shape[a] == 1 for a in extended):
        return "info"
    return "warning"


def _q_value(vector):
    return None if vector is None else tuple(float(x) for x in vector)


def _read_m_staggered(row):
    order = _with_q(row)
    if order is None:
        return _Cell()
    if order.staggered_norm is not None:
        return _Cell(order.staggered_norm)
    return _Cell(None, (_problem_for(
        None, ("m_staggered",), "unavailable",
        _staggered_severity(order.cell_shape, order.lattice_shape),
        "no staggered magnetization: {}".format(
            order.meta.get("staggered_unavailable", "not computed")), None),))


def _ordering_cell(row, column, order, vector, amplitude):
    """The cell of an ordering ``vector`` of the largest ``amplitude``, with
    an info when the floor derived from the residual of the run leaves the
    vector out, or when the vector is kept although that floor is at its
    upper limit. Amplitudes that the last step alone can change are left out
    without an info: they are noise, and their size depends on the
    platform."""
    floor, source = order.meta["order_floor"], order.meta["order_floor_source"]
    if source.startswith("residual"):
        if vector is None and amplitude > max(
                floor / ORDER_FLOOR_SAFETY, ORDER_FLOOR):
            row.note_once("order_floor_" + column, "order_floor", "info",
                          "no ordering vector: the largest amplitude {:.3g} is within "
                          "the accuracy of the run (order floor {:.3g}, from its "
                          "residual; raise EPS, or give order_floor)".format(
                              amplitude, floor), (column,))
        elif vector is not None and source.endswith("upper limit)"):
            row.note_once("order_floor_limit_" + column, "order_floor", "info",
                          "the accuracy of the run, estimated from its residual, is "
                          "worse than the highest order floor {:g}: the ordering "
                          "vector of an amplitude not much larger can be noise "
                          "(raise EPS)".format(floor), (column,))
    return _Cell(_q_value(vector))


def _read_m_ordering_q(row):
    order = _with_q(row)
    if order is None:
        return _Cell()
    return _ordering_cell(row, "m_ordering_q", order, order.spin_ordering_vector,
                          float(np.max(order.spin_amplitude)))


def _with_charge_q(row):
    order = _with_q(row)
    if order is None:
        return None
    if len(order.q_frac) == 1:
        row.note_once("no_q", "no_q_in_cell", "info",
                      "the magnetic cell {} has no wave vector Q != 0: no charge "
                      "order can be measured in it".format(order.cell_shape),
                      ("charge_order", "charge_order_q"))
        return None
    return order


def _read_charge_order(row):
    order = _with_charge_q(row)
    return _Cell(None if order is None else order.charge_order_amplitude)


def _read_charge_order_q(row):
    order = _with_charge_q(row)
    if order is None:
        return _Cell()
    return _ordering_cell(row, "charge_order_q", order, order.charge_ordering_vector,
                          order.charge_order_amplitude)


def _flex_sites(row):
    """``(norb_phys, n_site_cell, cells)`` of a FLEX run: the physical
    orbitals of the Geometry, the sites they form (``site_of_orbital``),
    and the cells of the lattice (``prod(CellShape)``)."""
    run = row.run
    site_of_orbital = (row.order_options or {}).get("site_of_orbital")

    def read():
        geometry = _io.read_geometry(_io.input_file_path(run, "Geometry"))
        norb_phys = physical_norb(geometry.norb, run.spin_orbital)
        sites = _site_of_orbital(site_of_orbital, norb_phys)
        cell, _ = config_lattice(run)
        return norb_phys, len(set(sites.tolist())), math.prod(cell)
    return row.get("flex_sites", read)


def _read_flex_m_uniform(row):
    """``|(Sx, Sy, Sz)| / (n_site_cell * cells)`` from the lattice totals of
    the FLEX energy file. FLEX writes ``Sx`` and ``Sy`` for every run of its
    spinful route -- ``enable_spin_orbital`` and a spin-resolved (9-column)
    Transfer alike (flex.py ``_init_spin_orbital`` sets ``_so_spinful``;
    ``solve`` adds ``_spin_vector`` to the physics when it is set, and
    ``save_results`` writes the keys present) -- so both are used whenever
    the file has them, and taken as 0 when it has neither (a run without a
    spin index, whose moment is along z). A spin-orbital run without them,
    or a file with only one of them, is an error."""
    energy = _energy(row)
    if energy.sz is None:
        return _Cell(None, (_problem_for(
            None, ("m_uniform",), "error", "error",
            "the energy file {} has no Sz".format(energy.source), None),))
    sx = sy = 0.0
    if energy.sx is not None and energy.sy is not None:
        sx, sy = energy.sx, energy.sy
    elif row.run.spin_orbital or energy.sx is not None or energy.sy is not None:
        absent = " and ".join(n for n, v in (("Sx", energy.sx), ("Sy", energy.sy))
                              if v is None)
        return _Cell(None, (_problem_for(
            None, ("m_uniform",), "error", "error",
            "the energy file {} has no {}".format(energy.source, absent), None),))
    norb_phys, n_site, cells = _flex_sites(row)
    problems = ()
    if norb_phys > 1 and (row.order_options or {}).get("site_of_orbital") is None:
        problems = (_problem_for(
            None, ("m_uniform",), "needs_option", "info",
            "{} orbitals per cell: one site per orbital assumed; pass "
            "order_options={{'site_of_orbital': ...}}".format(norb_phys), None),)
    return _Cell(math.hypot(sx, sy, energy.sz) / (n_site * cells), problems)


def _read_m_uniform(row):
    if row.run.mode == "FLEX":
        return _read_flex_m_uniform(row)
    return _Cell(_order(row).uniform_norm)


_UHF_DEFINED = _mode_in("UHFr", "UHFk")

_register("m_uniform", "float", "order",
          {"UHFr": ("order",), "UHFk": ("order",), "FLEX": ("energy", "flex_sites")},
          _mode_in("UHFr", "UHFk", "FLEX"), _read_m_uniform)
_register("m_staggered", "float", "order", ("order",), _UHF_DEFINED,
          _read_m_staggered)
_register("m_ordering_q", "q", "order", ("order",), _UHF_DEFINED, _read_m_ordering_q)
_register("mean_local_moment", "float", "order", ("order",), _UHF_DEFINED,
          lambda row: _Cell(_order(row).mean_local_moment))
_register("charge_order", "float", "order", ("order",), _UHF_DEFINED,
          _read_charge_order)
_register("charge_order_q", "q", "order", ("order",), _UHF_DEFINED,
          _read_charge_order_q)


# --------------------------------------------------------------------------
# Pairing eigenvalue


def _lambda_defined(run):
    """The exact-case top-level ``[eliashberg]`` table, in any mode."""
    return isinstance(run.config.get("eliashberg"), Mapping)


def _legacy_text(notes):
    return "; ".join(str(n.get("text", n)) if isinstance(n, Mapping) else str(n)
                     for n in notes)


def _read_lambda(row):
    """``read_pairing_eigenvalues(run).leading``: the largest real part of
    the configured sector, NaN when the eigen-solver did not converge or no
    computed state belongs to the channel."""
    run = row.run
    ev = row.get("eigen", lambda: read_pairing_eigenvalues(run, legacy=row.legacy))
    problems = []
    if ev.converged is False:
        problems.append(_problem_for(
            None, ("lambda",), "not_converged", "warning",
            "the eigen-solver did not converge or no computed state belongs to "
            "the channel ({}: eigen_converged = false): no eigenvalue is "
            "reported (NaN)".format(ev.source), None))
    notes = ev.meta.get("legacy_notes")
    if notes:
        problems.append(_problem_for(
            None, ("lambda",), "legacy", "info",
            "legacy file {}: {}".format(ev.source, _legacy_text(notes)), None))
    return _Cell(ev.leading, tuple(problems))


_register("lambda", "float", "lambda", ("eigen",), _lambda_defined, _read_lambda)


# --------------------------------------------------------------------------
# Susceptibilities

#: the susceptibility columns of each channel, in table order
_CHI_COLUMNS = {
    "s": ("chi_s_max", "chi_s_max_q", "chi_s_min_static"),
    "c": ("chi_c_max", "chi_c_max_q", "chi_c_min_static"),
}


def _spin_charge(row):
    """``read_spin_charge`` of the row, once, with its row-level notes (a
    legacy file; spin-up and spin-down blocks that differ), each on the
    first requested susceptibility column of either channel."""
    run = row.run
    sc = row.get("spin_charge", lambda: read_spin_charge(run, legacy=row.legacy))
    columns = _CHI_COLUMNS["s"] + _CHI_COLUMNS["c"]
    notes = sc.meta.get("legacy_notes")
    if notes:
        row.note_once("chi_legacy", "legacy", "info", "legacy file {}: {}".format(
            ", ".join(str(x) for x in sc.sources), _legacy_text(notes)), columns)
    if "su2_note" in sc.meta:
        row.note_once("su2", "su2_broken", "info",
                      "the spin-up and spin-down blocks differ (su2_residual = "
                      "{}): {}".format("unknown" if sc.su2_residual is None
                                       else "{:.4g}".format(sc.su2_residual),
                                       sc.meta["su2_note"]),
                      columns)
    return sc


def _peak(row, channel):
    """``chi_peak`` of one channel, once per row. A negative static minimum
    (``chi_peak``'s own rule, ``min_static_real < 0``, with no tolerance)
    adds one ``instability`` warning on the channel's first requested
    column; the values are kept."""
    sc = _spin_charge(row)
    peak = row.get("peak_" + channel, lambda: chi_peak(sc, channel=channel))
    low = peak.meta["min_static_real"]
    if low < 0:
        row.note_once(
            "instability_" + channel, "instability", "warning",
            "static χ_{} < 0 at q = {} (min {:.6g}): past an instability; the "
            "maximum is not a physical peak".format(
                channel, peak.meta["min_static_q"], low),
            _CHI_COLUMNS[channel])
    return peak


def _register_chi(channel):
    name_max, name_q, name_min = _CHI_COLUMNS[channel]
    keys = ("spin_charge", "peak_" + channel)
    defined = _mode_in("RPA", "FLEX")
    group = "chi_" + channel
    _register(name_max, "float", group, keys, defined,
              lambda row: _Cell(_peak(row, channel).value))
    _register(name_q, "q", group, keys, defined,
              lambda row: _Cell(_peak(row, channel).q_fractional))
    _register(name_min, "float", group, keys, defined,
              lambda row: _Cell(_peak(row, channel).meta["min_static_real"]))


_register_chi("s")
_register_chi("c")


# --------------------------------------------------------------------------
# Point-group weights of the gap (not in DEFAULT_OBSERVABLES)


def _gap_symmetry(row):
    """``gap_symmetry(run)`` of the row, once, with ``scan``'s
    ``point_group``, ``lattice_tol`` and ``legacy``. A gap that is not converged adds one
    ``not_converged`` warning on the requested gap columns; the values are
    kept."""
    run = row.run
    result = row.get("gap", lambda: gap_symmetry(
        run, point_group=row.point_group, legacy=row.legacy,
        lattice_tol=row.lattice_tol))
    if result.converged is False:
        row.note_once("gap_not_converged", "not_converged", "warning",
                      "the gap of {} is not converged: the point-group weights are "
                      "those of the last iterate".format(
                          ", ".join(str(p) for p in result.sources[:-1])),
                      _GAP_COLUMNS)
    return result


def _read_gap_symmetry_weight(row):
    result = _gap_symmetry(row)
    return _Cell(result.weights[result.dominant])


_register("gap_symmetry", "str", "gap", ("gap",), _lambda_defined,
          lambda row: _Cell(_gap_symmetry(row).dominant))
_register("gap_symmetry_weight", "float", "gap", ("gap",), _lambda_defined,
          _read_gap_symmetry_weight)


#: the built-in observables (name -> column type), read-only; the first
#: entries are :data:`DEFAULT_OBSERVABLES`, in that order. ``chi_<c>_max_q``
#: is in [-1/2, 1/2) (:func:`hwave.results.chi_peak`), ``m_ordering_q`` and
#: ``charge_order_q`` in (-1/2, 1/2] (the order-parameter readers). The
#: last two, ``gap_symmetry`` (the dominant irrep) and
#: ``gap_symmetry_weight`` (its weight), need ``point_group=``
OBSERVABLES = MappingProxyType({name: b.type for name, b in _BUILTINS.items()})

if tuple(OBSERVABLES)[:len(DEFAULT_OBSERVABLES)] != DEFAULT_OBSERVABLES:
    raise RuntimeError("the built-in observables are not registered in the order "
                       "of DEFAULT_OBSERVABLES")
