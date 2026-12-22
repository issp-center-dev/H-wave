"""The export of an H-wave run (:func:`hwave.results.export`).

:func:`export` validates its arguments, opens the run, calls the reader of
each applicable registry entry (``_export_registry``), streams the arrays
through the array store (:class:`_ArrayStore`) into ``arrays.npz``
(:class:`_NpzWriter`) and, with ``fmt="netcdf"``, into ``arrays.nc``
(``_netcdf.NetcdfWriter``), and writes ``metadata.json`` last (the header
:func:`_header`, the JSON rule :class:`_Json`, the limits, :func:`_fit`),
all in a staging directory next to the destination (:func:`_stage`) that
is renamed into place at the end (:func:`_finish`); :func:`_write_staged`
holds that sequence and its cleanup, shared with the export of a scan
table. Besides, the module holds:

* the **input records** (:func:`_input_records`): the input TOML and the
  interaction files of the run, hashed and (with ``copy_inputs``) copied
  into ``input/`` of the export under canonical names
  (:func:`_safe_name`); the ``[file.input]`` start files are recorded with
  explicit nulls and never resolved or copied;
* the **path map** (:class:`_PathMap`): every source path written outside
  the embedded inventory, keyed by the inventory's path rule (relative
  POSIX inside the run root, absolute POSIX outside), with its form
  relative to the export directory; the inventory itself is never
  rewritten;
* the **source snapshot** (:class:`_Snapshot`): ``os.stat`` of every
  source file when it is first met and again before ``metadata.json`` is
  written, reported in ``changed_during_export``. A file met late is
  baselined when it is first registered, so a change before that moment is
  not seen: the snapshot is a best-effort change report, not a
  transactional consistency check of the source tree.

POSIX is supported; on Windows the export is best effort (names are made
safe for it, a path on another drive has no relative form).
"""
import dataclasses
import datetime
import errno
import functools
import hashlib
import json
import math
import numbers
import os
import re
import secrets
import shutil
import stat
import sys
import warnings
import zipfile
from collections.abc import Mapping
from fractions import Fraction
from pathlib import Path, PurePath

import numpy as np

from hwave.results import _export_registry as _registry
from hwave.results import _io
from hwave.results import _netcdf
from hwave.results import _optional
from hwave.results._inventory import INVENTORY_SCHEMA_VERSION, _PathRule, inventory
from hwave.results._scan import ORDER_OPTION_KEYS
from hwave.results.discovery import discover_run
from hwave.results.errors import ResultsError, UnsupportedLayoutError
from hwave.results.run import _INPUT_KEYS, SUPPORTED_MODES, Run, open_run
from hwave.results.symmetry import _DEFAULT_LATTICE_TOL, POINT_GROUPS, _check_tol

#: block size of the single read that hashes and copies an input file
_BLOCK = 1 << 20

#: name limits of the copies in ``input/`` (characters)
_ROLE_MAX = 40
_BASE_MAX = 100
_SUFFIX_MAX = 16
_NAME_MAX = 160

_UNSAFE = re.compile(r"[^A-Za-z0-9._-]")

#: ``detail`` of a ``changed_during_export`` record of kind ``missing``: the
#: file did not exist when the export first met it (not a deletion)
MISSING_DETAIL = "missing when first met"

#: ``note`` of an input that names something other than a regular file
NOT_A_FILE_NOTE = "not a regular file (e.g. a directory); not hashed or copied"

START_FILE_NOTE = "a [file.input] file; not resolved or copied"

#: the fields of an input record, in the order they are built
_RECORD_FIELDS = ("role", "key", "value", "source", "resolved", "symlink", "exists",
                  "size", "sha256", "copied_as", "status", "note")


# ----------------------------------------------------------------- path map


class _PathMap:
    """The path map of an export (``metadata.paths.files``).

    :meth:`key` registers a source path and returns its path-map key, the
    form of inventory v1 (relative POSIX to ``root`` when inside it,
    absolute POSIX otherwise; ``os.path.normpath`` of the absolute path,
    so ``..`` is removed lexically). :meth:`files` gives, per key, the
    POSIX path relative to the export directory (null across drives) and
    whether the file is outside the root.

    A map without a root (``root=None``, the export of a scan table) keys
    every path by its absolute POSIX form, and ``outside_root`` is None."""

    def __init__(self, root):
        self.rule = None if root is None else _PathRule(root)
        self._paths = {}

    def key(self, path):
        if path is None:
            return None
        absolute = os.path.normpath(os.path.abspath(os.fspath(path)))
        key = Path(absolute).as_posix() if self.rule is None else self.rule(path)
        self._paths.setdefault(key, absolute)
        return key

    def files(self, dest):
        dest = _real_dest(dest)
        out = {}
        for key in sorted(self._paths):
            path = self._paths[key]
            try:
                relative = Path(os.path.relpath(path, dest)).as_posix()
            except ValueError:                  # another drive (Windows)
                relative = None
            out[key] = {"export_relative": relative,
                        "outside_root": (None if self.rule is None
                                         else self.rule.outside(path))}
        return out


def _real_dest(dest):
    """``dest`` with its parent resolved: the ``..`` of a relative path are
    followed physically, so the relative forms start from the real
    directory (``dest`` itself need not exist)."""
    dest = os.path.abspath(os.fspath(dest))
    return os.path.join(os.path.realpath(os.path.dirname(dest)), os.path.basename(dest))


# ---------------------------------------------------------- source snapshot


def _stat(path):
    """``("present", st_dev, st_ino, st_size, st_mtime_ns)`` of ``path``
    (symlinks followed), ``("missing",)`` when it does not exist, or
    ``("unstatable", <errno name or exception class name>)`` for any other
    OSError and for a path the system refuses as a value (ValueError, e.g.
    an embedded NUL); never raises."""
    try:
        st = os.stat(path)
    except (FileNotFoundError, NotADirectoryError):
        return ("missing",)
    except OSError as exc:
        name = errno.errorcode.get(exc.errno) if exc.errno is not None else None
        return ("unstatable", name or type(exc).__name__)
    except ValueError as exc:
        return ("unstatable", type(exc).__name__)
    return ("present", st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns)


class _Snapshot:
    """The source snapshot of an export: :meth:`add` stats a path the
    first time it is met (a later ``add`` keeps that baseline) and
    registers it in the path map; :meth:`changes` stats every path again
    and returns the ``changed_during_export`` records, sorted by path-map
    key."""

    def __init__(self, paths):
        self._map = paths
        self.paths = {}                     # normalised absolute path -> (key, stat)

    def add(self, path):
        if path is None:
            return
        absolute = os.path.normpath(os.path.abspath(os.fspath(path)))
        if absolute not in self.paths:
            self.paths[absolute] = (self._map.key(absolute), _stat(absolute))

    def changes(self):
        out = []
        for absolute, (key, first) in self.paths.items():
            change = _change(first, _stat(absolute))
            if change is not None:
                out.append({"path": key, "change": change[0], "detail": change[1]})
        return sorted(out, key=lambda c: c["path"])


def _change(first, last):
    if first[0] == "missing":
        return ("missing", MISSING_DETAIL)
    if first[0] == "unstatable":
        return ("unstatable", first[1])
    if last[0] == "unstatable":
        return ("unstatable", last[1])
    if last[0] == "missing":
        return ("deleted", None)
    if first[1:3] != last[1:3]:
        return ("replaced", None)
    if first[3:] != last[3:]:
        return ("modified", None)
    return None


# -------------------------------------------------------------------- names


def _clean(text):
    """``text`` with the characters outside ``[A-Za-z0-9._-]`` replaced by
    ``_``, after its trailing dots and spaces (invalid at the end of a
    Windows name) and its leading dots are removed."""
    return _UNSAFE.sub("_", text.rstrip(". ").lstrip("."))


def _safe_name(role, base, taken, *, suffix=""):
    """The name ``<role>__<base><suffix>`` of a copy in ``input/``, unique
    in ``taken`` when case is ignored; the name is added to ``taken``.

    ``base`` is reduced to its last path component (``/`` or ``\\``);
    role and base are cleaned (:func:`_clean`); the role is cut to 40
    characters (an empty role is ``file``), the base to 100 (the first
    ``100 - len(last suffix)`` characters, then the last suffix when it is
    at most 16 characters); an empty base is ``file``. A name already taken
    gets ``__2``, ``__3``, ... before the last suffix of the base. The final
    name is at most 160 characters (the base is shortened further when
    needed); the bound holds because ``suffix`` (``.copy`` or empty) is at
    most 16 characters too (ValueError otherwise)."""
    if len(suffix) > _SUFFIX_MAX:
        raise ValueError("suffix {!r} is longer than {} characters".format(
            suffix, _SUFFIX_MAX))
    role = _clean(role)[:_ROLE_MAX] or "file"
    base = _clean(re.split(r"[/\\]", base)[-1])
    dot = base.rfind(".")
    if dot > 0 and len(base) - dot <= _SUFFIX_MAX:
        stem, last = base[:dot], base[dot:]
    else:
        stem, last = base, ""
    if len(stem) + len(last) > _BASE_MAX:
        stem = stem[:_BASE_MAX - len(last)].rstrip(". ")
    if not stem + last:
        stem = "file"
    folded = {name.casefold() for name in taken}
    number = 1
    while True:
        count = "" if number == 1 else "__{}".format(number)
        tail = count + last + suffix
        cut = stem[:max(1, _NAME_MAX - len(role) - 2 - len(tail))]
        name = "{}__{}{}".format(role, cut, tail)
        if name.casefold() not in folded:
            taken.add(name)
            return name
        number += 1


# ------------------------------------------------------------ input records


def _record(**fields):
    record = dict.fromkeys(_RECORD_FIELDS)
    record.update(fields)
    return record


def _exact(mapping, key, default=None):
    return _io._exact(mapping, key, default) if isinstance(mapping, Mapping) else default


def _interaction_items(run):
    """``[(role, key, value, path or None, note)]`` of the interaction
    files, resolved as the solver resolves them (``reader="hwave_sc"``
    when the mode is not one of :data:`SUPPORTED_MODES`)."""
    reader = None if run.mode in SUPPORTED_MODES else "hwave_sc"
    table = _exact(_exact(_exact(run.config, "file", {}), "input", {}), "interaction", {})
    if not isinstance(table, Mapping):
        return [("interaction", "interaction", table, None,
                 "[file.input.interaction] is not a table in the input file")]
    items = []
    for key, value in table.items():
        if str(key).lower() == "path_to_input":
            continue
        try:
            path = _io.input_file_path(run, key, must_exist=False, reader=reader)
        except UnsupportedLayoutError as exc:
            items.append((str(key).lower(), key, value, None, str(exc)))
        else:
            items.append((str(key).lower(), key, value, path, None))
    return items


def _start_items(run):
    """``[(role, key, value, error)]`` of the ``[file.input]`` start files,
    with the solver's case rules: UHFr ``initial`` and ``onebodyg`` in any
    case; UHFk, RPA and FLEX the exact-case keys of ``_INPUT_KEYS`` (minus
    ``path_to_input``, ``interaction``, ``initial_mode``); RPA and FLEX
    also ``trans_mod``, ``green_init``, ``chi0q_init`` in any case (two
    spellings: an error record). A run whose mode is not one of
    :data:`SUPPORTED_MODES` is read by hwave_sc alone, which reads
    ``trans_mod`` and ``green_init`` in any case for its one-body band
    (eliashberg/band.py ``_ONE_BODY_FILE_KEYS``, io.py, two spellings
    refused) and, with ``[eliashberg] chi0q_mode = "calc"`` (default
    ``"load"``), ``chi0q_init`` through the RPA ``read_init``
    (eliashberg/io.py); a ``chi0q_mode`` that cannot be read gives an error
    item for ``chi0q_init``. UHFr reads the last of two spellings of
    ``initial`` or ``onebodyg`` (qlms.py, a case-insensitive dict): the
    earlier one is an error item naming the one read."""
    info_input = _exact(_exact(run.config, "file", {}), "input", {})
    if not isinstance(info_input, Mapping):
        return []
    items = []
    if run.mode == "UHFr":
        spellings = {}
        for key in info_input:
            if str(key).lower() in ("initial", "onebodyg"):
                spellings.setdefault(str(key).lower(), []).append(key)
        for key, value in info_input.items():
            role = str(key).lower()
            if role not in spellings:
                continue
            last = spellings[role][-1]
            if key == last:
                items.append((role, key, value, None))
            else:
                items.append((role, key, value,
                              "{!r} is given again as {!r}; the solver reads {!r} only"
                              .format(key, last, last)))
    elif run.mode not in SUPPORTED_MODES:
        keys = ["trans_mod", "green_init"]
        try:
            calc = run.eliashberg("chi0q_mode", "load") == "calc"
        except ResultsError as exc:
            items.append(("chi0q_init", None, None, str(exc)))
            calc = False
        if calc:
            keys.append("chi0q_init")
        items += _any_case_items(run, info_input, keys)
    elif run.mode in _INPUT_KEYS:
        for key in _INPUT_KEYS[run.mode]:
            if key in ("path_to_input", "interaction", "initial_mode"):
                continue
            if key in info_input:
                items.append((key, key, info_input[key], None))
        if run.mode in ("RPA", "FLEX"):
            items += _any_case_items(run, info_input, _io.CASE_INSENSITIVE_FILE_INPUT)
    return items


def _any_case_items(run, info_input, keys):
    """The start-file items of ``keys``, matched in any case through
    :func:`_io.file_input_value`; two spellings give one error item."""
    items = []
    for key in keys:
        try:
            _io.file_input_value(run, key)
        except UnsupportedLayoutError as exc:
            items.append((key, None, None, str(exc)))
            continue
        for spelling in info_input:
            if str(spelling).lower() == key:
                items.append((key, spelling, info_input[spelling], None))
    return items


def _hash_copy(real, target):
    """Read ``real`` once, in blocks, through one open file; each block is
    hashed and (when ``target`` is not None) written to ``target``, which
    must not exist. Returns ``(size, sha256 hex)``; an OSError propagates."""
    digest = hashlib.sha256()
    size = 0
    with open(real, "rb") as src:
        out = open(target, "xb") if target is not None else None
        try:
            while True:
                block = src.read(_BLOCK)
                if not block:
                    break
                digest.update(block)
                size += len(block)
                if out is not None:
                    out.write(block)
        finally:
            if out is not None:
                out.close()
    return size, digest.hexdigest()


def _input_records(run, stage, *, copy, paths=None, snapshot=None):
    """The input records of ``run`` (``metadata.inputs``), in order: the
    TOML (role ``toml``) first, then by ``(role.casefold(), role, key, kind)``
    (``kind``: interaction file before start file).

    With ``copy`` the files are copied to ``stage/input/<name>``
    (:func:`_safe_name`; the TOML gets ``.copy`` appended, so it is no
    longer an input file for :func:`hwave.results.find_runs`); ``input/``
    is created with the first copy, so it is absent when nothing is copied
    (always without ``copy``: the files are only hashed). A copy left
    partly written by an error is removed with the staging directory by
    :func:`export`. Each file is read once from its real path, the digest
    computed on the bytes written. Two roles naming one file share one copy
    (the first in order): one file is ``(st_dev, st_ino)``, or its
    normalised real path where the system gives no inode number (0).

    Status: ``invalid`` (the key cannot be resolved, e.g. a name that is
    not a string; the message in ``note``) > ``missing`` (no file, or a
    dangling symlink) > ``copied`` / ``hashed``; start files are
    ``not_copied`` with every path field null. ``source`` and ``resolved``
    (the real path, null when equal to the lexical path) are keys of
    ``paths`` (a :class:`_PathMap`), and both paths are added to
    ``snapshot`` (a :class:`_Snapshot`) when their record is made. A run
    without its input file has no records. An input is ``missing`` only
    when the system says it does not exist (FileNotFoundError or
    NotADirectoryError from ``lstat`` of the lexical path or ``stat`` of the
    real path); any other OSError (a permission error, a symlink loop, an
    I/O error), and every read or write OSError, propagates. An input that
    exists but is not a regular file (e.g. a directory) is ``invalid`` with
    :data:`NOT_A_FILE_NOTE`; it is not read.

    The TOML record's ``source`` is the resolved path of the input file:
    :func:`hwave.results.open_run` resolves it (``Run.input_path``), so a
    TOML reached through a symlink is recorded by its target and its
    ``symlink`` is false; the lexical path of the link is not kept."""
    if run.input_path is None or run.config_free:
        return []
    if paths is None:
        paths = _PathMap(run.root)
    if snapshot is None:
        snapshot = _Snapshot(paths)
    items = [(0, "toml", None, None, Path(run.input_path), None)]
    items += [(1, role, key, value, path, note)
              for role, key, value, path, note in _interaction_items(run)]
    items += [(2, role, key, value, None, note)
              for role, key, value, note in _start_items(run)]
    items.sort(key=lambda it: (it[0] != 0, it[1].casefold(), it[1],
                               "" if it[2] is None else str(it[2]), it[0]))
    directory = Path(stage) / "input"
    made = False
    taken, done, records = set(), {}, []
    for kind, role, key, value, path, note in items:
        if kind == 2:
            if note is not None:
                records.append(_record(role=role, key=key, value=value,
                                       status="invalid", note=note))
            else:
                records.append(_record(role=role, key=key, value=value,
                                       status="not_copied", note=START_FILE_NOTE))
            continue
        if path is None:
            records.append(_record(role=role, key=key, value=value, status="invalid",
                                   note=note))
            continue
        lexical = os.path.normpath(os.path.abspath(os.fspath(path)))
        real = os.path.realpath(lexical)
        snapshot.add(lexical)
        if real != lexical:
            snapshot.add(real)
        # one lstat and one stat: only "does not exist" is missing; any
        # other error propagates rather than being reported as missing
        try:
            link = os.lstat(lexical)
        except (FileNotFoundError, NotADirectoryError):
            link = None
        st = None
        if link is not None:
            try:
                st = os.stat(real)
            except (FileNotFoundError, NotADirectoryError):
                st = None
        record = _record(role=role, key=key, value=value, source=paths.key(lexical),
                         resolved=paths.key(real) if real != lexical else None,
                         symlink=link is not None and stat.S_ISLNK(link.st_mode))
        if st is None:
            record.update(exists=False, status="missing")
            records.append(record)
            continue
        if not stat.S_ISREG(st.st_mode):
            record.update(exists=True, status="invalid", note=NOT_A_FILE_NOTE)
            records.append(record)
            continue
        same = ((st.st_dev, st.st_ino) if st.st_ino != 0
                else ("path", os.path.normcase(real)))
        if same not in done:
            copied_as = None
            target = None
            if copy:
                if not made:
                    os.mkdir(directory)
                    made = True
                name = _safe_name(role, Path(lexical).name, taken,
                                  suffix=".copy" if kind == 0 else "")
                copied_as = "input/" + name
                target = directory / name
            size, sha256 = _hash_copy(real, target)
            done[same] = (size, sha256, copied_as)
        size, sha256, copied_as = done[same]
        record.update(exists=True, size=size, sha256=sha256, copied_as=copied_as,
                      status="copied" if copy else "hashed")
        records.append(record)
    return records


# ===================================================================== export
#
# The rest of the module is :func:`export` itself: argument validation, the
# JSON rule of ``metadata.json``, the npz writer and the staged write.

#: the format name written in ``metadata.json``
EXPORT_FORMAT = "hwave-results-export"
#: the version of the format
EXPORT_FORMAT_VERSION = 1
#: the values of ``metadata["content"]`` (``"scan"`` is reserved)
EXPORT_CONTENTS = ("run", "scan")
#: the registry entry names, in registry order
EXPORT_ENTRIES = _registry.EXPORT_ENTRIES

_FORMATS = ("npz", "netcdf")
#: the keys of ``metadata["options"]``, in order
_OPTION_KEYS = ("fmt", "include", "copy_inputs", "legacy", "with_vectors",
                "order_options", "order_options_ignored", "point_group", "lattice_tol",
                "lattice_tol_effective", "strict", "base_dir")

#: the JSON limits (module constants; tests patch them)
_MAX_STRING_BYTES = 16384
_MAX_LIST = 10000
_MAX_KEYS = 1000
_MAX_DEPTH = 32
_MAX_TOTAL = 64 << 20
#: the largest ndarray written into the metadata as nested lists
_MAX_JSON_ARRAY = 4096

#: the prefix of the staging directory (a sibling of ``dest``)
STAGE_PREFIX = ".hwave-export-"


_ZIP_DATE = (1980, 1, 1, 0, 0, 0)

_NAMES_TEXT = (
    "an array is <entry>__<field>[__<component>], a dimension <entry>__dim_<d>; every "
    "part matches [a-z0-9]+(_[a-z0-9]+)*; no array name ends with the part real, imag "
    "or missing, and no entry or field part starts with dim_; a dynamic component "
    "that would be reserved gets a numbered suffix (dim_x becomes dim_x_2: an array "
    "name with a component has three or more parts, a dimension name two); "
    "dimensions are never shared across entries")
_COMPLEX_NETCDF_TEXT = (
    "a complex array <name> is stored as <name>__real and <name>__imag (the dtype of "
    "its real part), with the attributes complex_name and part")
_BOOL_NETCDF_TEXT = "a bool array is stored as int8 with the attribute dtype = \"bool\""
_PATHS_TEXT = (
    "a path-map key is the inventory's form of a source path: relative POSIX to the "
    "source root when inside it, absolute POSIX otherwise; paths.files gives its "
    "path relative to the export directory (null on another drive), computed from "
    "the real path of the export directory's parent (symlinks resolved, so the "
    "relative path is followed physically from the export directory); source "
    "paths are taken lexically (absolute, not resolved). Files of the "
    "export are relative POSIX to the export directory. The inventory is embedded "
    "unchanged (format hwave-results-inventory version 1). Free text has the "
    "absolute source root removed; it may name a file outside the root by its "
    "absolute path")
_JSON_TEXT = (
    "outside the embedded inventory (written by its own schema): mappings and "
    "dataclasses sorted by key; sets sorted by the compact JSON of their converted "
    "elements; a non-finite float is {\"nonfinite\": \"nan\" | \"inf\" | \"-inf\"} "
    "(the embedded inventory keeps its own strings); complex {\"real\", \"imag\"}; "
    "bytes {\"bytes_hex\"}; fractions \"p/q\"; ndarrays of at most 4096 numeric "
    "elements as nested lists, others {\"omitted_array\": {\"shape\", \"dtype\"}}. "
    "Limits (entries' fields, meta, notes, legacy_notes, provenance, reader_args; "
    "skipped; inputs; options): a string over 16384 UTF-8 bytes is cut on a code "
    "point and marked \"…[truncated <n> bytes]\"; a list over 10000 items, a "
    "mapping over 1000 keys and nesting over 32 levels become {\"truncated\": "
    "{...}}; a metadata.json over 64 MiB has the entries' meta, then fields blocks "
    "replaced, largest first; every truncation is listed in truncation_notes")


def _pointer(parent, key):
    """``parent`` extended by ``key`` as an RFC 6901 JSON Pointer."""
    return "{}/{}".format(parent, str(key).replace("~", "~0").replace("/", "~1"))


def _truncate_text(text, limit):
    """``(text, removed bytes)``: ``text`` cut to the longest prefix of whole
    code points whose UTF-8 encoding fits in ``limit`` bytes, followed by the
    marker; ``removed`` is 0 when the text fits."""
    encoded = text.encode("utf-8")
    if len(encoded) <= limit:
        return text, 0
    kept = encoded[:limit].decode("utf-8", errors="ignore")
    removed = len(encoded) - len(kept.encode("utf-8"))
    return "{}…[truncated {} bytes]".format(kept, removed), removed


def _canonical(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=False, separators=(",", ":"),
                      allow_nan=False)


class _Json:
    """The JSON rule of ``metadata.json`` (:meth:`convert`), with the path
    map that typed paths are registered in and the ``truncation_notes``
    collected while walking with limits."""

    def __init__(self, paths):
        self.paths = paths
        self.notes = []

    def convert(self, value, pointer, *, entry=None, limits=True):
        """``value`` as JSON types; ``pointer`` is its JSON Pointer in
        ``metadata.json`` and ``entry`` the entry it belongs to (None
        outside ``entries``). With ``limits`` the string, list, mapping and
        depth limits apply (each truncation is noted)."""
        return self._walk(value, pointer, 0, entry, limits)

    def _note(self, pointer, kind, entry):
        self.notes.append({"json_path": pointer, "kind": kind, "entry": entry})

    def _walk(self, value, pointer, depth, entry, limits):
        if isinstance(value, np.generic):
            value = value.item()
        if value is None or isinstance(value, (bool, int)):
            return value
        if isinstance(value, float):
            if math.isfinite(value):
                return value
            return {"nonfinite": "nan" if math.isnan(value) else
                    ("inf" if value > 0 else "-inf")}
        if isinstance(value, str):
            if limits:
                value, removed = _truncate_text(value, _MAX_STRING_BYTES)
                if removed:
                    self._note(pointer, "string", entry)
            return value
        if isinstance(value, complex):
            return {"real": self._walk(value.real, _pointer(pointer, "real"), depth + 1,
                                       entry, limits),
                    "imag": self._walk(value.imag, _pointer(pointer, "imag"), depth + 1,
                                       entry, limits)}
        if isinstance(value, Fraction):
            return "{}/{}".format(value.numerator, value.denominator)
        if isinstance(value, PurePath):
            # a typed path: its path-map key (never truncated, it is a key)
            return self.paths.key(value)
        if isinstance(value, (bytes, bytearray)):
            return {"bytes_hex": self._walk(bytes(value).hex(),
                                            _pointer(pointer, "bytes_hex"), depth + 1,
                                            entry, limits)}
        if isinstance(value, np.ndarray):
            if value.dtype.kind in "biufc" and value.size <= _MAX_JSON_ARRAY:
                return self._walk(value.tolist(), pointer, depth, entry, limits)
            return {"omitted_array": {"shape": list(value.shape),
                                      "dtype": value.dtype.str}}
        container = (Mapping, list, tuple, set, frozenset)
        if not isinstance(value, container) and not (
                dataclasses.is_dataclass(value) and not isinstance(value, type)):
            raise TypeError("{} at {} is not written to metadata.json".format(
                type(value).__name__, pointer or "/"))
        if limits and depth >= _MAX_DEPTH:
            self._note(pointer, "depth", entry)
            return {"truncated": {"kind": "depth", "depth": _MAX_DEPTH}}
        if dataclasses.is_dataclass(value):
            # sorted by name, as every mapping
            return {name: self._walk(getattr(value, name), _pointer(pointer, name),
                                     depth + 1, entry, limits)
                    for name in sorted(f.name for f in dataclasses.fields(value))}
        if isinstance(value, Mapping):
            if limits and len(value) > _MAX_KEYS:
                self._note(pointer, "mapping", entry)
                return {"truncated": {"kind": "mapping", "keys": len(value)}}
            items = {}
            for key, item in value.items():
                # a typed path as a key is its path-map key
                text = self.paths.key(key) if isinstance(key, PurePath) else str(key)
                if text in items:
                    raise ValueError("two keys of the mapping at {} are {!r} as text"
                                     .format(pointer or "/", text))
                items[text] = item
            return {key: self._walk(items[key], _pointer(pointer, key), depth + 1,
                                    entry, limits)
                    for key in sorted(items)}
        if limits and len(value) > _MAX_LIST:
            self._note(pointer, "list", entry)
            return {"truncated": {"kind": "list", "length": len(value)}}
        if isinstance(value, (list, tuple)):
            return [self._walk(item, _pointer(pointer, i), depth + 1, entry, limits)
                    for i, item in enumerate(value)]
        # an unordered collection: sorted by the canonical text of each
        # converted element; the notes recorded inside an element are
        # walked under the placeholder index "-" and rewritten to the
        # element's final index once the order is known
        placeholder = _pointer(pointer, "-")
        items = []
        for item in value:
            start = len(self.notes)
            converted = self._walk(item, placeholder, depth + 1, entry, limits)
            items.append((converted, self.notes[start:]))
            del self.notes[start:]
        items.sort(key=lambda pair: _canonical(pair[0]))
        for index, (_, notes) in enumerate(items):
            final = _pointer(pointer, index)
            for note in notes:
                # the placeholder is the prefix of every note of the element
                note["json_path"] = final + note["json_path"][len(placeholder):]
                self.notes.append(note)
        return [converted for converted, _ in items]


def _dumps(meta):
    return json.dumps(meta, indent=1, ensure_ascii=False, allow_nan=False) + "\n"


#: the blocks of a run's metadata that :func:`_fit` may replace, in order
_ENTRY_BLOCKS = (("entries", "*", "meta"), ("entries", "*", "fields"))
#: what the error of :func:`_fit` names as truncated, and advises, for a run
_ENTRY_WHAT = "the meta and fields of every entry"
_ENTRY_HINT = "export fewer entries (include=)"


def _fit_candidates(meta, block):
    """``[(container, key, pointer, entry)]`` of the values at the key path
    ``block`` of ``meta``: ``"*"`` stands for every key of a mapping (that
    key is the ``entry`` of the candidate, None without a ``"*"``); a path
    that does not reach a value gives no candidate."""
    found = [(meta, "", None)]
    for step in block[:-1]:
        nxt = []
        for value, pointer, entry in found:
            if not isinstance(value, Mapping):
                continue
            if step == "*":
                nxt.extend((item, _pointer(pointer, key), key)
                           for key, item in value.items())
            elif step in value:
                nxt.append((value[step], _pointer(pointer, step), entry))
        found = nxt
    last = block[-1]
    return [(value, last, _pointer(pointer, last), entry)
            for value, pointer, entry in found
            if isinstance(value, Mapping) and last in value]


def _fit(meta, json_, blocks=_ENTRY_BLOCKS, *, hint=_ENTRY_HINT):
    """The text of ``metadata.json``: when it exceeds :data:`_MAX_TOTAL`
    bytes, the values at the key paths ``blocks`` (in their order; ``"*"``
    stands for every key of a mapping, default: the ``meta`` blocks of the
    entries, then their ``fields``) are replaced, within one key path
    largest first by their compact JSON size, until it fits (each noted in
    ``truncation_notes``, with the key ``"*"`` stood for as its ``entry``,
    whose earlier records inside a replaced block are dropped). A
    replacement is kept only when the written file (indented, with its
    updated notes) becomes smaller; otherwise the block and the notes are
    restored. ValueError, naming the blocks (the run's text for the
    default blocks, else the dotted key paths such as ``scan.meta``) and
    ending with ``hint``, when it still does not fit."""
    text = _dumps(meta)
    size = len(text.encode("utf-8"))
    if size <= _MAX_TOTAL:
        return text
    for block in blocks:
        sizes = sorted(((len(_canonical(container[key]).encode("utf-8")),
                         "" if entry is None else entry, container, key, path, entry)
                        for container, key, path, entry in _fit_candidates(meta, block)),
                       key=lambda item: (-item[0], item[1]))
        for nbytes, _, container, key, path, entry in sizes:
            original, notes = container[key], list(json_.notes)
            container[key] = {"truncated": {"kind": "size", "bytes": nbytes}}
            # the notes of the block itself and of values inside it no
            # longer resolve (a block truncated whole by a limit included)
            json_.notes[:] = [note for note in json_.notes
                              if note["json_path"] != path
                              and not note["json_path"].startswith(path + "/")]
            json_._note(path, "size", entry)
            new_text = _dumps(meta)
            new_size = len(new_text.encode("utf-8"))
            if new_size >= size:
                # the replacement and its note do not shrink the file
                container[key] = original
                json_.notes[:] = notes
                continue
            text, size = new_text, new_size
            if size <= _MAX_TOTAL:
                return text
    raise ValueError("metadata.json would be {} bytes, more than the limit of {} bytes "
                     "even with {} truncated; {}".format(
                         size, _MAX_TOTAL, _blocks_text(blocks), hint))


def _blocks_text(blocks):
    """The blocks of :func:`_fit` in prose: the run's text for the default
    blocks, else the dotted key paths joined by "and"."""
    if tuple(map(tuple, blocks)) == _ENTRY_BLOCKS:
        return _ENTRY_WHAT
    return " and ".join(".".join(block) for block in blocks)


# --------------------------------------------------------------- validation


def _check_bool(name, value):
    if not isinstance(value, bool):
        raise TypeError("{} must be True or False, got {!r}".format(name, value))


def _check_pathlike(name, value):
    if value is not None and not isinstance(value, (str, os.PathLike)):
        raise TypeError("{} must be None or a path, got {}".format(
            name, type(value).__name__))


def _check_include(include, point_group):
    if include is None:
        return None
    if isinstance(include, str):
        raise TypeError("include must be an iterable of entry names, not a single "
                        "string; pass include=[{!r}]".format(include))
    if isinstance(include, (bytes, bytearray)):
        raise TypeError("include must be an iterable of entry names (str), not {}"
                        .format(type(include).__name__))
    try:
        names = list(include)
    except TypeError:
        raise TypeError("include must be None or an iterable of entry names, got {}"
                        .format(type(include).__name__)) from None
    valid = ", ".join(EXPORT_ENTRIES)
    for name in names:
        if not isinstance(name, str):
            raise TypeError("include: {!r} is not an entry name (entries: {})".format(
                name, valid))
    unknown = [name for name in names if name not in EXPORT_ENTRIES]
    if unknown:
        raise ValueError("include: unknown entr{} {} (entries: {})".format(
            "y" if len(unknown) == 1 else "ies", ", ".join(map(repr, unknown)), valid))
    repeated = sorted({name for name in names if names.count(name) > 1})
    if repeated:
        raise ValueError("include: {} given more than once (entries: {})".format(
            ", ".join(map(repr, repeated)), valid))
    if "gap_symmetry" in names and point_group is None:
        raise ValueError("include: gap_symmetry needs point_group= (one of {})".format(
            ", ".join(POINT_GROUPS)))
    return tuple(name for name in EXPORT_ENTRIES if name in names)


def _integer(value):
    return (isinstance(value, (int, np.integer))
            and not isinstance(value, (bool, np.bool_)))


def _check_order_options(order_options):
    """``order_options`` validated: a dict with the keys given, the arrays as
    read-only numpy arrays, ``lattice_shape`` a tuple of ints and
    ``order_floor`` a float."""
    if order_options is None:
        return {}
    if not isinstance(order_options, Mapping):
        raise TypeError("order_options must be None or a mapping, got {}".format(
            type(order_options).__name__))
    out = {}
    for key, value in order_options.items():
        if key not in ORDER_OPTION_KEYS:
            raise ValueError("order_options: unknown key {!r} (keys: {})".format(
                key, ", ".join(ORDER_OPTION_KEYS)))
        if value is None:
            out[key] = None
        elif key == "site_positions":
            array = np.asarray(value)
            if array.dtype.kind not in "iuf":
                raise TypeError("order_options: site_positions must be real numbers, "
                                "got dtype {}".format(array.dtype))
            if array.ndim != 2 or array.shape[1] != 3:
                raise ValueError("order_options: site_positions must have shape "
                                 "(n, 3), got {}".format(array.shape))
            # checked after the conversion: a long double past the float64
            # range becomes infinite there
            array = array.astype(np.float64)
            if not np.all(np.isfinite(array)):
                raise ValueError("order_options: site_positions must be finite")
            out[key] = array
        elif key == "site_of_orbital":
            array = np.asarray(value)
            if array.dtype.kind not in "iu":
                raise TypeError("order_options: site_of_orbital must be integers, got "
                                "dtype {}".format(array.dtype))
            if array.ndim != 1:
                raise ValueError("order_options: site_of_orbital must be 1-d, got shape "
                                 "{}".format(array.shape))
            if array.size and array.min() < 0:
                raise ValueError("order_options: site_of_orbital must be >= 0")
            # checked before the conversion: a uint64 value past the int64
            # range would wrap to a negative index
            if array.size and int(array.max()) > np.iinfo(np.int64).max:
                raise ValueError("order_options: site_of_orbital must be at most {}"
                                 .format(np.iinfo(np.int64).max))
            out[key] = array.astype(np.int64)
        elif key == "order_floor":
            if isinstance(value, (bool, np.bool_)) or not isinstance(value, numbers.Real):
                raise TypeError("order_options: order_floor must be a real number, got "
                                "{!r}".format(value))
            try:
                floor = float(value)
            except OverflowError:       # an int beyond the range of float
                floor = math.inf
            if not math.isfinite(floor) or floor < 0:
                raise ValueError("order_options: order_floor must be finite and >= 0, "
                                 "got {!r}".format(value))
            out[key] = floor
        else:                                   # lattice_shape
            # an ordered sequence: a set or a mapping has no axis order, a
            # 0-d array no items
            ordered = (isinstance(value, (list, tuple))
                       or (isinstance(value, np.ndarray) and value.ndim == 1))
            if not ordered:
                raise TypeError("order_options: lattice_shape must be a sequence of "
                                "three positive integers, got {!r}".format(value))
            items = list(value)
            if not all(_integer(v) for v in items):
                raise TypeError("order_options: lattice_shape must be three positive "
                                "integers (bool excluded), got {!r}".format(value))
            if len(items) != 3:
                raise ValueError("order_options: lattice_shape must be three positive "
                                 "integers, got {} values".format(len(items)))
            if any(v <= 0 for v in items):
                raise ValueError("order_options: lattice_shape must be three positive "
                                 "integers, got {!r}".format(value))
            out[key] = tuple(int(v) for v in items)
        if isinstance(out[key], np.ndarray):
            out[key].flags.writeable = False
    return out


def _check_dest(dest):
    """``dest`` as an absolute :class:`Path` of a new directory: TypeError
    when it is not a path, FileExistsError when it exists (any path, an
    empty directory or a dangling symlink included), FileNotFoundError when
    its parent is not a directory."""
    if not isinstance(dest, (str, os.PathLike)):
        raise TypeError("dest must be a path, got {}".format(type(dest).__name__))
    dest = Path(os.fspath(dest)).absolute()
    if os.path.lexists(dest):
        raise FileExistsError(errno.EEXIST, "the export destination exists; export "
                              "writes a new directory", str(dest))
    if not dest.parent.is_dir():
        raise FileNotFoundError(errno.ENOENT, "the parent of the export destination is "
                                "not an existing directory", str(dest.parent))
    return dest


def _validate(target, dest, *, fmt, include, copy_inputs, deterministic, legacy,
              with_vectors, order_options, point_group, lattice_tol, base_dir,
              input_file, strict):
    """Check every argument of :func:`export` (nothing is read or written).
    Returns ``(how, include, order_options, dest)``: ``how`` is ``"run"``,
    ``"toml"`` or ``"dir"``; ``dest`` absolute."""
    if fmt not in _FORMATS:
        raise ValueError("fmt must be one of {}, got {!r}".format(
            ", ".join(map(repr, _FORMATS)), fmt))
    for name, value in (("copy_inputs", copy_inputs), ("deterministic", deterministic),
                        ("legacy", legacy), ("with_vectors", with_vectors),
                        ("strict", strict)):
        _check_bool(name, value)
    if point_group is not None and point_group not in POINT_GROUPS:
        raise ValueError("point_group must be one of {} or None, got {!r}".format(
            ", ".join(POINT_GROUPS), point_group))
    if lattice_tol is not None:
        if point_group is None:
            raise ValueError("lattice_tol is used only with point_group=")
        _check_tol(lattice_tol)
    include = _check_include(include, point_group)
    order_options = _check_order_options(order_options)
    _check_pathlike("base_dir", base_dir)
    _check_pathlike("input_file", input_file)
    if isinstance(target, Run):
        if base_dir is not None or input_file is not None:
            raise ValueError("base_dir= and input_file= cannot be given with a Run; it "
                             "was opened with its own; open the run again instead")
        how = "run"
    elif isinstance(target, (str, os.PathLike)):
        path = Path(os.fspath(target))
        if path.is_dir():
            how = "dir"
        elif not os.path.exists(path) and (input_file is not None
                                           or os.path.lexists(path)):
            # a directory was meant (input_file=), or a dangling symlink
            raise FileNotFoundError(errno.ENOENT, "the export target does not exist"
                                    + (" (a dangling symlink)" if os.path.lexists(path)
                                       else ""), str(path))
        elif path.suffix.lower() == ".toml" or not os.path.lexists(path):
            how = "toml"                        # open_run refuses a missing file
        else:
            raise ValueError("{} is not an input TOML file or a directory; export a "
                             "run: pass its input TOML file or its directory".format(
                                 path))
        if how == "toml" and input_file is not None:
            raise ValueError("input_file= is used only with a directory; {} is an "
                             "input TOML file".format(path))
    else:
        raise TypeError("export a run: pass a Run, its input TOML file or its "
                        "directory, not a {}".format(type(target).__name__))
    dest = _check_dest(dest)
    if fmt == "netcdf":
        _optional.check_extra("export", feature="export(fmt='netcdf')")
    return how, include, order_options, dest


# ---------------------------------------------------------------- npz writer


class _NpzWriter:
    """``arrays.npz`` streamed member by member: ZIP_STORED, ZIP64, a fixed
    time stamp and mode per member, written with
    ``np.lib.format.write_array(..., allow_pickle=False)``."""

    def __init__(self, path):
        self._zip = zipfile.ZipFile(path, "w", compression=zipfile.ZIP_STORED,
                                    allowZip64=True)
        self.members = 0

    def write(self, name, array):
        info = zipfile.ZipInfo(name + ".npy", date_time=_ZIP_DATE)
        info.compress_type = zipfile.ZIP_STORED
        info.external_attr = 0o644 << 16
        with self._zip.open(info, "w", force_zip64=True) as member:
            np.lib.format.write_array(member, array, allow_pickle=False)
        self.members += 1

    def close(self):
        self._zip.close()


def _sha256_array(array):
    """The sha256 of the C-contiguous bytes of ``array`` (no copy when it is
    already contiguous)."""
    contiguous = np.ascontiguousarray(array)
    return hashlib.sha256(memoryview(contiguous.reshape(-1)).cast("B")).hexdigest()


# ------------------------------------------------------------- staged write


def _stage(dest):
    """Create and return the staging directory, a sibling of ``dest`` (the
    process umask applies; ``os.umask`` is never called)."""
    stage = dest.parent / "{}{}".format(STAGE_PREFIX, secrets.token_hex(8))
    os.mkdir(stage, 0o777)
    return stage


def _finish(stage, dest):
    """Rename ``stage`` to ``dest``. A destination created meanwhile (a file,
    a symlink, a non-empty directory) is reported as FileExistsError raised
    from the original error; any other OSError propagates. On POSIX a
    concurrently created *empty* directory is replaced (accepted)."""
    try:
        os.rename(stage, dest)
    except (FileExistsError, IsADirectoryError, NotADirectoryError) as exc:
        raise FileExistsError(errno.EEXIST, "the export destination was created while "
                              "the export was being written", str(dest)) from exc
    except OSError as exc:
        if exc.errno in (errno.ENOTEMPTY, errno.EEXIST):
            raise FileExistsError(errno.EEXIST, "the export destination was created "
                                  "while the export was being written",
                                  str(dest)) from exc
        raise


def _check_content(content):
    if content not in EXPORT_CONTENTS:
        raise ValueError("content must be one of {}, got {!r}".format(
            ", ".join(map(repr, EXPORT_CONTENTS)), content))


def _netcdf_attrs(content):
    """The global attributes of ``arrays.nc`` of an export of ``content``
    (one of :data:`EXPORT_CONTENTS`; strings and ints only)."""
    _check_content(content)
    return {"format": EXPORT_FORMAT, "format_version": EXPORT_FORMAT_VERSION,
            "content": content, "metadata_file": "metadata.json",
            "complex_rule": _COMPLEX_NETCDF_TEXT, "bool_rule": _BOOL_NETCDF_TEXT}


def _header(content, *, deterministic):
    """The first keys of ``metadata.json``, in order: ``format``,
    ``format_version``, ``content``, ``reader_version`` (for a run then
    ``inventory_schema_version``), ``hwave_version``, ``created`` (the UTC
    time of this call to the second, null with ``deterministic``) and
    ``deterministic``."""
    _check_content(content)
    header = {"format": EXPORT_FORMAT, "format_version": EXPORT_FORMAT_VERSION,
              "content": content, "reader_version": _reader_version()}
    if content == "run":
        header["inventory_schema_version"] = INVENTORY_SCHEMA_VERSION
    header["hwave_version"] = _hwave_version()
    header["created"] = None if deterministic else datetime.datetime.now(
        datetime.timezone.utc).replace(microsecond=0).isoformat()
    header["deterministic"] = deterministic
    return header


class _ArrayStore:
    """The array files of one export in the staging directory ``stage``:
    ``arrays.npz`` always and, with ``fmt="netcdf"``, ``arrays.nc`` (its
    global attributes those of ``content``; an array without a unit is
    allowed only outside a run). The npz writer is opened first; when the
    NetCDF writer cannot be created, the npz writer is closed (an error of
    that close is suppressed) before the error propagates.

    :meth:`write` adds the arrays of one entry and records them in
    :attr:`records` (``metadata["arrays"]``); :meth:`close` closes the
    files and returns the ``files`` block of the metadata (a second call
    returns the same dict); :meth:`abort` closes whatever is still open,
    quietly, and does nothing after a successful :meth:`close`."""

    def __init__(self, stage, fmt, content):
        self._npz = _NpzWriter(Path(stage) / "arrays.npz")
        self._nc = None
        try:
            if fmt == "netcdf":
                # a run never writes an array without a unit: every registry
                # unit is checked against UNITS (test_units_vocabulary)
                self._nc = _netcdf.NetcdfWriter(Path(stage) / "arrays.nc",
                                                _netcdf_attrs(content),
                                                units_required=content == "run")
        except BaseException:
            try:
                self._npz.close()
            except Exception:                   # the original error matters
                pass
            raise
        self.records = {}
        self._files = None
        self._close_error = None

    def write(self, entry, rows, *, dims_notes=None):
        """Write the arrays ``rows`` of ``entry`` (``(name, array, spec,
        component, component_original)`` tuples, as ``Extracted.arrays``):
        to ``arrays.nc`` first (``dims_notes`` maps an array name to its
        ``dims_note`` attribute), then member by member to ``arrays.npz``.
        Returns the array names, in order."""
        if self._nc is not None:
            netcdf = self._nc.write_entry(entry, rows, dims_notes=dims_notes)
        names = []
        for name, array, spec, component, original in rows:
            self._npz.write(name, array)
            self.records[name] = {
                "entry": entry, "field": spec.field, "component": component,
                "component_original": original,
                "dims": [_registry.dim_name(entry, d) for d in spec.dims],
                "shape": list(array.shape), "dtype": array.dtype.str, "units": spec.units,
                "role": spec.role, "description": spec.description,
                "sha256": _sha256_array(array), "netcdf": None, "netcdf_coordinate": None}
            if self._nc is not None:
                self.records[name].update(netcdf[name])
            names.append(name)
        return names

    def close(self):
        """Close the files; returns the ``files`` block of the metadata.
        When closing fails, what is still open is closed quietly and the
        error propagates; every later call raises that same error."""
        if self._files is not None:
            return self._files
        if self._close_error is not None:
            raise self._close_error
        try:
            self._npz.close()
            files = {"arrays.npz": {"members": self._npz.members}}
            self._npz = None
            if self._nc is not None:
                self._nc.close()
                files["arrays.nc"] = {"variables": self._nc.variables,
                                      "dimensions": self._nc.dimensions,
                                      "writer": "h5netcdf"}
                self._nc = None
        except BaseException as exc:
            self._close_error = exc
            self.abort()
            raise
        self._files = files
        return files

    def abort(self):
        """Close what is still open without writing anything more; errors
        are suppressed (the error that made the export fail matters)."""
        for close in ((self._npz.close if self._npz is not None else None),
                      (functools.partial(self._nc.close, abort=True)
                       if self._nc is not None else None)):
            if close is not None:
                try:
                    close()
                except Exception:               # the original error matters
                    pass
        self._npz = self._nc = None


def _write_staged(dest, fmt, content, build):
    """Write an export of ``content`` to the new directory ``dest``: the
    staging directory (:func:`_stage`) gets the array files
    (:class:`_ArrayStore`), whatever ``build(store, stage)`` writes, and
    ``metadata.json`` with the text ``build`` returns; it is then renamed
    to ``dest`` (:func:`_finish`). ``build`` calls ``store.close()`` once,
    before it assembles the metadata. On any error (an interrupt included)
    the store is aborted and the staging directory removed before the
    error propagates. Returns ``dest``."""
    stage = _stage(dest)
    store = None
    try:
        store = _ArrayStore(stage, fmt, content)
        text = build(store, stage)
        with open(stage / "metadata.json", "x", encoding="utf-8", newline="\n") as f:
            f.write(text)
        _finish(stage, dest)
    except BaseException:
        if store is not None:
            store.abort()
        shutil.rmtree(stage, ignore_errors=True)
        raise
    return dest


def _reader_version():
    from hwave.results import READER_VERSION
    return READER_VERSION


def _options_json(json_, values):
    """``metadata["options"]``: each value of ``values`` (keys in the order
    of :data:`_OPTION_KEYS`) converted by the JSON rule with the limits."""
    return {key: json_.convert(values[key], _pointer("/options", key))
            for key in _OPTION_KEYS}


def _hwave_version():
    """``hwave.__version__``: the version of the code that wrote the export
    (the same source as every other H-wave provenance record), not the
    metadata of whatever distribution is installed."""
    import hwave
    return hwave.__version__


def _environment(fmt):
    """Python and numpy, and with ``fmt="netcdf"`` the h5netcdf and h5py
    that wrote ``arrays.nc`` (not recorded for an npz export, even when
    another part of the process loaded them)."""
    import platform
    env = {"python": platform.python_version(), "numpy": np.__version__}
    if fmt == "netcdf":
        for name in ("h5netcdf", "h5py"):
            module = sys.modules.get(name)
            if module is not None:
                env[name] = getattr(module, "__version__", None)
    return env


def _planned_outputs(run, entries):
    """The output files the planned ``entries`` read (several candidates of
    a key in a run opened without its input file)."""
    present = _registry._present(run)
    out = []
    for entry in entries:
        for key in _registry.entry_output_keys(entry, run):
            value = present[key]
            out.extend(value if isinstance(value, (tuple, list)) else (value,))
    return out


def _open(how, target, base_dir, input_file):
    if how == "run":
        return target
    if how == "toml":
        return open_run(target, base_dir=base_dir)
    return discover_run(target, input_file=input_file, base_dir=base_dir)


def _entry_fields(entry, extracted):
    """The fields of an entry as the JSON rule walks them: ``energy``
    ``values`` as ``[key, value]`` pairs in file order."""
    fields = dict(extracted.fields)
    if entry.name == "energy" and isinstance(fields.get("values"), Mapping):
        fields["values"] = [[key, value] for key, value in fields["values"].items()]
    return fields


#: the reader ``meta`` fields that hold the path of a source file, per
#: entry: each a key path into ``meta``, where ``"*"`` stands for every item
#: of a list and ``"{}"`` for every key of a mapping. They are typed paths:
#: written by the path-map rule (relative to the run root inside it,
#: absolute outside, listed in ``paths.files``)
PATH_META_FIELDS = {
    "scf_status": (("sources", "*"), ("residual_from",), ("payload_kind", "{}"),
                   ("map_iteration", "{}"), ("hf_density_error", "{}")),
    "chi0q": (("block_layout", "file"),),
    "chiq": (("block_layout", "file"),),
    "spin_charge": (("extra_members", "{}"),),
    "flex_sigma": (("green",),),
    "bond_archive": (("green_file",),),
}


def _typed_meta_path(value, spec):
    """``value`` with the strings at the key path ``spec`` made typed paths
    (containers on the way copied; anything else is left as it is). A
    ``"{}"`` step makes the keys of a mapping paths; its values are walked
    further only when ``spec`` continues after it (``("payload_kind",
    "{}")``: the keys are paths, the values such as ``"final_state"`` are
    not)."""
    if not spec:
        return Path(value) if isinstance(value, str) else value
    head, rest = spec[0], spec[1:]
    if head == "*":
        if isinstance(value, (list, tuple)):
            return [_typed_meta_path(item, rest) for item in value]
        return value
    if not isinstance(value, Mapping):
        return value
    if head == "{}":
        return {(Path(key) if isinstance(key, str) else key):
                (_typed_meta_path(item, rest) if rest else item)
                for key, item in value.items()}
    if head not in value:
        return value
    out = dict(value)
    out[head] = _typed_meta_path(value[head], rest)
    return out


def _entry_meta(entry, extracted, paths):
    """The reader's meta as the JSON rule walks it: the path-valued fields
    of :data:`PATH_META_FIELDS` as typed paths, and the path-keyed
    ``extra_members`` of SpinCharge as ``[{"source", "members"}]``."""
    meta = dict(extracted.meta)
    for spec in PATH_META_FIELDS.get(entry.name, ()):
        if spec[0] != "extra_members":
            meta = _typed_meta_path(meta, spec)
    if entry.name == "spin_charge" and isinstance(meta.get("extra_members"), Mapping):
        meta["extra_members"] = [
            {"source": paths.key(Path(path)), "members": list(members)}
            for path, members in sorted(meta["extra_members"].items(),
                                        key=lambda item: paths.key(Path(item[0])))]
    return meta


def _export_entry(entry, run, options, ctx):
    """Call the reader of ``entry`` and write its arrays; returns the entry's
    metadata, or None when the reader refused (recorded in ``ctx.skipped``,
    or raised with ``strict``). The arrays are released on return."""
    refusal = None
    try:
        with _registry._refusals_marked():
            extracted = entry.extract(run, options)
    except _registry._ReaderRefusal as exc:
        refusal = exc.original
    if refusal is not None:
        # only the reader call itself is skippable; anything else the
        # extractor raises (an internal error) propagates
        if ctx.strict:
            raise refusal                       # the reader's own exception
        exc = refusal
        message = ctx.rule.text(str(exc))
        pointer = _pointer(_pointer("/skipped", len(ctx.skipped)), "message")
        ctx.skipped.append(
            {"entry": entry.name,
             "output_keys": list(_registry.entry_output_keys(entry, run)),
             "error": type(exc).__name__,
             "message": ctx.json.convert(message, pointer)})
        return None
    for source in extracted.sources:
        ctx.snapshot.add(source)
    # the susceptibility's dims_note describes its stored array (field
    # "values") only, not the axes written with it (NetCDF only)
    dims_note = extracted.fields.get("dims_note")
    notes = ({name: dims_note for name, _, spec, _, _ in extracted.arrays
              if spec.field == "values"} if isinstance(dims_note, str) else None)
    names = ctx.store.write(entry.name, extracted.arrays, dims_notes=notes)
    base = _pointer("/entries", entry.name)
    convert = functools.partial(ctx.json.convert, entry=entry.name)
    fields = _entry_fields(entry, extracted)
    reader_args = dict(extracted.reader_args, base_dir=ctx.base_dir_key)
    return {
        "reader": entry.reader,
        "reader_args": convert(reader_args, _pointer(base, "reader_args")),
        "output_keys": list(extracted.output_keys),
        "sources": convert(list(extracted.sources), _pointer(base, "sources"),
                           limits=False),
        "arrays": names,
        "fields": convert(fields, _pointer(base, "fields")),
        "units": {key: entry.field_units[key] for key in sorted(entry.field_units)
                  if key in fields},
        "notes": convert([ctx.rule.text(note) for note in extracted.notes],
                         _pointer(base, "notes")),
        "legacy_notes": convert(list(extracted.legacy_notes),
                                _pointer(base, "legacy_notes")),
        "provenance": convert(extracted.provenance, _pointer(base, "provenance")),
        "meta": convert(_entry_meta(entry, extracted, ctx.json.paths),
                        _pointer(base, "meta")),
    }


class _Context:
    """The state of one export while its entries are written."""

    def __init__(self, *, json_, rule, snapshot, store, strict, base_dir_key):
        self.json = json_
        self.rule = rule
        self.snapshot = snapshot
        self.store = store
        self.strict = strict
        self.base_dir_key = base_dir_key
        self.skipped = []


def export(target, dest, *, fmt="npz", include=None, copy_inputs=True,
           deterministic=False, legacy=False, with_vectors=False, order_options=None,
           point_group=None, lattice_tol=None, base_dir=None, input_file=None,
           strict=False) -> Path:
    """Export one run as a self-describing dataset in the new directory
    ``dest``: ``metadata.json`` (format ``hwave-results-export`` version 1,
    content ``"run"``) and ``arrays.npz`` (and, with ``fmt="netcdf"``,
    ``arrays.nc``), plus copies of the input files under ``input/``.

    ``target`` is a :class:`hwave.results.Run`, an input TOML file
    (:func:`hwave.results.open_run` with ``base_dir``) or a directory
    (:func:`hwave.results.discover_run` with ``input_file`` and
    ``base_dir``). Each entry of :data:`EXPORT_ENTRIES` that applies to the
    run (and is in ``include``, an iterable of entry names) is read through
    its public reader, with ``legacy``, ``with_vectors``, ``order_options``
    (keys of ``ORDER_OPTION_KEYS``), ``point_group`` and ``lattice_tol``
    where the reader takes them.

    Every argument is checked before anything is read: ValueError or
    TypeError for a bad value, FileExistsError when ``dest`` exists (any
    path, an empty directory or a dangling symlink included),
    FileNotFoundError when its parent is not a directory.

    A reader that refuses (ResultsError, ValueError, OSError) skips its
    entry (``metadata["skipped"]``, one UserWarning), or with ``strict``
    the error is raised. Only an error raised inside the public reader call
    is a refusal: the same classes raised by the export's own processing of
    the result (names, array checks), any other error, and every error of
    writing propagate. Nothing is left behind on an error: the export is written
    in a sibling directory ``.hwave-export-<hex>`` and renamed to ``dest``
    at the end; a ``dest`` created meanwhile gives FileExistsError (a
    concurrently created *empty* directory is replaced on POSIX). The write
    is not crash-durable (nothing is fsynced): after a power loss a
    ``.hwave-export-*`` directory may remain or ``dest`` may be incomplete;
    treat an export as complete only when its ``metadata.json`` parses.

    Order options that no called entry (applicable and included) takes,
    and source files that changed (or were missing) while the export ran,
    each give one UserWarning and are recorded in the metadata
    (``options.order_options_ignored``, ``changed_during_export``). The
    warnings of skipped entries and changed sources are emitted after
    ``dest`` is complete: under ``-W error`` the call raises although the
    export is in place.

    The forms relative to ``dest`` (``paths``) are computed from the real
    path of ``dest``'s parent, since ``..`` is followed physically; the
    source paths are taken lexically, as in the inventory. With ``deterministic`` the time stamp and
    the environment are left out, so an unchanged run exported twice to the
    same relative position gives identical files. Returns ``dest``."""
    how, include, order_options, dest = _validate(
        target, dest, fmt=fmt, include=include, copy_inputs=copy_inputs,
        deterministic=deterministic, legacy=legacy, with_vectors=with_vectors,
        order_options=order_options, point_group=point_group, lattice_tol=lattice_tol,
        base_dir=base_dir, input_file=input_file, strict=strict)
    run = _open(how, target, base_dir, input_file)
    inv = inventory(run).to_dict()
    header = _header("run", deterministic=deterministic)

    options = _registry.ExportOptions(legacy=legacy, with_vectors=with_vectors,
                                      order_options=order_options,
                                      point_group=point_group, lattice_tol=lattice_tol)
    entries, not_exported = _registry.plan_entries(run, options, include)
    taken = set()
    for entry in entries:
        taken.update(_registry._ORDER_OPTIONS_BY_ENTRY.get(entry.name, ()))
    ignored = sorted(key for key in order_options if key not in taken)

    paths = _PathMap(run.root)
    snapshot = _Snapshot(paths)
    # the outputs the planned entries read, and the input file; a reader's
    # other files are baselined when it names them
    for path in _planned_outputs(run, entries):
        snapshot.add(path)
    if run.input_path is not None:
        snapshot.add(run.input_path)
    json_ = _Json(paths)
    rule = _PathRule(run.root)
    base_dir_key = paths.key(base_dir) if base_dir is not None else None
    # the base directory the readers used: the run's root when it was set by
    # an argument (also for a Run opened with base_dir=), else None
    reader_base_dir = paths.key(run.root) if run.base_dir_source == "argument" else None

    ctx = _Context(json_=json_, rule=rule, snapshot=snapshot, store=None,
                   strict=strict, base_dir_key=reader_base_dir)
    changes = []

    def build(store, stage):
        ctx.store = store
        entry_meta = {}
        for entry in entries:
            result = _export_entry(entry, run, options, ctx)
            if result is not None:
                entry_meta[entry.name] = result
        files = store.close()

        if run.config_free or run.input_path is None:
            inputs = []
            not_exported.append({"kind": "input", "name": "input",
                                 "reason": "the run was opened without its input file"})
        else:
            inputs = _input_records(run, stage, copy=copy_inputs, paths=paths,
                                    snapshot=snapshot)
        # the record order of the fields is kept (the JSON rule would sort them)
        inputs = [{key: json_.convert(value, _pointer(_pointer("/inputs", i), key))
                   for key, value in record.items()}
                  for i, record in enumerate(inputs)]
        options_json = _options_json(json_, {
            "fmt": fmt, "include": None if include is None else list(include),
            "copy_inputs": copy_inputs, "legacy": legacy, "with_vectors": with_vectors,
            "order_options": order_options, "order_options_ignored": ignored,
            "point_group": point_group, "lattice_tol": lattice_tol,
            "lattice_tol_effective": (None if point_group is None else
                                      (_DEFAULT_LATTICE_TOL if lattice_tol is None
                                       else lattice_tol)),
            "strict": strict, "base_dir": base_dir_key})
        source = {"input_path": paths.key(run.input_path),
                  "mode": run.mode, "spin_orbital": run.spin_orbital,
                  "config_source": run.config_source,
                  "base_dir_source": run.base_dir_source}
        changes.extend(snapshot.changes())
        try:
            source_root = Path(os.path.relpath(os.path.abspath(run.root),
                                               _real_dest(dest))).as_posix()
        except ValueError:                      # another drive
            source_root = None
        meta = dict(header)
        meta.update({
            "options": options_json,
            "source": source,
            "paths": {"source_root": source_root,
                      "source_root_absolute": Path(os.path.abspath(run.root)).as_posix(),
                      "files": paths.files(dest)},
            "files": files,
            "conventions": {"units": dict(_registry.UNITS), "names": _NAMES_TEXT,
                            "complex_netcdf": _COMPLEX_NETCDF_TEXT,
                            "bool_netcdf": _BOOL_NETCDF_TEXT, "paths": _PATHS_TEXT,
                            "json": _JSON_TEXT},
            "entries": entry_meta,
            "arrays": store.records,
            "skipped": ctx.skipped,
            "not_exported": not_exported,
            "inputs": inputs,
            "changed_during_export": changes,
            "truncation_notes": json_.notes,
            "inventory": inv,
            "environment": None if deterministic else _environment(fmt),
        })
        return _fit(meta, json_)

    _write_staged(dest, fmt, "run", build)
    if ignored:
        warnings.warn("export: order_options {} not taken by any exported entry of "
                      "this run; ignored".format(", ".join(ignored)), UserWarning,
                      stacklevel=2)
    if ctx.skipped:
        warnings.warn("export: entries skipped (their readers refused): {}; see "
                      "metadata.json \"skipped\"".format(
                          ", ".join(s["entry"] for s in ctx.skipped)),
                      UserWarning, stacklevel=2)
    if changes:
        warnings.warn("export: source files changed during the export or were "
                      "missing from the start: {}; see metadata.json "
                      "\"changed_during_export\"".format(
                          ", ".join("{} ({})".format(c["path"], c["change"])
                                    for c in changes)),
                      UserWarning, stacklevel=2)
    return dest
