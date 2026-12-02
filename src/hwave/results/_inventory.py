"""What a run wrote, listed without loading an array.

:func:`inventory` lists the outputs of a run (an input TOML file, a
:class:`hwave.results.Run`, a directory) or one output file: per file its
size and modification time, its kind (:func:`hwave.results.detect_kind`),
the shapes and dtypes of its archive members (from the ``.npy`` headers),
its 0-d markers (within the bounds of
:func:`hwave.results._io.bounded_scalars`) and the problems found. Every
other regular file of the searched directories is listed as unclaimed. No
array payload is loaded and no pickle is unpickled; the only data read are
the 0-d members, the first 64 KiB of the text files, the status file and the
input TOML file.

:meth:`Inventory.to_dict` gives the inventory in the versioned interchange
format ``hwave-results-inventory`` (:data:`INVENTORY_SCHEMA`, version
:data:`INVENTORY_SCHEMA_VERSION`); :func:`to_jsonable` converts a value to the JSON
types the same way.
"""
import dataclasses
import math
import os
import re
from collections.abc import Mapping
from pathlib import Path, PurePath
from types import MappingProxyType

import numpy as np

from hwave.results import _io
from hwave.results.discovery import (
    _NEUTRAL_KINDS, _looks_like_input, _not_an_input, _read_toml_candidate,
    _regular_files, discover_run)
from hwave.results.errors import MissingConfigError, MissingOutputError, ResultsError
from hwave.results.kinds import FileKind, _failed, detect_kind
from hwave.results.run import SUPPORTED_MODES, Run, as_run, open_run
from hwave.results.status import ScfStatus, _flex_status_file, read_scf_status

__all__ = ["MemberInfo", "InventoryEntry", "Inventory", "inventory", "to_jsonable",
           "INVENTORY_SCHEMA", "INVENTORY_SCHEMA_VERSION"]

#: the name of the :meth:`Inventory.to_dict` format
INVENTORY_SCHEMA = "hwave-results-inventory"
#: its version; any change of the layout increases it
INVENTORY_SCHEMA_VERSION = 1

#: the kinds of a file that cannot be read
_FAILED_KINDS = ("unreadable", "npz_unreadable", "npy_unreadable")

_NOT_WRITTEN = "configured, not written"
_CHANGED = "changed while being read"
_OUTSIDE = "info: symlink to a file outside the run directory"

_RPA_NOTE = "RPA is not self-consistent; it has no convergence status"
_FLEX_NOTE = (
    "from the FLEX status file, checked against the input; the convergence "
    "records of the archives were not cross-checked (that reads their axes; "
    "read_scf_status does it)")
_FLEX_NO_FILE = (
    "this FLEX run has no status file; its status would come from the convergence "
    "records of its archives, which are checked together with their axes (arrays "
    "this inventory does not load): use read_scf_status")
_NO_RUN_NOTE = "a single file: no run, no convergence status"
_NO_STATUS_FILE = "no status output was found among the files of the run"


@dataclasses.dataclass(frozen=True)
class MemberInfo:
    """An archive member, from its ``.npy`` header.

    Attributes
    ----------
    shape : tuple of int
        The stored shape.
    dtype : str
        ``dtype.str`` (e.g. ``"<c16"``) for a plain dtype;
        ``repr(numpy.lib.format.dtype_to_descr(dtype))`` for a structured or
        subarray dtype.
    structured : bool
        Whether the dtype has fields or a subarray.
    """
    shape: tuple[int, ...]
    dtype: str
    structured: bool


def _member_info(shape, dtype):
    plain = dtype.fields is None and dtype.subdtype is None
    text = dtype.str if plain else repr(np.lib.format.dtype_to_descr(dtype))
    return MemberInfo(shape=tuple(int(n) for n in shape), dtype=text,
                      structured=not plain)


@dataclasses.dataclass(frozen=True)
class InventoryEntry:
    """One file of an inventory.

    Attributes
    ----------
    key : str or None
        The output key (configured, or found by content in a run without its
        input file); None for an unclaimed file.
    path : Path
        The file, as the run names it (lexical: a symlink is not resolved);
        its identity.
    exists : bool
        ``os.path.lexists(path)``.
    size, mtime_ns : int or None
        From ``os.stat`` (through a symlink) before the file was read; None
        when the file is absent or cannot be stat-ed.
    target : Path or None
        ``os.path.realpath(path)`` when ``path`` is a symlink, else None.
    kind : FileKind or None
        The kind of the content; None when the file is absent. A file that
        cannot be stat-ed is of kind ``unreadable``.
    members : Mapping[str, MemberInfo]
        Read-only. The ``.npy`` members of an archive, by name; empty for
        other files.
    scalars : Mapping[str, object]
        Read-only. The 0-d members read within the bounds of
        :func:`hwave.results._io.bounded_scalars`, as Python scalars; the
        omitted ones are named in ``problems``.
    sidecars : tuple of Path
        A FLEX bond archive: the files its ``*_file`` members name, next to
        the archive, present or not.
    problems : tuple of str
        What is wrong or worth knowing; notes start with ``"info: "``.
    """
    key: str | None
    path: Path
    exists: bool
    size: int | None
    mtime_ns: int | None
    target: Path | None
    kind: FileKind | None
    members: Mapping[str, MemberInfo]
    scalars: Mapping[str, object]
    sidecars: tuple[Path, ...]
    problems: tuple[str, ...]


@dataclasses.dataclass(frozen=True)
class Inventory:
    """The files of a run, or one file, as :func:`inventory` lists them.

    Attributes
    ----------
    run : Run or None
        The run; None for a single file.
    entries : tuple of InventoryEntry
        The output keys of the run, sorted by key: every configured key, or,
        for a run without its input file, every candidate (one entry per
        file). A single file whose content has an output key.
    unclaimed : tuple of InventoryEntry
        Every other regular file of the searched directories (unreadable files
        included, the sidecars of a listed bond archive excluded), sorted by
        path; a single file whose content has no output key.
    status : ScfStatus or None
        The convergence status, when it was read.
    status_error : str or None
        ``"<ErrorClass>: <message>"`` of a status that could not be read, or
        why it was not read.
    meta : Mapping
        Read-only: ``reader_version``, ``payload_loaded`` (False),
        ``status_note`` (why there is no status, or how it was read; None
        otherwise), ``searched_dirs`` and ``unlisted_dirs`` (``{str(dir):
        why}`` of the searched directories that could not be listed).
    """
    run: Run | None
    entries: tuple[InventoryEntry, ...]
    unclaimed: tuple[InventoryEntry, ...]
    status: ScfStatus | None
    status_error: str | None
    meta: Mapping[str, object]

    def to_dict(self) -> dict:
        """The inventory as JSON types, in the format ``hwave-results-inventory``
        version 1 (keys in a fixed order; ``json.dumps(..., allow_nan=False)``
        accepts it).

        Paths are strings: ``path_base`` (``run.root``, or the directory of
        a single file) is absolute; every other path is relative to it (POSIX)
        when it lies inside it, taken lexically, and absolute otherwise. Each
        entry and the status record carry ``outside_base``. Free text (the
        problems, ``kind.meta``, the status record, ``status_error``) has the
        absolute paths inside the base rewritten by the same rule.
        ``Run.config``, the run record and every private field are left out.

        ``meta`` holds, in this order: ``reader_version``, ``payload_loaded``
        (False), ``status_note`` (string or null), ``searched_dirs`` (array
        of path-rule strings; empty for a single file) and ``unlisted_dirs``
        (object: path-rule string of a searched directory that could not be
        listed -> why, the text rewritten by the path rule; usually empty).
        These five keys are part of version 1."""
        base = self._path_base()
        rel = _PathRule(base)
        run = self.run
        if run is None:
            run_dict = None
        else:
            if run.config_free:
                candidates = run.candidates
            else:
                candidates = {}
            producer_conflict = run.meta.get("producer_conflict")
            run_dict = {
                "input_path": rel(run.input_path),
                "mode": run.mode,
                "spin_orbital": run.spin_orbital,
                "config_source": run.config_source,
                "base_dir_source": run.base_dir_source,
                "root": rel(run.root),
                "output_dir": rel(run.output_dir),
                "outputs": {key: rel(run.outputs[key]) for key in sorted(run.outputs)},
                "candidates": {key: sorted(rel(p) for p in candidates[key])
                               for key in sorted(candidates)},
                "run_record_path": rel(run.meta.get("run_record_path")),
                "ignored_keys": [str(k) for k in run.meta.get("ignored_keys", ())],
                "producer_conflict": (None if producer_conflict is None
                                      else list(producer_conflict)),
            }
        status = None
        if self.status is not None:
            status = {}
            for field in dataclasses.fields(ScfStatus):
                value = getattr(self.status, field.name)
                status[field.name] = (rel(value) if field.name == "source"
                                      else rel.text(to_jsonable(value)))
            status["outside_base"] = rel.outside(self.status.source)
        meta = {
            "reader_version": self.meta["reader_version"],
            "payload_loaded": self.meta["payload_loaded"],
            "status_note": self.meta["status_note"],
            "searched_dirs": [rel(p) for p in self.meta["searched_dirs"]],
            "unlisted_dirs": {rel(Path(d)): rel.text(why) for d, why
                              in sorted(self.meta["unlisted_dirs"].items())},
        }
        return {
            "schema": INVENTORY_SCHEMA,
            "schema_version": INVENTORY_SCHEMA_VERSION,
            "reader_version": self.meta["reader_version"],
            "path_base": base,
            "run": run_dict,
            "entries": [_entry_dict(e, rel) for e in self.entries],
            "unclaimed": [_entry_dict(e, rel) for e in self.unclaimed],
            "status": status,
            "status_error": rel.text(self.status_error),
            "meta": meta,
        }

    def _path_base(self):
        if self.run is not None:
            return Path(os.path.abspath(self.run.root)).as_posix()
        entry = (self.entries + self.unclaimed)[0]
        return Path(os.path.abspath(entry.path)).parent.as_posix()


class _PathRule:
    """The path rule of :meth:`Inventory.to_dict`."""

    def __init__(self, base):
        self.base = os.path.normpath(base)

    def _inside(self, path):
        path = os.path.normpath(os.path.abspath(os.fspath(path)))
        try:
            return os.path.commonpath([path, self.base]) == self.base, path
        except ValueError:                      # another drive
            return False, path

    def __call__(self, path):
        if path is None:
            return None
        inside, path = self._inside(path)
        if inside:
            return Path(os.path.relpath(path, self.base)).as_posix()
        return Path(path).as_posix()

    def outside(self, *paths):
        return any(not self._inside(p)[0] for p in paths if p is not None)

    def text(self, value):
        """``value`` (free text, or JSON types holding it) with every
        absolute path inside the base written by the path rule: the base
        (also as its resolved path) followed by ``/`` is removed, the base
        alone becomes ``.``; paths outside the base stay absolute."""
        if isinstance(value, str):
            for prefix in self._prefixes():
                value = re.sub(r"(?<![\w./~-]){}(/|(?![\w./~-]))".format(
                    re.escape(prefix)),
                    lambda m: "" if m.group(1) == "/" else ".", value)
            return value
        if isinstance(value, dict):
            return {key: self.text(item) for key, item in value.items()}
        if isinstance(value, list):
            return [self.text(item) for item in value]
        return value

    def _prefixes(self):
        prefixes = {self.base, os.path.realpath(self.base)}
        return sorted((p for p in prefixes if p != os.sep), key=len, reverse=True)


def _entry_dict(entry, rel):
    kind = None
    if entry.kind is not None:
        kind = {"kind": entry.kind.kind, "key": entry.kind.key,
                "producers": list(entry.kind.producers), "format": entry.kind.format,
                "evidence": list(entry.kind.evidence),
                "meta": rel.text(to_jsonable(entry.kind.meta))}
    return {
        "key": entry.key,
        "path": rel(entry.path),
        "outside_base": rel.outside(entry.path, entry.target),
        "target": rel(entry.target),
        "exists": entry.exists,
        "size": entry.size,
        "mtime_ns": entry.mtime_ns,
        "kind": kind,
        "members": {name: to_jsonable(entry.members[name])
                    for name in sorted(entry.members)},
        "scalars": {name: to_jsonable(entry.scalars[name])
                    for name in sorted(entry.scalars)},
        "sidecars": [rel(p) for p in entry.sidecars],
        "problems": rel.text(list(entry.problems)),
    }


def to_jsonable(value):
    """``value`` as JSON types (``json.dumps(..., allow_nan=False)`` accepts
    the result).

    ``None``, ``bool``, ``int``, ``str`` and finite floats are returned as
    they are; NaN, +inf and -inf become ``"nan"``, ``"inf"`` and ``"-inf"``;
    a complex number ``{"real": ..., "imag": ...}`` (each part by the same
    rule); a numpy scalar is converted with ``.item()`` first; bytes become
    ``{"bytes_hex": ...}``; a path ``str(path)``; a mapping a dict with
    ``str(key)`` keys (two keys equal after ``str()`` raise ValueError); a
    tuple or list a list; a dataclass a dict of its fields; anything else
    ``{"unsupported": <type name>, "repr": <repr, at most 200
    characters>}``."""
    if isinstance(value, np.generic):
        item = value.item()
        if isinstance(item, np.generic) or item is value:
            return _unsupported(value)
        return to_jsonable(item)
    if value is None or isinstance(value, (bool, int, str)):
        return value
    if isinstance(value, float):
        if math.isnan(value):
            return "nan"
        if math.isinf(value):
            return "inf" if value > 0 else "-inf"
        return value
    if isinstance(value, complex):
        return {"real": to_jsonable(value.real), "imag": to_jsonable(value.imag)}
    if isinstance(value, (bytes, bytearray)):
        return {"bytes_hex": bytes(value).hex()}
    if isinstance(value, PurePath):
        return str(value)
    if isinstance(value, Mapping):
        out, origin = {}, {}
        for key, item in value.items():
            name = str(key)
            if name in out:
                raise ValueError("the keys {!r} and {!r} are both {!r} after str()"
                                 .format(origin[name], key, name))
            origin[name] = key
            out[name] = to_jsonable(item)
        return out
    if isinstance(value, (tuple, list)):
        return [to_jsonable(item) for item in value]
    if dataclasses.is_dataclass(value) and not isinstance(value, type):
        return {f.name: to_jsonable(getattr(value, f.name))
                for f in dataclasses.fields(value)}
    return _unsupported(value)


def _unsupported(value):
    return {"unsupported": type(value).__name__, "repr": repr(value)[:200]}


# ----------------------------------------------------------------- entries


def _stamp(info):
    return info.st_size, info.st_mtime_ns, info.st_dev, info.st_ino


def _sidecars(path, scalars, problems):
    """The files the ``*_file`` members of the bond archive ``path`` name,
    next to it; a missing one, one that is not a regular file (a directory,
    a broken symlink) or a name that is not a plain file name is a
    problem."""
    from hwave.solver.fingerprint import _plain_file_name
    found = []
    for name in sorted(scalars):
        value = scalars[name]
        if not name.endswith("_file") or name == "green_file" \
                or not isinstance(value, str):
            continue
        if not _plain_file_name(value):
            problems.append("sidecar {} is named {!r}, which is not a file next to the "
                            "archive".format(name, value))
            continue
        sidecar = path.parent / value
        found.append(sidecar)
        if not os.path.lexists(sidecar):
            problems.append("missing sidecar {}: {}".format(name, value))
        elif not os.path.isfile(sidecar):
            problems.append("sidecar {} is not a regular file: {}".format(name, value))
    return tuple(found)


def _kind_problems(kind, key, expected, problems):
    if kind.kind in _FAILED_KINDS:
        problems.append("{}: {}".format(kind.kind, kind.meta.get("error", "")))
        return
    if kind.kind == "ambiguous":
        problems.append("ambiguous: the content matches {}".format(
            ", ".join(kind.meta.get("matches", ()))))
        return
    if key is not None:
        if kind.key is not None:
            wrong = kind.key != key
        else:
            wrong = kind.kind not in _NEUTRAL_KINDS.get(key, ())
        if wrong:
            problems.append("the content is {}, not the {} output".format(kind.kind, key))
    if expected is not None and kind.producers and expected not in kind.producers:
        problems.append("the content is written by {}, not by {}".format(
            ", ".join(kind.producers), expected))


def _entry(path, key, *, configured=False, expected=None, base=None):
    """The :class:`InventoryEntry` of ``path``. ``expected`` is the program
    that should have written it (None: not checked); ``base`` the path base
    of the inventory (:meth:`Inventory.to_dict`): a symlink whose target is
    outside it, by the path rule, gets an info problem."""
    path = Path(path)
    problems = []
    empty = MappingProxyType({})
    if not os.path.lexists(path):
        problems.append(_NOT_WRITTEN if configured
                        else "not found (removed after it was listed)")
        return InventoryEntry(key=key, path=path, exists=False, size=None,
                              mtime_ns=None, target=None, kind=None, members=empty,
                              scalars=empty, sidecars=(), problems=tuple(problems))
    target = Path(os.path.realpath(path)) if os.path.islink(path) else None
    if target is not None and base is not None and _PathRule(base).outside(target):
        problems.append(_OUTSIDE)
    try:
        first = os.stat(path)
    except OSError as exc:
        problems.insert(0, "cannot stat: {}: {}".format(type(exc).__name__, exc))
        return InventoryEntry(key=key, path=path, exists=True, size=None,
                              mtime_ns=None, target=target,
                              kind=_failed(path, "unreadable", "unreadable", exc),
                              members=empty, scalars=empty, sidecars=(),
                              problems=tuple(problems))
    try:
        kind = detect_kind(path)
    except ResultsError as exc:            # removed meanwhile, or a directory
        kind = _failed(path, "unreadable", "unreadable", exc)
    _kind_problems(kind, key, expected, problems)
    members, scalars, sidecars = {}, {}, ()
    if kind.format == "npz" and kind.kind != "npz_unreadable":
        try:
            headers = _io.member_headers(path)
            values, omitted = _io.bounded_scalars(path)
        except (ResultsError, OSError) as exc:
            problems.append("{}: the archive cannot be read again ({}: {})".format(
                _CHANGED, type(exc).__name__, exc))
        else:
            members = {name: _member_info(*headers[name]) for name in sorted(headers)}
            scalars = dict(sorted(values.items()))
            for name in sorted(omitted):
                problems.append("info: 0-d member {!r} not read ({})".format(
                    name, omitted[name]))
            if kind.kind == "flex_bond_archive":
                sidecars = _sidecars(path, scalars, problems)
    try:
        last = os.stat(path)
    except OSError as exc:
        problems.append("{} (cannot stat it afterwards: {}: {})".format(
            _CHANGED, type(exc).__name__, exc))
    else:
        retarget = target is not None and Path(os.path.realpath(path)) != target
        if _stamp(last) != _stamp(first) or retarget:
            problems.append(_CHANGED)
    return InventoryEntry(key=key, path=path, exists=True, size=first.st_size,
                          mtime_ns=first.st_mtime_ns, target=target, kind=kind,
                          members=MappingProxyType(members),
                          scalars=MappingProxyType(scalars), sidecars=sidecars,
                          problems=tuple(problems))


# ------------------------------------------------------------------ status


def _error_text(exc):
    return "{}: {}".format(type(exc).__name__, getattr(exc, "message", str(exc)))


def _status(run, entries):
    """``(status, status_error, status_note)`` of ``run``."""
    if run.config_free:
        if "scf_status" not in run.candidates:
            return None, None, _NO_STATUS_FILE
        reader, note = read_scf_status, None
    elif run.mode in ("UHFr", "UHFk"):
        reader, note = read_scf_status, None
    elif run.mode == "FLEX":
        reader, note = _flex_status, _FLEX_NOTE
    elif run.mode == "RPA":
        return None, None, _RPA_NOTE
    else:
        return None, None, "mode {!r} has no convergence status".format(run.mode)
    omitted = [e.path.name for e in entries
               if e.kind is not None and e.kind.meta.get("omitted_scalars")]
    if omitted:
        return None, ("not read: {} hold 0-d members that are not read (see their "
                      "problems); the status reader would read them unbounded"
                      .format(", ".join(omitted))), None
    try:
        status = reader(run)
    except (ResultsError, OSError) as exc:
        return None, _error_text(exc), None
    if status is None:
        return None, None, _FLEX_NO_FILE
    return status, None, note


def _flex_status(run):
    """The status of a FLEX run from its status file only (checked against
    the input), or None without one."""
    status = _flex_status_file(run)
    if status is None:
        return None
    meta = dict(status.meta)
    meta["archives_unchecked"] = True
    return dataclasses.replace(status, meta=meta)


# --------------------------------------------------------------- inventory


def _reader_version():
    from hwave.results import READER_VERSION
    return READER_VERSION


def _key_of(path):
    return os.path.normpath(os.path.abspath(path))


def _of_run(run):
    if run.config_free:
        searched = tuple(run.meta.get("searched_dirs", (run.output_dir,)))
        listed = [(key, path) for key in sorted(run.candidates)
                  for path in sorted(run.candidates[key], key=str)]
        configured = False
    else:
        searched = (run.output_dir,)
        listed = [(key, run.outputs[key]) for key in sorted(run.outputs)]
        configured = True
    mode = run.mode if run.mode in SUPPORTED_MODES else None
    base = os.path.abspath(run.root)
    entries = []
    for key, path in listed:
        expected = None
        if mode is not None:
            expected = "hwave_sc" if key.startswith("eliashberg:") else mode
        entries.append(_entry(path, key, configured=configured, expected=expected,
                              base=base))
    claimed = {_key_of(e.path) for e in entries}
    others, unlisted = [], {}
    for where in searched:
        if not os.path.isdir(where):
            continue
        try:
            names = _regular_files(where)
        except MissingConfigError as exc:
            unlisted[str(where)] = exc.message
            continue
        others += [Path(where) / name for name in names]
    others += [Path(p) for p in run.meta.get("unmapped", ())]
    seen, unclaimed = set(claimed), []
    for path in others:
        if _key_of(path) in seen:
            continue
        seen.add(_key_of(path))
        unclaimed.append(_entry(path, None, base=base))
    sidecars = {_key_of(p) for e in entries + unclaimed for p in e.sidecars}
    unclaimed = sorted((e for e in unclaimed if _key_of(e.path) not in sidecars),
                       key=lambda e: str(e.path))
    status, error, note = _status(run, entries)
    meta = {"reader_version": _reader_version(), "payload_loaded": False,
            "status_note": note, "searched_dirs": searched,
            "unlisted_dirs": MappingProxyType(unlisted)}
    return Inventory(run=run, entries=tuple(entries), unclaimed=tuple(unclaimed),
                     status=status, status_error=error, meta=MappingProxyType(meta))


def _of_file(path):
    path = Path(os.path.abspath(path))
    entry = _entry(path, None, base=str(path.parent))
    if path.name.endswith(".toml") and entry.kind is not None \
            and entry.kind.kind == "text_unknown":
        raw, why = _read_toml_candidate(path)
        if raw is not None:
            why = _not_an_input(raw)
        if why is not None:
            entry = dataclasses.replace(entry, problems=entry.problems + (
                "info: listed as a file, not opened as an H-wave input: {}".format(
                    why),))
    if entry.kind is not None and entry.kind.key is not None:
        entry = dataclasses.replace(entry, key=entry.kind.key)
        entries, unclaimed = (entry,), ()
    else:
        entries, unclaimed = (), (entry,)
    meta = {"reader_version": _reader_version(), "payload_loaded": False,
            "status_note": _NO_RUN_NOTE, "searched_dirs": (),
            "unlisted_dirs": MappingProxyType({})}
    return Inventory(run=None, entries=entries, unclaimed=unclaimed, status=None,
                     status_error=None, meta=MappingProxyType(meta))


def _is_input(path):
    try:
        return _looks_like_input(path)
    except (ResultsError, OSError):
        return False


def inventory(target, *, base_dir=None, input_file=None) -> Inventory:
    """The :class:`Inventory` of ``target``, read without loading an array.

    ``target`` is a :class:`hwave.results.Run` (also one opened without its
    input file), an input TOML file (an exact-case ``[mode]`` table:
    :func:`hwave.results.open_run` with ``base_dir``), a directory
    (:func:`hwave.results.discover_run` with ``input_file`` and
    ``base_dir``) or any other file. A single file is listed from its
    content alone (never through :func:`hwave.results.open_output`, so an
    unreadable file or one whose content names no output is listed, not
    refused): in ``entries`` under the output key of its content, else in
    ``unclaimed``; ``run`` and ``status`` are None. A ``*.toml`` file
    that is not an input file (no exact-case ``[mode]`` table, not valid
    TOML) is listed this way, with an ``info:`` problem saying why.

    A run lists its configured outputs (or, without its input file, every
    candidate) and every other regular file of the searched directories:
    ``output_dir``, or the directories :func:`discover_run` searched (for
    a run of :func:`hwave.results.open_output`, the directory of the file:
    every regular file there is listed and read within the bounds above,
    also beyond the 1000 files its status search reads). The
    problems of each file are recorded, never raised: a configured file
    that is absent (``"configured, not written"``), content of another
    output or of another program (``hwave_sc`` for the ``eliashberg:*``
    keys, else the mode of the run), a file that cannot be read or whose
    kind is ambiguous, a missing bond sidecar, a symlink out of the run
    directory, the 0-d members not read, a file that changed while it was
    read (its size, modification time or inode before and after).

    The status: :func:`hwave.results.read_scf_status` for UHFr and UHFk
    runs and for runs without their input file that have a status file;
    for FLEX runs the status file alone, checked against the input (the
    convergence records of the archives are not cross-checked: that reads
    their axes); none for RPA and other modes (``meta["status_note"]`` says
    why). A ResultsError of the status reader is kept in ``status_error``.
    The status is not read when an entry has 0-d members that are not read.

    Raises
    ------
    ValueError
        If ``input_file`` is given with a target that is not a directory, or
        ``base_dir`` with a file that is not an input file.
    MissingOutputError
        If ``target`` does not exist.
    ResultsError
        As :func:`hwave.results.open_run` and :func:`discover_run` raise
        when the run cannot be opened.
    """
    if isinstance(target, Run):
        if input_file is not None:
            raise ValueError("input_file= needs a directory; a Run was given")
        return _of_run(as_run(target, base_dir=base_dir, config_free=True))
    path = Path(os.fspath(target))
    if os.path.isdir(path):
        return _of_run(discover_run(path, input_file=input_file, base_dir=base_dir))
    if input_file is not None:
        raise ValueError("input_file= needs a directory; {} is not one".format(path))
    if not os.path.lexists(path):
        raise MissingOutputError("file not found: {}".format(path), path=path)
    if _is_input(path):
        return _of_run(open_run(path, base_dir=base_dir))
    if base_dir is not None:
        raise ValueError("base_dir= locates the outputs of an input file; {} is not "
                         "one".format(path))
    return _of_file(path)
