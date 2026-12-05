"""The export of an H-wave run (:func:`hwave.results.export`).

This module holds the parts of the export that do not depend on the
registry of arrays:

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
import errno as _errno
import hashlib
import os
import re
import stat
from collections.abc import Mapping
from pathlib import Path

from hwave.results import _io
from hwave.results._inventory import _PathRule
from hwave.results.errors import UnsupportedLayoutError
from hwave.results.run import _INPUT_KEYS, SUPPORTED_MODES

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
    whether the file is outside the root."""

    def __init__(self, root):
        self.rule = _PathRule(root)
        self._paths = {}

    def key(self, path):
        if path is None:
            return None
        key = self.rule(path)
        self._paths.setdefault(key, os.path.normpath(os.path.abspath(os.fspath(path))))
        return key

    def files(self, dest):
        dest = os.path.abspath(os.fspath(dest))
        out = {}
        for key in sorted(self._paths):
            path = self._paths[key]
            try:
                relative = Path(os.path.relpath(path, dest)).as_posix()
            except ValueError:                  # another drive (Windows)
                relative = None
            out[key] = {"export_relative": relative,
                        "outside_root": self.rule.outside(path)}
        return out


# ---------------------------------------------------------- source snapshot


def _stat(path):
    """``("present", st_dev, st_ino, st_size, st_mtime_ns)`` of ``path``
    (symlinks followed), ``("missing",)`` when it does not exist, or
    ``("unstatable", <errno name>)`` for any other OSError; never raises."""
    try:
        st = os.stat(path)
    except (FileNotFoundError, NotADirectoryError):
        return ("missing",)
    except OSError as exc:
        name = _errno.errorcode.get(exc.errno) if exc.errno is not None else None
        return ("unstatable", name or type(exc).__name__)
    return ("present", st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns)


class _Snapshot:
    """The source snapshot of an export (E15): :meth:`add` stats a path the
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
    characters, the base to 100 (the first ``100 - len(last suffix)``
    characters, then the last suffix when it is at most 16 characters); an
    empty base is ``file``. A name already taken gets ``__2``, ``__3``, ...
    before the last suffix of the base. The final name is at most 160
    characters (the base is shortened further when needed)."""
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
            items.append((key.lower(), key, value, None, str(exc)))
        else:
            items.append((key.lower(), key, value, path, None))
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
    (eliashberg/io.py)."""
    info_input = _exact(_exact(run.config, "file", {}), "input", {})
    if not isinstance(info_input, Mapping):
        return []
    items = []
    if run.mode == "UHFr":
        for key, value in info_input.items():
            if str(key).lower() in ("initial", "onebodyg"):
                items.append((key.lower(), key, value, None))
    elif run.mode not in SUPPORTED_MODES:
        keys = ["trans_mod", "green_init"]
        if run.eliashberg("chi0q_mode", "load") == "calc":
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
    TOML (role ``toml``) first, then by ``(role.casefold(), role, key)``.

    With ``copy`` the files are copied to ``stage/input/<name>``
    (:func:`_safe_name`; the TOML gets ``.copy`` appended, so it is no
    longer an input file for :func:`hwave.results.find_runs`); without it
    they are only hashed and ``input/`` is not created. Each file is read
    once from its real path, the digest computed on the bytes written. Two
    roles naming one file share one copy (the first in order).

    Status: ``invalid`` (the key cannot be resolved, e.g. a name that is
    not a string; the message in ``note``) > ``missing`` (no file, or a
    dangling symlink) > ``copied`` / ``hashed``; start files are
    ``not_copied`` with every path field null. ``source`` and ``resolved``
    (the real path, null when equal to the lexical path) are keys of
    ``paths`` (a :class:`_PathMap`), and both paths are added to
    ``snapshot`` (a :class:`_Snapshot`) when their record is made. A run
    without its input file has no records. A read or write OSError
    propagates. An input that exists but is not a regular file (e.g. a
    directory) is ``invalid`` with :data:`NOT_A_FILE_NOTE`; it is not read.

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
    if copy:
        os.mkdir(directory)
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
        symlink = os.path.islink(lexical)
        snapshot.add(lexical)
        if real != lexical:
            snapshot.add(real)
        record = _record(role=role, key=key, value=value, source=paths.key(lexical),
                         resolved=paths.key(real) if real != lexical else None,
                         symlink=symlink)
        if not os.path.lexists(lexical) or not os.path.exists(real):
            record.update(exists=False, status="missing")
            records.append(record)
            continue
        st = os.stat(real)
        if not stat.S_ISREG(st.st_mode):
            record.update(exists=True, status="invalid", note=NOT_A_FILE_NOTE)
            records.append(record)
            continue
        same = (st.st_dev, st.st_ino)
        if same not in done:
            copied_as = None
            target = None
            if copy:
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
