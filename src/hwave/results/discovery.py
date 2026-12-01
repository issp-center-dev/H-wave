"""Runs without an input file.

:func:`open_output` opens one output file without the input TOML file of
its run. The file's content decides which output it is
(:func:`hwave.results.detect_kind`); the status file of the run is looked
for among the files next to it, by content. Such a run is read by
:func:`hwave.results.read_energy` and :func:`hwave.results.read_scf_status`
only: every other reader needs the lattice, the orbitals and the parameters
of the input and refuses it (MissingConfigError).

The files are grouped by directory and content only: nothing proves that
they come from one execution of H-wave.
"""
import os
import re
from pathlib import Path
from types import MappingProxyType

import tomli

from hwave.results.errors import (
    MissingConfigError, MissingOutputError, UnsupportedLayoutError)
from hwave.results.kinds import (
    HEAD_LIMIT, _decide, _read_head, _text_lines, _TextFacts, detect_kind)
from hwave.results.run import OUTPUT_KEYS_ALL, Run

__all__ = ["open_output"]

#: a text file larger than this is never parsed as TOML
_TOML_LIMIT = 1024 * 1024
#: a sibling larger than this is not probed for the status file
_SIBLING_SIZE_LIMIT = 64 * 1024
#: at most this many siblings are probed for the status file
_SIBLING_LIMIT = 1000

_MODE_LINE = re.compile(r"^\s*\[mode\]\s*$", re.MULTILINE)

#: the kinds whose content does not tell the output key, and the keys an
#: explicit ``output_key`` may give each of them
_NEUTRAL_KINDS = {"green": {"index_value_text"}, "onebodyg": {"index_value_text"},
                  "fij": {"two_index_value_text"}, "eliashberg:gap": {"gap_text"}}

_NOTE = ("files are grouped by directory and content only; this does not prove "
         "they come from one execution")


def _looks_like_input(path, kind=None):
    """Whether ``path`` is an H-wave input file: a text file of unknown
    kind, at most 1 MiB, with a ``[mode]`` line in its head, which parses
    as TOML with an exact-case ``[mode]`` table. A larger file is never
    parsed."""
    path = Path(path)
    if kind is None:
        kind = detect_kind(path)
    if kind.kind != "text_unknown":
        return False
    try:
        if os.stat(path).st_size > _TOML_LIMIT:
            return False
        head, _ = _read_head(path, HEAD_LIMIT)
    except OSError:
        return False
    if not _MODE_LINE.search(head.decode("utf-8", errors="replace")):
        return False
    try:
        with open(path, "rb") as fh:
            raw = tomli.load(fh)
    except (OSError, tomli.TOMLDecodeError, UnicodeDecodeError):
        return False
    return isinstance(raw.get("mode"), dict)


def _status_siblings(path, meta):
    """The files next to ``path`` whose content is a status file, sorted
    by name. Only regular files of at most 64 KiB are read, through their
    head and the text predicates (no archive is opened); with more than
    1000 siblings, only the first 1000 by name are read, and nothing found
    is returned (``meta`` records why)."""
    names = []
    with os.scandir(path.parent) as it:
        for entry in it:
            if entry.name == path.name:
                continue
            try:
                if entry.is_file():
                    names.append(entry.name)
            except OSError:
                continue
    names.sort()
    incomplete = len(names) > _SIBLING_LIMIT
    found = []
    for name in names[:_SIBLING_LIMIT]:
        sibling = path.parent / name
        try:
            if os.stat(sibling).st_size > _SIBLING_SIZE_LIMIT:
                continue
            head, eof = _read_head(sibling, HEAD_LIMIT)
        except OSError:
            continue
        lines = _text_lines(head, eof) if head else None
        if not lines:
            continue
        kind = _decide(sibling, "text", _TextFacts(lines=lines, name=name),
                       "text_unknown")
        if kind.kind == "scf_status":
            found.append(sibling.resolve())
    if incomplete:
        meta["sibling_probe"] = "incomplete"
        meta["problems"] = tuple(meta.get("problems", ())) + (
            "too many files next to {} to find its status file; the zero-step rule "
            "was not applied".format(path),)
        if found:
            meta["unattached_status"] = tuple(found)
        return []
    return found


def open_output(path, *, output_key=None) -> Run:
    """A :class:`hwave.results.Run` of the output file ``path``, opened
    without the input file of its run (``config_source == "none"``).

    The content of the file decides its output key
    (:func:`hwave.results.detect_kind`). ``output_key`` names it when the
    content cannot: a UHFr green function or UHFk onebodyg text
    (``"green"``, ``"onebodyg"``), a UHFr fij text (``"fij"``), a gap text
    (``"eliashberg:gap"``). It must be one of
    :data:`hwave.results.run.OUTPUT_KEYS_ALL`, and it never overrides the
    content: a key the content contradicts is refused.

    Unless the file is itself a status file, the regular files next to it
    (at most 64 KiB each, not in subdirectories) are read for the
    convergence status file of the run, by content: exactly one becomes
    ``outputs["scf_status"]``; several are kept in
    ``candidates["scf_status"]`` and the readers raise AmbiguousRunError;
    none sets ``meta["steps_unchecked"]``. With more than 1000 files next
    to it the search is incomplete: no status file is used,
    ``meta["sibling_probe"] = "incomplete"`` and ``meta["problems"]`` says
    so.

    ``root`` and ``output_dir`` are the directory of the file. Only
    :func:`hwave.results.read_energy` and
    :func:`hwave.results.read_scf_status` read the run; every other reader,
    :meth:`Run.param` and :meth:`Run.eliashberg` raise MissingConfigError.

    Raises
    ------
    MissingOutputError
        If ``path`` does not exist.
    MissingConfigError
        If ``path`` is a directory.
    UnsupportedLayoutError
        If ``path`` is an H-wave input file, if its content does not tell
        which output it is (and ``output_key`` does not settle it), or if
        ``output_key`` contradicts the content.
    ValueError
        If ``output_key`` is not an output key.
    """
    path = Path(os.fspath(path))
    if output_key is not None and output_key not in OUTPUT_KEYS_ALL:
        raise ValueError("output_key {!r} is not an output key; accepted: {}".format(
            output_key, ", ".join(sorted(OUTPUT_KEYS_ALL))))
    if path.is_dir():
        raise MissingConfigError("{} is a directory".format(path), path=path,
                                 hint="use discover_run(directory)")
    if not os.path.lexists(path):
        raise MissingOutputError("file not found: {}".format(path), path=path)
    kind = detect_kind(path)
    if _looks_like_input(path, kind):
        raise UnsupportedLayoutError(
            "{} is an H-wave input file, not an output".format(path), path=path,
            hint="use open_run")
    meta = {}
    if kind.key is not None:
        if output_key not in (None, kind.key):
            raise UnsupportedLayoutError(
                "{}: the content ({}) is output {!r}, not {!r}; the content "
                "decides".format(path, kind.kind, kind.key, output_key), path=path)
        key = kind.key
    elif output_key is None:
        what = kind.kind
        if kind.kind == "ambiguous":
            what += ": " + ", ".join(kind.meta.get("matches", ()))
        allowed = sorted(k for k, kinds in _NEUTRAL_KINDS.items() if kind.kind in kinds)
        if allowed:
            hint = "pass output_key= ({})".format(" or ".join(allowed))
        else:
            hint = ("pass output_key= only for a file whose content fits that "
                    "output, or open the run from its input TOML file (open_run)")
        raise UnsupportedLayoutError(
            "{}: the content ({}) does not tell which output it is".format(path, what),
            path=path, hint=hint)
    elif kind.kind in _NEUTRAL_KINDS.get(output_key, ()):
        key = output_key
        meta["key_from_argument"] = True
    else:
        raise UnsupportedLayoutError(
            "{}: the content ({}) is not output {!r}".format(path, kind.kind, output_key),
            path=path, hint="open the run from its input TOML file (open_run)")

    resolved = path.resolve()
    output_dir = path.parent.resolve()
    outputs = {key: resolved}
    candidates = {key: (resolved,)}
    if key != "scf_status":
        found = _status_siblings(output_dir / path.name, meta)
        if found:
            candidates["scf_status"] = tuple(found)
        if len(found) == 1:
            outputs["scf_status"] = found[0]
        elif not found:
            meta["steps_unchecked"] = True
    meta.update({"kinds": MappingProxyType({key: kind.kind}),
                 "producers": MappingProxyType({key: kind.producers}),
                 "probed_dirs": (output_dir,),
                 "note": _NOTE})
    if "problems" in meta:
        meta["problems"] = tuple(meta["problems"])
    return Run(root=output_dir, base_dir_source="output_file", run_record=None,
               input_path=None, config=MappingProxyType({}), mode=None,
               spin_orbital=None, output_dir=output_dir,
               outputs=MappingProxyType(outputs), meta=MappingProxyType(meta),
               config_source="none", candidates=MappingProxyType(candidates))
