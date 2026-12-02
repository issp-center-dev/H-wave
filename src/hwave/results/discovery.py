"""Runs found in a directory, and runs without an input file.

:func:`discover_run` opens the run of a directory: its H-wave input file
(a ``*.toml`` file with an exact-case ``[mode]`` table) when it has one,
else the output files found there and in its ``output`` subdirectory, by
content. :func:`find_runs` lists the H-wave input files under a directory.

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
import logging
import os
from pathlib import Path
from types import MappingProxyType

import tomli

from hwave.results.errors import (
    AmbiguousRunError, MissingConfigError, MissingOutputError, ResultsError,
    UnsupportedLayoutError)
from hwave.results.kinds import (
    HEAD_LIMIT, _decide, _ordered, _read_head, _text_lines, _TextFacts, detect_kind)
from hwave.results.run import OUTPUT_KEYS_ALL, Run, open_run

__all__ = ["open_output", "discover_run", "find_runs"]

logger = logging.getLogger(__name__)

#: a text file larger than this is never parsed as TOML
_TOML_LIMIT = 1024 * 1024
#: a sibling larger than this is not read in the search for the status file
_SIBLING_SIZE_LIMIT = 64 * 1024
#: at most this many siblings are read in the search for the status file
_SIBLING_LIMIT = 1000

#: the kinds whose content does not tell the output key, by the keys an
#: explicit ``output_key`` (or the input file) may give them
_NEUTRAL_KINDS = {"green": {"index_value_text"}, "onebodyg": {"index_value_text"},
                  "fij": {"two_index_value_text"}, "eliashberg:gap": {"gap_text"},
                  "eigen:sz-free": {"uhfr_eigen"}, "eigen:spin-up": {"uhfr_eigen"},
                  "eigen:spin-down": {"uhfr_eigen"}}

_NOTE = ("files are grouped by directory and content only; this does not prove "
         "they come from one execution")


def _looks_like_input(path, kind=None):
    """Whether ``path`` is an H-wave input file: a text file of unknown
    kind, at most 1 MiB, which parses as TOML (the whole file) with an
    exact-case ``[mode]`` table, the rule of :func:`discover_run` and
    :func:`find_runs`. A larger file is never parsed."""
    path = Path(path)
    if kind is None:
        kind = detect_kind(path)
    if kind.kind != "text_unknown":
        return False
    raw, _ = _read_toml_candidate(path)
    return raw is not None and _not_an_input(raw) is None


def _add_problem(meta, text):
    meta["problems"] = tuple(meta.get("problems", ())) + (text,)


def _status_siblings(path, meta):
    """The status files next to ``path``, as ``[(sibling, FileKind)]``
    sorted by name; each sibling is ``path.parent / name`` (a symlink is
    not resolved). Only regular files of at most 64 KiB are read, through
    their head and the text predicates (no archive is opened). Nothing is
    returned, and ``meta`` records why (``sibling_search``, ``problems``),
    when the directory cannot be listed (``"unlisted"``) or holds more
    than 1000 other files (``"incomplete"``: only the first 1000 by name
    are read)."""
    names = []
    try:
        with os.scandir(path.parent) as it:
            for entry in it:
                if entry.name == path.name:
                    continue
                try:
                    if entry.is_file():
                        names.append(entry.name)
                except OSError:
                    continue
    except OSError as exc:
        meta["sibling_search"] = "unlisted"
        _add_problem(meta, "cannot list {} to find the status file of {} ({}: {}); "
                     "the zero-step rule was not applied".format(
                         path.parent, path, type(exc).__name__, exc))
        return []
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
            found.append((sibling, kind))
    if incomplete:
        meta["sibling_search"] = "incomplete"
        _add_problem(meta, "too many files next to {} to find its status file; the "
                     "zero-step rule was not applied".format(path))
        if found:
            meta["unattached_status"] = tuple(sibling for sibling, _ in found)
        return []
    return found


def _producer_meta(meta, mapped):
    """``meta["producers"]`` (the union over ``mapped``, ``[(key,
    producers)]``, in the order of :data:`hwave.results.kinds.PRODUCERS`)
    and ``meta["producer_conflict"]`` (only when the solver's own outputs
    have no producer in common: the producers they name)."""
    meta["producers"] = _ordered(p for _, names in mapped for p in names)
    solver_sets = [set(names) for key, names in mapped
                   if names and (key in _SOLVER_KEYS or key.startswith("eigen"))]
    if solver_sets and not set.intersection(*solver_sets):
        meta["producer_conflict"] = _ordered(set.union(*solver_sets))


def open_output(path, *, output_key=None) -> Run:
    """A :class:`hwave.results.Run` of the output file ``path``, opened
    without the input file of its run (``config_source == "none"``).

    The content of the file decides its output key
    (:func:`hwave.results.detect_kind`). ``output_key`` names it when the
    content cannot: a UHFr green function or UHFk onebodyg text
    (``"green"``, ``"onebodyg"``), a UHFr fij text (``"fij"``), a UHFr
    eigen archive (``"eigen:sz-free"``, ``"eigen:spin-up"``,
    ``"eigen:spin-down"``; the block prefix of the file name is never
    used), a gap text (``"eliashberg:gap"``). It must be one of
    :data:`hwave.results.run.OUTPUT_KEYS_ALL`, and it never overrides the
    content: a key the content contradicts is refused.

    The file keeps the name it was given (a symlink is not resolved; its
    directory is): ``outputs[key]`` is ``output_dir / name``, as
    :func:`discover_run` names the files it finds. Unless the file is
    itself a status file, the regular files next to it (at most 64 KiB
    each, not in subdirectories) are read for the convergence status file
    of the run, by content: exactly one becomes ``outputs["scf_status"]``;
    several are kept in ``candidates["scf_status"]`` and the readers raise
    AmbiguousRunError; none sets ``meta["steps_unchecked"]``. When the
    directory cannot be listed, or holds more than 1000 other files, the
    search is not made or is incomplete: no status file is used,
    ``meta["sibling_search"]`` is ``"unlisted"`` or ``"incomplete"``,
    ``meta["problems"]`` says why, and ``meta["steps_unchecked"]`` is set.

    ``meta`` has the shape :func:`discover_run` gives it: ``searched_dirs``,
    ``kinds`` (``{str(path): kind}`` of the file and of the status files
    found), ``producers`` (their union), ``producer_conflict`` (when they
    name no common program; diagnostic only) and ``note``.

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
    path = Path(os.path.abspath(os.fspath(path)))
    if output_key is not None and output_key not in OUTPUT_KEYS_ALL:
        raise ValueError("output_key {!r} is not an output key; accepted: {}".format(
            output_key, ", ".join(sorted(OUTPUT_KEYS_ALL))))
    if os.path.isdir(path):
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
    what = kind.kind
    if kind.kind == "ambiguous":
        what += ": " + ", ".join(kind.meta.get("matches", ()))
    if kind.key is not None:
        if output_key not in (None, kind.key):
            raise UnsupportedLayoutError(
                "{}: the content ({}) is output {!r}, not {!r}; the content "
                "decides".format(path, what, kind.key, output_key), path=path)
        key = kind.key
    elif output_key is None:
        allowed = sorted(k for k, kinds in _NEUTRAL_KINDS.items() if kind.kind in kinds)
        if allowed:
            hint = ("pass output_key= ({}); only read_energy and read_scf_status "
                    "read a run without its input file, so read it from its input "
                    "TOML file (open_run)".format(" or ".join(allowed)))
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
            "{}: the content ({}) is not output {!r}".format(path, what, output_key),
            path=path, hint="open the run from its input TOML file (open_run)")

    try:
        output_dir = path.parent.resolve()
    except (OSError, RuntimeError) as exc:
        raise MissingConfigError("cannot resolve the directory of {} ({}: {})".format(
            path, type(exc).__name__, exc), path=path) from None
    file = output_dir / path.name
    outputs = {key: file}
    candidates = {key: (file,)}
    kinds = {str(file): kind.kind}
    mapped = [(key, kind.producers)]
    if key != "scf_status":
        found = _status_siblings(file, meta)
        if found:
            candidates["scf_status"] = tuple(sibling for sibling, _ in found)
        if len(found) == 1:
            outputs["scf_status"] = found[0][0]
        elif not found:
            meta["steps_unchecked"] = True
        for sibling, status_kind in found:
            kinds[str(sibling)] = status_kind.kind
            mapped.append(("scf_status", status_kind.producers))
    meta.update({"searched_dirs": (output_dir,), "kinds": MappingProxyType(kinds)})
    _producer_meta(meta, mapped)
    meta["note"] = _NOTE
    return Run(root=output_dir, base_dir_source="output_file", run_record=None,
               input_path=None, config=MappingProxyType({}), mode=None,
               spin_orbital=None, output_dir=output_dir,
               outputs=MappingProxyType(outputs), meta=MappingProxyType(meta),
               config_source="none", candidates=MappingProxyType(candidates))


# ================================================================ discovery

#: the default ``path_to_output`` (run.py, ``open_run``)
_OUTPUT_SUBDIR = "output"

#: the output keys of the solver itself; their files must share a producer
_SOLVER_KEYS = ("energy", "scf_status", "print_check", "green")

_UNREADABLE_HINT = "fix it, or pass input_file= to choose the input"
_OTHER_CASE = "not an input: the solver matches [mode] with its exact case"


def _read_toml_candidate(path):
    """``(raw, None)`` for a TOML file that parses, ``(None, why)`` for one
    that does not: ``"not valid TOML (...)"`` for a syntax or UTF-8 error,
    ``"cannot be read (<OSError class>: <message>)"`` when it cannot be
    opened or read (permission, vanished after listing, a directory, any
    other OSError); ``"larger than 1 MiB (<n> bytes); not read"`` for a
    file over :data:`_TOML_LIMIT` (H-wave inputs are small)."""
    try:
        size = os.stat(path).st_size
        if size > _TOML_LIMIT:
            return None, "larger than 1 MiB ({} bytes); not read".format(size)
        with open(path, "rb") as fh:
            return tomli.load(fh), None
    except (tomli.TOMLDecodeError, UnicodeDecodeError) as exc:
        return None, "not valid TOML ({}: {})".format(type(exc).__name__, exc)
    except OSError as exc:
        return None, "cannot be read ({}: {})".format(type(exc).__name__, exc)


def _not_an_input(raw):
    """Why the parsed TOML ``raw`` is not an H-wave input, or None when it
    is one (an exact-case ``[mode]`` table, as ``open_run`` requires)."""
    if isinstance(raw.get("mode"), dict):
        return None
    if any(k != "mode" and k.lower() == "mode" and isinstance(v, dict)
           for k, v in raw.items()):
        return _OTHER_CASE
    return "not an input: no [mode] table"


def _as_directory(directory, what):
    """``directory`` resolved (a symlink to a directory is followed);
    MissingConfigError when it is not a directory, with a hint that
    depends on what it is."""
    given = Path(os.fspath(directory))
    if not os.path.lexists(given):
        raise MissingConfigError("directory not found: {}".format(given), path=given)
    if os.path.islink(given) and not os.path.exists(given):
        raise MissingConfigError(
            "directory not found: {} is a broken symlink".format(given), path=given,
            hint="pass an existing directory")
    if not os.path.isdir(given):
        try:
            is_input = os.path.isfile(given) and _looks_like_input(given)
        except (OSError, ResultsError):
            is_input = False
        hint = ("it is an H-wave input file: use open_run" if is_input
                else "use open_output to open an output file")
        raise MissingConfigError("{} needs a directory; {} is not one".format(what, given),
                                 path=given, hint=hint)
    try:
        return given.resolve()
    except (OSError, RuntimeError) as exc:
        raise MissingConfigError("cannot resolve {} ({}: {})".format(
            given, type(exc).__name__, exc), path=given) from None


def _regular_files(directory):
    """The names of the regular files in ``directory`` (a symlink to a
    regular file counts), sorted. MissingConfigError when ``directory``
    cannot be listed."""
    names = []
    try:
        with os.scandir(directory) as it:
            for entry in it:
                try:
                    if entry.is_file():
                        names.append(entry.name)
                except OSError:
                    continue
    except OSError as exc:
        raise MissingConfigError("cannot list {} ({}: {})".format(
            directory, type(exc).__name__, exc), path=directory) from None
    return sorted(names)


def find_runs(root, *, recursive=True) -> tuple:
    """The H-wave input files under the directory ``root``, sorted by
    ``str(path)``.

    An input file is a ``*.toml`` file that parses as TOML and has an
    exact-case ``[mode]`` table (the solver's rule). With
    ``recursive=False`` only the files directly in ``root`` are read.

    ``root`` is resolved first (it may be a symlink to a directory); below
    it, symlinked directories are never entered, so a symlink loop ends
    the search. A symlinked TOML file is read through the link. Paths that
    lead to the same file are reported once: the first path that is not a
    symlink, in lexicographic order, or else the first symlink.

    A search, not a choice of run: a TOML file that cannot be read or
    parsed or is larger than 1 MiB, and a subdirectory that cannot be listed, are logged at
    WARNING (one record each) and skipped.

    Raises
    ------
    MissingConfigError
        If ``root`` is not a directory, or cannot be listed.
    """
    top = _as_directory(root, "find_runs")
    top_files = _regular_files(top)               # MissingConfigError

    def warn(exc):
        logger.warning("cannot list %s (%s: %s); skipped", exc.filename,
                       type(exc).__name__, exc)

    if recursive:
        walk = os.walk(top, onerror=warn, followlinks=False)
    else:
        walk = [(str(top), None, top_files)]
    groups = {}
    for dirpath, _, filenames in walk:
        for name in filenames:
            if not name.endswith(".toml"):
                continue
            path = Path(dirpath) / name
            try:
                if not os.path.isfile(path):
                    continue
                groups.setdefault(path.resolve(), []).append(path)
            except (OSError, RuntimeError) as exc:
                logger.warning("%s cannot be resolved (%s: %s); skipped", path,
                               type(exc).__name__, exc)
    found = []
    for paths in groups.values():
        paths.sort(key=str)
        real = [p for p in paths if not os.path.islink(p)]
        path = (real or paths)[0]
        raw, why = _read_toml_candidate(path)
        if raw is None:
            logger.warning("%s: %s; skipped", path, why)
            continue
        if _not_an_input(raw) is None:
            found.append(path)
    return tuple(sorted(found, key=str))


def discover_run(directory, *, input_file=None, base_dir=None) -> Run:
    """The :class:`hwave.results.Run` of the directory ``directory``.

    ``directory`` is resolved first (it may be a symlink to a directory).

    With ``input_file``, the run of that input file (:func:`open_run`); a
    relative path is taken against ``directory``, and the path must lie
    inside ``directory`` lexically (through ``directory`` as given or as
    resolved: a symlink in ``directory`` is read through its link,
    wherever it points, as without ``input_file``) or once resolved. The other TOML files are not read.

    Otherwise every ``*.toml`` file directly in ``directory`` is read. The
    ones with an exact-case ``[mode]`` table are H-wave input files (the
    others are ignored; ``[Mode]`` is not read by the solver): one input
    file gives its run (:func:`open_run` with ``base_dir``); two or more
    raise AmbiguousRunError.

    Without an input file, the outputs are found by content
    (:func:`hwave.results.detect_kind`): every regular file in
    ``directory`` and in ``directory/output`` (the default
    ``path_to_output``, also when it is a symlink to a directory, unless it
    resolves to ``directory`` itself; no other subdirectory is entered) whose kind has an output key is a candidate
    for that key. The run is opened without an input file
    (``config_source == "none"``, ``base_dir_source == "discovery"``,
    ``mode`` None): ``candidates[key]`` holds every candidate, sorted;
    ``outputs`` the keys with exactly one; ``output_dir`` is the searched
    directory with the most candidates (``directory`` on a tie). Its
    ``meta`` records ``searched_dirs``, ``kinds`` (``{str(path): kind}`` of
    every file read), ``unmapped`` (the files whose kind has no key,
    unreadable files included, sorted), ``ignored_toml`` (``{str(path):
    why}``), ``producers`` (the union over the mapped files, in the order
    of :data:`hwave.results.kinds.PRODUCERS`), ``producer_conflict`` (only
    when the files of the solver's own outputs, ``energy``,
    ``scf_status``, ``print_check``, ``eigen*`` and ``green``, have no
    producer in common: the producers they name; diagnostic metadata, no
    reader refuses the run for it), ``steps_unchecked`` (no status file),
    ``problems`` (an ``output`` subdirectory that cannot be accessed) and
    ``note``. Only :func:`hwave.results.read_energy` and
    :func:`hwave.results.read_scf_status` read such a run.

    Raises
    ------
    MissingConfigError
        If ``directory`` is not a directory, or it (or its ``output``
        subdirectory) cannot be listed; if it has no input file and no
        recognised output; if ``base_dir`` is given and it has no input
        file.
    UnsupportedLayoutError
        If a ``*.toml`` file in it cannot be read or parsed, or is larger
        than 1 MiB (without ``input_file``).
    AmbiguousRunError
        If it holds two or more input files (without ``input_file``).
        With ``input_file``: as :func:`open_run` raises, e.g. when it is
        not a file (a subdirectory, a symlink loop).
    ValueError
        If ``input_file`` lies inside ``directory`` neither lexically
        (through ``directory`` as given or as resolved) nor after
        resolving it, or names ``directory`` itself.
    """
    given = Path(os.path.abspath(os.fspath(directory)))
    directory = _as_directory(directory, "discover_run")
    if input_file is not None:
        name = Path(os.fspath(input_file))
        # inside by the path as given (lexically, through the directory as it
        # was spelled or as resolved), or by the resolved file
        lexical = [Path(os.path.normpath(base / name)) for base in (given, directory)]
        try:
            resolved = lexical[1].resolve()
        except (OSError, RuntimeError) as exc:       # a symlink loop (Python < 3.13)
            raise MissingConfigError("input file {} cannot be resolved ({}: {})".format(
                lexical[1], type(exc).__name__, exc), path=lexical[1]) from None
        inside = [path for path, base in zip(lexical + [resolved],
                                             (given, directory, directory))
                  if path != base and path.is_relative_to(base)]
        if not inside:
            raise ValueError("input_file must name a file in {}; open other inputs "
                             "with open_run (got {})".format(directory, input_file))
        return open_run(inside[0], base_dir=base_dir)

    inputs, ignored = [], {}
    for name in _regular_files(directory):
        if not name.endswith(".toml"):
            continue
        path = directory / name
        raw, why = _read_toml_candidate(path)
        if raw is None:
            raise UnsupportedLayoutError("{}: {}".format(path, why), path=path,
                                         hint=_UNREADABLE_HINT)
        why = _not_an_input(raw)
        if why is None:
            inputs.append(path)
        else:
            ignored[str(path)] = why
    if len(inputs) == 1:
        return open_run(inputs[0], base_dir=base_dir)
    if inputs:
        raise AmbiguousRunError(
            "{} H-wave input files in {}: {}".format(
                len(inputs), directory, ", ".join(str(p) for p in inputs)),
            path=directory, hint="pass input_file=<one of them>")
    if base_dir is not None:
        raise MissingConfigError(
            "base_dir= locates the paths of an input file; this directory has none: "
            "{}".format(directory), path=directory)
    return _config_free_run(directory, ignored)


def _config_free_run(directory, ignored):
    """The run of the output files of ``directory`` (no input file)."""
    searched, problems = [directory], []
    output = directory / _OUTPUT_SUBDIR
    try:
        if os.path.isdir(output) and output.resolve() != directory:
            searched.append(output)
    except (OSError, RuntimeError) as exc:
        problems.append("{} cannot be accessed ({}: {}); not searched".format(
            output, type(exc).__name__, exc))
    found, kinds, unmapped, count = {}, {}, [], {}
    producers = {}
    for where in searched:
        count[where] = 0
        for name in _regular_files(where):
            path = where / name
            try:
                kind = detect_kind(path)
            except ResultsError:                  # vanished, or now a directory
                continue
            kinds[str(path)] = kind.kind
            if kind.key is None:
                unmapped.append(path)
                continue
            found.setdefault(kind.key, []).append(path)
            producers[path] = (kind.key, kind.producers)
            count[where] += 1
    if not found:
        message = "no H-wave input and no recognised output in {}".format(directory)
        if ignored:
            message += "; ignored: " + "; ".join(
                "{} ({})".format(path, why) for path, why in sorted(ignored.items()))
        raise MissingConfigError(message, path=directory,
                                 hint="pass the input TOML file of the run (open_run)")
    candidates = {key: tuple(sorted(paths, key=str)) for key, paths in found.items()}
    outputs = {key: paths[0] for key, paths in candidates.items() if len(paths) == 1}
    output_dir = max(searched, key=lambda where: count[where])  # first on a tie
    meta = {"searched_dirs": tuple(searched),
            "kinds": MappingProxyType(kinds),
            "unmapped": tuple(sorted(unmapped, key=str)),
            "ignored_toml": MappingProxyType(dict(sorted(ignored.items())))}
    _producer_meta(meta, list(producers.values()))
    if "scf_status" not in candidates:
        meta["steps_unchecked"] = True
    if problems:
        meta["problems"] = tuple(problems)
    meta["note"] = _NOTE
    return Run(root=directory, base_dir_source="discovery", run_record=None,
               input_path=None, config=MappingProxyType({}), mode=None,
               spin_orbital=None, output_dir=output_dir,
               outputs=MappingProxyType(outputs), meta=MappingProxyType(meta),
               config_source="none", candidates=MappingProxyType(candidates))
