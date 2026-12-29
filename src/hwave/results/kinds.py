"""The kind of an H-wave output file, decided from its content.

:func:`detect_kind` tells what a file holds and which programs write files
of that kind, from the content only: the members of an ``.npz`` archive and
its 0-d markers, the header of an ``.npy`` file, or the grammar of the first
64 KiB of a text file. The file *name* never decides a kind or an output
key: the block prefix that UHFr puts in front of its eigen and fij file names
(``sz-free_``, ``spin-up_``, ``spin-down_``, ``Sz0_``) is recorded in
``meta["name_prefix"]`` as a hint, and those kinds have no key (the output
key comes from the input file, or from an explicit ``output_key``).

Kinds describe content, not the run that wrote the file: a file with the
same members as a solver output (a start file holding only ``green``, a copy
of an output under another name) has the same kind.

Every kind is decided by independent signature predicates
(:data:`KIND_SIGNATURES`), all evaluated on the same evidence. An output key
is given only when exactly one predicate matches; with none the kind is
``npz_unknown`` or ``text_unknown``, with several it is ``ambiguous``
(``meta["matches"]`` names them) and the key is None. Some kinds are
recognised but never mapped to a key, because their content does not tell
which output or program they are (``gap_text``, ``index_value_text``,
``two_index_value_text``, ``uhfr_eigen``) or because no
reader exists for them yet (the in-process FLEX bond-pairing outputs).

Nothing but the headers, the 0-d members (within fixed size bounds,
:func:`hwave.results._io.bounded_scalars`) and the first 64 KiB of a text
file is read; no array payload is loaded and no pickle is ever unpickled.
"""
import codecs
import dataclasses
import os
import stat
from collections.abc import Callable, Mapping
from pathlib import Path
from types import MappingProxyType

from hwave.results import _io
from hwave.results._frozen import _read_only
from hwave.results.errors import MissingConfigError, MissingOutputError, ResultsError
from hwave.results.status import FORMAT_VERSION as _STATUS_FORMAT_VERSION
from hwave.results.status import KEYS as _STATUS_KEYS
from hwave.results.status import OPTIONAL_KEYS as _STATUS_OPTIONAL_KEYS
from hwave.results.uhf import _INT

__all__ = ["FileKind", "Signature", "detect_kind", "KIND_SIGNATURES", "PRODUCERS",
           "FORMATS", "HEAD_LIMIT"]

#: the programs that write H-wave outputs, in the order ``producers`` lists them
PRODUCERS = ("UHFr", "UHFk", "RPA", "FLEX", "hwave_sc")
#: the values of ``FileKind.format``
FORMATS = ("npz", "npy", "text", "empty", "binary", "unreadable")
#: the number of bytes of a file read to tell its format and text grammar
HEAD_LIMIT = 65536

#: the zip magics of an archive with members, and of an empty archive
_NPZ_MAGIC = (b"PK\x03\x04", b"PK\x05\x06")
_NPY_MAGIC = b"\x93NUMPY"


@dataclasses.dataclass(frozen=True)
class FileKind:
    """What a file holds, decided from its content.

    Attributes
    ----------
    kind : str
        The kind: a name of :data:`KIND_SIGNATURES`, or one of
        ``npz_unknown``, ``text_unknown``, ``ambiguous``, ``npy``, ``empty``,
        ``binary``, ``unreadable``, ``npz_unreadable``, ``npy_unreadable``.
    key : str or None
        The output key (as in ``Run.outputs``) of the kind, or None when the
        content does not establish one.
    producers : tuple of str
        The programs that write files of this kind, a subset of
        :data:`PRODUCERS` in that order; empty when unknown.
    format : str
        One of :data:`FORMATS`.
    evidence : tuple of str
        The archive members or text lines that decided the kind.
    path : Path
        The file examined.
    meta : Mapping
        Details, read-only: ``error`` (``"<ExceptionClass>: <message>"`` of a
        file that cannot be read), ``note`` (what the content cannot tell),
        ``matches`` (the matching kinds of an ``ambiguous`` file, sorted),
        ``name_prefix`` (the UHFr block prefix of the file name of a
        ``uhfr_eigen`` or ``two_index_value_text`` file: a hint only, never
        used for the key), ``bond`` (True for a
        dynamic gap of the bond route), ``omitted_scalars`` (``{member:
        reason}`` of the 0-d members not read).
    """
    kind: str
    key: str | None
    producers: tuple[str, ...]
    format: str
    evidence: tuple[str, ...]
    path: Path
    meta: Mapping[str, object]


@dataclasses.dataclass(frozen=True)
class _Match:
    """A predicate's verdict: the evidence, and the producers and meta when
    they depend on the content (``None`` keeps the table's producers)."""
    evidence: tuple[str, ...]
    producers: tuple[str, ...] | None = None
    meta: tuple[tuple[str, object], ...] = ()


@dataclasses.dataclass(frozen=True)
class Signature:
    """One row of :data:`KIND_SIGNATURES`.

    Attributes
    ----------
    kind : str
        The kind name.
    format : str
        ``"npz"`` or ``"text"``: the evidence the predicate reads.
    key : str or None
        The output key of the kind, or None when the content does not tell
        it.
    producers : tuple of str
        The programs that write the kind; a predicate may narrow it
        (``chi0q``, ``energy``, ``scf_status``).
    predicate : callable
        ``predicate(facts) -> _Match | None`` on the archive members and 0-d
        values, or on the complete text lines and the file name.
    rule : str
        The predicate in words.
    """
    kind: str
    format: str
    key: str | None
    producers: tuple[str, ...]
    predicate: Callable
    rule: str


@dataclasses.dataclass(frozen=True)
class _NpzFacts:
    members: frozenset
    values: Mapping
    name: str


@dataclasses.dataclass(frozen=True)
class _TextFacts:
    lines: tuple[str, ...]
    name: str


def _ordered(producers):
    producers = set(producers)
    return tuple(p for p in PRODUCERS if p in producers)


# ------------------------------------------------------------ npz predicates


def _all(facts, *names):
    return all(name in facts.members for name in names)


def _value(facts, name):
    return facts.values.get(name)


def _p_flex_bond_archive(f):
    return _Match(("bond_archive_schema",)) if _all(f, "bond_archive_schema") else None


_BOND_PAIRING = ("bond_channels", "gap", "iomega", "scf_converged", "state")


def _p_flex_bond_pairing_gap(f):
    return _Match(_BOND_PAIRING) if _all(f, *_BOND_PAIRING) else None


def _p_sc_gap_dynamic(f):
    if not _all(f, "gap", "iomega") or "scf_converged" in f.members \
            or "state" in f.members:
        return None
    if _value(f, "frequency") == "dynamic":
        marker = "frequency"
    elif _value(f, "producer_stage") in ("sc_so_dynamic", "sc_so_bond_dynamic"):
        marker = "producer_stage"
    else:
        return None
    bond = ("bond_channels" in f.members
            or _value(f, "producer_stage") == "sc_so_bond_dynamic")
    meta = (("bond", True),) if bond else ()
    return _Match(tuple(sorted(("gap", "iomega", marker))), meta=meta)


def _p_sc_gap_npz(f):
    if "gap" in f.members and "iomega" not in f.members \
            and _value(f, "producer_stage") == "sc_so_static":
        return _Match(("gap", "producer_stage"))
    return None


def _p_sc_so_bond_gap(f):
    if "gap" in f.members and "iomega" not in f.members \
            and _value(f, "producer_stage") == "sc_so_bond_static":
        return _Match(("gap", "producer_stage"))
    return None


def _p_flex_chiq(f):
    m = f.members
    if {"chiq_s", "chiq_c"} <= m or ("chiq" in m and ("chiq_s" in m or "chiq_c" in m)):
        return _Match(tuple(sorted(name for name in ("chiq", "chiq_c", "chiq_s")
                                   if name in m)))
    return None


def _only(f, present, *absent):
    if present in f.members and not any(name in f.members for name in absent):
        return _Match((present,))
    return None


def _p_flex_chiq_s(f):
    return _only(f, "chiq_s", "chiq_c", "chiq")


def _p_flex_chiq_c(f):
    return _only(f, "chiq_c", "chiq_s", "chiq")


def _p_chiq(f):
    return _only(f, "chiq", "chiq_s", "chiq_c")


def _p_chi0q(f):
    if "chi0q" not in f.members:
        return None
    if "scf_converged" in f.members:
        return _Match(("chi0q", "scf_converged"), producers=("FLEX",))
    return _Match(("chi0q",))


def _p_flex_sigma(f):
    return _Match(("sigma",)) if "sigma" in f.members else None


_FLEX_AXES = ("beta", "freq_index", "matsubara_basis")


def _p_flex_green(f):
    axes = tuple(name for name in _FLEX_AXES if name in f.members)
    if "green" in f.members and axes:
        return _Match(("green",) + axes)
    return None


def _p_uhfk_green(f):
    found = tuple(name for name in ("green", "green_sublattice") if name in f.members)
    if found and not any(name in f.members for name in _FLEX_AXES + ("sigma",)):
        return _Match(found)
    return None


def _p_uhfk_eigen(f):
    names = ("eigenvalue", "eigenvector", "wavevector_index")
    return _Match(names) if _all(f, *names) else None


#: the block prefixes of the UHFr eigen file names (uhfr.py:1300)
_UHFR_BLOCKS = ("sz-free", "spin-up", "spin-down")

_UHFR_EIGEN_NOTE = ("UHFr eigenvectors of one block; the content does not tell "
                    "which block (pass output_key=eigen:<block>, or the input file)")


def _name_prefix(name, prefixes):
    """``(("name_prefix", prefix),)`` for the first of ``prefixes`` that
    ``name`` starts with (followed by ``_``), else ``()``: a hint, never a
    key."""
    for prefix in prefixes:
        if name.startswith(prefix + "_"):
            return (("name_prefix", prefix),)
    return ()


def _p_uhfr_eigen(f):
    if f.members != frozenset(("eigenvalue", "eigenvector")):
        return None
    return _Match(("eigenvalue", "eigenvector"),
                  meta=(("note", _UHFR_EIGEN_NOTE),) + _name_prefix(f.name, _UHFR_BLOCKS))


def _p_uhfk_trans_mod(f):
    return _Match(("trans_mod",)) if "trans_mod" in f.members else None


# ----------------------------------------------------------- text predicates


def _is_float(text):
    try:
        float(text)
    except ValueError:
        return False
    return True


_STATUS_SOLVERS = ("UHFr", "UHFk", "FLEX")


def _p_scf_status(f):
    rows = {}
    for line in f.lines:
        if not line.strip():
            continue
        key, sep, value = line.partition("=")
        key = key.strip()
        if not sep or not key:                # the status reader's grammar
            return None
        rows.setdefault(key, (value.strip(), line))
    if "format_version" not in rows or "solver" not in rows:
        return None
    solver = rows["solver"][0]
    if solver not in _STATUS_SOLVERS:
        return None
    if rows["format_version"][0] == str(_STATUS_FORMAT_VERSION) \
            and not set(rows) <= set(_STATUS_KEYS + _STATUS_OPTIONAL_KEYS):
        return None
    return _Match((rows["format_version"][1], rows["solver"][1]), producers=(solver,))


_ENERGY_NOTE = ("the energy keys do not tell which solver wrote it (UHFk writes "
                "Energy_Total, UHFr Energy_total, FLEX no Energy_* key)")


#: the keys of the energy files besides ``Energy_*``, ``FreeEnergy_*`` and
#: ``ChemicalPotential_*`` (uhfk.py:1497-1535, uhfr.py:1270-1293,
#: flex.py:6136-6145)
_ENERGY_PLAIN_KEYS = ("NCond", "Sz", "Sx", "Sy", "ChemicalPotential")
_ENERGY_PREFIXES = ("Energy_", "FreeEnergy_", "ChemicalPotential_")


def _p_energy(f):
    keys = {}
    for line in f.lines:
        if not line.strip():
            continue
        key, sep, value = line.partition("=")
        key = key.strip()
        if not sep or not key or not _is_float(value.strip()):
            return None
        if key not in _ENERGY_PLAIN_KEYS and not key.startswith(_ENERGY_PREFIXES):
            return None
        keys.setdefault(key, line)
    if "NCond" not in keys or "Sz" not in keys:
        return None
    energy_keys = [key for key in keys
                   if key.startswith("Energy_") or key.startswith("FreeEnergy_")]
    upper, lower = "Energy_Total" in keys, "Energy_total" in keys
    if upper and not lower:
        return _Match((keys["NCond"], keys["Energy_Total"]), producers=("UHFk",))
    if lower and not upper:
        return _Match((keys["NCond"], keys["Energy_total"]), producers=("UHFr",))
    if not energy_keys:
        if "ChemicalPotential" not in keys:     # FLEX always writes it
            return None
        return _Match((keys["NCond"],), producers=("FLEX",))
    return _Match((keys["NCond"],), producers=(), meta=(("note", _ENERGY_NOTE),))


#: the title lines of the hwave_sc eigenvalue files (dynamic: pairing.py:116;
#: static: eliashberg/output.py:204, 226)
EIGENVALUE_TITLES = ("# Dynamic Eliashberg leading eigenvalue", "# Iteration eigenvalue",
                     "# Eigenvalue analysis")
#: the header token of the in-process FLEX bond-pairing eigenvalue file
#: (eliashberg/bond_io.py:1238-1243)
_SCF_TOKEN = "scf_converged="


def _eigenvalue_title(f):
    """``(title line, scf_converged token line or None)``, or None."""
    for index, line in enumerate(f.lines):
        if line.rstrip() in EIGENVALUE_TITLES:
            if not all(prev.startswith("#") for prev in f.lines[:index]):
                return None
            # the header: the comment lines from the top down to the first
            # line that is not a comment (the value line)
            token = None
            for other in f.lines:
                if not other.startswith("#"):
                    break
                if any(word.startswith(_SCF_TOKEN) for word in other[1:].split()):
                    token = other
                    break
            return line, token
    return None


def _p_sc_eigenvalue(f):
    found = _eigenvalue_title(f)
    if found is None or found[1] is not None:
        return None
    return _Match((found[0],))


def _p_flex_bond_pairing_eigenvalue(f):
    found = _eigenvalue_title(f)
    if found is None or found[1] is None:
        return None
    return _Match(found)


_GAP_HEADER = ["#", "kx", "ky", "kz", "Re(sigma_00)"]
_GAP_NOTE = ("hwave_sc gap or FLEX in-process bond-pairing gap; the content does "
             "not tell which")


def _p_gap_text(f):
    for line in f.lines:
        if line.split()[:5] == _GAP_HEADER:
            return _Match((line,), meta=(("note", _GAP_NOTE),))
    return None


def _rows(lines):
    return [line for line in lines if line.strip()]


def _p_print_check(f):
    rows = _rows(f.lines)
    if not rows:
        return None
    for line in rows:
        fields = [field.strip() for field in line.split(",")]
        if len(fields) != 5 or not _INT.fullmatch(fields[0]) \
                or not all(_is_float(field) for field in fields[1:]):
            return None
    return _Match((rows[0],))


def _ints_floats(line, n_int, n_float):
    fields = line.split()
    return (len(fields) == n_int + n_float
            and all(_INT.fullmatch(x) for x in fields[:n_int])
            and all(_is_float(x) for x in fields[n_int:]))


def _rule_line(line):
    text = line.strip()
    return bool(text) and set(text) == {"="}


def _p_uhfr_initial(f):
    lines = f.lines
    if len(lines) < 5 or not all(_rule_line(lines[i]) for i in (0, 2, 3, 4)):
        return None
    head = lines[1].split()
    if len(head) != 2 or head[0] != "NCisAjs" or not _INT.fullmatch(head[1]):
        return None
    if not all(_ints_floats(line, 4, 2) for line in _rows(lines[5:])):
        return None
    return _Match((lines[1],))


_INDEX_NOTE = "UHFr green or UHFk onebodyg; the content does not tell which"


def _p_index_value_text(f):
    rows = _rows(f.lines)
    if rows and all(_ints_floats(line, 4, 2) for line in rows):
        return _Match((rows[0],), meta=(("note", _INDEX_NOTE),))
    return None


#: the file name prefixes of the UHFr fij outputs (uhfr.py:1352, 1372)
_FIJ_PREFIXES = ("sz-free", "Sz0")
_FIJ_NOTE = ("2 integers and 2 floats per line, as UHFr fij; the content does not "
             "tell it (pass output_key=fij, or the input file)")


def _p_two_index_value_text(f):
    rows = _rows(f.lines)
    if not rows or not all(_ints_floats(line, 2, 2) for line in rows):
        return None
    return _Match((rows[0],), meta=(("note", _FIJ_NOTE),)
                  + _name_prefix(f.name, _FIJ_PREFIXES))


def _sig(kind, fmt, key, producers, predicate, rule):
    return kind, Signature(kind, fmt, key, tuple(producers), predicate, rule)


#: the signature predicates, by kind
KIND_SIGNATURES = MappingProxyType(dict([
    _sig("flex_bond_archive", "npz", "longitudinal_bond", ("FLEX",),
         _p_flex_bond_archive, "bond_archive_schema is a member"),
    _sig("flex_bond_pairing_gap", "npz", None, ("FLEX",), _p_flex_bond_pairing_gap,
         "gap, iomega, bond_channels, scf_converged and state are members "
         "(the in-process FLEX bond-pairing archive; no output key yet)"),
    _sig("sc_gap_dynamic", "npz", "eliashberg:gap_dynamic", ("hwave_sc",),
         _p_sc_gap_dynamic,
         "gap and iomega are members, scf_converged and state are not, and "
         "frequency == 'dynamic' or producer_stage is 'sc_so_dynamic' or "
         "'sc_so_bond_dynamic'; meta['bond'] when bond_channels is a member or "
         "producer_stage == 'sc_so_bond_dynamic'"),
    _sig("sc_gap_npz", "npz", "eliashberg:gap_npz", ("hwave_sc",), _p_sc_gap_npz,
         "gap is a member, iomega is not, producer_stage == 'sc_so_static'"),
    _sig("sc_so_bond_gap", "npz", None, ("hwave_sc",), _p_sc_so_bond_gap,
         "gap is a member, iomega is not, producer_stage == 'sc_so_bond_static' "
         "(the spin-orbital bond static gap of hwave_sc; no output key yet)"),
    _sig("flex_chiq", "npz", "chiq", ("FLEX",), _p_flex_chiq,
         "chiq_s and chiq_c are members, or chiq and one of them (the combined "
         "FLEX archive)"),
    _sig("flex_chiq_s", "npz", "chiq_s", ("FLEX",), _p_flex_chiq_s,
         "chiq_s is a member, chiq_c and chiq are not"),
    _sig("flex_chiq_c", "npz", "chiq_c", ("FLEX",), _p_flex_chiq_c,
         "chiq_c is a member, chiq_s and chiq are not"),
    _sig("chiq", "npz", "chiq", ("RPA", "FLEX"), _p_chiq,
         "chiq is a member, chiq_s and chiq_c are not (a spin-orbital FLEX chiq "
         "cannot be told from an RPA chiq by its content)"),
    _sig("chi0q", "npz", "chi0q", ("RPA", "FLEX"), _p_chi0q,
         "chi0q is a member; FLEX only when scf_converged is a member"),
    _sig("flex_sigma", "npz", "sigma", ("FLEX",), _p_flex_sigma, "sigma is a member"),
    _sig("flex_green", "npz", "green", ("FLEX",), _p_flex_green,
         "green is a member with one of freq_index, beta, matsubara_basis"),
    _sig("uhfk_green", "npz", "green", ("UHFk",), _p_uhfk_green,
         "green or green_sublattice is a member, none of freq_index, beta, "
         "matsubara_basis, sigma is"),
    _sig("uhfk_eigen", "npz", "eigen", ("UHFk",), _p_uhfk_eigen,
         "eigenvalue, eigenvector and wavevector_index are members"),
    _sig("uhfr_eigen", "npz", None, ("UHFr",), _p_uhfr_eigen,
         "the members are exactly eigenvalue and eigenvector (a UHFr eigen "
         "block; the content does not tell which block, so no key)"),
    _sig("uhfk_trans_mod", "npz", "rpa", ("UHFk",), _p_uhfk_trans_mod,
         "trans_mod is a member"),
    _sig("scf_status", "text", "scf_status", _STATUS_SOLVERS, _p_scf_status,
         "every non-blank line is key = value, format_version and solver are "
         "keys, the solver one of UHFr, UHFk, FLEX (the producer); for format "
         "version 1 every key is a key of that version"),
    _sig("energy", "text", "energy", ("UHFr", "UHFk", "FLEX"), _p_energy,
         "every non-blank line is key = <float>, every key is NCond, Sz, Sx, Sy, "
         "ChemicalPotential or starts with Energy_, FreeEnergy_ or "
         "ChemicalPotential_, and NCond and Sz are keys; UHFk with Energy_Total, "
         "UHFr with Energy_total, FLEX with ChemicalPotential and no Energy_* or "
         "FreeEnergy_* key, else no producer"),
    _sig("sc_eigenvalue", "text", "eliashberg:eigenvalue", ("hwave_sc",),
         _p_sc_eigenvalue,
         "an eigenvalue title is a whole line, every line before it is a "
         "comment, and no comment has a scf_converged= token"),
    _sig("flex_bond_pairing_eigenvalue", "text", None, ("FLEX",),
         _p_flex_bond_pairing_eigenvalue,
         "as sc_eigenvalue, with a scf_converged= header token (the in-process "
         "FLEX bond-pairing file; no output key yet)"),
    _sig("gap_text", "text", None, ("FLEX", "hwave_sc"), _p_gap_text,
         "a '# kx ky kz Re(sigma_00) ...' header line (hwave_sc gap.dat and the "
         "in-process gap_bond_<eta>.dat share it)"),
    _sig("print_check", "text", "print_check", ("UHFr", "UHFk"), _p_print_check,
         "every line has 5 comma-separated fields, an integer then 4 floats"),
    _sig("uhfr_initial", "text", "initial", ("UHFr",), _p_uhfr_initial,
         "lines 1, 3, 4, 5 are runs of '=', line 2 is 'NCisAjs <int>', then 4 "
         "integers and 2 floats per line"),
    _sig("index_value_text", "text", None, ("UHFr", "UHFk"), _p_index_value_text,
         "every line is 4 integers and 2 floats (UHFr green or UHFk onebodyg)"),
    _sig("two_index_value_text", "text", None, ("UHFr",), _p_two_index_value_text,
         "every line is 2 integers and 2 floats (UHFr fij; the content does not "
         "tell it, so no key)"),
]))

#: the two kinds a gap archive with only part of the FLEX convergence record
#: could be
_MIXED_GAP = ("flex_bond_pairing_gap", "sc_gap_dynamic")


# ------------------------------------------------------------------ reading


def _read_head(path, limit=HEAD_LIMIT):
    """``(the first limit bytes of path, whether the end of the file was
    reached)``; the only place where the content of a text file is read
    (archives are told by their first six bytes, read on their own)."""
    with open(path, "rb") as fh:
        head = fh.read(limit)
        eof = len(head) < limit or fh.read(1) == b""
    return head, eof


def _error(exc):
    return "{}: {}".format(type(exc).__name__, exc)


def _make(path, kind, key, producers, fmt, evidence=(), meta=None):
    return FileKind(kind=kind, key=key, producers=_ordered(producers), format=fmt,
                    evidence=tuple(evidence), path=path,
                    meta=_read_only(dict(meta or {})))


def _failed(path, kind, fmt, exc):
    return _make(path, kind, None, (), fmt, meta={"error": _error(exc)})


def _decide(path, fmt, facts, unknown, mixed=False, extra_meta=None):
    """The FileKind from the signature predicates of ``fmt`` on ``facts``."""
    extra_meta = dict(extra_meta or {})
    matches = []
    for sig in KIND_SIGNATURES.values():
        if sig.format != fmt:
            continue
        found = sig.predicate(facts)
        if found is not None:
            matches.append((sig, found))
    if not mixed:
        if not matches:
            return _make(path, unknown, None, (), fmt, meta=extra_meta)
        if len(matches) == 1:
            sig, found = matches[0]
            key = sig.key
            producers = sig.producers if found.producers is None else found.producers
            meta = dict(found.meta)
            meta.update(extra_meta)
            return _make(path, sig.kind, key, producers, fmt, found.evidence, meta)
    names, producers, evidence = set(), set(), []
    if mixed:
        names |= set(_MIXED_GAP)
        producers |= {"FLEX", "hwave_sc"}
        evidence += [m for m in ("bond_channels", "gap", "iomega", "scf_converged",
                                 "state") if m in facts.members]
    for sig, found in matches:
        names.add(sig.kind)
        producers |= set(sig.producers if found.producers is None else found.producers)
        evidence += [e for e in found.evidence if e not in evidence]
    extra_meta["matches"] = tuple(sorted(names))
    if fmt == "npz":
        evidence = sorted(set(evidence))
    return _make(path, "ambiguous", None, producers, fmt, evidence, extra_meta)


def _mixed_gap_markers(members):
    """A gap archive with only part of the FLEX convergence record: one of
    scf_converged and state, or both without bond_channels."""
    if not {"gap", "iomega"} <= members:
        return False
    scf, state = "scf_converged" in members, "state" in members
    return scf != state or (scf and state and "bond_channels" not in members)


def _npz_kind(path):
    try:
        headers = _io.member_headers(path)
        values, omitted = _io.bounded_scalars(path)
    except MissingOutputError as exc:          # removed while being read
        return _failed(path, "unreadable", "unreadable", exc)
    except ResultsError as exc:
        return _failed(path, "npz_unreadable", "npz", exc)
    except OSError as exc:
        return _failed(path, "unreadable", "unreadable", exc)
    # an omitted member is present for the membership tests (its name is in
    # the header listing) and absent only for the value tests
    members = frozenset(headers)
    facts = _NpzFacts(members=members, values=MappingProxyType(values), name=path.name)
    meta = {"omitted_scalars": dict(omitted)} if omitted else {}
    return _decide(path, "npz", facts, "npz_unknown",
                   mixed=_mixed_gap_markers(members), extra_meta=meta)


def _npy_kind(path):
    from hwave.solver.npy_header import read_npy_header
    try:
        with open(path, "rb") as fh:
            read_npy_header(fh)
    except OSError as exc:
        return _failed(path, "unreadable", "unreadable", exc)
    except Exception as exc:                  # malformed or unknown header
        return _failed(path, "npy_unreadable", "npy", exc)
    return _make(path, "npy", None, (), "npy")


def _text_lines(head, eof):
    """The complete lines of the head (the last, cut line dropped unless the
    head reached the end of the file), or None when it is not UTF-8."""
    try:
        text = codecs.getincrementaldecoder("utf-8")(errors="strict").decode(
            head, final=eof)
    except UnicodeDecodeError:
        return None
    lines = text.split("\n")
    if not eof or lines[-1] == "":
        lines = lines[:-1]
    return tuple(line[:-1] if line.endswith("\r") else line for line in lines)


def detect_kind(path):
    """The :class:`FileKind` of the file ``path``, from its content.

    The format comes from the first bytes: an ``.npz`` archive (zip magic),
    an ``.npy`` file, an empty file, UTF-8 text, or else binary. Archives are
    classified from their member names and 0-d markers, text files from the
    complete lines of their first 64 KiB, by the predicates of
    :data:`KIND_SIGNATURES`; ``.npy`` files are of kind ``npy`` (bond
    sidecars belong to the archive that names them). Empty and binary files
    are never mapped to a key.

    Every failure to read the file is a kind with ``meta["error"]``:
    ``unreadable`` (an OSError, or not a regular file), ``npz_unreadable`` (a
    zip that cannot be opened or listed, a bad entry, an ``.npy`` header that
    cannot be parsed; also an OSError raised inside the zip layer, which
    happens only when the file changes or loses its permissions between the
    first read and the archive read) and ``npy_unreadable``. 0-d members that
    are not read (object, structured, subarray or too large:
    ``meta["omitted_scalars"]``) are present for the membership tests and
    absent for the value tests; the archive is classified from that
    evidence, never refused for them.

    Raises
    ------
    MissingOutputError
        If ``path`` does not exist.
    MissingConfigError
        If ``path`` is a directory (use ``discover_run(directory)``).
    """
    path = Path(path)
    try:
        info = os.stat(path)
    except ValueError:                            # a NUL character
        raise MissingOutputError("file not found: {!r} is not a valid path".format(
            str(path)), path=path) from None
    except FileNotFoundError as exc:
        if not os.path.lexists(path):
            raise MissingOutputError("file not found: {}".format(path),
                                     path=path) from None
        return _failed(path, "unreadable", "unreadable", exc)   # broken link
    except OSError as exc:
        return _failed(path, "unreadable", "unreadable", exc)
    if stat.S_ISDIR(info.st_mode):
        raise MissingConfigError("{} is a directory".format(path), path=path,
                                 hint="use discover_run(directory)")
    if not stat.S_ISREG(info.st_mode):
        return _make(path, "unreadable", None, (), "unreadable",
                     meta={"error": "OSError: {} is not a regular file".format(path)})
    if info.st_size == 0:
        return _make(path, "empty", None, (), "empty")
    try:
        with open(path, "rb") as fh:
            magic = fh.read(len(_NPY_MAGIC))
    except OSError as exc:
        return _failed(path, "unreadable", "unreadable", exc)
    if magic.startswith(_NPZ_MAGIC):
        return _npz_kind(path)
    if magic.startswith(_NPY_MAGIC):
        return _npy_kind(path)
    try:
        head, eof = _read_head(path, HEAD_LIMIT)
    except OSError as exc:
        return _failed(path, "unreadable", "unreadable", exc)
    if not head:
        return _make(path, "empty", None, (), "empty")
    lines = _text_lines(head, eof)
    if lines is None:
        return _make(path, "binary", None, (), "binary")
    return _decide(path, "text", _TextFacts(lines=lines, name=path.name), "text_unknown")
