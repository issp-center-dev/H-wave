"""The eigenvalues and gaps of hwave_sc (the linearized Eliashberg solver).

hwave_sc reads the input file of the run that produced its susceptibilities
(RPA or FLEX) plus an ``[eliashberg]`` table, and never reads ``[mode]
mode``, so any mode is accepted here (also ``"SC"``). Its outputs
(eliashberg/static.py ``_read_static_options``; dynamic.py
``write_dynamic_outputs``; dynamic_so.py ``write_outputs``):

* the eigenvalue file, ``[eliashberg] output_eigenvalue`` (default
  ``eigenvalue.dat``): read by :func:`read_pairing_eigenvalues`;
* the gap: ``output_gap`` (default ``gap.dat``) in static runs that are
  not spin-orbital; the archive ``gap.npz`` (the gap name with ``.npz``) in
  static spin-orbital runs; the fixed ``gap_dynamic.npz`` in dynamic runs.
  Read by :func:`read_pairing_gap`.

The eigen reporting contract (PR #316): the reported eigenvalue is the
largest real part of the requested sector (the configured ``pairing_type``;
the fermion-antisymmetric sector in spin-orbital runs), or NaN when the
eigen-solver did not converge or, in the dynamic solver, no computed state
belongs to the channel. Then ``eigen_converged = false`` is written,
every output is still written, and ``hwave_sc`` exits with status 3
(eliashberg/static.py ``EXIT_EIGEN_NOT_CONVERGED``). One exception: a
dynamic run with a ``seed_eigenvector`` and a shift-invert method reports
the seed-tracked branch instead (issue #392); both readers then set
``meta["seed_tracked_branch"] = True``. Eigenvalue files
without ``eigen_converged`` were written before the contract: their value
may be the norm of a power iteration that did not converge, and they are
read only with ``legacy=True``.

Legacy table, one row per marker (``legacy=False`` refuses every absent
marker):

* eigenvalue file, ``eigen_converged``: ``converged = None`` with the note
  :data:`LEGACY_EIGEN_NOTE` in ``meta["legacy_notes"]`` and ``notes``;
* eigenvalue file, ``# leading_eigenvalue`` (only in a file without
  ``eigen_converged`` and with an eigenvalue analysis, written by
  ``solver_mode = "eigenvalue"`` or ``"both"`` before the contract): the
  value line is taken, with the note :data:`LEGACY_LEADING_NOTE`. A file
  with ``eigen_converged`` and an analysis but without the line is refused,
  also with ``legacy=True``;
* ``gap_dynamic.npz``, ``momentum_convention``: assumed ``e_plus_ikR``;
* ``gap_dynamic.npz``, ``eigen_converged``: follows the eigenvalue-file
  row; ``axis_order`` and ``normalization``: assumed to be the current
  writer's values, with a note. A gap shape that disagrees with the input
  is refused in every case.

The static gaps (``gap.dat``, ``gap.npz``) carry no momentum marker and
need none: their k mesh is ``k_i = 2 pi i / N`` (eliashberg/static.py
``_build_hamiltonian``), stored as fractions ``i / N`` in
:attr:`PairingGap.k_fractional`.

``[mode.param]`` keys ``T`` and ``Nmat`` are read with their exact case, as
hwave_sc reads them (a plain dict); a key in another case is not used, as in
hwave_sc. ``CellShape`` and ``SubShape`` are read case-insensitively, as
hwave_sc reads them.
"""
from __future__ import annotations

import dataclasses
import math
import re
from collections.abc import Mapping
from pathlib import Path
from types import MappingProxyType
from typing import Optional

import numpy as np

from hwave.results import _io
from hwave.results._frozen import _freeze
from hwave.results._lattice import (
    ScLattice, _sc_param, refuse_duplicate_shape_keys, sc_geometry, sc_mesh)
from hwave.results.axes import FrequencyAxis
from hwave.results.errors import UnsupportedLayoutError
from hwave.results.provenance import Provenance, check_same_run, read_provenance
from hwave.results.run import as_run

__all__ = ["PairingEigenvalues", "read_pairing_eigenvalues", "PairingGap",
           "read_pairing_gap", "LEGACY_EIGEN_NOTE", "LEGACY_LEADING_NOTE",
           "LEGACY_STATE_NOTE", "LAST_ITERATE_NOTE", "ITERATION_GAP_NOTE",
           "NOT_EIGENVECTOR_NOTE", "NOT_CONVERGED_NOTE"]

MOMENTUM_CONVENTION = _io.MOMENTUM_CONVENTION

_LEGACY_HINT = "pass legacy=True to read it with the assumption listed in meta"
_REGENERATE = "regenerate the file with the current H-wave"
_SAME_RUN_HINT = ("read the outputs of one hwave_sc run; rerun hwave_sc with this "
                  "input")
_T_HINT = "H-wave requires [mode.param] T > 0"

#: the legacy note of an eigenvalue file without ``eigen_converged``
LEGACY_EIGEN_NOTE = ("written before the eigen reporting contract; the value may be "
                     "the norm of a non-converged iteration, not an eigenvalue")
#: the legacy note of a pre-contract analysis file without
#: ``# leading_eigenvalue``
LEGACY_LEADING_NOTE = ("the file records no leading eigenvalue; the value line is "
                       "taken, and it may be the iteration's or a table row of the "
                       "other parity")
#: the note of a gap whose power iteration did not converge
#: (``eigenvalue_selection = "iteration"``, and every static gap.dat run)
LAST_ITERATE_NOTE = ("eigen_converged = false: the gap of the power iteration is not "
                     "certified as an eigenvector of the requested channel")
#: the note of a dynamic gap whose eigenvalue solve gave no certified leader
#: (``eigenvalue_selection = "not-converged"``) or whose selection is not
#: recorded (an older archive)
NOT_EIGENVECTOR_NOTE = ("eigen_converged = false: the stored gap is not a "
                        "converged channel eigenvector")
#: the note of a "both" gap whose analysis failed after a converged power
#: iteration: the gap written is the iteration's (static.py:1166-1172)
ITERATION_GAP_NOTE = ("eigen_converged = false: the eigenvalue analysis did not "
                      "converge; the gap is the converged power iteration's, not "
                      "an eigenvector of the analysis")
#: the note of a result with eigen_converged = false
#: a spin-orbital eigenvalue file without ``state_beta`` (legacy=True)
LEGACY_STATE_NOTE = ("the spin-orbital file records no state_beta (written before "
                     "hwave_sc recorded its state); its temperature is not checked")
NOT_CONVERGED_NOTE = ("eigen_converged = false: hwave_sc reports no eigenvalue "
                      "(the leading value is NaN) and exits with status 3")
_PARITY_SECTOR_NOTE = (
    "no k-parity residual: the same-frequency relation Delta(k) = p Delta^T(-k) "
    "holds only in the even-frequency channel sector (sector_selection = "
    "\"channel\"); see sector_weights")
_ZERO_GAP_NOTE = "no k-parity residual: the gap is zero everywhere"

#: the first lines of the eigenvalue files: the dynamic writers
#: (dynamic.py ``write_eigenvalue_file``, dynamic_so.py ``write_outputs``)
#: start with this line; the static writer (output.py ``_save_results``)
#: writes the two section headers
_DYNAMIC_TITLE = "# Dynamic Eliashberg leading eigenvalue"
_ITERATION_TITLE = "# Iteration eigenvalue"
_ANALYSIS_TITLE = "# Eigenvalue analysis"

#: the header grammars of the eigenvalue files: ``# key = value`` (static
#: and the provenance lines), ``# key: value`` (``eigenvalue_selection``),
#: ``# key=value`` (dynamic ``eigen_converged``, ``sector_selection``) and
#: ``# name k1=v1 k2=v2 ...`` (``gap_sector_weights``)
_KV = re.compile(r"^# ([A-Za-z_]\w*) = (.*)$")
_COLON = re.compile(r"^# ([A-Za-z_]\w*): (.*)$")
_TOKEN = re.compile(r"^# ([A-Za-z_]\w*)=(\S*)$")
_TOKENS = re.compile(r"^# ([A-Za-z_]\w*)((?:\s+[A-Za-z_]\w*=\S+)+)$")
#: a line of ``key=value`` tokens only (dynamic.py ``zero_chi_s=...
#: zero_chi_c=...``)
_TOKENS_ONLY = re.compile(r"^# ([A-Za-z_]\w*=\S+(?:\s+[A-Za-z_]\w*=\S+)+)$")
#: a ``# rpa_pole_q_<channel>=(qx, qy, qz)`` line of a dynamic file (its
#: value has blanks, so no token rule above matches it)
_POLE_Q = re.compile(r"^# (rpa_pole_q_[A-Za-z]\w*)=(\([^()]*\))$")
#: the static RPA pole provenance (issues #345, #397): written only past
#: the pole
_POLE_FLAG = "rpa_past_pole"
_POLE_INDICATOR = "rpa_pole_indicator_"
_POLE_Q_PREFIX = "rpa_pole_q_"
#: the column header of the eigenvalue table (output.py ``_save_results``,
#: dynamic.py ``write_eigenvalue_file``, dynamic_so.py ``write_outputs``)
_TABLE_HEADER = re.compile(r"^# index\s{2,}Re\(eigenvalue\)")

#: the table columns: header text -> column name
_COLUMNS = {"index": "index", "Re(eigenvalue)": "re", "Im(eigenvalue)": "im",
            "|eigenvalue|": "abs"}
_WEIGHT_COLUMNS = ("w_psi", "w_dx", "w_dy", "w_dz", "w_even_w", "w_odd_w")
_INT_COLUMNS = ("index", "match")
#: the text of an integer table entry (ASCII digits only)
_INT_TEXT = re.compile(r"[+-]?[0-9]+")

#: the axis_order and normalization markers of gap_dynamic.npz
#: (dynamic.py ``write_dynamic_outputs``; dynamic_so.py ``write_outputs``)
_AXIS_ORDER = {False: "(orb1, orb2, kx, ky, kz, iomega)",
               True: "(A, B, kx, ky, kz, iomega), A = spin * norb_phys + orb"}
_NORMALIZATION = {
    False: ("L2-normalized over all (orb,k,iomega) components; global phase fixes "
            "the largest-|magnitude| component real-positive (lexicographic "
            "(orb1,orb2,kx,ky,kz,iomega) tie-break)"),
    True: ("L2-normalized over all (A,B,k,iomega) components; global phase fixes "
           "the largest-|magnitude| component real-positive (lexicographic "
           "tie-break)"),
}
#: the provenance stages of the spin-orbital gap archives read here
#: (fingerprint.py ``KIND_STAGES``); a dynamic run with bond_channels = true
#: writes ``sc_so_bond_dynamic`` (:func:`_so_members`)
_SO_STAGES = {"static": "sc_so_static", "dynamic": "sc_so_dynamic"}
#: |T_file - T| <= _T_RTOL * T for the temperature stored in gap_dynamic.npz
_T_RTOL = 1e-12
#: iomega must equal (2j + 1 - nmat) pi T within this relative tolerance
_IOMEGA_RTOL = 1e-12
#: the k mesh of the spin-orbital archives: linspace(0, 2 pi, N) within this
_K_ATOL = 1e-12
#: a gap.dat k must lie within ``_K_DAT_TOL + 1e-8 N`` of a mesh point, in
#: units of 2 pi / N: the writer prints 8 decimals (an error of 5e-9 in k,
#: 8e-10 N in these units), so the bound grows with N
_K_DAT_TOL = 1e-6
#: the eigenvalue file and gap_dynamic.npz agree within rel or abs (the
#: 8-digit text format)
_EIG_RTOL = 1e-7
_EIG_ATOL = 1e-12


def _bad(path, message, hint=_REGENERATE):
    return UnsupportedLayoutError("{}: {}".format(path, message), path=path, hint=hint)


def _note(marker, assumed, text):
    return {"marker": marker, "assumed": assumed, "text": text}


# ------------------------------------------------------------- the inputs


def _frequency(run):
    value = run.eliashberg("frequency", "static")
    if value not in ("static", "dynamic"):
        raise UnsupportedLayoutError(
            "[eliashberg] frequency = {!r} in {}; hwave_sc reads \"static\" or "
            "\"dynamic\"".format(value, run.input_path), path=run.input_path)
    return value


def _bond_dynamic(run):
    """Whether hwave_sc takes its bond-resolved dynamic route for ``run``
    (static.py ``main``: frequency = "dynamic" and ``[eliashberg]
    bond_channels``, read with ``config._bond_bool_option``; spin-orbital
    runs take the spin-orbital dynamic solver before)."""
    return not run._sc_spin_orbital and _dynamic_bond_channels(run)


def _dynamic_bond_channels(run):
    """``[eliashberg] bond_channels`` of a run with frequency = "dynamic"
    (False with any other frequency)."""
    if run.eliashberg("frequency", "static") != "dynamic":
        return False
    from hwave.solver.eliashberg.config import _bond_bool_option
    try:
        return _bond_bool_option({"bond_channels": run.eliashberg("bond_channels", False)},
                                 "bond_channels", False)
    except ValueError as exc:
        raise UnsupportedLayoutError(
            "[eliashberg] bond_channels in {}: {}".format(run.input_path, exc),
            path=run.input_path) from None


def _pairing_type(run):
    # exact values, except on the bond-resolved dynamic route, where hwave_sc
    # reads str(value).lower() (bond_io.py ``solve_dynamic_bond``): "Singlet"
    # runs there; the other routes compare the value as written
    value = run.eliashberg("pairing_type", "singlet")
    if _bond_dynamic(run):
        value = str(value).lower()
    if value not in ("singlet", "triplet"):
        raise UnsupportedLayoutError(
            "[eliashberg] pairing_type = {!r} in {}; this reader reads \"singlet\" "
            "or \"triplet\"".format(value, run.input_path), path=run.input_path)
    return value


def _config_T(run, path):
    """The configured T, which must be finite and > 0 (refused naming
    ``path``, the file whose check needs it)."""
    T = _sc_param(run, "T", path=path)
    if (not isinstance(T, (int, float, np.integer, np.floating))
            or isinstance(T, (bool, np.bool_)) or not math.isfinite(T) or T <= 0):
        raise UnsupportedLayoutError(
            "the temperature [mode.param] T = {!r} of the run of {} is not a finite "
            "number > 0".format(T, path), path=path, hint=_T_HINT)
    return float(T)


def _config_nmat(run, path):
    """The configured Nmat (hwave_sc's default 1024, eliashberg/io.py
    ``_DEFAULT_NMAT``), a positive even integer."""
    nmat = _sc_param(run, "Nmat", 1024)
    if (isinstance(nmat, (bool, np.bool_)) or not isinstance(nmat, (int, np.integer))
            or nmat <= 0 or nmat % 2):
        raise UnsupportedLayoutError(
            "[mode.param] Nmat = {!r} of the run of {} is not a positive even "
            "integer".format(nmat, path), path=path,
            hint="H-wave requires an even integer Nmat")
    return int(nmat)


def _mesh(run):
    """The k mesh of hwave_sc (:func:`hwave.results._lattice.sc_mesh`)."""
    return sc_mesh(run)


def _geometry_norb(run):
    """The orbitals of the Geometry file, as hwave_sc reads it: the
    ``[file.input.interaction]`` key in any case, joined to that table's
    ``path_to_input`` (eliashberg/io.py, ``QLMSkInput``; the RPA rules of
    :func:`hwave.results._io.input_file_path`). Spin-orbital runs count
    spin-orbitals. The mesh is not checked
    (:func:`hwave.results._lattice.sc_geometry`)."""
    return sc_geometry(run).norb


def _expected_n(run, path, norb_phys=None, *, geometry_norb=None):
    """The gap's orbital dimension: the Geometry norb, or ``2 norb_phys`` in
    spin-orbital runs (``norb_phys`` stored in the archive must be half the
    Geometry's count). ``geometry_norb``, when given, is the Geometry norb
    already read (the Geometry is then not read again)."""
    norb = _geometry_norb(run) if geometry_norb is None else geometry_norb
    if norb_phys is None:
        return norb
    if 2 * norb_phys != norb:
        raise _bad(path, "norb_phys = {} but the Geometry of {} declares {} "
                   "spin-orbitals".format(norb_phys, run.input_path, norb),
                   hint="read the file with the input of the run that wrote it")
    return norb


# ------------------------------------------------------ the eigenvalue file


@dataclasses.dataclass(frozen=True)
class PairingEigenvalues:
    """The eigenvalue file of a hwave_sc run (module text).

    Attributes
    ----------
    leading : float
        The reported eigenvalue (its real part): the largest real part of
        the requested sector, NaN when hwave_sc did not converge; for a
        seeded shift-invert dynamic run the seed-tracked branch
        (``meta["seed_tracked_branch"]``). The
        ``# leading_eigenvalue`` line when the file has one (static runs
        with an eigenvalue analysis); otherwise the value line (static
        ``solver_mode = "iteration"`` and dynamic runs, where it is the
        reported value). Never the iteration scalar of a ``"both"`` run and
        never the table maximum, whose rows may be of the other parity.
    leading_imag : float
        Its imaginary part; 0.0 when the file records only the real value
        (NaN when ``leading`` is NaN).
    converged : bool or None
        ``eigen_converged``; None for a legacy file (``legacy=True``).
    status : str
        ``"converged"``, ``"not_converged"`` or ``"unknown"`` (legacy).
    iteration_converged : bool or None
        ``solver_mode = "both"`` only: the power iteration's own verdict,
        which may differ from ``converged`` (that of the analysis).
    frequency : str
        ``"static"`` or ``"dynamic"``.
    channel : str or None
        The configured ``pairing_type``; None in spin-orbital runs, whose
        pairing is spin-mixed.
    spin_orbital : bool
    iteration_value : float or None
        The power iteration's value after ``# Iteration eigenvalue``:
        static ``solver_mode = "iteration"`` and ``"both"`` only. None in
        ``"eigenvalue"`` mode (the line there repeats the analysis' leader),
        in dynamic runs and in legacy analysis files (whose value line
        cannot be attributed).
    table : Mapping[str, ndarray]
        Read-only. The eigenvalue table by column: ``index``, ``re``,
        ``im``, ``abs``, and ``match`` (1 = in the channel's sector),
        ``w_psi``, ``w_dx``, ``w_dy``, ``w_dz``, ``w_even_w``, ``w_odd_w``
        when the file has them. Empty without an eigenvalue analysis.
    header : Mapping[str, str]
        Read-only. Every ``# key = value`` line, ``# key: value`` line and
        ``key=value`` token (a line ``# name k1=v1 k2=v2`` gives ``name``,
        with the rest of the line, and each token).
    notes : tuple of str
        The comment lines that are not headers, the legacy note, and
        :data:`NOT_CONVERGED_NOTE` when ``converged`` is false.
    source : Path
    meta : dict
        ``legacy_notes``, ``layout`` (``"iteration"``, ``"analysis"``
        (``solver_mode = "eigenvalue"``), ``"iteration+analysis"``
        (``"both"``), ``"legacy_analysis"`` or ``"dynamic"``),
        ``match_meaning`` (the text of the ``match`` column header),
        ``eigenvalue_selection`` (the ``# eigenvalue_selection:`` header,
        None when absent) and ``seed_tracked_branch`` (True when the file
        carries the seed-tracked-branch note of a seeded shift-invert
        dynamic run). When the run was past the static RPA pole (the
        ``rpa_past_pole`` header, written only then, issues #345 and #397):
        ``rpa_past_pole`` (True) and ``rpa_pole`` (``{channel:
        {"indicator": float, "q": (qx, qy, qz)}}``); both are absent
        otherwise, also for a file written before the check.
    """
    leading: float
    leading_imag: float
    converged: Optional[bool]
    status: str
    iteration_converged: Optional[bool]
    frequency: str
    channel: Optional[str]
    spin_orbital: bool
    iteration_value: Optional[float]
    table: Mapping
    header: Mapping
    notes: tuple
    source: Path
    meta: dict


def _float(path, lineno, text):
    try:
        return float(text)
    except ValueError:
        raise _bad(path, "line {}: {!r} is not a number".format(lineno, text)) from None


def _table_columns(path, lineno, line):
    names = []
    meaning = None
    for part in re.split(r"\s{2,}", line[1:].strip()):
        if part in _COLUMNS:
            names.append(_COLUMNS[part])
        elif part.startswith("match(") and part.endswith(")"):
            names.append("match")
            meaning = part[len("match("):-1]
        elif part in _WEIGHT_COLUMNS:
            names.append(part)
        else:
            raise _bad(path, "line {}: unknown column {!r} in the eigenvalue table "
                       "header".format(lineno, part))
    if names[:4] != ["index", "re", "im", "abs"] or len(set(names)) != len(names):
        raise _bad(path, "line {}: the eigenvalue table header {!r} is not "
                   "'index Re Im |eigenvalue| ...'".format(lineno, line))
    return names, meaning


def _parse_eigenvalue_file(path):
    """The lines of the eigenvalue file ``path``: header, notes, value
    lines, the table and the section titles, with line numbers."""
    try:
        lines = Path(path).read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeDecodeError) as exc:
        raise UnsupportedLayoutError("{} cannot be read as text: {}".format(path, exc),
                                     path=path) from None
    header, where, notes, titles, values = {}, {}, [], {}, []
    columns, meaning, rows = None, None, []

    def put(key, value, lineno):
        if key in header and header[key] != value:
            raise _bad(path, "{} is given twice with different values (line {}: {!r}, "
                       "line {}: {!r})".format(key, where[key], header[key], lineno,
                                               value))
        header.setdefault(key, value)
        where.setdefault(key, lineno)

    for lineno, raw in enumerate(lines, start=1):
        line = raw.rstrip()
        if not line.strip():
            continue
        if not line.startswith("#"):
            if columns is None:
                values.append((lineno, line.strip()))
                continue
            parts = line.split()
            if len(parts) != len(columns):
                raise _bad(path, "line {} has {} columns, but the eigenvalue table "
                           "has {} ({})".format(lineno, len(parts), len(columns),
                                                " ".join(columns)))
            rows.append([(int(p) if name in _INT_COLUMNS and _INT_TEXT.fullmatch(p)
                          else _float(path, lineno, p)) for name, p in zip(columns, parts)])
            continue
        if columns is not None:
            raise _bad(path, "line {}: a comment line inside the eigenvalue table"
                       .format(lineno))
        if line in (_DYNAMIC_TITLE, _ITERATION_TITLE, _ANALYSIS_TITLE):
            if line in titles:
                raise _bad(path, "line {} repeats {!r} (line {})".format(
                    lineno, line, titles[line]))
            titles[line] = lineno
        elif _TABLE_HEADER.match(line):
            columns, meaning = _table_columns(path, lineno, line)
        elif _KV.match(line):
            m = _KV.match(line)
            put(m.group(1), m.group(2).strip(), lineno)
        elif _COLON.match(line):
            m = _COLON.match(line)
            put(m.group(1), m.group(2).strip(), lineno)
        elif _POLE_Q.match(line):
            m = _POLE_Q.match(line)
            put(m.group(1), m.group(2), lineno)
        elif _TOKEN.match(line):
            m = _TOKEN.match(line)
            put(m.group(1), m.group(2), lineno)
        elif _TOKENS_ONLY.match(line):
            for token in _TOKENS_ONLY.match(line).group(1).split():
                key, _, value = token.partition("=")
                put(key, value, lineno)
        elif _TOKENS.match(line):
            m = _TOKENS.match(line)
            put(m.group(1), m.group(2).strip(), lineno)
            for token in m.group(2).split():
                key, _, value = token.partition("=")
                put(key, value, lineno)
        else:
            notes.append(line[1:].strip())
    for name in _INT_COLUMNS:
        if columns is not None and name in columns:
            j = columns.index(name)
            for row in rows:
                if not isinstance(row[j], int):
                    raise _bad(path, "the {} column holds a non-integer value {!r}"
                               .format(name, row[j]))
    table = {}
    if columns is not None:
        data = list(zip(*rows)) if rows else [()] * len(columns)
        for name, col in zip(columns, data):
            dtype = np.int64 if name in _INT_COLUMNS else float
            table[name] = np.array(col, dtype=dtype)
    return dict(header=header, where=where, notes=notes, titles=titles,
                values=values, columns=columns, meaning=meaning, table=table)


def _flag(path, header, where, key):
    if key not in header:
        return None
    value = header[key]
    if value not in ("true", "false"):
        raise _bad(path, "line {}: {} = {!r}, expected true or false".format(
            where[key], key, value))
    return value == "true"


def _pole_q_text(path, lineno, key, text):
    parts = text.strip().strip("()").split(",")
    try:
        q = tuple(float(x) for x in parts)
    except ValueError:
        q = ()
    if len(q) != 3 or not all(math.isfinite(x) for x in q):
        raise _bad(path, "line {}: {} = {!r} is not '(qx, qy, qz)'".format(lineno, key, text))
    return q


def _pole_from_header(path, header, where):
    """``{"rpa_past_pole": True, "rpa_pole": {channel: {"indicator",
    "q"}}}`` from the header of an eigenvalue file past the static RPA
    pole (issues #345, #397), else ``{}`` (the keys are written only past
    the pole, so a file without them is below it or predates the check)."""
    keys = [k for k in header if k == _POLE_FLAG or k.startswith(
        (_POLE_INDICATOR, _POLE_Q_PREFIX))]
    if not keys:
        return {}
    if header.get(_POLE_FLAG) != "true":
        raise _bad(path, "{} = {!r}; the static RPA pole keys are written only with "
                   "{} = true".format(_POLE_FLAG, header.get(_POLE_FLAG), _POLE_FLAG))
    pole = {}
    for k in keys:
        if k.startswith(_POLE_INDICATOR):
            ch = k[len(_POLE_INDICATOR):]
            qk = _POLE_Q_PREFIX + ch
            if qk not in header:
                raise _bad(path, "line {}: {} has no {} line".format(where[k], k, qk))
            value = _float(path, where[k], header[k])
            if not math.isfinite(value):
                raise _bad(path, "line {}: {} = {!r} is not finite".format(
                    where[k], k, header[k]))
            pole[ch] = {"indicator": value,
                        "q": _pole_q_text(path, where[qk], qk, header[qk])}
        elif k.startswith(_POLE_Q_PREFIX) and (
                _POLE_INDICATOR + k[len(_POLE_Q_PREFIX):]) not in header:
            raise _bad(path, "line {}: {} has no indicator line".format(where[k], k))
    _require_past(path, pole)
    return {_POLE_FLAG: True, "rpa_pole": pole}


def _require_past(path, pole):
    """``rpa_past_pole = true`` is written only with an indicator >= 1."""
    if not any(e["indicator"] >= 1.0 for e in pole.values()):
        raise _bad(path, "{} = true, but no rpa_pole_indicator_* is >= 1 ({})".format(
            _POLE_FLAG, ", ".join("{}={!r}".format(c, e["indicator"])
                                  for c, e in sorted(pole.items())) or "none"))


def _pole_from_npz(path, data, shapes, scalars):
    """:func:`_pole_from_header` for the members of a gap archive."""
    keys = [k for k in shapes if k == _POLE_FLAG or k.startswith(
        (_POLE_INDICATOR, _POLE_Q_PREFIX))]
    if not keys:
        return {}
    if _scalar(path, scalars, shapes, _POLE_FLAG, (bool,)) is not True:
        raise _bad(path, "member {!r} must be the value True; the static RPA pole "
                   "members are written only past the pole".format(_POLE_FLAG))
    pole = {}
    for k in keys:
        if not k.startswith(_POLE_INDICATOR):
            continue
        ch = k[len(_POLE_INDICATOR):]
        qk = _POLE_Q_PREFIX + ch
        value = _scalar(path, scalars, shapes, k, (float,))
        if value is None or not math.isfinite(value):
            raise _bad(path, "member {!r} = {!r} is not a finite number".format(k, value))
        if shapes.get(qk) != (3,):
            raise _bad(path, "member {!r} must have shape (3,), got {}".format(
                qk, shapes.get(qk)))
        q = tuple(float(x) for x in _io.npz_member(data, path, qk, "f"))
        if not all(math.isfinite(x) for x in q):
            raise _bad(path, "member {!r} = {} is not finite".format(qk, q))
        pole[ch] = {"indicator": float(value), "q": q}
    if len([k for k in keys if k.startswith(_POLE_Q_PREFIX)]) != len(pole):
        raise _bad(path, "the rpa_pole_q_* members do not pair with the "
                   "rpa_pole_indicator_* members")
    _require_past(path, pole)
    return {_POLE_FLAG: True, "rpa_pole": pole}


def _same_pole(a, b):
    """Two ``rpa_pole`` blocks (text or npz) agree: the same channels, the
    same indicators (to the printed precision) and the same q (the text
    prints q with four significant digits)."""
    if set(a) != set(b):
        return False
    for ch in a:
        x, y = a[ch], b[ch]
        if abs(x["indicator"] - y["indicator"]) > 1e-12 * max(1.0, abs(y["indicator"])):
            return False
        if any(abs(u - v) > 5e-4 * max(abs(u), abs(v), 1e-3) for u, v in zip(x["q"], y["q"])):
            return False
    return True


def _leading_line(path, header, where):
    parts = header["leading_eigenvalue"].split()
    lineno = where["leading_eigenvalue"]
    if len(parts) != 2:
        raise _bad(path, "line {}: leading_eigenvalue must be '<Re> <Im>', got {!r}"
                   .format(lineno, header["leading_eigenvalue"]))
    return _float(path, lineno, parts[0]), _float(path, lineno, parts[1])


def _check_state_beta(run, path, header, where, legacy):
    """A spin-orbital eigenvalue file records ``state_beta`` (every writer
    since hwave_sc records its state: the provenance members, so_solve.py
    ``_so_provenance_lines``): it must be a finite number > 0 and the
    configured 1 / T within 1e-12 (the rule of check_same_run). A file
    without it needs ``legacy``; returns the legacy note then, else None."""
    if "state_beta" not in header:
        if not legacy:
            raise UnsupportedLayoutError(
                "{}: the spin-orbital eigenvalue file records no state_beta, so its "
                "temperature cannot be checked".format(path), path=path,
                hint=_LEGACY_HINT, meta={"check": "state"})
        return _note("state_beta", None, LEGACY_STATE_NOTE)
    beta = _float(path, where["state_beta"], header["state_beta"])
    if not math.isfinite(beta) or beta <= 0:
        raise _bad(path, "line {}: state_beta = {!r} is not a finite number > 0".format(
            where["state_beta"], beta))
    T = _config_T(run, path)
    if abs(beta * T - 1.0) > 1e-12:
        raise UnsupportedLayoutError(
            "{} was written at state_beta = {!r} (T = {}), but the input configures "
            "T = {}".format(path, beta, 1.0 / beta, T), path=path,
            hint="the file belongs to another temperature; rerun hwave_sc at this T",
            meta={"check": "state"})
    return None


def read_pairing_eigenvalues(run_or_toml, *, base_dir=None,
                             legacy=False) -> PairingEigenvalues:
    """Read the eigenvalue file of the hwave_sc run of ``run_or_toml`` (a
    :class:`~hwave.results.Run` or its input TOML file; the file is
    ``[eliashberg] output_eigenvalue``).

    The reported eigenvalue follows the eigen reporting contract (module
    text): the largest real part of the requested sector, or NaN when the
    eigen-solver did not converge or no computed state belongs to the
    channel (``eigen_converged = false``; hwave_sc then exits with status 3). A seeded shift-invert dynamic run reports
    the seed-tracked branch instead (``meta["seed_tracked_branch"]``). ``converged`` comes from the
    ``eigen_converged`` line(s) only; ``iteration_converged`` (``solver_mode
    = "both"``) is read separately and never compared with it.

    Refused with UnsupportedLayoutError naming the file: a file of another
    frequency (a static input next to a dynamic file, or the reverse) or of
    another spin-orbital setting; two ``eigen_converged`` (or any header)
    lines with different values; a contract violation, i.e. NaN with
    ``eigen_converged = true`` or a finite value with ``eigen_converged =
    false`` (the writers write NaN then: output.py ``_save_results`` with
    static.py ``_write_results``; dynamic.py ``write_eigenvalue_file``); a
    table row with another column count (the message names the line); a
    file without the reported value (an eigenvalue analysis without its
    ``# leading_eigenvalue`` line in a file with ``eigen_converged``); a
    spin-orbital file whose ``state_beta`` is not 1 / T. A file without
    ``eigen_converged`` needs ``legacy=True`` (module text)."""
    run = as_run(run_or_toml, base_dir=base_dir)
    refuse_duplicate_shape_keys(run)
    path = run.path("eliashberg:eigenvalue")
    frequency = _frequency(run)
    so = bool(run._sc_spin_orbital)
    p = _parse_eigenvalue_file(path)
    header, where, titles = p["header"], p["where"], p["titles"]

    dynamic_file = _DYNAMIC_TITLE in titles
    if dynamic_file != (frequency == "dynamic"):
        raise _bad(path, "the file was written by a {} hwave_sc run, but the input "
                   "configures [eliashberg] frequency = {!r}".format(
                       "dynamic" if dynamic_file else "static", frequency),
                   hint=_SAME_RUN_HINT)
    so_file = header.get("spin_orbital") == "true"
    if so_file != so:
        raise _bad(path, "the file was written by a {}spin-orbital hwave_sc run, but "
                   "the input {} spin-orbital".format(
                       "" if so_file else "non-", "is" if so else "is not"),
                   hint=_SAME_RUN_HINT)
    state_note = _check_state_beta(run, path, header, where, legacy) if so else None

    values = p["values"]
    if len(values) > 1:
        raise _bad(path, "lines {} and {} both hold a value outside the table".format(
            values[0][0], values[1][0]))
    scalar = _float(path, *values[0]) if values else None
    has_iter = _ITERATION_TITLE in titles
    has_analysis = _ANALYSIS_TITLE in titles
    if has_analysis and p["columns"] is None:
        raise _bad(path, "'# Eigenvalue analysis' is not followed by the table")
    if not dynamic_file:
        if has_iter != (scalar is not None):
            raise _bad(path, "'# Iteration eigenvalue' and its value line must come "
                       "together")
        if not (has_iter or has_analysis):
            raise _bad(path, "neither '# Iteration eigenvalue' nor '# Eigenvalue "
                       "analysis' was found; this is not a hwave_sc eigenvalue file")
    elif scalar is None:
        raise _bad(path, "the reported value line is missing")

    converged = _flag(path, header, where, "eigen_converged")
    iteration_converged = _flag(path, header, where, "iteration_converged")
    # the layouts of the static writer (output.py _save_results):
    # "iteration" (solver_mode = "iteration"); "iteration+analysis" ("both":
    # the value line is the power iteration's, with iteration_converged);
    # "analysis" ("eigenvalue": the analysis' leader is also written under
    # "# Iteration eigenvalue", static.py:1169-1171, with eigen_converged
    # right after that title and no iteration_converged); "legacy_analysis"
    # (before the contract, "eigenvalue" and "both" files cannot be told
    # apart); "dynamic"
    if dynamic_file:
        layout = "dynamic"
    elif not has_analysis:
        layout = "iteration"
    elif not has_iter:
        layout = "analysis"
    elif iteration_converged is not None:
        layout = "iteration+analysis"
    elif converged is not None:
        layout = "analysis"
    else:
        layout = "legacy_analysis"
    notes = list(p["notes"])
    legacy_notes = []
    if state_note is not None:
        legacy_notes.append(state_note)
        notes.append(LEGACY_STATE_NOTE)
    if converged is None:
        if not legacy:
            raise UnsupportedLayoutError(
                "{} has no eigen_converged marker: it was written before the eigen "
                "reporting contract, and its value may not be an eigenvalue".format(
                    path), path=path, hint=_LEGACY_HINT)
        legacy_notes.append(_note("eigen_converged", None, LEGACY_EIGEN_NOTE))
        notes.append(LEGACY_EIGEN_NOTE)

    if "leading_eigenvalue" in header:
        leading, leading_imag = _leading_line(path, header, where)
    elif has_analysis and not dynamic_file:
        # every writer since the contract writes the line with an analysis
        # (static.py:1156-1163, 1334-1338): the table may lead with a row
        # of the other parity and the value line of a "both" run is the
        # iteration's, so neither is promoted. Before the contract the
        # line did not exist (the value line was the iteration's, or table
        # row 0 in solver_mode = "eigenvalue"); legacy=True reads it with a
        # note
        if converged is not None or scalar is None:
            raise _bad(path, "the eigenvalue analysis has no '# leading_eigenvalue' "
                       "line, so the reported value is not recorded (legacy=True "
                       "does not apply: the file carries eigen_converged)"
                       if converged is not None else
                       "the eigenvalue analysis has no '# leading_eigenvalue' "
                       "line and no value line, so no value is recorded")
        legacy_notes.append(_note("leading_eigenvalue", "the value line",
                                  LEGACY_LEADING_NOTE))
        notes.append(LEGACY_LEADING_NOTE)
        leading, leading_imag = scalar, 0.0
    else:
        leading, leading_imag = scalar, 0.0
    if math.isnan(leading):
        leading_imag = float("nan")

    if converged is True and not math.isfinite(leading):
        raise _bad(path, "eigen_converged = true with the eigenvalue {!r} violates the "
                   "eigen reporting contract (a converged eigenvalue is finite; the "
                   "value is NaN only when the solver did not converge)".format(leading))
    if converged is False and not math.isnan(leading):
        raise _bad(path, "eigen_converged = false with the value {!r} (not NaN) "
                   "violates the eigen reporting contract (hwave_sc writes NaN "
                   "when the solver did not converge)".format(leading))
    if converged is False:
        notes.append(NOT_CONVERGED_NOTE)
    status = {True: "converged", False: "not_converged", None: "unknown"}[converged]

    from hwave.solver.eliashberg.dynamic import SEED_BRANCH_NOTE
    seed_tracked = any(str(n).strip().lstrip("#").strip() == SEED_BRANCH_NOTE
                       for n in notes)
    if seed_tracked and not (dynamic_file
                             and header.get("eigenvalue_selection") == "shift-invert"
                             and converged is True):
        # hwave_sc writes the note only in a dynamic file, with a seeded
        # shift-invert selection and a finite channel-matched leader
        raise _bad(path, "the seed-tracked-branch note is written only by a "
                   "converged dynamic run with eigenvalue_selection = "
                   "'shift-invert', but the file has eigenvalue_selection = {!r} "
                   "and eigen_converged = {!r}".format(
                       header.get("eigenvalue_selection"), converged))
    meta = {"legacy_notes": legacy_notes, "layout": layout,
            "eigenvalue_selection": header.get("eigenvalue_selection"),
            "seed_tracked_branch": seed_tracked}
    if p["meaning"] is not None:
        meta["match_meaning"] = p["meaning"]
    meta.update(_pole_from_header(path, header, where))
    return PairingEigenvalues(
        leading=float(leading), leading_imag=float(leading_imag), converged=converged,
        status=status, iteration_converged=iteration_converged, frequency=frequency,
        channel=None if so else _pairing_type(run), spin_orbital=so,
        iteration_value=(scalar if layout in ("iteration", "iteration+analysis")
                         else None),
        table=MappingProxyType(_freeze(p["table"])),
        header=MappingProxyType(dict(header)), notes=tuple(notes), source=path,
        meta=_freeze(meta))


# ------------------------------------------------------------------ the gap


@dataclasses.dataclass(frozen=True)
class PairingGap:
    """The gap of a hwave_sc run (module text).

    Attributes
    ----------
    gap : ndarray complex
        ``(n, n, Nx, Ny, Nz)`` static, ``(n, n, Nx, Ny, Nz, nmat)`` dynamic;
        ``n`` is the orbital count, ``2 norb_phys`` in spin-block order
        (A = spin * norb_phys + orb) in spin-orbital runs.
    k_fractional : tuple of three ndarray
        ``i / N`` per axis, in [0, 1): the k mesh of hwave_sc
        (``k = 2 pi i / N``). The ``gap.dat`` rows with ``k > pi``, which
        hwave_sc writes shifted by ``-2 pi``, are mapped back.
    freq : FrequencyAxis or None
        Dynamic runs: the fermionic frequencies ``(2j + 1 - nmat) pi T`` of
        the last axis (checked against the stored ``iomega``).
    pairing_type : str or None
        The configured ``pairing_type``; None in spin-orbital runs.
    channel_model : str
        ``"singlet"``, ``"triplet"`` or ``"fermion_antisymmetric"``
        (spin-orbital: ``Delta_AB(k) = -Delta_BA(-k)``).
    frequency : str
        ``"static"`` or ``"dynamic"``.
    index_convention : str or None
        ``"spin_block"`` in spin-orbital runs.
    spin_orbital : bool
    converged : bool or None
        ``eigen_converged`` of the archive (spin-orbital static, dynamic)
        or, for ``gap.dat``, of the run's eigenvalue file; None when unknown.
        When false the gap is not certified as an eigenvector of the channel:
        that of a power iteration without an eigenvalue, or (dynamic eigenvalue solver) a vector without a
        certified channel leader (note in ``meta["notes"]``).
    spin_weights : Mapping or None
        Spin-orbital runs: the weights ``psi``, ``dx``, ``dy``, ``dz`` of
        ``Delta = (psi + d . sigma) i sigma_y``.
    sz_report : Mapping or None
        Spin-orbital runs: ``upup``, ``dndn``, ``singlet0``, ``triplet0``
        (one weight per reported gap or eigenvector), ``residual`` (the S_z
        conservation residual) and ``conserved``.
    sector_weights : Mapping or None
        Dynamic runs that are not spin-orbital: the weights of the four
        k/frequency parity sectors by label (numbers only; the stored
        ``sector_selection`` is ``meta["sector_selection"]``).
    frequency_parity_weights : Mapping or None
        Spin-orbital dynamic runs: ``even_w`` and ``odd_w``.
    pauli_leakage : float or None
        Spin-orbital dynamic runs.
    eigenvalue : float or None
        Dynamic runs: the eigenvalue stored with the gap.
    eigenvectors : ndarray or None
        Spin-orbital static runs with ``with_vectors=True``: the stored
        ``(n_eig, n, n, Nx, Ny, Nz)`` eigenvectors (eliashberg/so_solve.py
        ``_so_output_record``). None otherwise, also with
        ``with_vectors=True``: ``gap.dat`` and the dynamic archive store
        none, and neither does a static archive without ``eigenvectors``.
    parity_residual : float or None
        ``max|Delta - p Delta^T(-k)| / max|Delta|``, one number: the
        same-frequency relation, maximised over every k and every stored
        frequency and normalised by the largest ``|Delta|`` of the whole
        gap, ``p = +1`` singlet, ``-1`` triplet (``^T`` swaps the orbitals). It
        is given for static gaps that are not spin-orbital, and for dynamic
        ones only when ``sector_selection = "channel"`` (the even-frequency
        sector, where the same-frequency relation holds); never for
        spin-orbital gaps, whose antisymmetry is recorded in the weights.
        None, with a note, for a zero gap. A k-parity check only; no
        point-group decomposition is made.
    provenance : Provenance or None
        Spin-orbital archives.
    sources : tuple of Path
        The files read: the gap, then the eigenvalue file when it was read.
    meta : dict
        ``notes``, ``legacy_notes`` (those of the gap file, then those of
        the eigenvalue file read with it), ``eigenvalue_file_unchecked`` (no
        eigenvalue file to reconcile with), ``sector_selection`` (dynamic
        runs that are not spin-orbital), ``eigenvalue_selection`` and
        ``seed_tracked_branch`` (dynamic runs: the stored selection, None in
        an older archive, and whether a seeded shift-invert run reported the
        seed-tracked branch). ``rpa_past_pole`` and ``rpa_pole`` as in
        :class:`PairingEigenvalues`, from the members of ``gap_dynamic.npz``
        or of the spin-orbital ``gap.npz`` (past the pole only; never from
        ``gap.dat``); they must agree with the eigenvalue file read with
        the gap.
    """
    gap: np.ndarray
    k_fractional: tuple
    freq: Optional[FrequencyAxis]
    pairing_type: Optional[str]
    channel_model: str
    frequency: str
    index_convention: Optional[str]
    spin_orbital: bool
    converged: Optional[bool]
    spin_weights: Optional[Mapping]
    sz_report: Optional[Mapping]
    sector_weights: Optional[Mapping]
    frequency_parity_weights: Optional[Mapping]
    pauli_leakage: Optional[float]
    eigenvalue: Optional[float]
    eigenvectors: Optional[np.ndarray]
    parity_residual: Optional[float]
    provenance: Optional[Provenance]
    sources: tuple
    meta: dict


def _k_fractional(mesh):
    return tuple(np.arange(n, dtype=float) / n for n in mesh)


def _parity_residual(gap, p):
    """``max|Delta - p Delta^T(-k)| / max|Delta|`` over every axis (None for
    a zero gap)."""
    scale = float(np.max(np.abs(gap))) if gap.size else 0.0
    if scale == 0.0:
        return None
    flipped = np.swapaxes(gap, 0, 1)
    for axis in (2, 3, 4):
        n = gap.shape[axis]
        flipped = np.take(flipped, (-np.arange(n)) % n, axis=axis)
    return float(np.max(np.abs(gap - p * flipped)) / scale)


def _eigen_file(run, legacy):
    """The run's eigenvalue file, read, or None when it is not configured or
    absent."""
    path = run.outputs.get("eliashberg:eigenvalue")
    if path is None or not path.is_file():
        return None
    return read_pairing_eigenvalues(run, legacy=legacy)


def _different_runs(ev, gap_path, what):
    return UnsupportedLayoutError(
        "eigenvalue file and gap from different hwave_sc runs: {} and {} record "
        "different {}".format(ev.source, gap_path, what), path=gap_path,
        hint=_SAME_RUN_HINT)


def _reconcile(ev, gap_path, converged, eigenvalue=None):
    if ev.converged is not None and converged is not None and ev.converged != converged:
        raise _different_runs(ev, gap_path, "eigen_converged ({} and {})".format(
            str(ev.converged).lower(), str(converged).lower()))
    if eigenvalue is None:
        return
    a, b = ev.leading, eigenvalue
    if math.isnan(a) and math.isnan(b):
        return
    if (math.isnan(a) or math.isnan(b)
            or abs(a - b) > max(_EIG_RTOL * abs(b), _EIG_ATOL)):
        raise _different_runs(ev, gap_path, "eigenvalues ({!r} and {!r})".format(a, b))


def _reconcile_selection(ev, gap_path, selection, seed_tracked_branch):
    """The dynamic gap and its eigenvalue file must agree on the selection
    criterion and on the seed-tracked-branch marker, when both record
    them (an older file records neither)."""
    ev_selection = ev.meta.get("eigenvalue_selection")
    if (ev_selection is not None and selection is not None
            and ev_selection != selection):
        raise _different_runs(ev, gap_path, "eigenvalue_selection ({!r} and {!r})"
                              .format(ev_selection, selection))
    ev_seed = bool(ev.meta.get("seed_tracked_branch", False))
    if ev_seed != bool(seed_tracked_branch):
        raise _different_runs(ev, gap_path, "the seed-tracked-branch note ({} and "
                              "{})".format(str(ev_seed).lower(),
                                           str(bool(seed_tracked_branch)).lower()))


def _read_gap_dat(run, path, n, mesh):
    """The gap of a static ``gap.dat`` (output.py ``_save_results``)."""
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeDecodeError) as exc:
        raise UnsupportedLayoutError("{} cannot be read as text: {}".format(path, exc),
                                     path=path) from None
    expected = ["kx", "ky", "kz"] + [
        "{}(sigma_{}{})".format(part, i, j) for i in range(n) for j in range(n)
        for part in ("Re", "Im")]
    columns = None
    gap = np.zeros((n, n) + tuple(mesh), dtype=complex)
    seen = {}
    two_pi = 2.0 * math.pi
    for lineno, raw in enumerate(lines, start=1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith("#"):
            if "frequency=dynamic" in line:
                raise _bad(path, "line {}: the file is the slice written by a dynamic "
                           "hwave_sc run, but the input configures frequency = "
                           "\"static\"".format(lineno), hint=_SAME_RUN_HINT)
            if columns is not None or not line[1:].split()[:1] == ["kx"]:
                raise _bad(path, "line {}: unexpected comment line {!r}; the gap of a "
                           "static run that is not spin-orbital has one column header"
                           .format(lineno, line), hint=_SAME_RUN_HINT)
            columns = line[1:].split()
            if columns != expected:
                raise _bad(path, "line {}: the header has {} columns; {} orbitals give "
                           "3 + 2 x {}^2 = {} (kx ky kz Re/Im(sigma_ij))".format(
                               lineno, len(columns), n, n, len(expected)),
                           hint="read the file with the input of the run that wrote it")
            continue
        if columns is None:
            raise _bad(path, "line {}: a data row before the column header".format(lineno))
        parts = line.split()
        if len(parts) != len(columns):
            raise _bad(path, "line {} has {} columns, the header {}".format(
                lineno, len(parts), len(columns)))
        values = [_float(path, lineno, x) for x in parts]
        index = []
        for axis, (k, N) in enumerate(zip(values[:3], mesh)):
            x = k * N / two_pi
            r = round(x)
            if not math.isfinite(x) or abs(x - r) > _K_DAT_TOL + 1e-8 * N:
                raise _bad(path, "line {}: k{} = {!r} is not on the {}-point mesh "
                           "2 pi i / {}".format(lineno, "xyz"[axis], k, N, N))
            index.append(int(r) % N)
        index = tuple(index)
        if index in seen:
            raise _bad(path, "line {} repeats the k point of line {} (mesh index {})"
                       .format(lineno, seen[index], index))
        seen[index] = lineno
        pairs = np.array(values[3::2]) + 1j * np.array(values[4::2])
        gap[(slice(None), slice(None)) + index] = pairs.reshape(n, n)
    if columns is None:
        raise _bad(path, "no column header '# kx ky kz ...'")
    if len(seen) != int(np.prod(mesh)):
        missing = next(i for i in np.ndindex(*mesh) if i not in seen)
        raise _bad(path, "{} of the {} k points of the mesh {} are present (missing "
                   "e.g. mesh index {})".format(len(seen), int(np.prod(mesh)),
                                                tuple(mesh), missing),
                   hint="read the file with the input of the run that wrote it")
    return gap


def _scalar(path, scalars, shapes, name, kinds):
    if name not in shapes:
        return None
    if name not in scalars:
        raise _bad(path, "member {!r} must be a single value, got shape {}".format(
            name, shapes[name]))
    value = scalars[name]
    if not isinstance(value, kinds) or (bool not in kinds and isinstance(value, bool)):
        raise _bad(path, "member {!r} = {!r} has the wrong type".format(name, value))
    return value


def _text(path, scalars, shapes, name):
    return _scalar(path, scalars, shapes, name, (str,))


def _check_marker(path, scalars, shapes, name, expected, *, legacy, notes,
                  assumable=True, text=None):
    value = _text(path, scalars, shapes, name)
    if value is None:
        if not assumable:
            raise _bad(path, "member {!r} is missing".format(name))
        if not legacy:
            raise UnsupportedLayoutError(
                "{} has no {} marker; {!r} would be assumed".format(path, name, expected),
                path=path, hint=_LEGACY_HINT)
        notes.append(_note(name, expected, text or "the file has no {}; the current "
                           "writer's {!r} is assumed".format(name, expected)))
        return expected
    if value != expected:
        raise _bad(path, "{} = {!r}; this version of hwave.results reads {!r}".format(
            name, value, expected))
    return value


def _eigen_converged_member(path, scalars, shapes, *, legacy, notes):
    value = _scalar(path, scalars, shapes, "eigen_converged", (bool,))
    if value is None:
        if not legacy:
            raise UnsupportedLayoutError(
                "{} has no eigen_converged marker: it was written before the eigen "
                "reporting contract".format(path), path=path, hint=_LEGACY_HINT)
        notes.append(_note("eigen_converged", None, LEGACY_EIGEN_NOTE))
    return value


def _check_k_members(path, data, shapes, mesh):
    for name, N in zip(("kx", "ky", "kz"), mesh):
        if name not in shapes or shapes[name] != (N,):
            raise _bad(path, "member {!r} must have shape ({},), got {}".format(
                name, N, shapes.get(name)),
                hint="read the file with the input of the run that wrote it")
        k = _io.npz_member(data, path, name, "f")
        want = np.linspace(0.0, 2.0 * math.pi, N, endpoint=False)
        if not np.all(np.abs(k - want) <= _K_ATOL):
            raise _bad(path, "member {!r} is not the mesh linspace(0, 2 pi, {}, "
                       "endpoint=False) of hwave_sc".format(name, N))


def _so_members(run, path, data, shapes, scalars, frequency, mesh):
    """The spin-orbital checks of a gap archive: provenance (stage, the
    configured T), the markers, norb_phys and the k mesh."""
    from hwave.solver import spin_orbital
    prov = read_provenance(data, path, kind="gap")
    if prov is None:
        raise _bad(path, "the file has no spin_orbital member, but the input is "
                   "spin-orbital", hint=_SAME_RUN_HINT)
    stage = "sc_so_bond_dynamic" if _dynamic_bond_channels(run) else _SO_STAGES[frequency]
    if prov.stage != stage:
        raise _bad(path, "producer_stage = {!r}; this reader reads the {} spin-orbital "
                   "gap ({!r}) for this input; the static off-site (bond) spin-orbital gap "
                   "is not read by this version".format(prov.stage, frequency, stage),
                   hint=_SAME_RUN_HINT)
    T = _config_T(run, path)
    check_same_run([prov], T=T)
    if _scalar(path, scalars, shapes, "spin_orbital", (bool,)) is not True:
        raise _bad(path, "member 'spin_orbital' must be true")
    convention = _text(path, scalars, shapes, "index_convention")
    if convention != spin_orbital.INDEX_CONVENTION:
        raise _bad(path, "index_convention = {!r}; this version of hwave.results reads "
                   "{!r}".format(convention, spin_orbital.INDEX_CONVENTION))
    norb_phys = _scalar(path, scalars, shapes, "norb_phys", (int,))
    if norb_phys is None or norb_phys < 1:
        raise _bad(path, "member 'norb_phys' must be a positive integer, got {!r}"
                   .format(norb_phys))
    _check_k_members(path, data, shapes, mesh)
    return prov, convention, norb_phys


def _labelled(path, data, shapes, labels_name, values_name, expected_labels=None):
    if labels_name not in shapes and values_name not in shapes:
        return None
    if labels_name not in shapes or values_name not in shapes:
        raise _bad(path, "members {!r} and {!r} come together".format(
            labels_name, values_name))
    labels = np.asarray(data[labels_name])
    values = _io.npz_member(data, path, values_name, "f")
    if labels.dtype.kind != "U" or labels.ndim != 1 or values.shape[:1] != labels.shape:
        raise _bad(path, "members {!r} and {!r} do not match".format(
            labels_name, values_name))
    labels = [str(x) for x in labels]
    if expected_labels is not None and tuple(labels) != tuple(expected_labels):
        raise _bad(path, "{} = {} differ from {}".format(
            labels_name, labels, list(expected_labels)))
    return {label: (float(v) if np.ndim(v) == 0 else np.array(v))
            for label, v in zip(labels, values)}


def _sz_report(path, data, shapes, scalars):
    from hwave.solver import so_pairing
    # the writer stores the whole report or none of it (so_pairing.py
    # ``sz_report``): a part of it is refused, not dropped
    names = (["sz_weight_" + c for c in so_pairing.SZ_COMPONENTS]
             + ["sz_conservation_residual", "sz_conserved"])
    present = [name for name in names if name in shapes]
    if not present:
        return None
    if len(present) != len(names):
        raise _bad(path, "the S_z report is incomplete: {} present, {} missing; "
                   "hwave_sc writes all of {} or none".format(
                       ", ".join(present),
                       ", ".join(n for n in names if n not in shapes),
                       ", ".join(names)))
    report = {}
    for c in so_pairing.SZ_COMPONENTS:
        if "sz_weight_" + c not in shapes:
            raise _bad(path, "member 'sz_weight_{}' is missing".format(c))
        report[c] = _io.npz_member(data, path, "sz_weight_" + c, "f")
    residual = _scalar(path, scalars, shapes, "sz_conservation_residual", (float,))
    conserved = _scalar(path, scalars, shapes, "sz_conserved", (bool,))
    if residual is None or conserved is None:
        raise _bad(path, "the S_z report needs sz_conservation_residual and "
                   "sz_conserved")
    report["residual"] = float(residual)
    report["conserved"] = bool(conserved)
    return report


def _spin_weights(path, data, shapes):
    from hwave.solver import so_pairing
    return _labelled(path, data, shapes, "spin_components", "gap_spin_weights",
                     so_pairing.SPIN_COMPONENTS)


def _gap_member(path, data, shapes, expected):
    if "gap" not in shapes:
        raise _bad(path, "member 'gap' is missing")
    if shapes["gap"] != expected:
        raise _bad(path, "gap has shape {}, but the input gives {}".format(
            shapes["gap"], expected),
            hint="read the file with the input of the run that wrote it")
    return _io.npz_member(data, path, "gap", "c").astype(complex)


def _read_static_so(run, legacy, with_vectors, mesh, notes, legacy_notes,
                    geometry_norb=None):
    path = run.path("eliashberg:gap_npz")
    shapes = _io.member_shapes(path)
    scalars = _io.scalar_members(path)
    with _io.open_npz(path) as data:
        prov, convention, norb_phys = _so_members(run, path, data, shapes, scalars,
                                                  "static", mesh)
        n = _expected_n(run, path, norb_phys, geometry_norb=geometry_norb)
        gap = _gap_member(path, data, shapes, (n, n) + tuple(mesh))
        converged = _eigen_converged_member(path, scalars, shapes, legacy=legacy,
                                            notes=legacy_notes)
        vectors = None
        if with_vectors and "eigenvectors" in shapes:
            vshape = shapes["eigenvectors"]
            if len(vshape) != 6 or vshape[1:] != (n, n) + tuple(mesh):
                raise _bad(path, "eigenvectors have shape {}, expected (n_eig, {}, {}, "
                           "{}, {}, {})".format(vshape, n, n, *mesh))
            vectors = _io.npz_member(data, path, "eigenvectors", "c")
        fields = dict(spin_weights=_spin_weights(path, data, shapes),
                      sz_report=_sz_report(path, data, shapes, scalars),
                      rpa_pole=_pole_from_npz(path, data, shapes, scalars))
    return path, dict(gap=gap, converged=converged, provenance=prov,
                      index_convention=convention, eigenvectors=vectors, **fields)


def _read_dynamic(run, legacy, mesh, notes, legacy_notes, geometry_norb=None):
    from hwave.solver.eliashberg import dynamic_so
    so = bool(run._sc_spin_orbital)
    path = run.path("eliashberg:gap_dynamic")
    shapes = _io.member_shapes(path)
    scalars = _io.scalar_members(path)
    if _text(path, scalars, shapes, "frequency") != "dynamic":
        raise _bad(path, "member 'frequency' must be \"dynamic\", got {!r}".format(
            scalars.get("frequency")))
    stored_so = _scalar(path, scalars, shapes, "spin_orbital", (bool,)) or False
    if stored_so != so:
        raise _bad(path, "the file was written by a {}spin-orbital hwave_sc run, but "
                   "the input {} spin-orbital (gap_dynamic.npz has a fixed name, so "
                   "another hwave_sc input in this directory may have replaced it)"
                   .format("" if stored_so else "non-", "is" if so else "is not"),
                   hint=_SAME_RUN_HINT)
    _check_marker(path, scalars, shapes, "momentum_convention", MOMENTUM_CONVENTION,
                  legacy=legacy, notes=legacy_notes)
    _check_marker(path, scalars, shapes, "axis_order", _AXIS_ORDER[so],
                  legacy=legacy, notes=legacy_notes)
    _check_marker(path, scalars, shapes, "normalization", _NORMALIZATION[so],
                  legacy=legacy, notes=legacy_notes)
    pairing_type = None
    if not so:
        pairing_type = _pairing_type(run)
        stored = _text(path, scalars, shapes, "pairing_type")
        if stored != pairing_type:
            raise _bad(path, "pairing_type = {!r}, but the input configures {!r} "
                       "(gap_dynamic.npz has a fixed name, so another hwave_sc input "
                       "in this directory may have replaced it)".format(
                           stored, pairing_type), hint=_SAME_RUN_HINT)
    T_file = _scalar(path, scalars, shapes, "T", (float, int))
    if T_file is None or not math.isfinite(T_file) or T_file <= 0:
        raise _bad(path, "the stored temperature T = {!r} is not a finite number > 0"
                   .format(T_file))
    T = _config_T(run, path)
    if abs(T_file - T) > _T_RTOL * T:
        raise _bad(path, "the gap was computed at T = {!r}, but the input configures "
                   "T = {!r}".format(T_file, T),
                   hint="the gap belongs to another temperature; rerun hwave_sc at "
                        "this T")
    nmat = _config_nmat(run, path)
    eigenvalue = _scalar(path, scalars, shapes, "eigenvalue", (float, int))
    if eigenvalue is None:
        raise _bad(path, "member 'eigenvalue' is missing")
    eigenvalue = float(eigenvalue)
    converged = _eigen_converged_member(path, scalars, shapes, legacy=legacy,
                                        notes=legacy_notes)
    if converged is True and not math.isfinite(eigenvalue):
        raise _bad(path, "eigen_converged = true with the eigenvalue {!r} violates the "
                   "eigen reporting contract (a converged eigenvalue is finite)"
                   .format(eigenvalue))
    if converged is False and not math.isnan(eigenvalue):
        raise _bad(path, "eigen_converged = false with the eigenvalue {!r} (not NaN) "
                   "violates the eigen reporting contract".format(eigenvalue))

    eig_selection = _text(path, scalars, shapes, "eigenvalue_selection")
    marker = _text(path, scalars, shapes, "eigenvalue_seed_branch")
    if marker is not None:
        # written only by a seeded shift-invert run with a finite,
        # channel-matched (hence converged) leader
        from hwave.solver.eliashberg.dynamic import SEED_BRANCH_NOTE
        if marker != SEED_BRANCH_NOTE:
            raise _bad(path, "member 'eigenvalue_seed_branch' = {!r} is not the "
                       "seed-tracked-branch note hwave_sc writes".format(marker))
        if eig_selection != "shift-invert":
            raise _bad(path, "member 'eigenvalue_seed_branch' is written only with "
                       "eigenvalue_selection = 'shift-invert', got {!r}".format(
                           eig_selection))
        if converged is not True:
            raise _bad(path, "member 'eigenvalue_seed_branch' is written only with "
                       "a converged leader, but eigen_converged = {!r}".format(
                           converged))
    out = dict(pairing_type=pairing_type, eigenvalue=eigenvalue, converged=converged,
               eigenvalue_selection=eig_selection,
               seed_tracked_branch=marker is not None)
    with _io.open_npz(path) as data:
        if so:
            prov, convention, norb_phys = _so_members(run, path, data, shapes, scalars,
                                                      "dynamic", mesh)
            n = _expected_n(run, path, norb_phys, geometry_norb=geometry_norb)
            out.update(provenance=prov, index_convention=convention,
                       spin_weights=_spin_weights(path, data, shapes),
                       sz_report=_sz_report(path, data, shapes, scalars),
                       frequency_parity_weights=_labelled(
                           path, data, shapes, "gap_frequency_parity_labels",
                           "gap_frequency_parity_weights",
                           dynamic_so.FREQUENCY_PARITY_LABELS))
            leakage = _scalar(path, scalars, shapes, "pauli_leakage", (float,))
            out["pauli_leakage"] = None if leakage is None else float(leakage)
        else:
            n = _expected_n(run, path, geometry_norb=geometry_norb)
            weights = _labelled(path, data, shapes, "gap_sector_labels",
                                "gap_sector_weights")
            selection = _text(path, scalars, shapes, "sector_selection")
            out.update(sector_weights=weights, sector_selection=selection)
        out["gap"] = _gap_member(path, data, shapes, (n, n) + tuple(mesh) + (nmat,))
        if shapes.get("iomega") != (nmat,):
            raise _bad(path, "iomega has shape {}, expected ({},)".format(
                shapes.get("iomega"), nmat))
        iomega = _io.npz_member(data, path, "iomega", "f")
        out["rpa_pole"] = _pole_from_npz(path, data, shapes, scalars)
    index = np.arange(nmat, dtype=np.int64)
    values = (2 * index + 1 - nmat).astype(float) * math.pi * T
    if not np.all(np.abs(iomega - values) <= _IOMEGA_RTOL * np.abs(values)):
        raise _bad(path, "iomega is not the fermionic grid (2j + 1 - {}) pi T of the "
                   "configured T = {!r}".format(nmat, T))
    out["freq"] = FrequencyAxis(
        statistics="fermion", index=_freeze(index), nmat=nmat, T=T,
        values=_freeze(values), matsubara=_freeze(index - nmat // 2),
        static_position=None)
    return path, out


def read_pairing_gap(run_or_toml, *, base_dir=None, legacy=False,
                     with_vectors=False) -> PairingGap:
    """Read the gap of the hwave_sc run of ``run_or_toml`` (a
    :class:`~hwave.results.Run` or its input TOML file).

    The file follows the input: ``gap_dynamic.npz`` when ``[eliashberg]
    frequency = "dynamic"``; else the archive ``gap.npz`` in spin-orbital
    runs (its ``gap.dat`` is not read); else ``gap.dat``. The k mesh is
    CellShape // SubShape of the input; the orbital count comes from the
    Geometry file.

    Refused with UnsupportedLayoutError naming the file:

    * ``gap.dat``: a header other than ``kx ky kz`` and ``Re/Im(sigma_ij)``
      for the model's orbitals, a k off the mesh (beyond 1e-6 of a mesh
      point in units of ``2 pi / N``), a repeated or missing k point (the
      message names the line), the slice written by a dynamic run;
    * spin-orbital archives: a provenance that ``fingerprint.validate_structure``
      refuses, another producer stage, a ``state_beta`` that is not the
      configured 1 / T (every spin-orbital gap, also when no other file is
      read), another ``index_convention``, a ``norb_phys`` that does not
      match the Geometry, ``kx``/``ky``/``kz`` that are not
      ``linspace(0, 2 pi, N, endpoint=False)`` within 1e-12;
    * ``gap_dynamic.npz``: ``frequency`` other than ``"dynamic"``, another
      ``axis_order``, ``normalization`` or ``momentum_convention`` (absent
      ones follow the legacy table), a stored T that is not finite and > 0
      or not the configured T within 1e-12 relative, a ``pairing_type`` or
      ``spin_orbital`` other than the input's (the name is fixed, so another
      input in the same directory may have replaced the file), a gap shape
      other than ``(n, n, Nx, Ny, Nz, Nmat)``, an ``iomega`` other than
      ``(2j + 1 - Nmat) pi T`` within 1e-12 relative;
    * a ``[eliashberg] pairing_type`` other than exactly ``"singlet"`` or
      ``"triplet"`` (on the bond-resolved dynamic route, ``bond_channels =
      true``, the value is lowercased first, as hwave_sc does there);
    * a contract violation (``eigen_converged`` true with a NaN eigenvalue,
      or false with a finite one);
    * an eigenvalue file of another run: when the run's eigenvalue file
      exists, its ``eigen_converged`` must equal the archive's, and in
      dynamic runs its value must equal the stored eigenvalue within 1e-7
      relative or 1e-12 absolute (NaN matching NaN). Without an eigenvalue
      file, ``meta["eigenvalue_file_unchecked"]`` is true.

    The eigenvalue file is read with :func:`read_pairing_eigenvalues` (and
    its rules) and gives ``converged`` for ``gap.dat``."""
    return _read_pairing_gap(as_run(run_or_toml, base_dir=base_dir), legacy=legacy,
                             with_vectors=with_vectors, lattice=None)


def _read_pairing_gap(run, *, legacy, with_vectors, lattice: Optional[ScLattice]):
    """The body of :func:`read_pairing_gap` for a :class:`Run`. ``lattice``,
    when given, is the run's :class:`~hwave.results._lattice.ScLattice`
    already read: its mesh and Geometry norb are used, and no Geometry file
    is read here. With ``lattice=None`` the mesh and the Geometry are read
    where :func:`read_pairing_gap` has always read them."""
    refuse_duplicate_shape_keys(run)
    frequency = _frequency(run)
    so = bool(run._sc_spin_orbital)
    if lattice is None:
        mesh = _mesh(run)
        geometry_norb = None
    else:
        mesh = tuple(lattice.mesh)
        geometry_norb = lattice.geometry.norb
    notes, legacy_notes = [], []
    fields = dict(spin_weights=None, sz_report=None, sector_weights=None,
                  frequency_parity_weights=None, pauli_leakage=None, eigenvalue=None,
                  eigenvectors=None, provenance=None, index_convention=None, freq=None,
                  pairing_type=None if so else _pairing_type(run))
    if frequency == "dynamic":
        path, out = _read_dynamic(run, legacy, mesh, notes, legacy_notes,
                                  geometry_norb)
    elif so:
        path, out = _read_static_so(run, legacy, with_vectors, mesh, notes,
                                    legacy_notes, geometry_norb)
    else:
        path = run.path("eliashberg:gap")
        out = dict(gap=_read_gap_dat(run, path, _expected_n(
            run, path, geometry_norb=geometry_norb), mesh), converged=None)
    selection = out.pop("sector_selection", None)
    eig_selection = out.pop("eigenvalue_selection", None)
    seed_branch = out.pop("seed_tracked_branch", None)
    pole = out.pop("rpa_pole", None) or {}
    fields.update(out)

    sources = [path]
    iteration_gap = False
    ev = _eigen_file(run, legacy)
    meta = {}
    if ev is None:
        meta["eigenvalue_file_unchecked"] = True
    else:
        sources.append(ev.source)
        legacy_notes.extend(ev.meta["legacy_notes"])
        if frequency == "static" and not so:
            fields["converged"] = ev.converged
            iteration_gap = (ev.converged is False
                             and ev.iteration_converged is True)
        else:
            _reconcile(ev, path, fields["converged"],
                       fields["eigenvalue"] if frequency == "dynamic" else None)
            if frequency == "dynamic":
                _reconcile_selection(ev, path, eig_selection, bool(seed_branch))
            # the static RPA pole block (issue #397): both files carry it or
            # neither, with the same values
            ev_pole = ev.meta.get("rpa_pole")
            if (ev_pole is None) != (not pole) or (
                    pole and not _same_pole(dict(ev_pole), pole["rpa_pole"])):
                raise _different_runs(ev, path, "static RPA pole keys (rpa_past_pole: "
                                      "{} and {})".format(
                                          "present" if ev_pole is not None else "absent",
                                          "present" if pole else "absent"))
            if fields["converged"] is None:
                # an archive without eigen_converged (legacy=True) follows
                # the eigenvalue file
                fields["converged"] = ev.converged
    if fields["converged"] is False:
        if iteration_gap:
            notes.append(ITERATION_GAP_NOTE)
        elif frequency == "dynamic" and eig_selection != "iteration":
            # the eigenvalue solver's NaN (no certified leader) or an
            # archive that does not record its selection: the gap is not
            # an iterate
            notes.append(NOT_EIGENVECTOR_NOTE)
        else:
            notes.append(LAST_ITERATE_NOTE)

    residual = None
    if not so:
        p = 1.0 if fields["pairing_type"] == "singlet" else -1.0
        if frequency == "dynamic" and selection != "channel":
            notes.append(_PARITY_SECTOR_NOTE + " (sector_selection = {!r})".format(
                selection))
        else:
            residual = _parity_residual(fields["gap"], p)
            if residual is None:
                notes.append(_ZERO_GAP_NOTE)
    notes.extend(n["text"] for n in legacy_notes)
    meta.update(notes=notes, legacy_notes=legacy_notes)
    if frequency == "dynamic" and not so:
        meta["sector_selection"] = selection
    if frequency == "dynamic":
        meta["eigenvalue_selection"] = eig_selection
        meta["seed_tracked_branch"] = bool(seed_branch)
    meta.update(pole)
    return PairingGap(
        gap=_freeze(fields["gap"]), k_fractional=_freeze(_k_fractional(mesh)),
        freq=fields["freq"], pairing_type=fields["pairing_type"],
        channel_model="fermion_antisymmetric" if so else fields["pairing_type"],
        frequency=frequency, index_convention=fields["index_convention"],
        spin_orbital=so, converged=fields["converged"],
        spin_weights=_freeze(fields["spin_weights"]),
        sz_report=_freeze(fields["sz_report"]),
        sector_weights=_freeze(fields["sector_weights"]),
        frequency_parity_weights=_freeze(fields["frequency_parity_weights"]),
        pauli_leakage=fields["pauli_leakage"], eigenvalue=fields["eigenvalue"],
        eigenvectors=_freeze(fields["eigenvectors"]), parity_residual=residual,
        provenance=fields["provenance"], sources=tuple(sources), meta=_freeze(meta))
