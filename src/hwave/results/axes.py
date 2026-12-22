"""Frequency and momentum axes of the RPA, FLEX and hwave_sc outputs, and the
convention markers of the susceptibility, Green-function and self-energy
files.

* :class:`FrequencyAxis`, built by :func:`frequency_axis` from the stored
  ``freq_index`` and ``nmat`` and the configured temperature.
* :class:`QGrid`, built by :func:`q_grid` from the stored ``wavevector_index``
  and ``wavevector_unit`` and the configured mesh.
* :func:`check_chi_markers`: the legacy table of the markers below.

Matsubara frequencies. A stored index ``n`` in ``[0, nmat)`` is the bosonic
frequency ``nu = (2n - nmat) pi T`` (rpa.py ``RPA._init_wavevec``) or the
fermionic one ``omega = (2n + 1 - nmat) pi T`` (flex.py). The static bosonic
frequency is ``n = nmat // 2``; RPA's ``matsubara_frequency`` option stores a
subset of the indices, so the static slice is found from ``freq_index``,
never from a position.

Legacy table (``check_chi_markers`` and ``frequency_axis``), one row per
marker; ``legacy=False`` refuses every absent marker:

* ``momentum_convention`` (RPA and FLEX susceptibilities, FLEX Green
  function and self-energy): with ``legacy=True`` an unmarked payload is
  accepted when it is even under ``q -> -q``
  (``hwave.solver.rpa.validate_momentum_convention``); the sign is then
  assumed to be ``e_plus_ikR``. Otherwise the file is refused: its momentum
  sign cannot be verified.
* ``index_convention`` (files with stored spin axes: RPA ``chi0q``/``chiq``,
  FLEX ``chi0q``, the spin-orbital FLEX ``chiq``): assumed ``spin_block``
  in runs that are not spin-orbital; always refused in spin-orbital runs.
  The FLEX ``chiq_s``/``chiq_c`` files never carry it: their layout is
  fixed by ``chi_convention``/``chi_orbital_layout``.
* ``freq_index`` (every file with a frequency axis): assumed
  ``arange(nfreq)`` only when ``nfreq`` equals the configured ``Nmat``;
  otherwise refused. hwave_sc also accepts an unmarked single-frequency file
  as static; this reader does not. A file whose ``freq_index`` is shorter
  than its frequency axis (FLEX before it recorded the full grid: the
  payload holds every frequency, the index only the configured
  ``matsubara_frequency`` subset) is read as ``arange(Nmat)`` when the axis
  has exactly ``Nmat`` frequencies and the index lies in ``[0, Nmat)``, as
  hwave_sc reads it (eliashberg/io.py); otherwise refused.
* ``nmat`` in a file of an RPA run from ``[file.input] chi0q_init``: RPA
  passes on the source file's ``nmat`` and ``freq_index`` (the run's own
  Nmat does not describe the axis). When the source recorded no ``nmat``,
  RPA stores ``freq_index = arange(nfreq)`` without it; the axis is then
  read with ``nmat = nfreq`` only when ``nfreq`` equals the configured
  ``Nmat`` (as hwave_sc does), and refused otherwise (a full grid of its
  own and a restriction of another grid cannot be told apart). This row
  applies with ``legacy=False`` too: RPA writes such files today.
* ``calc_scheme`` (susceptibilities): inferred from the rank of the stored
  array (rank 4 or 5: ``reduced``; rank 6 or 7: ``general``).
* ``chi_convention`` (FLEX ``chiq_s``/``chiq_c``): rank 4 is assumed
  ``kuroki``. A rank-6 file needs ``chi_convention = "myo"`` and
  ``chi_orbital_layout = "acbd"``; files without them (written before the
  orbital-pair order was fixed) are refused, also with ``legacy=True``.

Each note is a dict ``{"marker", "assumed", "text"}``.
"""
from __future__ import annotations

import dataclasses
import math
from pathlib import Path
from typing import Optional

import numpy as np

from hwave.results import _io
from hwave.results._frozen import _freeze
from hwave.results.errors import UnsupportedLayoutError

__all__ = ["FrequencyAxis", "QGrid"]

#: the momentum sign of every RPA/FLEX output (rpa.py ``MOMENTUM_CONVENTION``)
MOMENTUM_CONVENTION = _io.MOMENTUM_CONVENTION

_LEGACY_HINT = "pass legacy=True to read it with the assumption listed in meta"
_REGENERATE = "regenerate the file with the current H-wave"
_DENSIFIED_HINT = "write the densified output ([mode.param] write_densified = true)"
_T_HINT = "H-wave requires [mode.param] T > 0"

#: the note of a run whose frequencies come from ``[file.input] chi0q_init``
TEMPERATURE_UNVERIFIED_NOTE = ("the frequencies come from chi0q_init, whose "
                               "temperature is not recorded")

#: the kinds of :func:`check_chi_markers`, and the payload member(s) of each
CHI_MARKER_KINDS = {
    "rpa_chi0q": ("chi0q",),
    "rpa_chiq": ("chiq",),
    "flex_chi0q": ("chi0q",),
    "flex_chiq": ("chiq",),
    "flex_channel": ("chiq_s", "chiq_c"),
    "flex_green": ("green",),
    "flex_sigma": ("sigma",),
}
#: kinds whose stored axes include spin (the ``index_convention`` row)
_SPIN_AXIS_KINDS = ("rpa_chi0q", "rpa_chiq", "flex_chi0q", "flex_chiq")
#: susceptibility kinds (the ``calc_scheme`` row)
_CHI_KINDS = ("rpa_chi0q", "rpa_chiq", "flex_chi0q", "flex_chiq", "flex_channel")
_SCHEMES = ("reduced", "general")


def _note(marker, assumed, text):
    return {"marker": marker, "assumed": assumed, "text": text}


def _bad(path, message, hint=_REGENERATE, legacy_hint=False):
    return UnsupportedLayoutError("{}: {}".format(path, message), path=path,
                                  hint=_LEGACY_HINT if legacy_hint else hint)


def _is_int(value):
    return isinstance(value, (int, np.integer)) and not isinstance(value, (bool, np.bool_))


# ------------------------------------------------------------- frequencies


@dataclasses.dataclass(frozen=True)
class FrequencyAxis:
    """The Matsubara frequencies of a stored frequency axis.

    Attributes
    ----------
    statistics : str
        ``"boson"`` or ``"fermion"``.
    index : ndarray of int64
        The stored indices ``n`` in ``[0, nmat)``, one per position of the
        stored frequency axis, in stored order: strictly increasing, or
        strictly decreasing for an RPA ``matsubara_frequency = [max, min,
        -step]`` window, which RPA writes in that order.
    nmat : int
        The size of the full grid of the producing run.
    T : float or None
        The temperature of the frequencies.
    values : ndarray of float or None
        The real number ``nu`` or ``omega`` of each stored frequency (the
        frequency itself is ``i nu`` or ``i omega``): ``(2n - nmat) pi T``
        for bosons, ``(2n + 1 - nmat) pi T`` for fermions.
    matsubara : ndarray of int64
        The Matsubara integer ``m = n - nmat // 2`` of each stored frequency
        (``nu = 2 pi m T``; ``omega = (2m + 1) pi T``).
    static_position : int or None
        The position of the static frequency ``n = nmat // 2`` on a bosonic
        axis, ``None`` when it is not stored and always on a fermionic axis.

    ``T`` and ``values`` are ``None`` only for an RPA run that started from
    ``[file.input] chi0q_init``: neither file records the temperature of
    its frequencies, so the configured T cannot be verified. Test
    ``freq.values is not None`` before using them; ``index``, ``matsubara``
    and ``static_position`` are always valid.
    """
    statistics: str
    index: np.ndarray
    nmat: int
    T: Optional[float]
    values: Optional[np.ndarray]
    matsubara: np.ndarray
    static_position: Optional[int]


def _effective_nmat(scalars, shapes, config_nmat, path, from_chi0q_init):
    if not _is_int(config_nmat):
        raise UnsupportedLayoutError(
            "[mode.param] Nmat must be an integer, got {!r}".format(config_nmat),
            path=path, hint="H-wave requires an even integer Nmat")
    if "nmat" in shapes:
        if "nmat" not in scalars or not _is_int(scalars["nmat"]):
            raise _bad(path, "member 'nmat' must be a single integer, got shape {}"
                       .format(shapes["nmat"]))
        stored = int(scalars["nmat"])
        if stored <= 0 or stored % 2:
            raise _bad(path, "stored nmat = {} is not a positive even integer"
                       .format(stored))
        # an RPA run from chi0q_init writes the source file's nmat and
        # freq_index whatever its own Nmat is (rpa.py RPA.save_results,
        # ``_freq_meta_kwargs``, rpa.py:3228-3268; the solver only logs a
        # partial range, rpa.py:2779-2781), so the config does not define
        # this axis
        if not from_chi0q_init and stored != int(config_nmat):
            raise UnsupportedLayoutError(
                "{} stores nmat = {} but the input configures Nmat = {}".format(
                    path, stored, config_nmat), path=path,
                hint="read the file with the input of the run that wrote it")
        return stored
    nmat = int(config_nmat)
    if nmat <= 0 or nmat % 2:
        raise UnsupportedLayoutError(
            "[mode.param] Nmat = {} is not a positive even integer".format(nmat),
            path=path, hint="H-wave requires an even integer Nmat")
    return nmat


def _chi0q_init_nmat(path, index, nfreq, config_nmat):
    """The ``nmat`` of a file of an RPA run from ``chi0q_init`` that stores
    no ``nmat`` (rpa.py ``RPA.save_results``, ``_freq_meta_kwargs``: the
    source recorded none, so ``freq_index = arange(nfreq)`` is written
    without one). Read as a full grid of its own only when ``nfreq`` equals
    the configured Nmat, as hwave_sc does (eliashberg/io.py, the "ambiguous"
    rule); refused otherwise."""
    if np.array_equal(index, np.arange(nfreq)) and nfreq == config_nmat:
        return config_nmat
    raise UnsupportedLayoutError(
        "{}: the frequencies come from a chi0q_init file that records no nmat, so "
        "the grid they belong to is unknown (freq_index = {}..{} of {} stored "
        "frequencies, configured Nmat = {}): a full grid of its own and a "
        "restriction of another grid cannot be told apart".format(
            path, int(index.min()) if index.size else None,
            int(index.max()) if index.size else None, nfreq, config_nmat),
        path=path, hint="regenerate the chi0q_init file with the current H-wave, "
        "which records nmat, or set [mode.param] Nmat to its number of frequencies "
        "when it holds a full grid")


def _stored_freq_index(path, shapes):
    if len(shapes["freq_index"]) != 1:
        raise _bad(path, "freq_index must be one-dimensional, got shape {}"
                   .format(shapes["freq_index"]))
    with _io.open_npz(path) as data:
        arr = np.asarray(data["freq_index"])
    if arr.dtype.kind not in "iu":
        raise _bad(path, "freq_index must hold integers, got dtype {}".format(arr.dtype))
    return arr.astype(np.int64)


def frequency_axis(scalars, shapes, *, statistics, T, frequency_source, config_nmat,
                   legacy, path, payload_axis_len):
    """The :class:`FrequencyAxis` of the file ``path`` and its legacy notes.

    ``scalars`` and ``shapes`` are :func:`hwave.results._io.scalar_members`
    and :func:`~hwave.results._io.member_shapes` of the file; ``freq_index``
    is read from ``path``. ``statistics`` is ``"boson"`` or ``"fermion"``,
    ``config_nmat`` the configured Nmat (1024 when unset),
    ``payload_axis_len`` the length of the frequency axis of the payload.

    ``frequency_source`` is ``"config"`` (the values are built from the
    configured ``T``, which must be finite and > 0) or
    ``"external_unverified"`` (an RPA run with ``[file.input] chi0q_init``:
    ``T`` is ignored and the axis has ``T = values = None``; every other
    check still runs).

    Refused with UnsupportedLayoutError naming the file: an IR-native file
    (no ``freq_index``, ``matsubara_basis = "ir"``); a stored ``nmat`` that
    is not a single positive even integer or differs from the configured
    Nmat; a ``freq_index`` that is not one-dimensional, integer, strictly
    monotonic (RPA stores a descending ``matsubara_frequency`` window as
    given) and within ``[0, nmat)``; a frequency count other than
    ``payload_axis_len``; a configured T that is not finite and > 0. An
    absent ``freq_index``, one shorter than the payload axis, and a file
    of a run from ``chi0q_init`` without ``nmat`` follow the legacy table
    of this module.

    Returns ``(FrequencyAxis, notes)``."""
    if statistics not in ("boson", "fermion"):
        raise ValueError("statistics must be 'boson' or 'fermion', got {!r}"
                         .format(statistics))
    if frequency_source not in ("config", "external_unverified"):
        raise ValueError("frequency_source must be 'config' or 'external_unverified', "
                         "got {!r}".format(frequency_source))
    path = Path(path)
    if "freq_index" not in shapes and (
            str(scalars.get("matsubara_basis", "")).lower() == "ir"
            or "ir_freq_n" in shapes):
        raise UnsupportedLayoutError(
            "{} holds an IR-native frequency axis (sampling nodes, no freq_index), "
            "which hwave.results does not read".format(path), path=path,
            hint=_DENSIFIED_HINT)
    if frequency_source == "config":
        if (not isinstance(T, (int, float, np.integer, np.floating))
                or isinstance(T, (bool, np.bool_)) or not math.isfinite(T) or T <= 0):
            raise UnsupportedLayoutError(
                "the temperature [mode.param] T = {!r} of the run of {} is not a "
                "finite number > 0".format(T, path), path=path, hint=_T_HINT)
        T = float(T)
    else:
        T = None
    nmat = _effective_nmat(scalars, shapes, config_nmat, path,
                           frequency_source == "external_unverified")

    notes = []
    if "freq_index" in shapes:
        index = _stored_freq_index(path, shapes)
        if frequency_source == "external_unverified" and "nmat" not in shapes:
            nmat = _chi0q_init_nmat(path, index, payload_axis_len, nmat)
        if index.size != payload_axis_len and payload_axis_len == nmat and (
                index.size == 0 or (index.min() >= 0 and index.max() < nmat)):
            if not legacy:
                raise UnsupportedLayoutError(
                    "{}: freq_index has {} entries but the stored frequency axis has "
                    "the full grid of Nmat = {}; arange({}) would be assumed (a file "
                    "written before FLEX recorded the full grid)".format(
                        path, index.size, nmat, nmat), path=path, hint=_LEGACY_HINT)
            index = np.arange(nmat, dtype=np.int64)
            notes.append(_note("freq_index", "arange({})".format(nmat),
                               "the file's freq_index is shorter than its {} stored "
                               "frequencies; they are taken as the full grid of "
                               "Nmat = {}".format(nmat, nmat)))
    elif payload_axis_len == nmat:
        if not legacy:
            raise UnsupportedLayoutError(
                "{} has no freq_index marker; arange({}) would be assumed".format(
                    path, payload_axis_len), path=path, hint=_LEGACY_HINT)
        index = np.arange(nmat, dtype=np.int64)
        notes.append(_note("freq_index", "arange({})".format(nmat),
                           "the file has no freq_index; its {} frequencies are taken "
                           "as the full grid of Nmat = {}".format(nmat, nmat)))
    else:
        raise UnsupportedLayoutError(
            "{} has no freq_index and its {} stored frequencies are not the full grid "
            "of Nmat = {}, so the stored frequencies cannot be identified".format(
                path, payload_axis_len, nmat), path=path, hint=_REGENERATE)
    steps = np.diff(index)
    if steps.size and not (np.all(steps > 0) or np.all(steps < 0)):
        raise _bad(path, "freq_index is neither strictly increasing nor strictly "
                   "decreasing (a repeated or unordered frequency)")
    if index.size and (index.min() < 0 or index.max() >= nmat):
        raise _bad(path, "freq_index has values outside [0, {}) (min {}, max {})"
                   .format(nmat, index.min(), index.max()))
    if index.size != payload_axis_len:
        raise _bad(path, "freq_index has {} entries but the stored frequency axis has "
                   "{}".format(index.size, payload_axis_len))

    matsubara = index - nmat // 2
    values = None
    if T is not None:
        shift = 0 if statistics == "boson" else 1
        values = (2 * index + shift - nmat).astype(float) * math.pi * T
    static = None
    if statistics == "boson":
        hits = np.nonzero(index == nmat // 2)[0]
        static = int(hits[0]) if hits.size else None
    axis = FrequencyAxis(statistics=statistics, index=_freeze(index), nmat=nmat, T=T,
                         values=None if values is None else _freeze(values),
                         matsubara=_freeze(matsubara), static_position=static)
    return axis, notes


def temperature_meta(freq):
    """The ``meta`` entries of a result on the axis ``freq``:
    ``{"temperature_unverified": True, "temperature_note": ...}`` when the
    axis has no values (a run from ``chi0q_init``), else ``{}``."""
    if freq.values is None:
        return {"temperature_unverified": True,
                "temperature_note": TEMPERATURE_UNVERIFIED_NOTE}
    return {}


def rpa_frequency_source(run):
    """``"external_unverified"`` for an RPA run with ``[file.input]
    chi0q_init`` (matched in any case, as RPA does; two spellings raise
    UnsupportedLayoutError), else ``"config"``. FLEX does not consume
    ``chi0q_init``."""
    if run.mode == "RPA" and _io.file_input_value(run, "chi0q_init") is not None:
        return "external_unverified"
    return "config"


def payload_axes(member, shape):
    """``(frequency axis, q axis)`` of the stored payload ``member`` of
    ``shape``: green and sigma ``(1, nmat, nvol, n, n)`` give ``(1, 2)``; the
    spin-diagonal RPA bubble (rank 5 or 7, a leading spin axis of 2) gives
    ``(1, 2)``; every other susceptibility leads with frequency, ``(0, 1)``."""
    if member in ("green", "sigma"):
        return 1, 2
    if member == "chi0q" and len(shape) in (5, 7) and shape[0] == 2:
        return 1, 2
    return 0, 1


def file_frequency_axis(run, path, *, member, statistics, legacy):
    """:func:`frequency_axis` of the payload ``member`` of the file ``path``
    of ``run``, with the configured T and Nmat and the frequency source of
    :func:`rpa_frequency_source`."""
    shapes = _io.member_shapes(path)
    scalars = _io.scalar_members(path)
    if member not in shapes:
        raise _bad(path, "member {!r} is missing; members: {}".format(
            member, ", ".join(sorted(shapes)) or "none"))
    freq_ax, _ = payload_axes(member, shapes[member])
    if len(shapes[member]) <= freq_ax:
        raise _bad(path, "member {!r} has shape {}, which has no frequency axis"
                   .format(member, shapes[member]))
    return frequency_axis(scalars, shapes, statistics=statistics, T=run.param("T"),
                          frequency_source=rpa_frequency_source(run),
                          config_nmat=run.param("Nmat"), legacy=legacy, path=path,
                          payload_axis_len=shapes[member][freq_ax])


# ---------------------------------------------------------------- momentum


@dataclasses.dataclass(frozen=True)
class QGrid:
    """The momentum mesh of a stored q axis.

    Attributes
    ----------
    index : ndarray (nq, 3) of int64
        The stored ``wavevector_index``, one row per position of the stored
        q axis (FFT order: ``0, 1, ..., -1`` per axis, x slowest).
    unit : ndarray (3, 3)
        The stored ``wavevector_unit``.
    shape : tuple of int
        The mesh ``CellShape // SubShape`` of the input.
    fractional : ndarray (nq, 3)
        ``index / shape`` in fractional coordinates of the reciprocal basis,
        wrapped into ``[-1/2, 1/2)``. Gap files use the k mesh of their
        writer, ``[0, 1)``, instead.
    """
    index: np.ndarray
    unit: np.ndarray
    shape: tuple
    fractional: np.ndarray

    def position(self, frac):
        """The position on the stored q axis of the point ``frac``
        (fractional coordinates, wrapped mod 1). Raises ValueError unless
        the point lies on the mesh within 1e-9."""
        f = np.asarray(frac, dtype=float).reshape(-1)
        if f.size != 3 or not np.all(np.isfinite(f)):
            raise ValueError("a q point needs three finite fractional coordinates, "
                             "got {!r}".format(frac))
        shape = np.array(self.shape)
        m = f * shape
        r = np.round(m)
        if np.any(np.abs(m - r) / shape > 1e-9):
            raise ValueError("q = {} is not on the {} mesh".format(tuple(f), self.shape))
        key = np.mod(r.astype(np.int64), shape)
        hits = np.nonzero(np.all(np.mod(self.index, shape) == key, axis=1))[0]
        return int(hits[0])


def config_lattice(run):
    """``(cell_shape, sub_shape)`` of ``run`` as the RPA/FLEX lattice reads
    them (rpa.py ``Lattice``): ``CellShape`` padded to three axes,
    ``SubShape`` defaulting to ``CellShape``. Raises UnsupportedLayoutError
    for a shape the solver refuses."""
    def values(value, what):
        values = list(value) if isinstance(value, (list, tuple)) else [value]
        if not 1 <= len(values) <= 3 or not all(_is_int(v) and v > 0 for v in values):
            raise UnsupportedLayoutError(
                "[mode.param] {} = {!r} is not a list of one to three positive integers"
                .format(what, value), path=run.input_path)
        return [int(v) for v in values]

    if run.param("CellShape") is None:
        raise UnsupportedLayoutError("[mode.param] CellShape is not set in {}".format(
            run.input_path), path=run.input_path)
    cell = values(run.param("CellShape"), "CellShape")
    sub_value = run.param("SubShape", None)
    sub = list(cell) if sub_value is None else values(sub_value, "SubShape")
    if len(sub) != len(cell):
        raise UnsupportedLayoutError("SubShape and CellShape have different dimensions "
                                     "in {}".format(run.input_path), path=run.input_path)
    cell = tuple(cell) + (1,) * (3 - len(cell))
    sub = tuple(sub) + (1,) * (3 - len(sub))
    if any(c % s for c, s in zip(cell, sub)):
        raise UnsupportedLayoutError("SubShape {} does not divide CellShape {} in {}"
                                     .format(sub, cell, run.input_path),
                                     path=run.input_path)
    return cell, sub


def q_grid(data, *, cell_shape, sub_shape, path, payload_q_len):
    """The :class:`QGrid` of the open file ``data`` (an ``.npz`` archive or a
    mapping of its members) named ``path``, for the mesh
    ``cell_shape // sub_shape``. Refused with UnsupportedLayoutError: a
    missing member, a ``wavevector_unit`` that is not a real (3, 3) array, a
    ``wavevector_index`` that is not an integer (nq, 3) array, a set of rows
    other than exactly the mesh (a duplicated or a missing point), and nq
    other than ``payload_q_len``."""
    path = Path(path)
    names = set(data.files) if hasattr(data, "files") else set(data)
    for name in ("wavevector_unit", "wavevector_index"):
        if name not in names:
            raise _bad(path, "member {!r} is missing".format(name))
    unit = np.asarray(data["wavevector_unit"])
    if unit.shape != (3, 3) or unit.dtype.kind not in "iuf":
        raise _bad(path, "wavevector_unit must be a real (3, 3) array, got {} of dtype {}"
                   .format(unit.shape, unit.dtype))
    index = np.asarray(data["wavevector_index"])
    if index.ndim != 2 or index.shape[1] != 3 or index.dtype.kind not in "iu":
        raise _bad(path, "wavevector_index must be an integer (nq, 3) array, got {} of "
                   "dtype {}".format(index.shape, index.dtype))
    index = index.astype(np.int64)
    cell = tuple(int(c) for c in cell_shape)
    sub = tuple(int(s) for s in sub_shape)
    shape = tuple(c // s for c, s in zip(cell, sub))
    nvol = int(np.prod(shape))
    folded = np.mod(index, np.array(shape))
    codes = (folded[:, 0] * shape[1] + folded[:, 1]) * shape[2] + folded[:, 2]
    if index.shape[0] != nvol or np.unique(codes).size != nvol:
        raise _bad(path, "wavevector_index does not list each point of the {} mesh "
                   "(CellShape {} // SubShape {}) exactly once ({} rows, {} distinct "
                   "points)".format(shape, cell, sub, index.shape[0],
                                    np.unique(codes).size))
    if index.shape[0] != payload_q_len:
        raise _bad(path, "wavevector_index has {} rows but the stored q axis has {}"
                   .format(index.shape[0], payload_q_len))
    half = np.array(shape) // 2
    fractional = (np.mod(index + half, shape) - half) / np.array(shape, dtype=float)
    return QGrid(index=_freeze(index), unit=_freeze(unit.astype(float)), shape=shape,
                 fractional=_freeze(fractional))


# ----------------------------------------------------------------- markers


def _text_marker(path, name, shapes, scalars):
    """The value of the text marker ``name`` (None when absent); a member
    that is not a single string raises."""
    if name not in shapes:
        return None
    if name not in scalars or not isinstance(scalars[name], str):
        raise _bad(path, "marker {!r} must be a single text value".format(name))
    return scalars[name]


def _scheme_from_rank(rank):
    return {4: "reduced", 5: "reduced", 6: "general", 7: "general"}.get(rank)


def check_chi_markers(path, kind, run, *, legacy, payloads=None):
    """Check the convention markers of the RPA/FLEX file ``path`` of
    ``kind`` (one of :data:`CHI_MARKER_KINDS`) of ``run`` against the legacy
    table of this module, except ``freq_index`` (:func:`frequency_axis`).

    The momentum row calls ``hwave.solver.rpa.validate_momentum_convention``
    on the payload (also for a marked file: it refuses non-finite values).
    A reader that loads the payload anyway passes it as ``payloads``
    (``{member: array}``), so the file is read once; a member not given is
    loaded here. Returns the legacy notes;
    raises UnsupportedLayoutError for a marker with another value, a missing
    payload and every refusal of the table (the message mentions
    ``legacy=True`` only for an assumable row)."""
    from hwave.solver import rpa, spin_orbital
    if kind not in CHI_MARKER_KINDS:
        raise ValueError("unknown marker kind {!r}; expected one of {}".format(
            kind, ", ".join(CHI_MARKER_KINDS)))
    path = Path(path)
    shapes = _io.member_shapes(path)
    scalars = _io.scalar_members(path)
    loaded = dict(payloads or {})
    payloads = [m for m in CHI_MARKER_KINDS[kind] if m in shapes]
    if not payloads:
        raise _bad(path, "no {} member; members: {}".format(
            " or ".join(repr(m) for m in CHI_MARKER_KINDS[kind]),
            ", ".join(sorted(shapes)) or "none"))
    so = bool(run.spin_orbital) or scalars.get("spin_orbital") is True
    rank = len(shapes[payloads[0]])
    notes = []

    # index_convention
    ic = _text_marker(path, "index_convention", shapes, scalars)
    if ic is not None and ic != spin_orbital.INDEX_CONVENTION:
        raise _bad(path, "index_convention = {!r}; this version reads {!r} only".format(
            ic, spin_orbital.INDEX_CONVENTION))
    if ic is None and kind in _SPIN_AXIS_KINDS:
        if so:
            raise _bad(path, "the spin-orbital file has no index_convention marker; the "
                       "order of its spin-orbital axes cannot be verified")
        if not legacy:
            raise _bad(path, "no index_convention marker; spin_block would be assumed",
                       legacy_hint=True)
        notes.append(_note("index_convention", spin_orbital.INDEX_CONVENTION,
                           "the file has no index_convention marker; its spin axes are "
                           "taken in the spin-block order (spin * norb + orbital)"))

    # calc_scheme
    if kind in _CHI_KINDS:
        scheme = _text_marker(path, "calc_scheme", shapes, scalars)
        if scheme is not None and scheme not in _SCHEMES:
            raise _bad(path, "calc_scheme = {!r}; this version reads {} only".format(
                scheme, " and ".join(_SCHEMES)))
        if scheme is None:
            inferred = _scheme_from_rank(rank)
            if inferred is None:
                raise _bad(path, "no calc_scheme marker, and a rank-{} {} member fits no "
                           "layout".format(rank, payloads[0]))
            if not legacy:
                raise _bad(path, "no calc_scheme marker; {!r} would be inferred from the "
                           "rank {} of {}".format(inferred, rank, payloads[0]),
                           legacy_hint=True)
            notes.append(_note("calc_scheme", inferred,
                               "the file has no calc_scheme marker; {!r} is inferred "
                               "from the rank {} of {}".format(inferred, rank,
                                                               payloads[0])))

    # chi_convention of the FLEX channel files
    if kind == "flex_channel":
        conv = _text_marker(path, "chi_convention", shapes, scalars)
        layout = _text_marker(path, "chi_orbital_layout", shapes, scalars)
        if layout == "pairs":
            # the compact pair-space block of general FLEX (#394); its pair
            # list is validated by the chi reader
            if rank != 4 or conv != "myo":
                raise _bad(path, "a compact pair-space channel file needs a rank-4 "
                           "member and chi_convention = 'myo' (found rank {} and {!r})"
                           .format(rank, conv))
        elif rank == 4:
            if conv is not None and conv != "kuroki":
                raise _bad(path, "chi_convention = {!r} does not fit a rank-4 channel "
                           "file (expected 'kuroki')".format(conv))
            if conv is None:
                if not legacy:
                    raise _bad(path, "no chi_convention marker; 'kuroki' would be "
                               "assumed for the rank-4 channel file", legacy_hint=True)
                notes.append(_note("chi_convention", "kuroki",
                                   "the file has no chi_convention marker; the rank-4 "
                                   "channel file is taken as 'kuroki'"))
        elif rank == 6:
            if conv != "myo" or layout != "acbd":
                raise _bad(path, "a rank-6 channel file needs chi_convention = 'myo' and "
                           "chi_orbital_layout = 'acbd' (found {!r} and {!r}); files "
                           "written before the orbital-pair order was fixed cannot be "
                           "read".format(conv, layout))
        else:
            raise _bad(path, "a channel file of rank {} fits no layout (rank 4 or 6)"
                       .format(rank))

    # momentum_convention, checked by the solver's validator on the payload
    marked = _text_marker(path, "momentum_convention", shapes, scalars)
    if marked is not None and marked != MOMENTUM_CONVENTION:
        raise _bad(path, "momentum_convention = {!r}; this version reads {!r} only"
                   .format(marked, MOMENTUM_CONVENTION))
    if marked is None and not legacy:
        raise _bad(path, "no momentum_convention marker; {!r} would be assumed for a "
                   "payload even under q -> -q".format(MOMENTUM_CONVENTION),
                   legacy_hint=True)
    cell, sub = config_lattice(run)
    lattice = tuple(c // s for c, s in zip(cell, sub))
    with _io.open_npz(path) as data:
        for member in payloads:
            _, q_ax = payload_axes(member, shapes[member])
            if len(shapes[member]) <= q_ax or shapes[member][q_ax] != int(np.prod(lattice)):
                raise _bad(path, "member {!r} of shape {} has no q axis of length {} "
                           "(the {} mesh)".format(member, shapes[member],
                                                  int(np.prod(lattice)), lattice))
            payload = (loaded[member] if member in loaded
                       else _io.npz_member(data, path, member, "c"))
            if marked is None:
                _io.solver_check(
                    rpa.validate_momentum_convention, data, str(path), payload, q_ax,
                    lattice, path=path, check="momentum_convention",
                    hint="the momentum sign of the unmarked file cannot be verified; "
                         + _REGENERATE)
            else:
                _io.solver_check(rpa.validate_momentum_convention, data, str(path),
                                 payload, q_ax, lattice, path=path,
                                 check="momentum_convention")
    if marked is None:
        notes.append(_note("momentum_convention", MOMENTUM_CONVENTION,
                           "the file has no momentum_convention marker; its payload is "
                           "even under q -> -q, so both sign conventions give the same "
                           "values"))
    return notes
