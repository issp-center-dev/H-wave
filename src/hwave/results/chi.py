"""Susceptibilities of the RPA and FLEX runs, and the spin and charge
susceptibilities in one fixed convention.

* :func:`read_chi0q` and :func:`read_chiq` read the bare bubble and the
  RPA (or spin-orbital FLEX) susceptibility as stored, as a
  :class:`Susceptibility`; :func:`density_block` takes its density-density
  block of two spins.
* :func:`read_spin_charge` gives the spin and charge susceptibilities, a
  :class:`SpinCharge`: from ``chiq`` (RPA, spin-orbital FLEX), or from the
  spin and charge channel files ``chiq_s``/``chiq_c`` of a FLEX run that is
  not spin-orbital.
* :func:`chi_peak`, :func:`q_path` and :func:`on_grid` give the static
  peak, the static values along a path of q points, and the values on the
  q mesh.

The spin and charge convention
------------------------------
With ``chi^{st}_{ab}(q, i nu)`` the density-density block of the spins
``s, t`` and the orbitals ``a, b`` (:func:`density_block`), the values are
read in the spin-up row::

    chi_s[ab] = chi^{up,up}_{ab} - chi^{up,dn}_{ab}
    chi_c[ab] = chi^{up,up}_{ab} + chi^{up,dn}_{ab}

with no factor 1/2; ``chi_s_total`` and ``chi_c_total`` are the sums over
all orbital pairs ``(a, b)`` (not the trace). In the SU(2) limit
``chi_s = 2 chi_zz`` and ``chi_c = chi_nn / 2``. The alternative
``(chi^{up,up} + chi^{dn,dn} - chi^{up,dn} - chi^{dn,up}) / 2`` is
``2 chi_zz`` also without SU(2) (see issue #358); here the spin-up row is
kept so that RPA and FLEX numbers compare directly: for the Hubbard
interaction U the RPA values equal ``chi0 / (1 -+ U chi0)``, which is what
FLEX stores as its spin and charge channels (the Kuroki and Myo forms).

When ``chi^{dn,dn}`` differs from ``chi^{up,up}`` (a Zeeman field, or a
spin-orbital run with a field along z), the spin-up-row values are still
returned; :func:`read_spin_charge` then logs a WARNING and sets
``meta["su2_note"]``. ``density_block`` gives the four spin blocks.

Sign and units. Every susceptibility uses the sign convention of the
bare bubble ``chi0 = -(T/N) sum G G``. A finite Matsubara cutoff can make
even a static density bubble negative. The values are in inverse units
of the energies of the Transfer file, per
(super)cell: with a SubShape, the orbitals of a supercell are counted
(``norb = Geometry norb * prod(SubShape)``, spin excluded) and q runs over
the supercell zone, so the totals scale with the SubShape volume;
``meta["supercell"]`` records SubShape.

How the density blocks are read from the stored arrays (``n = norb``,
spin-block index ``A = s n + a``):

* ``spin_block`` (every ``chiq``; a spinful bubble): reduced
  ``values[..., s n + a, t n + b]``; general
  ``values[..., s n + a, s n + a, t n + b, t n + b]``.
* ``spin_free`` (a bubble of a spin-independent band): reduced
  ``values[..., a, b]``, general ``values[..., a, a, b, b]``, for
  ``s = t``; zero for ``s != t``.
* ``spin_diag`` (a bubble of a spin-diagonal band, a leading spin axis):
  ``values[s, ...]`` read as ``spin_free``; zero for ``s != t``.
* ``channel`` (the FLEX ``chiq_s``/``chiq_c`` of a run that is not
  spin-orbital, already ``chi_s``/``chi_c``): reduced (Kuroki) files are
  stored in the spin-degenerate spin-block form and read in their up block
  ``values[..., a, b]``, ``a, b < n``; general (Myo) files are over the
  orbital pairs ``(a, c), (b, d)`` (``chi_orbital_layout = "acbd"``) and
  read in the density pairs ``values[..., a, a, b, b]``. They hold no spin
  blocks (:func:`density_block` refuses them).

Legacy files. Files written before the q-grid members
(``wavevector_index``, ``wavevector_unit``) are read with ``legacy=True``:
the q points are then taken in the order every RPA and FLEX version stores
them (the FFT order ``0, 1, ..., -1`` per axis, x slowest), the unit from
the Geometry file as the writer computes it, with a note in
``meta["legacy_notes"]``. The other markers follow the legacy table of
:mod:`hwave.results.axes`.
"""
from __future__ import annotations

import dataclasses
import logging
import math
from pathlib import Path
from typing import Optional

import numpy as np

from hwave.results import _io
from hwave.results._frozen import _freeze
from hwave.results.axes import (
    FrequencyAxis, QGrid, check_chi_markers, config_lattice, file_frequency_axis,
    payload_axes, q_grid, temperature_meta)
from hwave.results.errors import MissingOutputError, UnsupportedLayoutError
from hwave.results.provenance import Provenance, check_same_run, read_provenance
from hwave.results.run import as_run, require_mode
from hwave.results.status import require_scf_steps

__all__ = ["Susceptibility", "SpinCharge", "ChiPeak", "QPath", "read_chi0q",
           "read_chiq", "density_block", "read_spin_charge", "chi_peak", "q_path",
           "on_grid"]

logger = logging.getLogger(__name__)

_LEGACY_HINT = "pass legacy=True to read it with the assumption listed in meta"
_REGENERATE = "regenerate the file with the current H-wave"

#: above this ``su2_residual``, :func:`read_spin_charge` warns
SU2_TOLERANCE = 1e-8
#: the note of a run whose up and down blocks differ
SU2_NOTE = ("χ↑↑ ≠ χ↓↓: the spin-up-row χ_s is not 2χ_zz here; use density_block "
            "for the four spin blocks")
#: the note of a negative static value (:func:`chi_peak`)
NEGATIVE_NOTE = ("negative static χ can indicate a Stoner or charge instability. "
                 "Beyond a pole the maximum is not a physical peak. Check Matsubara "
                 "convergence and round-off before inferring a pole.")
_NEGATIVE_ROW_NOTE = ("the spin-up row alone can give a negative value even for "
                      "a positive definite response. Check all four spin blocks "
                      "with density_block before inferring an instability.")
#: the orbital-pair order of the general FLEX files (flex.py
#: ``FLEX.save_results``: axes (a, c, b, d))
_PAIR_ORDER = "acbd"
#: ties of :func:`chi_peak`, relative to the maximum
TIE_RTOL = 1e-12

#: members listed in ``meta["extra_members"]`` and not read: the RPA
#: transverse channel and the bond-resolved channels
_EXTRA_PREFIXES = ("chiq_pm", "transverse_", "longitudinal_bond_")

# The layouts, per producer and file, as (axes, scheme, spin_layout). "F" is
# the frequency axis, "Q" the q axis, "n" the orbitals, "N" = 2 n the
# spin-block spin-orbitals, "2" a leading spin axis.
#   RPA (rpa.py ``RPA._check_chi0q``, ``RPA.save_results``): the bubble is
#   spin-free, spin-diagonal or spinful; chiq is always spin-block.
#   FLEX (flex.py ``FLEX.save_results``): the reduced bubble is inflated to
#   the spin-block form; the general bubble is spin-free over orbitals, or
#   spin-block in spin-orbital runs; chiq is written by spin-orbital runs
#   only (general).
_LAYOUTS = {
    ("RPA", "chi0q"): (
        (("F", "Q", "n", "n"), "reduced", "spin_free"),
        (("2", "F", "Q", "n", "n"), "reduced", "spin_diag"),
        (("F", "Q", "N", "N"), "reduced", "spin_block"),
        (("F", "Q", "n", "n", "n", "n"), "general", "spin_free"),
        (("2", "F", "Q", "n", "n", "n", "n"), "general", "spin_diag"),
        (("F", "Q", "N", "N", "N", "N"), "general", "spin_block"),
    ),
    ("RPA", "chiq"): (
        (("F", "Q", "N", "N"), "reduced", "spin_block"),
        (("F", "Q", "N", "N", "N", "N"), "general", "spin_block"),
    ),
    ("FLEX", "chi0q"): (
        (("F", "Q", "N", "N"), "reduced", "spin_block"),
        (("F", "Q", "n", "n", "n", "n"), "general", "spin_free"),
        (("F", "Q", "N", "N", "N", "N"), "general", "spin_block"),
    ),
    ("FLEX", "chiq"): (
        (("F", "Q", "N", "N", "N", "N"), "general", "spin_block"),
    ),
    # the spin and charge channels of a run that is not spin-orbital: the
    # reduced (Kuroki) files are inflated to the spin-block form, the
    # general (Myo) files are over orbital pairs (a, c, b, d)
    ("FLEX", "chiq_s"): (
        (("F", "Q", "N", "N"), "reduced", "channel"),
        (("F", "Q", "n", "n", "n", "n"), "general", "channel"),
    ),
}
_LAYOUTS[("FLEX", "chiq_c")] = _LAYOUTS[("FLEX", "chiq_s")]

#: the chi_convention of each FLEX channel layout (flex.py
#: ``FLEX.save_results``)
_CHANNEL_CONVENTION = {"reduced": "kuroki", "general": "myo"}
#: the relative size above which the spin-block structure of a reduced
#: channel file (equal diagonal blocks, zero cross blocks) is refused
_INFLATION_RTOL = 1e-12


@dataclasses.dataclass(frozen=True)
class Susceptibility:
    """A susceptibility file of an RPA or FLEX run, as stored.

    Attributes
    ----------
    kind : str
        ``"chi0q"``, ``"chiq"``, or a FLEX channel ``"chiq_s"``/``"chiq_c"``.
    producer : str
        ``"RPA"`` or ``"FLEX"``.
    values : ndarray
        The stored array (read-only), in the layout ``scheme`` and
        ``spin_layout`` describe (module text).
    scheme : str
        ``"reduced"`` (two orbital indices per spin pair) or ``"general"``
        (four).
    spin_layout : str
        ``"spin_free"``, ``"spin_diag"``, ``"spin_block"`` or, for a FLEX
        channel file, ``"channel"``.
    norb : int
        The orbitals per (super)cell, spin excluded.
    nd : int
        The size of the stored orbital axes: ``2 norb`` for the spin-block
        layout and a reduced FLEX channel file, ``norb`` otherwise.
    chi_convention : str or None
        The stored ``chi_convention`` marker (FLEX); None for RPA.
    freq : FrequencyAxis
        The bosonic frequencies of the stored frequency axis.
    q : QGrid
        The q points of the stored q axis.
    spin_orbital : bool
        Whether the file is a spin-orbital archive.
    provenance : Provenance or None
        The provenance of a spin-orbital archive.
    source : Path
        The file read.
    meta : dict
        ``legacy_notes``; ``supercell`` (SubShape); the stored
        ``calc_scheme_requested``, ``scheme_resolution``, ``coeff_tail``
        and ``tail_endpoint`` where present; ``spin_resolved`` (a
        spin-resolved Transfer); ``block_layout`` (spin-orbital archives
        only, as validated by H-wave): a dict ``{"value", "file",
        "describes", "note"}``. The value (``"dense"`` or ``"sz_packed"``)
        is the slot layout of the run's bond archive
        (``longitudinal_bond``), stamped on this file as provenance; the
        array ``values`` of this file is always dense;
        ``extra_members`` (members not read: the transverse and the
        bond-resolved channels); ``temperature_unverified`` and
        ``temperature_note`` for a run from ``chi0q_init``;
        ``rpa_past_pole`` (True) and ``rpa_pole`` (``{channel:
        {"indicator", "q"}}``) when the final on-site FLEX iterate was past
        the static RPA pole (the archive keys are written only then, issue
        #397). The prefixed keys of a bond FLEX run
        (``longitudinal_bond_rpa_*``) are not read.
    """
    kind: str
    producer: str
    values: np.ndarray
    scheme: str
    spin_layout: str
    norb: int
    nd: int
    chi_convention: Optional[str]
    freq: FrequencyAxis
    q: QGrid
    spin_orbital: bool
    provenance: Optional[Provenance]
    source: Path
    meta: dict


@dataclasses.dataclass(frozen=True)
class SpinCharge:
    """The spin and charge susceptibilities of a run (module text).

    Attributes
    ----------
    chi_s, chi_c : ndarray (nfreq, nq, norb, norb)
        ``chi_s[ab]`` and ``chi_c[ab]`` of the convention of this module.
    chi_s_total, chi_c_total : ndarray (nfreq, nq)
        Their sums over all orbital pairs ``(a, b)``.
    su2_residual : float or None
        ``max(|chi^{dn,dn} - chi^{up,up}|, |chi^{dn,up} - chi^{up,dn}|) /
        max(|chi^{up,up}|, |chi^{up,dn}|)`` (largest absolute values over
        every element); None where the file holds no spin resolution. It
        measures only the up/down exchange symmetry, not full SU(2):
        ``chi_xx = chi_zz`` is not tested, and a field in the xy plane can
        give 0.
    convention : str
        ``"spin_up_row"`` (from a spin-resolved ``chiq``), or
        ``"flex_channel:kuroki"`` / ``"flex_channel:myo"`` (from the FLEX
        channel files).
    freq : FrequencyAxis
    q : QGrid
    sources : tuple of Path
        The files read.
    meta : dict
        ``producer``, ``supercell``, ``legacy_notes``; ``extra_members``
        (a dict from each file in ``sources`` to the members of it that are
        not read, e.g. the static bond-resolved channels
        ``longitudinal_bond_*`` that FLEX writes into ``chiq_s``);
        ``su2_note`` when ``su2_residual`` exceeds 1e-8;
        ``temperature_unverified`` and ``temperature_note`` for a run from
        ``chi0q_init``; ``rpa_past_pole`` and ``rpa_pole`` as in
        :class:`Susceptibility` (from ``chiq_s`` of a FLEX run that is not
        spin-orbital).
    """
    chi_s: np.ndarray
    chi_c: np.ndarray
    chi_s_total: np.ndarray
    chi_c_total: np.ndarray
    su2_residual: Optional[float]
    convention: str
    freq: FrequencyAxis
    q: QGrid
    sources: tuple
    meta: dict


@dataclasses.dataclass(frozen=True)
class ChiPeak:
    """The largest static value of ``chi_s_total`` or ``chi_c_total``.

    Attributes
    ----------
    channel : str
        ``"s"`` or ``"c"``.
    q_index : int
        Its position on the stored q axis.
    q_fractional : tuple of float
        ``q.fractional[q_index]``, in ``[-1/2, 1/2)``.
    value : float
        The real part of the static total there.
    imag : float
        Its imaginary part.
    ties : int
        The number of q points within ``1e-12 |value|`` of the maximum; the
        first of them in stored q order is returned.
    meta : dict
        ``min_static_real`` (the smallest real part over q),
        ``min_static_index`` (its position on the stored q axis, the first
        of ties) and ``min_static_q`` (``q.fractional`` there, in
        ``[-1/2, 1/2)``), ``note`` when it is negative, ``static_position``.
    """
    channel: str
    q_index: int
    q_fractional: tuple
    value: float
    imag: float
    ties: int
    meta: dict


@dataclasses.dataclass(frozen=True)
class QPath:
    """The static values along a path of q points (:func:`q_path`).

    Attributes
    ----------
    fractional : ndarray (n, 3)
        The path points, unwrapped (fractional coordinates of the
        reciprocal basis; they may lie outside ``[-1/2, 1/2)``).
    q_index : ndarray (n,) of int64
        The position of each point on the stored q axis (wrapped mod 1).
    distance : ndarray (n,)
        The cumulative Euclidean length along the path, in fractional
        coordinates. Cartesian lengths need the reciprocal basis
        (``q.unit``), which this function does not apply.
    values : ndarray (n,) complex
        The static total at each point.
    """
    fractional: np.ndarray
    q_index: np.ndarray
    distance: np.ndarray
    values: np.ndarray


# ------------------------------------------------------------------ helpers


def _bad(path, message, hint=_REGENERATE):
    return UnsupportedLayoutError("{}: {}".format(path, message), path=path, hint=hint)


def _chi_run(run_or_toml, base_dir):
    return require_mode(as_run(run_or_toml, base_dir=base_dir), ("RPA", "FLEX"))


def _norb(run):
    """The orbitals per (super)cell, spin excluded: Geometry norb times the
    SubShape volume, halved in spin-orbital runs (where the Geometry counts
    spin-orbitals)."""
    geometry = _io.read_geometry(_io.input_file_path(run, "Geometry"))
    _, sub = config_lattice(run)
    n = geometry.norb
    if run.spin_orbital:
        if n % 2:
            raise UnsupportedLayoutError(
                "{}: the Geometry of a spin-orbital run declares {} orbitals, which is "
                "not a number of spin-orbital pairs".format(geometry.source, n),
                path=geometry.source)
        n //= 2
    return n * int(np.prod(sub))


def _render(axes, n):
    names = {"F": "nfreq", "N": str(2 * n), "n": str(n), "2": "2"}
    return "({})".format(", ".join(names.get(a, a) for a in axes))


#: the switch that makes general FLEX write the full orbital layout
_CHI_FULL_HINT = "write the full susceptibilities with [file.output] chi_full = true"
#: the members of a general FLEX run that have a compact pair-space form
_COMPACT_KEYS = ("chi0q", "chiq_s", "chiq_c")


def _compact_meta(path, producer, key, scalars, shapes, marked_so, n, nq):
    """``(PairSpace, shape check)`` of a compact pair-space member (#394), or
    None when the file holds the full layout. The pair list is validated by
    the solver reader (``load_pair_space_meta``)."""
    if "chi_orbital_layout" not in shapes or scalars.get("chi_orbital_layout") != "pairs":
        return None
    if producer != "FLEX" or key not in _COMPACT_KEYS or marked_so:
        raise _bad(path, "chi_orbital_layout = 'pairs' does not fit a {} {}{} file".format(
            producer, key, " of a spin-orbital run" if marked_so else ""),
            hint=_CHI_FULL_HINT)
    from hwave.solver.eliashberg.io import load_pair_space_meta
    with _io.open_npz(path) as data:
        try:
            ps = load_pair_space_meta(data, str(path))
        except ValueError as exc:
            raise _bad(path, str(exc), hint=_CHI_FULL_HINT) from None
        stored_norb = int(data["norb"])
    if stored_norb != n:
        raise _bad(path, "the pair-space archive holds norb = {}, but the run has {} "
                   "orbitals".format(stored_norb, n), hint=_CHI_FULL_HINT)
    return ps


def _layout(path, producer, key, shape, n, nq):
    """``(scheme, spin_layout)`` of a stored ``shape``; UnsupportedLayoutError
    naming the shape and the expected ones when no row fits. An RPA run with
    matsubara_frequency = "none" stores no frequency."""
    rows = _LAYOUTS[(producer, key)]
    sizes = {"Q": nq, "n": n, "N": 2 * n, "2": 2}
    min_freq = 0 if producer == "RPA" else 1
    for axes, scheme, spin_layout in rows:
        if len(axes) == len(shape) and all(
                (dim >= min_freq if a == "F" else dim == sizes[a]) for a, dim in zip(axes, shape)):
            return scheme, spin_layout
    expected = ", ".join(_render([str(nq) if a == "Q" else a for a in axes], n)
                         for axes, _, _ in rows)
    raise _bad(path, "member {!r} has shape {}, which fits no {} {} layout for {} "
               "orbitals and {} q points; expected one of {}".format(
                   key, tuple(shape), producer, key, n, nq, expected))


def _pair_meta(ps):
    """The metadata of a compact archive: the stored values are the ``P x P``
    block of the acbd orbital-pair matrix, row ``i`` the pair
    ``pair_index[i]`` (first two legs), column ``j`` the pair ``pair_index[j]``
    (last two)."""
    return {"chi_orbital_layout": "pairs", "pair_index": np.array(ps.pairs),
            "pair_site_labels": np.array(ps.site_labels),
            "pair_note": "values hold the same-site pair block (|P|, |P|) of the "
                         "full (norb, norb, norb, norb) layout, not zero-padded; "
                         + _CHI_FULL_HINT + " for the full layout"}


def _klist(n):
    # the writer's order of one axis (rpa.py ``RPA._init_wavevec``)
    return np.roll(np.arange(n) - (n // 2), -(n // 2))


def _legacy_q_members(run, path):
    """``{"wavevector_index", "wavevector_unit"}`` as the writer computes
    them (rpa.py ``RPA._init_wavevec``, on the folded geometry of
    ``fold.reshape_geometry``)."""
    from hwave.solver import fold
    cell, sub = config_lattice(run)
    shape = tuple(c // s for c, s in zip(cell, sub))
    geometry = _io.read_geometry(_io.input_file_path(run, "Geometry"))
    rvec = np.asarray(geometry.lattice_vectors, dtype=float)
    if any(s > 1 for s in sub):
        rvec = fold.reshape_geometry(
            {"norb": geometry.norb, "rvec": rvec,
             "center": np.asarray(geometry.centres, dtype=float)}, sub)["rvec"]
    omega = np.dot(rvec[0], np.cross(rvec[1], rvec[2]))
    unit = np.array([np.cross(rvec[(i + 1) % 3], rvec[(i + 2) % 3]) / omega
                     * 2 * np.pi / shape[i] for i in range(3)])
    index = np.array([(i, j, k) for i in _klist(shape[0]) for j in _klist(shape[1])
                      for k in _klist(shape[2])], dtype=np.int64)
    return {"wavevector_index": index, "wavevector_unit": unit}


def _text(path, scalars, shapes, name):
    if name not in shapes:
        return None
    if name not in scalars or not isinstance(scalars[name], str):
        raise _bad(path, "marker {!r} must be a single text value".format(name))
    return scalars[name]


def _read_sus(run, key, legacy):
    """The :class:`Susceptibility` of output ``key`` (``"chi0q"`` or
    ``"chiq"``) of the RPA or FLEX ``run``."""
    producer = run.mode
    require_scf_steps(run, key)
    try:
        path = run.path(key)
    except MissingOutputError as exc:
        if producer == "RPA" and key == "chiq" and key in run.outputs:
            raise MissingOutputError(
                exc.message, path=exc.path,
                hint="RPA writes chiq only when the Hamiltonian has a two-body term "
                     "(an interaction file such as CoulombIntra)") from None
        raise
    shapes = _io.member_shapes(path)
    scalars = _io.scalar_members(path)
    if key not in shapes:
        raise _bad(path, "member {!r} is missing; members: {}".format(
            key, ", ".join(sorted(shapes)) or "none"))

    marked_so = "spin_orbital" in shapes
    if marked_so and scalars.get("spin_orbital") is not True:
        raise _bad(path, "member 'spin_orbital' must be the value True")
    if marked_so and not run.spin_orbital:
        raise UnsupportedLayoutError(
            "{} is a spin-orbital archive, but {} is not a spin-orbital run".format(
                path, run.input_path), path=path,
            hint="read the file with the input of the run that wrote it")
    if run.spin_orbital and not marked_so:
        raise UnsupportedLayoutError(
            "{} of the spin-orbital run {} has no spin_orbital marker, so its axes "
            "cannot be told from those of a run that is not spin-orbital".format(
                path, run.input_path), path=path,
            hint="rerun the spin-orbital run so that it computes {} itself".format(key))

    n = _norb(run)
    cell, sub = config_lattice(run)
    mesh = tuple(c // s for c, s in zip(cell, sub))
    nq = int(np.prod(mesh))
    pair_space = _compact_meta(path, producer, key, scalars, shapes, marked_so, n, nq)
    if pair_space is not None:
        shp = tuple(shapes[key])
        if len(shp) != 4 or shp[1] != nq or shp[2:] != (pair_space.n, pair_space.n):
            raise _bad(path, "member {!r} has shape {}, but a pair-space archive of {} "
                       "pairs and {} q points holds (nfreq, {}, {}, {})".format(
                           key, shp, pair_space.n, nq, nq, pair_space.n, pair_space.n),
                       hint=_CHI_FULL_HINT)
        scheme = "general"
        spin_layout = "channel" if key != "chi0q" else "spin_free"
    else:
        scheme, spin_layout = _layout(path, producer, key, shapes[key], n, nq)
    stored_scheme = _text(path, scalars, shapes, "calc_scheme")
    if stored_scheme is not None and stored_scheme != scheme:
        raise _bad(path, "calc_scheme = {!r}, but member {!r} of shape {} has the {} "
                   "layout".format(stored_scheme, key, shapes[key], scheme))
    # the orbital-pair order of the four-index FLEX files: FLEX stamps
    # chi_orbital_layout = "acbd" on its general chiq (flex.py
    # ``FLEX.save_results``) so that a later change of the order fails
    # fast; RPA never writes the marker
    pair_order = _text(path, scalars, shapes, "chi_orbital_layout")
    if producer == "FLEX" and scheme == "general" and key == "chiq" and pair_order is None:
        raise _bad(path, "the general FLEX chiq has no chi_orbital_layout marker; its "
                   "orbital-pair order cannot be verified")
    if pair_space is not None:
        pass        # validated by _compact_meta
    elif pair_order is not None and (producer != "FLEX" or scheme != "general"
                                     or pair_order != _PAIR_ORDER):
        raise _bad(path, "chi_orbital_layout = {!r} does not fit a {} {} {} file (this "
                   "version reads {!r} on general FLEX files only)".format(
                       pair_order, scheme, producer, key, _PAIR_ORDER))
    if "block_layout" in shapes and not marked_so:
        raise _bad(path, "member 'block_layout' is written on spin-orbital archives "
                   "only, and this file is not one")

    freq, freq_notes = file_frequency_axis(run, path, member=key, statistics="boson",
                                           legacy=legacy)
    notes = list(freq_notes)
    _, q_ax = payload_axes(key, shapes[key])
    with _io.open_npz(path) as data:
        values = _io.npz_member(data, path, key, "c")
        has = [m in shapes for m in ("wavevector_index", "wavevector_unit")]
        if all(has):
            q = q_grid(data, cell_shape=cell, sub_shape=sub, path=path,
                       payload_q_len=shapes[key][q_ax])
        elif any(has) or marked_so:
            raise _bad(path, "the q-grid members wavevector_index and wavevector_unit "
                       "are not both present ({} missing)".format(
                           " and ".join(m for m, h in zip(
                               ("wavevector_index", "wavevector_unit"), has) if not h)))
        elif not legacy:
            raise UnsupportedLayoutError(
                "{} has no wavevector_index/wavevector_unit; the q order the writer "
                "uses (FFT order, x slowest) would be assumed".format(path), path=path,
                hint=_LEGACY_HINT)
        else:
            q = q_grid(_legacy_q_members(run, path), cell_shape=cell, sub_shape=sub,
                       path=path, payload_q_len=shapes[key][q_ax])
            notes.append({"marker": "wavevector_index", "assumed": "fft_order",
                          "text": "the file has no wavevector_index/wavevector_unit; "
                                  "its q points are taken in the FFT order every "
                                  "writer uses (0, 1, ..., -1 per axis, x slowest), "
                                  "the unit from the Geometry file"})
        prov = read_provenance(data, path, kind=key)
        # the static RPA pole of the final FLEX iterate (issue #397), written
        # only past the pole
        from hwave.results.pairing import _pole_from_npz
        pole = _pole_from_npz(path, data, shapes, scalars)
    marker_kind = ("flex_channel" if key in ("chiq_s", "chiq_c")
                   else "{}_{}".format(producer.lower(), key))
    notes.extend(check_chi_markers(path, marker_kind, run, legacy=legacy,
                                   payloads={key: values}))
    if prov is not None:
        check_same_run(prov, T=run.param("T"))

    meta = {"legacy_notes": notes, "supercell": tuple(sub)}
    if pair_space is not None:
        meta.update(_pair_meta(pair_space))
    for name in ("calc_scheme_requested", "scheme_resolution", "tail_endpoint"):
        value = _text(path, scalars, shapes, name)
        if value is not None:
            meta[name] = value
    layout = _text(path, scalars, shapes, "block_layout")
    if layout is not None:        # validated by fingerprint.validate_structure
        meta["block_layout"] = {
            "value": layout, "file": str(path),
            "describes": "the slot layout of the run's bond archive "
                         "(longitudinal_bond), recorded on this file as provenance",
            "note": "the array of this file is dense whatever the value"}
    if "coeff_tail" in scalars:
        meta["coeff_tail"] = scalars["coeff_tail"]
    if scalars.get("spin_resolved") is True:
        meta["spin_resolved"] = True
    meta["extra_members"] = sorted(m for m in shapes if m.startswith(_EXTRA_PREFIXES))
    meta.update(temperature_meta(freq))
    meta.update(pole)
    return Susceptibility(
        kind=key, producer=producer, values=_freeze(values), scheme=scheme,
        spin_layout=spin_layout, norb=n, nd=int(shapes[key][-1]),
        chi_convention=_text(path, scalars, shapes, "chi_convention"), freq=freq, q=q,
        spin_orbital=marked_so, provenance=prov, source=Path(path), meta=_freeze(meta))


# ------------------------------------------------------------------ readers


def read_chi0q(run_or_toml, *, base_dir=None, legacy=False) -> Susceptibility:
    """Read the bare bubble ``chi0q`` of an RPA or FLEX run (a
    :class:`hwave.results.Run` or the path of its input TOML file).

    Raises MissingOutputError when ``chi0q`` is not configured or its file
    is absent (and, for FLEX, when the run performed no step);
    UnsupportedLayoutError for another mode, a stored shape that fits no
    layout (the message lists the expected ones), a marker the legacy table
    refuses (module text), a spin-orbital file of a run that is not
    spin-orbital or the reverse, and a spin-orbital archive whose
    provenance does not fit the configured temperature."""
    return _read_sus(_chi_run(run_or_toml, base_dir), "chi0q", legacy)


def read_chiq(run_or_toml, *, base_dir=None, legacy=False) -> Susceptibility:
    """Read the susceptibility ``chiq`` of an RPA run or a spin-orbital
    FLEX run, as :func:`read_chi0q` reads ``chi0q``. RPA writes it only when
    the Hamiltonian has a two-body term. A FLEX run that is not
    spin-orbital stores its spin and charge channels instead: MissingOutputError,
    with a hint naming :func:`read_spin_charge`; with a spin-resolved
    Transfer file (``w90spin``) such a run is not supported
    (UnsupportedLayoutError)."""
    run = _chi_run(run_or_toml, base_dir)
    if run.mode == "FLEX" and not run.spin_orbital:
        _refuse_spin_resolved_flex(run)
        raise MissingOutputError(
            "{}: a FLEX run that is not spin-orbital stores no spin-resolved chiq"
            .format(run.input_path), path=run.input_path,
            hint="FLEX stores the spin and charge channels; use read_spin_charge")
    return _read_sus(run, "chiq", legacy)


def _check_spin(s, name):
    if isinstance(s, (bool, np.bool_)) or not isinstance(s, (int, np.integer)) \
            or s not in (0, 1):
        raise ValueError("{} must be the spin 0 (up) or 1 (down), got {!r}".format(name, s))
    return int(s)


def density_block(sus, s, t):
    """The density-density block ``chi^{st}_{ab}`` of the spins ``s, t``
    (0 up, 1 down) of the :class:`Susceptibility` ``sus``, a new array of
    shape ``(nfreq, nq, norb, norb)`` (module text for each layout). For the
    spin-free and spin-diagonal bubbles it is zero for ``s != t``. A FLEX
    channel file holds no spin blocks: ValueError, as for a spin other than
    0 or 1."""
    s = _check_spin(s, "s")
    t = _check_spin(t, "t")
    if sus.meta.get("chi_orbital_layout") == "pairs":
        raise ValueError("{} is a compact pair-space archive, which holds no full "
                         "orbital legs; {}".format(sus.source, _CHI_FULL_HINT))
    if sus.spin_layout == "channel":
        raise ValueError("{} is a FLEX channel file ({}), which holds no spin blocks; "
                         "read it with read_spin_charge".format(sus.source, sus.kind))
    n = sus.norb
    values = sus.values
    if sus.spin_layout == "spin_block":
        rows = s * n + np.arange(n)
        cols = t * n + np.arange(n)
    elif sus.spin_layout in ("spin_free", "spin_diag"):
        if sus.spin_layout == "spin_diag":
            values = values[s]
        if s != t:
            return np.zeros(values.shape[:2] + (n, n), dtype=values.dtype)
        rows = cols = np.arange(n)
    else:
        raise ValueError("unknown spin_layout {!r}".format(sus.spin_layout))
    if sus.scheme == "reduced":
        return np.array(values[:, :, rows[:, None], cols[None, :]])
    return np.array(values[:, :, rows[:, None], rows[:, None], cols[None, :],
                           cols[None, :]])


def _refuse_spin_resolved_flex(run):
    """A FLEX run that is not spin-orbital with a spin-resolved Transfer
    file (``w90spin``) writes the spinful ``chiq`` and, unless its one-body
    term is spin-diagonal, no channel files; neither is read by this
    version (UnsupportedLayoutError)."""
    if run.meta.get("unresolved_outputs"):
        raise UnsupportedLayoutError(
            "{}: the susceptibilities of a FLEX run with a spin-resolved Transfer file "
            "that is not spin-orbital are not supported by this version of "
            "hwave.results ({})".format(run.input_path, run.meta.get("unresolved_note")),
            path=run.input_path,
            hint="no reader of this version reads them; run the model in spin-orbital "
                 "mode ([mode] enable_spin_orbital = true) to read chiq with read_chiq")


def _channel_path(run, key):
    _refuse_spin_resolved_flex(run)
    return run.path(key)


def _channel_values(sus):
    """``chi[..., a, b]`` of the FLEX channel file ``sus``: the up block of
    a reduced (Kuroki) file, whose spin-block structure is checked (equal
    diagonal blocks, zero cross blocks: the SU(2) inflation of flex.py), or
    the density pairs ``[a, a, b, b]`` of a general (Myo) file."""
    n = sus.norb
    v = sus.values
    if sus.meta.get("chi_orbital_layout") == "pairs":
        # the density pairs (a, a) are always in P: row/column of the pair
        # (a, a) in the stored list
        pairs = np.asarray(sus.meta["pair_index"])
        flat = {(int(a), int(b)): i for i, (a, b) in enumerate(pairs)}
        diag = np.array([flat[(a, a)] for a in range(n)])
        return np.array(v[:, :, diag[:, None], diag[None, :]])
    if sus.scheme == "general":
        idx = np.arange(n)
        return np.array(v[:, :, idx[:, None], idx[:, None], idx[None, :], idx[None, :]])
    up = v[..., :n, :n]
    scale = max(float(np.max(np.abs(up))) if up.size else 0.0, 1e-300)
    off = max(float(np.max(np.abs(v[..., :n, n:]))), float(np.max(np.abs(v[..., n:, :n]))),
              float(np.max(np.abs(v[..., n:, n:] - up)))) if up.size else 0.0
    if off > _INFLATION_RTOL * scale:
        raise UnsupportedLayoutError(
            "{}: the reduced channel file is not the spin-degenerate spin-block form "
            "(its down block or a cross block differs from the up block by {:.3e}, "
            "relative {:.3e})".format(sus.source, off, off / scale), path=sus.source,
            hint="this reader reads the spin and charge channels of SU(2) FLEX runs")
    return np.array(up)


def _flex_spin_charge(run, legacy):
    """:func:`read_spin_charge` of a FLEX run that is not spin-orbital: the
    channel files ``chiq_s`` and ``chiq_c``."""
    from hwave.results.flex import _check_flex_identity
    for key in ("chiq_s", "chiq_c"):
        require_scf_steps(run, key)
    paths = [_channel_path(run, key) for key in ("chiq_s", "chiq_c")]
    _check_flex_identity(run, paths, legacy=legacy)
    s_sus = _read_sus(run, "chiq_s", legacy)
    c_sus = _read_sus(run, "chiq_c", legacy)
    if s_sus.scheme != c_sus.scheme:
        from hwave.results.flex import _different
        raise _different(paths[0], paths[1], "have the {} and the {} layout ({} and {})"
                         .format(s_sus.scheme, c_sus.scheme,
                                 _CHANNEL_CONVENTION[s_sus.scheme],
                                 _CHANNEL_CONVENTION[c_sus.scheme]))
    chi_s = _channel_values(s_sus)
    chi_c = _channel_values(c_sus)
    meta = {"producer": "FLEX", "supercell": s_sus.meta["supercell"],
            "legacy_notes": list(s_sus.meta["legacy_notes"])
            + list(c_sus.meta["legacy_notes"]),
            "extra_members": {str(x.source): list(x.meta["extra_members"])
                              for x in (s_sus, c_sus)}}
    # the two channel files of one FLEX run carry the same static RPA pole
    # block (issue #397), or neither does
    from hwave.results.pairing import _same_pole
    ps, pc = s_sus.meta.get("rpa_pole"), c_sus.meta.get("rpa_pole")
    if (ps is None) != (pc is None) or (
            ps is not None and not _same_pole(dict(ps), dict(pc))):
        from hwave.results.flex import _different
        raise _different(paths[0], paths[1], "carry different static RPA pole keys "
                         "(rpa_past_pole: {} and {})".format(
                             "present" if ps is not None else "absent",
                             "present" if pc is not None else "absent"))
    for name in ("rpa_past_pole", "rpa_pole"):
        if name in s_sus.meta:
            meta[name] = s_sus.meta[name]
    # both files of one run carry the same pair space (or neither does)
    for name in ("chi_orbital_layout", "pair_index", "pair_site_labels"):
        a, b = s_sus.meta.get(name), c_sus.meta.get(name)
        if (a is None) != (b is None) or (a is not None and not np.array_equal(a, b)):
            from hwave.results.flex import _different
            raise _different(paths[0], paths[1], "differ in {} (compact and full "
                             "layouts or different pair lists)".format(name))
        if a is not None:
            meta[name] = a
    return SpinCharge(
        chi_s=_freeze(chi_s), chi_c=_freeze(chi_c),
        chi_s_total=_freeze(chi_s.sum(axis=(-2, -1))),
        chi_c_total=_freeze(chi_c.sum(axis=(-2, -1))),
        su2_residual=None,
        convention="flex_channel:" + _CHANNEL_CONVENTION[s_sus.scheme],
        freq=s_sus.freq, q=s_sus.q, sources=(s_sus.source, c_sus.source),
        meta=_freeze(meta))


def read_spin_charge(run_or_toml, *, base_dir=None, legacy=False) -> SpinCharge:
    """The spin and charge susceptibilities of an RPA or FLEX run, in the
    convention of this module.

    * RPA, and spin-orbital FLEX: from :func:`read_chiq`, the spin-up row
      (``convention = "spin_up_row"``). When the up and down blocks differ
      (``su2_residual > 1e-8``), a WARNING is logged and
      ``meta["su2_note"]`` is set; the values are still the spin-up-row
      ones.
    * FLEX that is not spin-orbital: from the channel files ``chiq_s`` and
      ``chiq_c``, which hold ``chi0 / (1 -+ U chi0)`` already
      (``convention = "flex_channel:kuroki"`` for the reduced files, read in
      their up block, ``"flex_channel:myo"`` for the general files, read in
      the density pairs ``[a, a, b, b]``); ``su2_residual`` is None (the
      files hold no spin resolution). The two files must have the same
      layout, frequency and q axes and convergence record
      (UnsupportedLayoutError "files from different runs" otherwise), and a
      reduced file must have the spin-degenerate form.

    Raises what :func:`read_chiq` raises."""
    run = _chi_run(run_or_toml, base_dir)
    if run.mode == "FLEX" and not run.spin_orbital:
        return _flex_spin_charge(run, legacy)
    sus = _read_sus(run, "chiq", legacy)
    uu, ud = density_block(sus, 0, 0), density_block(sus, 0, 1)
    du, dd = density_block(sus, 1, 0), density_block(sus, 1, 1)
    chi_s = uu - ud
    chi_c = uu + ud

    def norm(x):
        return float(np.max(np.abs(x))) if x.size else 0.0

    residual = (max(norm(dd - uu), norm(du - ud))
                / max(norm(uu), norm(ud), 1e-300))
    meta = {"producer": sus.producer, "supercell": sus.meta["supercell"],
            "legacy_notes": sus.meta["legacy_notes"],
            "extra_members": {str(sus.source): list(sus.meta["extra_members"])}}
    for name in ("temperature_unverified", "temperature_note", "rpa_past_pole",
                 "rpa_pole"):
        if name in sus.meta:
            meta[name] = sus.meta[name]
    if residual > SU2_TOLERANCE:
        meta["su2_note"] = SU2_NOTE
        logger.warning("%s: su2_residual = %.3e; %s", sus.source, residual, SU2_NOTE)
    return SpinCharge(
        chi_s=_freeze(chi_s), chi_c=_freeze(chi_c),
        chi_s_total=_freeze(chi_s.sum(axis=(-2, -1))),
        chi_c_total=_freeze(chi_c.sum(axis=(-2, -1))),
        su2_residual=residual, convention="spin_up_row", freq=sus.freq, q=sus.q,
        sources=(sus.source,), meta=_freeze(meta))


# ------------------------------------------------------------------ analysis


def _total(sc, channel):
    if channel == "s":
        return sc.chi_s_total
    if channel == "c":
        return sc.chi_c_total
    raise ValueError("channel must be 's' (spin) or 'c' (charge), got {!r}".format(channel))


def _static(sc, channel, what):
    total = _total(sc, channel)
    st = sc.freq.static_position
    if st is None:
        raise ValueError("{} needs the static frequency, which these data do not hold "
                         "(stored freq_index: {})".format(what, list(sc.freq.index)))
    return np.asarray(total[st]), st


def chi_peak(sc, *, channel="s") -> ChiPeak:
    """The largest real part of the static ``chi_s_total`` (``channel =
    "s"``) or ``chi_c_total`` (``"c"``) of the :class:`SpinCharge` ``sc``
    over the stored q points. Uses ``freq.static_position`` only: ValueError
    when the static frequency is not stored, or for another channel.
    A non-finite static value raises UnsupportedLayoutError naming its q.
    ``meta`` holds ``min_static_real``, the smallest static real part,
    ``min_static_index``, the position of its first q in the stored order,
    and ``min_static_q``, that q in fractional coordinates (range
    [-1/2, 1/2), as ``q_fractional``). When ``min_static_real`` is negative,
    ``meta["note"]`` flags a possible instability. The sign alone does not
    establish a pole, particularly when the two spin rows differ."""
    values, st = _static(sc, channel, "chi_peak")
    bad = np.nonzero(~np.isfinite(values))[0]
    if bad.size:
        q = tuple(float(x) for x in sc.q.fractional[bad[0]])
        raise UnsupportedLayoutError(
            "the static chi_{}_total is not finite at q = {} (position {})".format(
                channel, q, int(bad[0])), path=sc.sources[0] if sc.sources else None)
    real = values.real
    top = float(real.max())
    near = np.nonzero(real >= top - TIE_RTOL * abs(top))[0]
    i = int(near[0])
    j = int(np.argmin(real))                # the first minimum in stored order
    meta = {"min_static_real": float(real[j]), "min_static_index": j,
            "min_static_q": tuple(float(x) for x in sc.q.fractional[j]),
            "static_position": st}
    if meta["min_static_real"] < 0:
        meta["note"] = _NEGATIVE_ROW_NOTE if "su2_note" in sc.meta else NEGATIVE_NOTE
    return ChiPeak(channel=channel, q_index=i,
                   q_fractional=tuple(float(x) for x in sc.q.fractional[i]),
                   value=float(real[i]), imag=float(values[i].imag), ties=int(near.size),
                   meta=_freeze(meta))


def _mesh_path(shape, corners, *, noun="q", with_corners=False):
    """The mesh points of the path through ``corners`` on the mesh ``shape``
    (three positive ints): ``(m, frac)``, the integer points ``m`` (int64,
    ``(n, 3)``, unwrapped: the corners as given times ``shape``) and
    ``frac = m / shape``. Each corner is three fractional coordinates on the
    mesh within 1e-9; each segment ``c0 -> c1`` is stepped as described in
    :func:`q_path`. ValueError (its text names ``noun``, ``"q"`` or ``"k"``)
    for a corner that is not three finite numbers or is off the mesh, fewer
    than two corners, and two equal consecutive corners. With
    ``with_corners``, also the rows of ``m`` that are the corners (int64)."""
    shape = np.array(shape)
    pts = []
    for c in corners:
        c = np.asarray(c, dtype=float).reshape(-1)
        if c.size != 3:
            raise ValueError("a corner needs three fractional coordinates, got {!r}"
                             .format(c.tolist()))
        if not np.all(np.isfinite(c)):
            raise ValueError("a {} point needs three finite fractional coordinates, "
                             "got {!r}".format(noun, c.tolist()))
        m = c * shape
        r = np.round(m)
        if np.any(np.abs(m - r) / shape > 1e-9):
            raise ValueError("{} = {} is not on the {} mesh".format(
                noun, tuple(c.tolist()), tuple(int(n) for n in shape)))
        pts.append(r.astype(np.int64))
    if len(pts) < 2:
        raise ValueError("a {} path needs at least two corners, got {}".format(
            noun, len(pts)))
    mesh = [pts[0]]
    rows = [0]
    for c0, c1 in zip(pts[:-1], pts[1:]):
        delta = c1 - c0
        g = math.gcd(*(abs(int(d)) for d in delta))
        if g == 0:
            raise ValueError("two consecutive corners are equal: {}".format(
                tuple((c0 / shape).tolist())))
        step = delta // g
        mesh.extend(c0 + j * step for j in range(1, g + 1))
        rows.append(len(mesh) - 1)
    mesh = np.array(mesh, dtype=np.int64)
    if with_corners:
        return mesh, mesh / shape, np.array(rows, dtype=np.int64)
    return mesh, mesh / shape


def q_path(sc, corners, *, channel="s") -> QPath:
    """The static ``chi_s_total`` (or ``chi_c_total``) of the
    :class:`SpinCharge` ``sc`` along the path through ``corners`` (at least
    two points of three fractional coordinates each, unwrapped: any real
    values, each on the q mesh within 1e-9).

    Each segment ``c0 -> c1`` is stepped in mesh units: with the integer
    steps ``D = (c1 - c0) * shape`` and ``g = gcd(|Dx|, |Dy|, |Dz|)``, the
    points are ``c0 + j D / (g shape)``, ``j = 0 .. g``. A corner shared by
    two segments appears once; a closed path lists its start at both ends.
    Raises ValueError for fewer than two corners, a corner off the mesh,
    two equal consecutive corners, another channel, and when the static
    frequency is not stored."""
    values, _ = _static(sc, channel, "q_path")
    _, frac = _mesh_path(sc.q.shape, corners)
    index = np.array([sc.q.position(f) for f in frac], dtype=np.int64)
    steps = np.linalg.norm(np.diff(frac, axis=0), axis=1)
    distance = np.concatenate([[0.0], np.cumsum(steps)])
    return QPath(fractional=_freeze(frac), q_index=_freeze(index),
                 distance=_freeze(distance), values=_freeze(values[index]))


def on_grid(sc, *, channel="s"):
    """``chi_s_total`` (or ``chi_c_total``) of the :class:`SpinCharge`
    ``sc`` at every stored frequency on the q mesh, a new complex array of
    shape ``(nfreq, Lx, Ly, Lz)`` indexed by ``q.index mod q.shape`` (q = 0
    at ``[:, 0, 0, 0]``, ``(-1/2, -1/2, 0)`` at ``[:, Lx//2, Ly//2, 0]``
    for even ``Lx`` and ``Ly``);
    q-plane slices are views of it. Uses no frequency value. The same
    indexing puts any array on a stored q axis on the mesh, e.g. a FLEX
    Green function ``fg``::

        grid[(slice(None),) * 2 + tuple(np.mod(fg.q.index, fg.q.shape).T)] = fg.green

    with ``grid`` of shape ``fg.green.shape[:2] + fg.q.shape + fg.green.shape[3:]``."""
    total = np.asarray(_total(sc, channel))
    grid = np.zeros((total.shape[0],) + tuple(sc.q.shape), dtype=complex)
    ix, iy, iz = np.mod(sc.q.index, np.array(sc.q.shape)).T
    grid[:, ix, iy, iz] = total
    return grid
