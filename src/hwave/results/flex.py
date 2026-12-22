"""The Green function and the self-energy of a FLEX run.

* :func:`read_flex_green` reads ``green`` as a :class:`FlexGreen`;
* :func:`read_flex_sigma` reads ``sigma`` as a :class:`FlexSigma`;
* :func:`read_bond_archive_summary` describes the bond archive
  ``longitudinal_bond`` as a :class:`BondArchiveSummary`, from its headers
  and small members only.

Both arrays are stored as ``(nblock, nfreq, nq, n, n)``: one block
(``nblock = 1``) in every FLEX version, the fermionic Matsubara frequencies
``omega = (2j + 1 - nmat) pi T`` (the full grid: FLEX ignores
``matsubara_frequency``), the q points of :class:`hwave.results.QGrid`, and
``n`` orbital indices: the orbitals per (super)cell in a run that is not
spin-orbital (SU(2) FLEX stores one spin-degenerate block), and the
``2 norb`` spin-orbitals in spin-block order (``s norb + a``) in a
spin-orbital run. They satisfy FLEX's Dyson equation (flex.py
``FLEX._calc_dressed_green``)::

    G(k, i omega)^{-1} = (i omega + mu) - H0(k) - Sigma(k, i omega)

with ``H0(k) = sum_R t(R) e^{+ikR}`` (``momentum_convention =
"e_plus_ikR"``) and ``mu`` the ``ChemicalPotential`` of ``energy.dat``.

A run with ``flex_hartree_fock`` or ``longitudinal_bond_channels`` stores
the self-energy split into its frequency-independent part ``sigma_static``
and the rest ``sigma_fluct`` (``convention = "split"``); every other run
stores only the total (``"full"``). With ``flex_hf_double_counting`` the
static part is ``Sigma_HF[rho[G]] - Sigma_HF[rho0]``, and the file records
the scheme and the subtracted ``Sigma_HF[rho0]``
(:attr:`FlexSigma.hf_double_counting`, :attr:`FlexSigma.sigma_hf_dc`).

Files of one run. FLEX writes no run identifier into the files of a run
without ``flex_hartree_fock`` or ``longitudinal_bond_channels``, so a file
left over from another parameter point at the same mesh cannot be told from
this run's; keep one output directory per parameter point. The readers that
combine files of one run refuse files that disagree in their frequency or
q axes, their mesh, or their convergence record ("files from different
runs").
"""
from __future__ import annotations

import dataclasses
import math
import zipfile
from pathlib import Path
from typing import Optional

import numpy as np

from hwave.results import _io
from hwave.results._frozen import _freeze, _read_only
from hwave.results.axes import (
    FrequencyAxis, QGrid, check_chi_markers, config_lattice, file_frequency_axis,
    payload_axes, q_grid)
from hwave.results.errors import MissingOutputError, UnsupportedLayoutError
from hwave.results.provenance import Provenance, check_same_run, read_provenance
from hwave.results.run import as_run, require_mode
from hwave.results.status import require_scf_steps
from hwave.solver.hf_double_counting import read_record, refuse_record_without_static

__all__ = ["FlexGreen", "FlexSigma", "read_flex_green", "read_flex_sigma",
           "BondArchiveSummary", "read_bond_archive_summary"]

_REGENERATE = "regenerate the file with the current H-wave"
_SAME_RUN_HINT = ("read files written by one run; keep one output directory per "
                  "parameter point")
#: the hint of a convergence record of zero steps next to one of more: a
#: rerun with IterationMax = 0 rewrites energy, green and sigma only
_ZERO_STEP_RERUN_HINT = ("IterationMax = 0 did not rewrite chi*/longitudinal_bond; they "
                         "are from an earlier run")
_LEGACY_HINT = "pass legacy=True to read it with the assumption listed in meta"
_SIDECAR_HINT = "keep the .npy sidecar files next to the archive"
#: the momentum sign of every RPA/FLEX output (rpa.py ``MOMENTUM_CONVENTION``)
MOMENTUM_CONVENTION = _io.MOMENTUM_CONVENTION
#: |beta T - 1| above this refuses a file
BETA_TOLERANCE = 1e-12
#: the relative size (of max |sigma|) above which a split self-energy whose
#: parts do not sum to the stored total is refused (the writer is exact)
SPLIT_RTOL = 1e-10
#: the note of a self-energy whose temperature no file records
TEMPERATURE_UNCHECKED_NOTE = (
    "the sigma file records no temperature and no Green function file of this run "
    "is present, so the configured temperature is not checked against the file")
#: the members of the convergence record of a run with flex_hartree_fock or
#: longitudinal_bond_channels (flex.py ``FLEX._provenance_block``); the
#: first two are compared between the files of one run
_BLOCK_COMPARED = ("scf_converged", "scf_iterations")
_BLOCK_MEMBERS = _BLOCK_COMPARED + (
    "map_iteration", "state_iteration", "scf_sigma_residual", "scf_green_residual",
    "scf_component_residual", "payload_kind")
#: the payload member and the statistics of each FLEX file kind
_PAYLOADS = (("green", "fermion"), ("sigma", "fermion"), ("chi0q", "boson"),
             ("chiq", "boson"), ("chiq_s", "boson"), ("chiq_c", "boson"))


@dataclasses.dataclass(frozen=True)
class FlexGreen:
    """The Green function ``green`` of a FLEX run (module text).

    Attributes
    ----------
    green : ndarray (nblock, nfreq, nq, n, n) complex
        As stored (read-only); ``nblock = 1``.
    freq : FrequencyAxis
        The fermionic frequencies of axis 1 (``static_position`` is None).
    q : QGrid
        The q points of axis 2.
    beta : float
        The inverse temperature stored in the file; ``|beta T - 1| <=
        1e-12`` for the configured T.
    spin_orbital : bool
        A spin-orbital run: ``n = 2 norb`` in spin-block order.
    index_convention : str or None
        ``"spin_block"`` in a spin-orbital file, None otherwise.
    provenance : Provenance or None
        The provenance of a spin-orbital file (its stored digest of the
        Green function checked against the array).
    source : Path
        The file read.
    meta : dict
        ``legacy_notes``, ``supercell`` (SubShape), ``norb`` (orbitals per
        (super)cell, spin excluded).
    """
    green: np.ndarray
    freq: FrequencyAxis
    q: QGrid
    beta: float
    spin_orbital: bool
    index_convention: Optional[str]
    provenance: Optional[Provenance]
    source: Path
    meta: dict


@dataclasses.dataclass(frozen=True)
class FlexSigma:
    """The self-energy ``sigma`` of a FLEX run (module text).

    Attributes
    ----------
    sigma : ndarray (nblock, nfreq, nq, n, n) complex
        The total self-energy as stored, on the axes of
        :attr:`FlexGreen.green`.
    sigma_static, sigma_fluct : ndarray or None
        The two parts of a ``"split"`` file, as stored; None for ``"full"``.
        ``sigma_fluct`` has the shape of ``sigma``. ``sigma_static`` is
        frequency independent: the writer stores it with a frequency axis of
        length one, ``(nblock, 1, nq, n, n)``; a file may also store the
        shape of ``sigma`` or ``(nblock, nq, n, n)`` (no frequency axis).
        ``sigma = sigma_static + sigma_fluct`` along the frequency axis
        (``np.broadcast_to(sigma_static, sigma.shape)``, or
        ``sigma_static[:, None]`` for the shape without a frequency axis).
    convention : str
        ``"split"`` or ``"full"`` (the stored ``sigma_convention``;
        ``"full"`` when absent).
    freq : FrequencyAxis
        The fermionic frequencies of axis 1.
    q : QGrid
    cell_shape : tuple of int
        The stored ``cell_shape``: the q mesh ``CellShape // SubShape``.
    spin_orbital : bool
    index_convention : str or None
    provenance : Provenance or None
    source : Path
    meta : dict
        ``legacy_notes``, ``supercell``, ``norb``; ``split_residual``
        (``max |sigma - sigma_static - sigma_fluct|``, at most 1e-10 of
        ``max |sigma|``: a larger one is refused) of a split file;
        ``green`` (the Green function file the temperature was checked
        against). A self-energy of a run that is not spin-orbital records no
        temperature: without a present Green function file
        ``temperature_unchecked = True`` and ``temperature_note``.
    hf_double_counting : str or None
        The stored double-counting scheme (``"fll_noninteracting"``) of a
        run with ``flex_hf_double_counting``; None when the file records
        none.
    sigma_hf_dc : ndarray or None
        The matrix ``Sigma_HF[rho0]`` subtracted from the Hartree-Fock
        self-energy ``Sigma_HF[rho[G]]`` to form ``sigma_static``, in its
        shape: ``sigma_static + sigma_hf_dc`` is ``Sigma_HF[rho[G]]`` of a
        converged run. None with ``hf_double_counting``.
    """
    sigma: np.ndarray
    sigma_static: Optional[np.ndarray]
    sigma_fluct: Optional[np.ndarray]
    convention: str
    freq: FrequencyAxis
    q: QGrid
    cell_shape: tuple
    spin_orbital: bool
    index_convention: Optional[str]
    provenance: Optional[Provenance]
    source: Path
    meta: dict
    hf_double_counting: Optional[str] = None
    sigma_hf_dc: Optional[np.ndarray] = None


# ------------------------------------------------------------------ helpers


def _bad(path, message, hint=_REGENERATE):
    return UnsupportedLayoutError("{}: {}".format(path, message), path=path, hint=hint)


def _different(a, b, what, hint=_SAME_RUN_HINT):
    return UnsupportedLayoutError(
        "files from different runs: {} and {} {}".format(a, b, what), path=b,
        hint=hint, meta={"check": "same_run", "files": (str(a), str(b))})


def _payload(path, shapes):
    for member, statistics in _PAYLOADS:
        if member in shapes:
            return member, statistics
    raise _bad(path, "no FLEX payload member ({}); members: {}".format(
        ", ".join(m for m, _ in _PAYLOADS), ", ".join(sorted(shapes)) or "none"))


def _mesh(run):
    cell, sub = config_lattice(run)
    return tuple(c // s for c, s in zip(cell, sub))


def _stored_nmat(path, shapes, scalars):
    if "nmat" not in shapes:
        return None
    value = scalars.get("nmat")
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise _bad(path, "member 'nmat' must be a single integer")
    return int(value)


def _block(path, shapes, scalars):
    """The compared members of the convergence record, or None."""
    if not any(m in shapes for m in _BLOCK_MEMBERS):
        return None
    block = {}
    for name in _BLOCK_COMPARED:
        if name not in scalars:
            raise _bad(path, "the convergence record (scf_*) has no single {!r} "
                       "member".format(name))
        block[name] = scalars[name]
    if not isinstance(block["scf_converged"], bool) or isinstance(
            block["scf_iterations"], bool) or not isinstance(block["scf_iterations"], int):
        raise _bad(path, "scf_converged must be a boolean and scf_iterations an integer")
    return block


def _momentum_marker(path, shapes, scalars, *, legacy, assumable=True):
    """Whether ``path`` carries the momentum marker ``e_plus_ikR`` (True),
    or none (False: allowed only with ``legacy``; the reader of the file
    then applies the q-even rule of :mod:`hwave.results.axes`). A marker
    that is not a single text value, or another value, raises, and so does
    an absent marker that is not ``assumable`` (a bond archive: every
    bond archive H-wave writes carries it)."""
    if "momentum_convention" not in shapes:
        if not assumable:
            raise _bad(path, "no momentum_convention marker; every bond archive H-wave "
                       "writes carries it (since bond archive schema 1), so this file "
                       "was modified or not written by H-wave",
                       hint="re-run FLEX with longitudinal_bond_channels and "
                            "longitudinal_bond_output_full")
        if not legacy:
            raise UnsupportedLayoutError(
                "{}: no momentum_convention marker; {!r} would be assumed for a "
                "payload even under q -> -q".format(path, MOMENTUM_CONVENTION),
                path=path, hint=_LEGACY_HINT, meta={"check": "momentum_convention"})
        return False
    value = scalars.get("momentum_convention")
    if shapes["momentum_convention"] != () or not isinstance(value, str):
        raise _bad(path, "marker 'momentum_convention' must be a single text value, got "
                   "a member of shape {}".format(shapes["momentum_convention"]))
    from hwave.solver import rpa
    _io.solver_check(rpa.check_momentum_marker, {"momentum_convention": np.str_(value)},
                     str(path), path=path, check="momentum_convention")
    return True


def _identity_entry(run, path, legacy):
    """What :func:`_check_flex_identity` compares of the FLEX file ``path``."""
    shapes = _io.member_shapes(path)
    scalars = _io.scalar_members(path)
    if "bond_archive_schema" in shapes:
        return _bond_identity(run, path, shapes, scalars, legacy)
    member, statistics = _payload(path, shapes)
    freq_ax, _ = payload_axes(member, shapes[member])
    nfreq = shapes[member][freq_ax] if len(shapes[member]) > freq_ax else None
    _momentum_marker(path, shapes, scalars, legacy=legacy)
    entry = {"path": path, "statistics": statistics, "nfreq": nfreq,
             "nmat": _stored_nmat(path, shapes, scalars),
             "block": _block(path, shapes, scalars)}
    with _io.open_npz(path) as data:
        for name in ("freq_index", "wavevector_index", "wavevector_unit", "cell_shape"):
            entry[name] = (_io.npz_member(data, path, name, "c") if name in shapes
                           else None)
    return entry


def _check_flex_identity(run, paths, *, legacy=False):
    """Refuse FLEX files of ``run`` (the present files ``paths``) that do not
    belong to one run: UnsupportedLayoutError "files from different runs"
    naming both files, for files that differ in

    * the effective ``nmat`` (the stored one, else the configured Nmat);
    * ``freq_index`` and the length of the frequency axis, among the files
      of one statistics (bosonic susceptibilities and bond archives, whose
      axis is the full grid ``arange(nmat)``; fermionic green and sigma);
    * ``wavevector_index`` (exactly) and ``wavevector_unit`` (within 1e-12
      of its largest element);
    * ``cell_shape`` where stored, which must also be the configured mesh
      ``CellShape // SubShape``;
    * the convergence record of runs with ``flex_hartree_fock`` or
      ``longitudinal_bond_channels``: every file carries one or none does,
      and ``scf_converged`` and ``scf_iterations`` agree. The spin-orbital
      bond archive records ``scf_converged`` only; it is compared with the
      ``scf_converged`` of the others.

    Every file must carry the momentum marker ``e_plus_ikR``; a file
    without one is refused unless ``legacy`` (its reader then applies the
    q-even rule). The files are compared before any of them is read, from
    their headers and small members; each reader then checks its own file
    against the input."""
    paths = [Path(p) for p in paths]
    mesh = _mesh(run)
    config_nmat = run.param("Nmat")
    info = [_identity_entry(run, path, legacy) for path in paths]

    def nmat(e):
        return e["nmat"] if e["nmat"] is not None else config_nmat

    def same_array(x, y, tol=0.0):
        if x is None or y is None:
            return x is None and y is None
        if x.shape != y.shape:
            return False
        if tol == 0.0:
            return bool(np.array_equal(x, y))
        scale = max(float(np.max(np.abs(x))) if x.size else 0.0, 1.0)
        return bool(np.max(np.abs(x - y)) <= tol * scale) if x.size else True

    for i, a in enumerate(info):
        for b in info[i + 1:]:
            pa, pb = a["path"], b["path"]
            if nmat(a) != nmat(b):
                raise _different(pa, pb, "have nmat {} and {}".format(nmat(a), nmat(b)))
            if a["statistics"] == b["statistics"]:
                if a["nfreq"] != b["nfreq"]:
                    raise _different(pa, pb, "store {} and {} frequencies".format(
                        a["nfreq"], b["nfreq"]))
                if not same_array(a["freq_index"], b["freq_index"]):
                    raise _different(pa, pb, "store different freq_index")
            if not same_array(a["wavevector_index"], b["wavevector_index"]):
                raise _different(pa, pb, "store different wavevector_index (q points or "
                                 "their order)")
            if a["wavevector_unit"] is not None and b["wavevector_unit"] is not None \
                    and not same_array(a["wavevector_unit"].astype(float),
                                       b["wavevector_unit"].astype(float), 1e-12):
                raise _different(pa, pb, "store different wavevector_unit")
            if (a["cell_shape"] is not None and b["cell_shape"] is not None
                    and not same_array(a["cell_shape"].reshape(-1),
                                       b["cell_shape"].reshape(-1))):
                raise _different(pa, pb, "store different cell_shape")
            if (a["block"] is None) != (b["block"] is None):
                has, lacks = (pa, pb) if a["block"] is not None else (pb, pa)
                raise _different(pa, pb, "disagree in their convergence record: {} has "
                                 "one (scf_converged, scf_iterations) and {} has none"
                                 .format(has, lacks))
            if a["block"] is not None:
                for name in _BLOCK_COMPARED:
                    if name not in a["block"] or name not in b["block"]:
                        continue
                    if a["block"][name] != b["block"][name]:
                        hint = _SAME_RUN_HINT
                        if 0 in (a["block"].get("scf_iterations"),
                                 b["block"].get("scf_iterations")):
                            hint = _ZERO_STEP_RERUN_HINT
                        raise _different(pa, pb, "record {} = {!r} and {!r}".format(
                            name, a["block"][name], b["block"][name]), hint=hint)
    for e in info:
        if e["cell_shape"] is not None:
            cs = e["cell_shape"].reshape(-1)
            if cs.size != 3 or cs.dtype.kind not in "iu" or tuple(int(c) for c in cs) != mesh:
                raise _bad(e["path"], "cell_shape = {} is not the q mesh {} (CellShape // "
                           "SubShape) of {}".format(cs.tolist(), mesh, run.input_path),
                           hint="read the file with the input of the run that wrote it")


def _flex_run(run_or_toml, base_dir):
    return require_mode(as_run(run_or_toml, base_dir=base_dir), ("FLEX",))


def _expected_n(run):
    from hwave.results.chi import _norb
    n = _norb(run)
    return 2 * n if run.spin_orbital else n, n


def _so_marker(run, path, shapes, scalars):
    """Whether ``path`` is a spin-orbital archive, checked against ``run``."""
    marked = "spin_orbital" in shapes
    if marked and scalars.get("spin_orbital") is not True:
        raise _bad(path, "member 'spin_orbital' must be the value True")
    if marked and not run.spin_orbital:
        raise UnsupportedLayoutError(
            "{} is a spin-orbital archive, but {} is not a spin-orbital run".format(
                path, run.input_path), path=path,
            hint="read the file with the input of the run that wrote it")
    if run.spin_orbital and not marked:
        raise UnsupportedLayoutError(
            "{} of the spin-orbital run {} has no spin_orbital marker, so its axes "
            "cannot be told from those of a run that is not spin-orbital".format(
                path, run.input_path), path=path,
            hint="rerun the spin-orbital run")
    if marked:
        ic = scalars.get("index_convention") if "index_convention" in shapes else None
        from hwave.solver import spin_orbital
        if ic != spin_orbital.INDEX_CONVENTION:
            raise _bad(path, "the spin-orbital file has index_convention = {!r}; this "
                       "version reads {!r} only".format(ic, spin_orbital.INDEX_CONVENTION))
    return marked


def _check_beta(path, beta, T):
    if not isinstance(T, (int, float, np.integer, np.floating)) or isinstance(
            T, (bool, np.bool_)) or not math.isfinite(T) or T <= 0:
        raise UnsupportedLayoutError(
            "the temperature [mode.param] T = {!r} of the run of {} is not a finite "
            "number > 0".format(T, path), path=path, hint="H-wave requires [mode.param] T > 0")
    if abs(beta * float(T) - 1.0) > BETA_TOLERANCE:
        raise UnsupportedLayoutError(
            "{} was written at beta = {!r} (T = {!r}), but the input configures T = {}"
            .format(path, beta, 1.0 / beta if beta else beta, T), path=path,
            hint="the file belongs to another temperature; read it with the input of "
                 "the run that wrote it", meta={"check": "beta"})


def _stored_beta(path, shapes, scalars):
    if "beta" not in shapes:
        raise _bad(path, "the file has no beta member, so its "
                   "temperature cannot be verified")
    beta = scalars.get("beta")
    if isinstance(beta, (bool, np.bool_)) or not isinstance(beta, (int, float)) \
            or not math.isfinite(beta) or beta <= 0:
        raise _bad(path, "member 'beta' must be a single finite number > 0, got {!r}"
                   .format(beta))
    return float(beta)


def _read_payload(run, key, legacy, steps_checked=False):
    """The common part of the green and sigma readers: ``(path, shapes,
    scalars, values, freq, q, provenance, notes, spin_orbital, n)``.
    ``steps_checked``: the caller has already called
    :func:`require_scf_steps` for ``key`` (it is not repeated, so its
    warnings are issued once per read)."""
    if not steps_checked:
        require_scf_steps(run, key)
    path = run.path(key)
    shapes = _io.member_shapes(path)
    scalars = _io.scalar_members(path)
    if key not in shapes:
        raise _bad(path, "member {!r} is missing; members: {}".format(
            key, ", ".join(sorted(shapes)) or "none"))
    so = _so_marker(run, path, shapes, scalars)
    n, norb = _expected_n(run)
    cell, sub = config_lattice(run)
    nq = int(np.prod([c // s for c, s in zip(cell, sub)]))
    shape = tuple(shapes[key])
    if len(shape) != 5 or shape[2] != nq or shape[3:] != (n, n) or shape[1] < 1:
        raise _bad(path, "member {!r} has shape {}; expected (1, nfreq, {}, {}, {}) "
                   "for {} q points and {} {}".format(
                       key, shape, nq, n, n, nq, n,
                       "spin-orbitals" if so else "orbitals per (super)cell"))
    if shape[0] != 1:
        raise _bad(path, "member {!r} has {} blocks on its leading axis; every FLEX "
                   "version stores one block".format(key, shape[0]))
    freq, notes = file_frequency_axis(run, path, member=key, statistics="fermion",
                                      legacy=legacy)
    notes = list(notes)
    with _io.open_npz(path) as data:
        values = _io.npz_member(data, path, key, "c")
        q = q_grid(data, cell_shape=cell, sub_shape=sub, path=path,
                   payload_q_len=shape[2])
        prov = read_provenance(data, path, kind=key)
    notes.extend(check_chi_markers(path, "flex_" + key, run, legacy=legacy,
                                   payloads={key: values}))
    if prov is not None:
        check_same_run(prov, T=run.param("T"))
    return path, shapes, scalars, values, freq, q, prov, notes, so, norb


def _meta(notes, run, norb):
    _, sub = config_lattice(run)
    return {"legacy_notes": notes, "supercell": tuple(sub), "norb": norb}


# ------------------------------------------------------------------ readers


def read_flex_green(run_or_toml, *, base_dir=None, legacy=False) -> FlexGreen:
    """Read the Green function ``green`` of a FLEX run (a
    :class:`hwave.results.Run` or the path of its input TOML file).

    Raises MissingOutputError when ``green`` is not configured, its file is
    absent, or the configuration performs no FLEX step (the file is then
    left over from an earlier run). Raises UnsupportedLayoutError for
    another mode; a stored shape other than ``(1, nfreq, nq, n, n)``; a file
    without ``beta`` or whose ``beta`` does not fit the configured T (within
    1e-12); a marker the legacy table of :mod:`hwave.results.axes` refuses;
    a spin-orbital file of a run that is not spin-orbital or the reverse; a
    spin-orbital file whose provenance does not validate, whose stored
    digest ``fp_green`` differs from the digest of the stored array, or
    whose ``state_beta`` does not fit T."""
    run = _flex_run(run_or_toml, base_dir)
    path, shapes, scalars, values, freq, q, prov, notes, so, norb = _read_payload(
        run, "green", legacy)
    beta = _stored_beta(path, shapes, scalars)
    _check_beta(path, beta, run.param("T"))
    return FlexGreen(
        green=_freeze(values), freq=freq, q=q, beta=beta, spin_orbital=so,
        index_convention=scalars.get("index_convention") if so else None,
        provenance=prov, source=Path(path), meta=_freeze(_meta(notes, run, norb)))


def _split_parts(path, shapes, scalars, sigma_shape):
    """``(convention, has_split)``; refuses an inconsistent split."""
    conv = "full"
    if "sigma_convention" in shapes:
        conv = scalars.get("sigma_convention")
        if conv not in ("full", "split"):
            raise _bad(path, "sigma_convention = {!r}; this version reads 'split' and "
                       "'full' only".format(conv))
    parts = [m for m in ("sigma_static", "sigma_fluct") if m in shapes]
    if conv == "full":
        if parts:
            raise _bad(path, "{} present without sigma_convention = 'split'".format(
                " and ".join(parts)))
        return conv
    for m in ("sigma_static", "sigma_fluct"):
        if m not in shapes:
            raise _bad(path, "sigma_convention = 'split' but member {!r} is missing"
                       .format(m))
    if tuple(shapes["sigma_fluct"]) != sigma_shape:
        raise _bad(path, "sigma_fluct has shape {}, not the shape {} of sigma".format(
            tuple(shapes["sigma_fluct"]), sigma_shape))
    static = tuple(shapes["sigma_static"])
    allowed = (sigma_shape, sigma_shape[:1] + (1,) + sigma_shape[2:],
               sigma_shape[:1] + sigma_shape[2:])
    if static not in allowed:
        raise _bad(path, "sigma_static has shape {}; expected one of {} (frequency "
                   "independent, with or without a frequency axis)".format(
                       static, ", ".join(str(s) for s in allowed)))
    return conv


def _double_counting(data, path, static):
    """The double-counting record of a sigma file, or None; ``static`` is its
    ``sigma_static`` (None for a ``"full"`` file, which may hold no record)."""
    try:
        if static is None:
            refuse_record_without_static(data, path)
            return None
        return read_record(data, path, static.shape)
    except ValueError as exc:       # its message begins with the path
        raise UnsupportedLayoutError(str(exc), path=path, hint=_REGENERATE) from exc


def read_flex_sigma(run_or_toml, *, base_dir=None, legacy=False) -> FlexSigma:
    """Read the self-energy ``sigma`` of a FLEX run, as
    :func:`read_flex_green` reads ``green``.

    The sigma file records no temperature of its own. A spin-orbital file is
    checked through its ``state_beta``. When ``green`` is configured and
    its file is present, the two files are checked to belong to one run
    (frequency and q axes, mesh, convergence record; for spin-orbital files
    also ``fp_band``, ``fingerprint_version`` and ``fp_interaction``), and
    the green file's ``beta`` against the configured T. A self-energy of a
    run that is not spin-orbital without such a green file is returned with
    ``meta["temperature_unchecked"] = True`` and a note.

    Raises what :func:`read_flex_green` raises, UnsupportedLayoutError
    "files from different runs" naming both files, and
    UnsupportedLayoutError for a ``sigma_convention`` other than ``"split"``
    and ``"full"``, a split file without both parts, and a part of another
    shape than those :class:`FlexSigma` lists, or parts that do not sum to
    ``sigma`` within 1e-10 of ``max |sigma|``, and for a double-counting
    record that is incomplete, malformed or without a ``sigma_static``. A
    sigma file without ``cell_shape`` (written before July 2026) needs
    ``legacy=True``: its mesh is then the configured
    ``CellShape // SubShape``, which its ``wavevector_index`` must list (as
    FLEX reads such a ``sigma_init``, with a warning), and a note says so."""
    run = _flex_run(run_or_toml, base_dir)
    green_path = run.outputs.get("green")
    with_green = green_path is not None and green_path.is_file()
    if with_green:
        require_scf_steps(run, "sigma")
        _check_flex_identity(run, [green_path, run.path("sigma")], legacy=legacy)
    path, shapes, scalars, values, freq, q, prov, notes, so, norb = _read_payload(
        run, "sigma", legacy, steps_checked=with_green)
    conv = _split_parts(path, shapes, scalars, tuple(shapes["sigma"]))
    static = fluct = None
    meta = _meta(notes, run, norb)
    with _io.open_npz(path) as data:
        if conv == "split":
            static = _io.npz_member(data, path, "sigma_static", "c")
            fluct = _io.npz_member(data, path, "sigma_fluct", "c")
        dc = _double_counting(data, path, static)
        cell = _io.npz_member(data, path, "cell_shape", "i") if "cell_shape" in shapes \
            else None
    if cell is None:
        if not legacy:
            raise UnsupportedLayoutError(
                "{}: member 'cell_shape' is missing (a file written before FLEX "
                "recorded it); the configured mesh {} would be assumed".format(
                    path, q.shape), path=path, hint=_LEGACY_HINT)
        text = ("the file has no cell_shape; the configured mesh {} (CellShape // "
                "SubShape), which its wavevector_index lists, is assumed".format(
                    list(q.shape)))
        meta["legacy_notes"].append({"marker": "cell_shape", "assumed": list(q.shape),
                                     "text": text})
        cell = np.asarray(q.shape)
    if cell.shape != (3,) or tuple(int(c) for c in cell) != q.shape:
        raise _bad(path, "cell_shape = {} is not the q mesh {} (CellShape // SubShape) "
                   "of {}".format(cell.tolist(), q.shape, run.input_path),
                   hint="read the file with the input of the run that wrote it")
    if conv == "split":
        lifted = static[:, None] if static.ndim == 4 else static
        total = np.broadcast_to(lifted, values.shape) + fluct
        residual = float(np.max(np.abs(values - total))) if values.size else 0.0
        scale = max(float(np.max(np.abs(values))) if values.size else 0.0, 1e-300)
        if residual > SPLIT_RTOL * scale:
            raise _bad(path, "sigma_static + sigma_fluct differs from sigma by {:.3e} "
                       "(relative {:.3e}); the parts must sum to the stored total "
                       "within {:g} of max |sigma|".format(residual, residual / scale,
                                                           SPLIT_RTOL))
        meta["split_residual"] = residual
    if with_green:
        gshapes = _io.member_shapes(green_path)
        gscalars = _io.scalar_members(green_path)
        _check_beta(green_path, _stored_beta(green_path, gshapes, gscalars),
                    run.param("T"))
        meta["green"] = str(green_path)
        if prov is not None:
            with _io.open_npz(green_path) as data:
                gprov = read_provenance(data, green_path, kind="green")
            check_same_run([gprov, prov], T=run.param("T"))
    elif not so:
        meta["temperature_unchecked"] = True
        meta["temperature_note"] = TEMPERATURE_UNCHECKED_NOTE
    return FlexSigma(
        sigma=_freeze(values), sigma_static=None if static is None else _freeze(static),
        sigma_fluct=None if fluct is None else _freeze(fluct), convention=conv,
        freq=freq, q=q, cell_shape=tuple(int(c) for c in cell), spin_orbital=so,
        index_convention=scalars.get("index_convention") if so else None,
        provenance=prov, source=Path(path), meta=_freeze(meta),
        hf_double_counting=None if dc is None else dc.scheme,
        sigma_hf_dc=None if dc is None else _freeze(dc.sigma))


# ------------------------------------------------------------ bond archive

# Private solver helpers reused below (not re-implemented; this module must
# not change solver code, so they stay private there). Lines as of
# develop 246190f0 / this branch:
#   hwave.solver.so_bond_archive._is_so_archive      so_bond_archive.py:964
#   hwave.solver.so_bond_archive._peek_scalars       so_bond_archive.py:996
#   hwave.solver.so_bond_archive._Malformed          so_bond_archive.py:1043
#   hwave.solver.so_bond_archive._check_extras       so_bond_archive.py:1065
#   hwave.solver.so_bond_archive._check_files        so_bond_archive.py:1144
#   hwave.solver.so_bond_archive._BLOCK_RE           so_bond_archive.py:371
#   hwave.solver.fingerprint._readable_label         fingerprint.py:858
#   hwave.solver.fingerprint._malformed_raiser       fingerprint.py:902
#   hwave.solver.fingerprint._plain_file_name        fingerprint.py:1259
#   hwave.solver.eliashberg.bond_io._INDEX_ORDER     bond_io.py:14
#   hwave.solver.eliashberg.bond_io._FREQ_AXIS       bond_io.py:15 (pinned by a test)

#: the bond archive schemas this version reads: 3 (FLEX.save_results, runs
#: that are not spin-orbital) and 4 (so_bond_archive, spin-orbital runs);
#: 2 only with ``legacy=True``
BOND_SCHEMAS = (3, 4)
#: the frequency-axis marker of each schema (flex.py ``FLEX.save_results``;
#: so_bond_archive ``FREQ_AXIS``)
BOND_FREQ_AXIS = {2: "bosonic l -> 2l - nmat", 3: "bosonic l -> 2l - nmat",
                  4: "uniform_boson_centered"}
#: the payload members of a schema-3 archive with a frequency axis, and the
#: static ones
_BOND3_DYNAMIC = ("chi_s_w", "chi_c_w")
_BOND3_STATIC = ("S_bond", "C_bond")
_SCHEMA2_NOTE = (
    "bond archive schema 2 was written by a version that filed an off-site row on "
    "the bond opposite its Transfer row (issue #232); for an interaction that is not "
    "symmetric under R -> -R it describes a different Hamiltonian")


@dataclasses.dataclass(frozen=True)
class BondArchiveSummary:
    """The bond archive ``longitudinal_bond`` of a FLEX run with
    ``longitudinal_bond_channels`` and ``longitudinal_bond_output_full``,
    described from its headers and small members.

    The bond-resolved tensors themselves (``chi_s_w``, ``chi_c_w``,
    ``S_bond``, ``C_bond`` of schema 3; the ``Gamma_bond@*`` and
    ``chi_w@*`` slot blocks of schema 4) are deliberately not returned and
    never loaded: they can be large, and their layout is internal to H-wave.
    ``member_shapes`` gives their shapes.

    Attributes
    ----------
    schema : int
        ``bond_archive_schema``: 3 (not spin-orbital), 4 (spin-orbital), or
        2 (read with ``legacy=True`` only).
    spin_orbital : bool
    layout : str
        ``"npz"`` (every member in the archive) or ``"sidecar"`` (the
        frequency-dependent blocks are ``.npy`` files next to it).
    block_layout : str or None
        The slot layout of a spin-orbital archive, ``"dense"`` or
        ``"sz_packed"``; None for schema 3.
    n_channels : int
        The bond channels: the rows of ``delta_r``.
    norb : int
        The orbitals per (super)cell (schema 3 ``norb``), or the physical
        orbitals (schema 4 ``norb_phys``).
    nd : int or None
        The spin-orbitals per cell of a spin-orbital archive (``2 norb``).
    nmat : int
        The bosonic frequencies, the full grid ``nu = (2l - nmat) pi T``.
    cell_shape : tuple of int
        The q mesh ``CellShape // SubShape``.
    beta : float
        ``1 / T`` (within 1e-12 of the configured T).
    types : tuple of str
        The interaction types the bond vertices were built from (schema 3)
        or the archive's ``types`` (schema 4).
    delta_r : ndarray (n_channels, 3) of int64
        The bond vectors; row 0 is the on-site channel.
    scf_converged : bool or None
        The run's convergence flag, where the archive records one.
    scf_iterations : int or None
        The steps performed (schema 3 with the convergence record); the
        spin-orbital archive does not record them.
    member_shapes : Mapping
        ``{member: shape}`` of every member, the sidecar blocks included
        (keyed by member name, from their ``.npy`` headers).
    sidecar_files : tuple of Path
        The sidecar files, present and checked (header, dtype, shape, size).
    provenance : Provenance or None
        The provenance of a spin-orbital archive.
    source : Path
        The archive read.
    meta : dict
        ``legacy_notes``; ``index_order``, ``freq_axis``, ``momentum_convention``;
        schema 4: ``green_file`` (the companion Green function the archive
        names) and ``green_present``; the convergence record's
        ``payload_kind`` and ``map_iteration`` where stored.
    """
    schema: int
    spin_orbital: bool
    layout: str
    block_layout: Optional[str]
    n_channels: int
    norb: int
    nd: Optional[int]
    nmat: int
    cell_shape: tuple
    beta: float
    types: tuple
    delta_r: np.ndarray
    scf_converged: Optional[bool]
    scf_iterations: Optional[int]
    member_shapes: object
    sidecar_files: tuple
    provenance: Optional[Provenance]
    source: Path
    meta: dict


def _bond_schema(path, shapes, scalars, *, legacy):
    """``(schema, notes)`` of the bond archive ``path`` (the legacy table of
    :mod:`hwave.results.axes`: 3 and 4 are read, 2 with ``legacy=True``, 1
    and an absent schema never)."""
    if "bond_archive_schema" not in shapes:
        raise _bad(path, "no bond_archive_schema member; the bond archive was written by "
                   "a version without the bond vertices, which this version does not "
                   "read", hint="re-run FLEX with longitudinal_bond_channels and "
                   "longitudinal_bond_output_full")
    value = scalars.get("bond_archive_schema")
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise _bad(path, "member 'bond_archive_schema' must be a single integer")
    value = int(value)
    if value in BOND_SCHEMAS:
        return value, []
    if value == 2:
        if not legacy:
            raise UnsupportedLayoutError(
                "{}: bond archive schema 2; schema 3 would be assumed for its members, "
                "but {}".format(path, _SCHEMA2_NOTE), path=path, hint=_LEGACY_HINT)
        return 2, [{"marker": "bond_archive_schema", "assumed": "the schema-3 members",
                    "text": _SCHEMA2_NOTE}]
    raise _bad(path, "bond archive schema {}; this version reads schemas 3 and 4".format(
        value), hint="re-run FLEX with longitudinal_bond_channels and "
        "longitudinal_bond_output_full")


def _npz_header(path, name):
    """``(shape, dtype)`` of the member ``name`` of the npz ``path``, from its
    ``.npy`` header; no data is read."""
    from hwave.solver.npy_header import UnsupportedNpyHeaderVersion, read_npy_header
    try:
        with zipfile.ZipFile(path) as zf, zf.open(name + ".npy") as fh:
            head = read_npy_header(fh)
    except (OSError, KeyError, ValueError, zipfile.BadZipFile,
            UnsupportedNpyHeaderVersion) as exc:
        raise _bad(path, "the header of member {!r} cannot be read: {}".format(
            name, exc)) from None
    return tuple(int(n) for n in head.shape), np.dtype(head.dtype)


def _sidecar_header(archive, member, fname):
    """``(shape, dtype, path)`` of the sidecar ``fname`` of ``member`` of the
    bond archive ``archive``, from its ``.npy`` header; no data is read.
    The name must be a plain file name in the archive's directory; a missing
    file raises MissingOutputError, a bad header or a file shorter than its
    header declares UnsupportedLayoutError."""
    from hwave.solver import fingerprint
    from hwave.solver.npy_header import UnsupportedNpyHeaderVersion, read_npy_header
    if not isinstance(fname, str) or not fingerprint._plain_file_name(fname):
        raise _bad(archive, "the sidecar of {} is named {!r}, which is not a plain file "
                   "name in the directory of the archive".format(member, fname))
    path = archive.parent / fname
    if not path.is_file():
        raise MissingOutputError(
            "{}: the sidecar file {} of member {} is missing".format(
                archive, path, member),
            path=path, hint=_SIDECAR_HINT)
    try:
        with open(path, "rb") as fh:
            head = read_npy_header(fh)
            offset = fh.tell()
    except (OSError, ValueError, UnsupportedNpyHeaderVersion) as exc:
        raise _bad(path, "the .npy header of the sidecar of {} cannot be read: {}".format(
            member, exc)) from None
    shape = tuple(int(n) for n in head.shape)
    dtype = np.dtype(head.dtype)
    need = offset + int(np.prod(shape, dtype=np.int64)) * dtype.itemsize
    size = path.stat().st_size
    if size < need:
        raise _bad(path, "the sidecar of {} is truncated: {} bytes, but its header "
                   "declares {}".format(member, size, need))
    return shape, dtype, path


def _bond_blocks(archive, shapes, scalars, schema):
    """``{member: (shape, dtype or None, sidecar path or None)}`` of the payload
    members of a bond archive, inline or sidecar, from their headers."""
    from hwave.solver import so_bond_archive as SBA
    out = {}
    if schema == 4:
        inline = [m for m in shapes if SBA._BLOCK_RE.match(m)]
        side = [m[:-5] for m in shapes
                if m.endswith("_file") and SBA._BLOCK_RE.match(m[:-5])]
    else:
        inline = [m for m in _BOND3_DYNAMIC + _BOND3_STATIC if m in shapes]
        side = [m for m in _BOND3_DYNAMIC if m + "_file" in shapes and m not in shapes]
    for m in inline:
        shape, dtype = _npz_header(archive, m)
        out[m] = (shape, dtype, None)
    for m in side:
        out[m] = _sidecar_header(archive, m, scalars.get(m + "_file"))
    return out


def _frequency_length(archive, blocks, nmat, schema):
    """The frequency length of the bond archive's dynamic blocks, which must
    be ``nmat`` (the implicit axis ``arange(nmat)``)."""
    dynamic = [m for m in blocks if (m in _BOND3_DYNAMIC if schema != 4
                                     else not m.startswith("Gamma_bond"))]
    if not dynamic:
        raise _bad(archive, "the bond archive has no frequency-dependent member ({})"
                   .format("chi_s_w, chi_c_w" if schema != 4 else "chi_w"))
    for m in dynamic:
        shape = blocks[m][0]
        if not shape or shape[0] != nmat:
            raise _bad(archive, "member {} has shape {}: its frequency axis is not the "
                       "nmat = {} frequencies of the archive".format(m, shape, nmat))
    return nmat


def _bond_identity(run, path, shapes, scalars, legacy):
    """The :func:`_check_flex_identity` entry of a bond archive."""
    schema, _ = _bond_schema(path, shapes, scalars, legacy=legacy)
    _momentum_marker(path, shapes, scalars, legacy=legacy, assumable=False)
    nmat = _stored_nmat(path, shapes, scalars)
    if nmat is None:
        raise _bad(path, "member 'nmat' is missing")
    blocks = _bond_blocks(path, shapes, scalars, schema)
    nfreq = _frequency_length(path, blocks, nmat, schema)
    if schema == 4:
        value = scalars.get("scf_converged")
        if not isinstance(value, bool):
            raise _bad(path, "the spin-orbital bond archive has no boolean scf_converged")
        block = {"scf_converged": value}
    else:
        block = _block(path, shapes, scalars)
    entry = {"path": path, "statistics": "boson", "nfreq": nfreq, "nmat": nmat,
             "block": block, "freq_index": np.arange(nmat, dtype=np.int64)}
    with _io.open_npz(path) as data:
        for name in ("wavevector_index", "wavevector_unit", "cell_shape"):
            entry[name] = (_io.npz_member(data, path, name, "c") if name in shapes
                           else None)
    return entry


def _text(path, shapes, scalars, name):
    if name not in shapes:
        raise _bad(path, "member {!r} is missing".format(name))
    value = scalars.get(name)
    if not isinstance(value, str):
        raise _bad(path, "member {!r} must be a single text value".format(name))
    return value


def _first_missing_sidecar(path, shapes, scalars):
    """The first sidecar file the archive names that is not next to it."""
    for m in sorted(shapes):
        if m.endswith("_file") and m != "green_file":
            fname = scalars.get(m)
            if isinstance(fname, str) and not (path.parent / fname).is_file():
                return path.parent / fname
    return path


def _so_bond_structure(run, path, shapes, scalars):
    """The checks of H-wave's spin-orbital bond archive reader
    (so_bond_archive ``load_so_bond_archive``, steps 1b to 3: markers,
    scalars, sidecar locations, ``fingerprint.validate_structure`` with the
    archive's directory, the schema-4 members), without the compatibility
    with compiled run inputs. Returns ``(provenance, sources, out_layout,
    green_file)``."""
    from hwave.solver import fingerprint, so_bond_archive as SBA
    spath = str(path)
    side_dir = str(path.parent)
    with _io.open_npz(path) as data:
        names = set(data.files)
        _io.solver_check(SBA._is_so_archive, data, names, spath, path=path)
        sv = _io.solver_check(SBA._peek_scalars, data, names,
                              SBA._Malformed(spath, SBA.PRODUCER_LABEL), path=path)
        _io.solver_check(SBA._check_files, data, names, spath, side_dir, path=path)
        sources = {}
        try:
            prov = read_provenance(data, path, kind="bond", sidecar_dir=side_dir,
                                   sources_out=sources)
        except UnsupportedLayoutError as exc:
            if exc.meta.get("check") == "sidecar":
                missing = _first_missing_sidecar(path, shapes, scalars)
                raise MissingOutputError(exc.message, path=missing,
                                         hint=_SIDECAR_HINT, meta=exc.meta) from None
            raise
        label = fingerprint._readable_label(data, names)
        if label == fingerprint.UNKNOWN_PRODUCER:
            label = SBA.PRODUCER_LABEL
        sv["layout"] = _text(path, shapes, scalars, "block_layout")
        out_layout, green_file, _ = _io.solver_check(
            SBA._check_extras, data, names, spath, sv, sources,
            fingerprint._malformed_raiser(spath, label), path=path)
    return prov, sources, out_layout, green_file


def _small(path, shapes, name, kind):
    if name not in shapes:
        raise _bad(path, "member {!r} is missing".format(name))
    with _io.open_npz(path) as data:
        return _io.npz_member(data, path, name, kind)


def _check_bond_tables(path, delta_r, reverse):
    """``delta_r`` an integer (B, 3) table starting with the on-site channel,
    ``reverse`` its reversal involution (bond_io ``load_bond_archive``)."""
    if delta_r.ndim != 2 or delta_r.shape[1] != 3 or delta_r.shape[0] < 1 \
            or tuple(delta_r[0]) != (0, 0, 0):
        raise _bad(path, "delta_r must be an integer (B, 3) table with delta_r[0] = "
                   "(0, 0, 0), got shape {}".format(delta_r.shape))
    B = delta_r.shape[0]
    if reverse.shape != (B,) or np.any(reverse < 0) or np.any(reverse >= B) \
            or np.any(reverse[reverse] != np.arange(B)) \
            or np.any(delta_r[reverse] != -delta_r):
        raise _bad(path, "reverse is not the reversal involution of delta_r")


def _summarize_bond(run, path, *, legacy):
    """The fields of the :class:`BondArchiveSummary` of the bond archive
    ``path`` of ``run``; see :func:`read_bond_archive_summary`."""
    from hwave.results.axes import _effective_nmat
    from hwave.results.chi import _norb
    path = Path(path)
    shapes = _io.member_shapes(path)
    scalars = _io.scalar_members(path)
    schema, notes = _bond_schema(path, shapes, scalars, legacy=legacy)
    so = schema == 4
    if so != bool(run.spin_orbital):
        raise UnsupportedLayoutError(
            "{} is a {} bond archive, but {} is {}a spin-orbital run".format(
                path, "spin-orbital" if so else "non-spin-orbital", run.input_path,
                "" if run.spin_orbital else "not "), path=path,
            hint="read the file with the input of the run that wrote it")
    _momentum_marker(path, shapes, scalars, legacy=legacy, assumable=False)
    freq_axis = _text(path, shapes, scalars, "freq_axis")
    if freq_axis != BOND_FREQ_AXIS[schema]:
        raise _bad(path, "freq_axis = {!r}; a schema-{} archive has {!r}".format(
            freq_axis, schema, BOND_FREQ_AXIS[schema]))
    nmat = _effective_nmat(scalars, shapes, run.param("Nmat"), path, False)
    beta = _stored_beta(path, shapes, scalars)
    _check_beta(path, beta, run.param("T"))
    cell = _small(path, shapes, "cell_shape", "i").reshape(-1)
    mesh = _mesh(run)
    if cell.shape != (3,) or tuple(int(c) for c in cell) != mesh:
        raise _bad(path, "cell_shape = {} is not the q mesh {} (CellShape // SubShape) of "
                   "{}".format(cell.tolist(), mesh, run.input_path),
                   hint="read the file with the input of the run that wrote it")
    nvol = int(np.prod(mesh))
    with _io.open_npz(path) as data:
        q_grid(data, cell_shape=config_lattice(run)[0], sub_shape=config_lattice(run)[1],
               path=path, payload_q_len=nvol)
    delta_r = _small(path, shapes, "delta_r", "i")
    reverse = _small(path, shapes, "reverse", "i")
    _check_bond_tables(path, delta_r, reverse)
    with _io.open_npz(path) as data:
        types = np.asarray(data["types"]) if "types" in shapes else None
    if types is None or types.ndim != 1 or types.dtype.kind != "U" or types.size == 0:
        raise _bad(path, "member 'types' must be a non-empty one-dimensional text array")
    norb = _norb(run)
    meta = {"index_order": _text(path, shapes, scalars, "index_order"),
            "freq_axis": freq_axis}
    member_shape = dict(shapes)
    prov = None
    block_layout = None
    nd = None
    sidecars = ()
    if so:
        prov, sources, layout, green_file = _so_bond_structure(run, path, shapes, scalars)
        check_same_run(prov, T=run.param("T"))
        block_layout = scalars["block_layout"]
        nd = int(scalars["nd"])
        if int(scalars["norb_phys"]) != norb:
            raise _bad(path, "norb_phys = {} is not the {} physical orbitals of {}".format(
                scalars["norb_phys"], norb, run.input_path),
                hint="read the file with the input of the run that wrote it")
        for block, (src, shape) in sources.items():
            member_shape[block] = tuple(int(n) for n in shape)
        sidecars = tuple(sorted(Path(src) for src, _ in sources.values()
                                if src != "inline"))
        green = path.parent / green_file
        meta.update(green_file=str(green), green_present=green.is_file())
        scf_converged, scf_iterations = scalars["scf_converged"], None
        for key in ("chi0q", "chiq", "green", "sigma"):
            other = run.outputs.get(key)
            if other is None or not other.is_file():
                continue
            oshapes = _io.member_shapes(other)
            if "block_layout" not in oshapes:
                continue
            value = _io.scalar_members(other).get("block_layout")
            if value != block_layout:
                raise _different(other, path, "record block_layout = {!r} and {!r}"
                                 .format(value, block_layout))
    else:
        layout = scalars.get("bond_archive_layout", "npz")
        if "bond_archive_layout" in shapes and not isinstance(
                scalars.get("bond_archive_layout"), str):
            raise _bad(path, "member 'bond_archive_layout' must be a single text value")
        if layout not in ("npz", "sidecar"):
            raise _bad(path, "bond_archive_layout = {!r}; this version reads 'npz' and "
                       "'sidecar'".format(layout))
        from hwave.solver.eliashberg import bond_io
        if meta["index_order"] != bond_io._INDEX_ORDER:
            raise _bad(path, "index_order = {!r}; this version reads {!r}".format(
                meta["index_order"], bond_io._INDEX_ORDER))
        if "norb" not in scalars or isinstance(scalars["norb"], bool) \
                or not isinstance(scalars["norb"], int):
            raise _bad(path, "member 'norb' must be a single integer")
        if scalars["norb"] != norb:
            raise _bad(path, "norb = {} is not the {} orbitals per (super)cell of {}"
                       .format(scalars["norb"], norb, run.input_path),
                       hint="read the file with the input of the run that wrote it")
        for m in _BOND3_DYNAMIC:
            inline, side = m in shapes, m + "_file" in shapes
            if (layout == "sidecar") != (side and not inline):
                raise _bad(path, "member {} does not follow bond_archive_layout {!r}"
                           .format(m, layout))
        blocks = _bond_blocks(path, shapes, scalars, schema)
        _frequency_length(path, blocks, nmat, schema)
        ND = delta_r.shape[0] * norb ** 2
        for m in _BOND3_DYNAMIC + _BOND3_STATIC:
            if m not in blocks:
                raise _bad(path, "member {!r} is missing".format(m))
            shape, dtype, _ = blocks[m]
            want = ((nmat, nvol, ND, ND) if m in _BOND3_DYNAMIC else (nvol, ND, ND))
            if shape != want:
                raise _bad(path, "member {} has shape {}; expected {} for {} channels of "
                           "{} orbitals".format(m, shape, want, delta_r.shape[0], norb))
            if m in _BOND3_DYNAMIC and dtype != np.dtype(np.complex128):
                raise _bad(path, "member {} has dtype {}; the writer stores complex128"
                           .format(m, dtype))
            if m not in _BOND3_DYNAMIC and dtype.kind not in "fc":
                raise _bad(path, "member {} has dtype {}, not a real or complex array"
                           .format(m, dtype))
            member_shape[m] = shape
        sidecars = tuple(blocks[m][2] for m in _BOND3_DYNAMIC if blocks[m][2] is not None)
        block = _block(path, shapes, scalars)
        scf_converged = block["scf_converged"] if block else None
        scf_iterations = block["scf_iterations"] if block else None
    meta["momentum_convention"] = MOMENTUM_CONVENTION
    for name in ("payload_kind", "map_iteration"):
        if name in scalars:
            meta[name] = scalars[name]
    meta["legacy_notes"] = notes
    return dict(
        schema=schema, spin_orbital=so, layout=layout, block_layout=block_layout,
        n_channels=int(delta_r.shape[0]), norb=norb, nd=nd, nmat=nmat,
        cell_shape=tuple(int(c) for c in cell), beta=beta,
        types=tuple(str(t) for t in types), delta_r=_freeze(delta_r),
        scf_converged=scf_converged, scf_iterations=scf_iterations,
        member_shapes=_read_only(member_shape), sidecar_files=sidecars, provenance=prov,
        source=path, meta=_freeze(meta))


def read_bond_archive_summary(run_or_toml, *, base_dir=None,
                              legacy=False) -> BondArchiveSummary:
    """Describe the bond archive ``longitudinal_bond`` of a FLEX run (a
    :class:`hwave.results.Run` or the path of its input TOML file) as a
    :class:`BondArchiveSummary`.

    Header-only: the payload members are never loaded (the tensors are
    deliberately not returned). The archive is checked as H-wave's
    own readers check it: its schema, frequency-axis marker, ``nmat``
    (the configured Nmat), ``beta`` (``|beta T - 1| <= 1e-12``),
    ``cell_shape`` (the q mesh), its q grid, the bond tables and the
    header shape and dtype of every payload member; a spin-orbital archive
    through ``fingerprint.validate_structure`` and the schema-4 member
    checks of ``so_bond_archive``, then :func:`check_same_run`, and its
    ``block_layout`` against that of the run's other spin-orbital files.

    Sidecar files must be plain file names next to the archive with a valid
    ``.npy`` header of the expected dtype and shape, and at least as long as
    the header declares (a truncated file is refused without being read).

    Raises MissingOutputError when ``longitudinal_bond`` is not configured
    (it needs ``longitudinal_bond_channels`` and
    ``longitudinal_bond_output_full``), its file or a sidecar file is
    absent, or the configuration performs no FLEX step; UnsupportedLayoutError
    for another mode and every refusal above. A schema-2 archive needs
    ``legacy=True``; schema 1 and an archive without a schema are refused.
    An archive without ``momentum_convention`` is refused, also with
    ``legacy=True``: every bond archive H-wave writes carries it."""
    run = _flex_run(run_or_toml, base_dir)
    require_scf_steps(run, "longitudinal_bond")
    path = run.path("longitudinal_bond")
    return BondArchiveSummary(**_summarize_bond(run, path, legacy=legacy))
