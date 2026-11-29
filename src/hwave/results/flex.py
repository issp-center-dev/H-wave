"""The Green function and the self-energy of a FLEX run.

* :func:`read_flex_green` reads ``green`` as a :class:`FlexGreen`;
* :func:`read_flex_sigma` reads ``sigma`` as a :class:`FlexSigma`.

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
stores only the total (``"full"``).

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
from pathlib import Path
from typing import Optional

import numpy as np

from hwave.results import _io
from hwave.results._frozen import _freeze
from hwave.results.axes import (
    FrequencyAxis, QGrid, check_chi_markers, config_lattice, file_frequency_axis,
    payload_axes, q_grid)
from hwave.results.errors import UnsupportedLayoutError
from hwave.results.provenance import Provenance, check_same_run, read_provenance
from hwave.results.run import as_run, require_mode
from hwave.results.status import require_scf_steps

__all__ = ["FlexGreen", "FlexSigma", "read_flex_green", "read_flex_sigma"]

_REGENERATE = "regenerate the file with the current H-wave"
_SAME_RUN_HINT = ("read files written by one run; keep one output directory per "
                  "parameter point")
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


# ------------------------------------------------------------------ helpers


def _bad(path, message, hint=_REGENERATE):
    return UnsupportedLayoutError("{}: {}".format(path, message), path=path, hint=hint)


def _different(a, b, what):
    return UnsupportedLayoutError(
        "files from different runs: {} and {} {}".format(a, b, what), path=b,
        hint=_SAME_RUN_HINT, meta={"check": "same_run", "files": (str(a), str(b))})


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


def _check_flex_identity(run, paths):
    """Refuse FLEX files of ``run`` (the present files ``paths``) that do not
    belong to one run: UnsupportedLayoutError "files from different runs"
    naming both files, for files that differ in

    * the effective ``nmat`` (the stored one, else the configured Nmat);
    * ``freq_index`` and the length of the frequency axis, among the files
      of one statistics (bosonic susceptibilities; fermionic green and
      sigma);
    * ``wavevector_index`` (exactly) and ``wavevector_unit`` (within 1e-12
      of its largest element);
    * ``cell_shape`` where stored, which must also be the configured mesh
      ``CellShape // SubShape``;
    * the convergence record of runs with ``flex_hartree_fock`` or
      ``longitudinal_bond_channels``: every file carries one or none does,
      and ``scf_converged`` and ``scf_iterations`` agree.

    The files are compared before any of them is read, from their headers
    and small members; each reader then checks its own file against the
    input."""
    paths = [Path(p) for p in paths]
    mesh = _mesh(run)
    config_nmat = run.param("Nmat")
    info = []
    for path in paths:
        shapes = _io.member_shapes(path)
        scalars = _io.scalar_members(path)
        member, statistics = _payload(path, shapes)
        freq_ax, _ = payload_axes(member, shapes[member])
        nfreq = shapes[member][freq_ax] if len(shapes[member]) > freq_ax else None
        entry = {"path": path, "statistics": statistics, "nfreq": nfreq,
                 "nmat": _stored_nmat(path, shapes, scalars),
                 "block": _block(path, shapes, scalars)}
        with _io.open_npz(path) as data:
            for name in ("freq_index", "wavevector_index", "wavevector_unit",
                         "cell_shape"):
                entry[name] = (_io.npz_member(data, path, name, "c") if name in shapes
                               else None)
        info.append(entry)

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
                    if a["block"][name] != b["block"][name]:
                        raise _different(pa, pb, "record {} = {!r} and {!r}".format(
                            name, a["block"][name], b["block"][name]))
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
        raise _bad(path, "the Green function file has no beta member, so its "
                   "temperature cannot be verified")
    beta = scalars.get("beta")
    if isinstance(beta, (bool, np.bool_)) or not isinstance(beta, (int, float)) \
            or not math.isfinite(beta) or beta <= 0:
        raise _bad(path, "member 'beta' must be a single finite number > 0, got {!r}"
                   .format(beta))
    return float(beta)


def _read_payload(run, key, legacy):
    """The common part of the green and sigma readers: ``(path, shapes,
    scalars, values, freq, q, provenance, notes, spin_orbital, n)``."""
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
    ``sigma`` within 1e-10 of ``max |sigma|``. A sigma file without
    ``cell_shape`` (written before July 2026) is refused, also with
    ``legacy=True``: regenerate it."""
    run = _flex_run(run_or_toml, base_dir)
    green_path = run.outputs.get("green")
    with_green = green_path is not None and green_path.is_file()
    if with_green:
        require_scf_steps(run, "sigma")
        _check_flex_identity(run, [green_path, run.path("sigma")])
    path, shapes, scalars, values, freq, q, prov, notes, so, norb = _read_payload(
        run, "sigma", legacy)
    conv = _split_parts(path, shapes, scalars, tuple(shapes["sigma"]))
    static = fluct = None
    meta = _meta(notes, run, norb)
    with _io.open_npz(path) as data:
        if conv == "split":
            static = _io.npz_member(data, path, "sigma_static", "c")
            fluct = _io.npz_member(data, path, "sigma_fluct", "c")
        cell = _io.npz_member(data, path, "cell_shape", "i") if "cell_shape" in shapes \
            else None
    if cell is None:
        raise _bad(path, "member 'cell_shape' is missing")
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
        provenance=prov, source=Path(path), meta=_freeze(meta))
