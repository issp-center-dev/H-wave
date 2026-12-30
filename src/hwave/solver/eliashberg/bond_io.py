"""Entries, configuration and files of the bond-resolved dynamic pairing kernel."""
import logging
import os
import secrets
import time
import zipfile
from dataclasses import dataclass

import numpy as np
from numpy.lib import format as _npfmt

logger = logging.getLogger("qlms").getChild("solver").getChild("eliashberg_bond")


_INDEX_ORDER = "I = m*norb**2 + l1*norb + l2"
_FREQ_AXIS = "bosonic l -> 2l - nmat"
_SOLVER_MODES = ("iteration", "eigenvalue", "both")
#: the eigen family eliashberg.eigen._solve_leading accepts (see sc.calc_eliashberg)
_EIGENVALUE_METHODS = ("arnoldi", "shift-invert-bicgstab", "shift-invert-gmres",
                       "shift-invert-lgmres")


@dataclass(frozen=True)
class PairingControls:
    pairing_types: tuple
    solver_mode: str = "iteration"
    eigenvalue_method: str = "arnoldi"
    num_eigenvalues: int = 10
    max_iter: int = 1000
    alpha: float = 0.5
    convergence_tol: float = 1.0e-5
    spectral_shift: object = None
    sigma_shift: object = None
    init_gap: object = None
    seed_eigenvector: object = None
    matsubara_basis: str = "uniform"
    ir_wmax: object = None
    ir_tol: float = 1.0e-8
    ir_keep_static_chi: bool = False
    ir_fit_tol: float = 0.5
    parity_leakage_tol: object = None
    fft_workers: int = 1
    bond_memory_cap_gb: object = None

    @classmethod
    def from_param(cls, eli_param, *, pairing_types, default_solver_mode=None):
        """``default_solver_mode`` is the ``solver_mode`` of an input that does
        not set one: ``None`` means ``hwave.solver.eliashberg.static.DEFAULT_SOLVER_MODE`` (the
        ``hwave_sc`` file entry, as the on-site solver); the in-process
        pairing step of the FLEX run passes
        ``hwave.solver.eliashberg.static.IN_PROCESS_DEFAULT_SOLVER_MODE``
        (``FLEX._install_pairing_controls``)."""
        if default_solver_mode is None:
            from hwave.solver.eliashberg.static import DEFAULT_SOLVER_MODE as default_solver_mode
        p = dict(eli_param or {})
        for eta in pairing_types:
            if eta not in ("singlet", "triplet"):
                raise ValueError("pairing type must be 'singlet' or 'triplet', got {!r}".format(eta))

        def _fft_workers(key, default):
            """``scipy.fft`` worker counts: a positive count, or a negative one
            that ``scipy.fft`` reads as ``os.cpu_count() + 1 + n`` (``-1`` =
            every core, the value the dynamic-solver documentation names) and
            accepts only down to ``-os.cpu_count()``; ``0`` is refused by
            ``scipy.fft`` itself. Checked here so the run fails at input
            parsing, not at the first spatial FFT after the FLEX solve."""
            # the shared check (issue #391); 0 and strings stay refused here, as before
            from hwave.solver.threaded import validate_fft_workers
            return validate_fft_workers(p.get(key, default), "[eliashberg] " + key,
                                        allow_zero=False, allow_str=False)

        def _pos_int(key, default):
            v = p.get(key, default)
            try:
                ok = not isinstance(v, bool) and int(v) == v and int(v) > 0
            except (TypeError, ValueError, OverflowError):
                ok = False
            if not ok:
                raise ValueError("[eliashberg] {} must be a positive integer, got {!r}".format(key, v))
            return int(v)

        def _pos_float(key, default, allow_zero=False, allow_none=False):
            v = p.get(key, default)
            if v is None and allow_none:
                return None
            # a bool is an int in Python: "alpha = true" would become 1.0
            if isinstance(v, bool):
                raise ValueError("[eliashberg] {} must be a positive finite number, got {!r}".format(key, p.get(key)))
            v = float(v)
            if not np.isfinite(v) or v < 0 or (v == 0 and not allow_zero):
                raise ValueError("[eliashberg] {} must be a positive finite number, got {!r}".format(key, p.get(key)))
            return v

        def _bool(key, default):
            """A boolean option, refusing unrecognised spellings: read as
            plain truthiness a typo like "ture" would become TRUE and the
            silently wrong branch would run."""
            v = p.get(key, default)
            if isinstance(v, bool):
                return v
            if isinstance(v, str):
                s = v.strip().lower()
                if s in ("true", "yes", "on", "1"):
                    return True
                if s in ("false", "no", "off", "0"):
                    return False
            raise ValueError("[eliashberg] {} must be a boolean, got {!r}".format(key, v))

        sm = str(p.get("solver_mode", default_solver_mode)).lower()
        if sm not in _SOLVER_MODES:
            raise ValueError("[eliashberg] solver_mode must be one of {}, got {!r}".format(_SOLVER_MODES, sm))
        mb = str(p.get("matsubara_basis", "uniform")).lower()
        if mb not in ("uniform", "ir"):
            raise ValueError("[eliashberg] matsubara_basis must be 'uniform' or 'ir', got {!r}".format(mb))
        ir_wmax, ir_tol = p.get("ir_wmax"), _pos_float("ir_tol", 1.0e-8)
        if mb == "ir":
            from hwave.solver.ir_axis import positive_number
            ir_tol = positive_number(ir_tol, "[eliashberg] ir_tol", below=1.0)
            if ir_wmax is not None:
                ir_wmax = positive_number(ir_wmax, "[eliashberg] ir_wmax")
        em = str(p.get("eigenvalue_method", "arnoldi")).lower()
        if em not in _EIGENVALUE_METHODS:
            raise ValueError("[eliashberg] eigenvalue_method must be one of {}, got {!r}"
                             .format(_EIGENVALUE_METHODS, p.get("eigenvalue_method")))
        return cls(
            pairing_types=tuple(pairing_types), solver_mode=sm,
            eigenvalue_method=em,
            num_eigenvalues=_pos_int("num_eigenvalues", 10), max_iter=_pos_int("max_iter", 1000),
            alpha=_pos_float("alpha", 0.5), convergence_tol=_pos_float("convergence_tol", 1.0e-5),
            spectral_shift=p.get("spectral_shift"), sigma_shift=p.get("sigma_shift"),
            init_gap=p.get("init_gap"), seed_eigenvector=p.get("seed_eigenvector"),
            matsubara_basis=mb, ir_wmax=ir_wmax, ir_tol=ir_tol,
            ir_keep_static_chi=_bool("ir_keep_static_chi", False),
            ir_fit_tol=_pos_float("ir_fit_tol", 0.5, allow_zero=True),
            parity_leakage_tol=_pos_float("parity_leakage_tol", None, allow_zero=True,
                                          allow_none=True),
            fft_workers=_fft_workers("fft_workers", 1),
            bond_memory_cap_gb=_pos_float("bond_memory_cap_gb", None, allow_none=True))

    @property
    def resolved_parity_leakage_tol(self):
        """The parity-probe refusal threshold this run actually uses (4.4).

        ``parity_leakage_tol = None`` (the default) resolves per basis: 1e-8
        on the uniform grid, which real archives reach at machine precision,
        and 2e-2 with ``matsubara_basis = "ir"``, where the IR representation
        of a uniform-FFT archive carries a parity asymmetry of its own that
        decays as ``Nmat^-2`` (measured 7.6e-3 / 1.3e-3 at Nmat 64 / 128 on
        the single-band U = 4, V = 1 run) and is not kernel algebra.
        """
        if self.parity_leakage_tol is not None:
            return float(self.parity_leakage_tol)
        return 2.0e-2 if self.matsubara_basis == "ir" else 1.0e-8

    def as_eli_param(self):
        """The dict run_leading_eigenproblem / build_seed read."""
        return {"solver_mode": self.solver_mode, "eigenvalue_method": self.eigenvalue_method,
                "num_eigenvalues": self.num_eigenvalues, "max_iter": self.max_iter, "alpha": self.alpha,
                "convergence_tol": self.convergence_tol, "spectral_shift": self.spectral_shift,
                "sigma_shift": self.sigma_shift, "init_gap": self.init_gap,
                "seed_eigenvector": self.seed_eigenvector}


def _npz_member_header(path, name):
    """(shape, dtype) of one npz member from its npy header, without loading it."""
    with zipfile.ZipFile(path) as zf:
        with zf.open(name + ".npy") as fh:
            version = _npfmt.read_magic(fh)
            if version == (1, 0):
                shape, fortran, dtype = _npfmt.read_array_header_1_0(fh)
            elif version == (2, 0):
                shape, fortran, dtype = _npfmt.read_array_header_2_0(fh)
            else:
                raise ValueError(
                    "npz member {!r} in {}: unsupported .npy format version {}".format(name, path, version))
    return tuple(int(x) for x in shape), dtype


def _npy_header(path):
    """(shape, dtype) of a raw ``.npy`` file from its header, without loading
    it -- the sidecar-layout counterpart of :func:`_npz_member_header` (issue
    #205)."""
    with open(path, "rb") as fh:
        version = _npfmt.read_magic(fh)
        if version == (1, 0):
            shape, fortran, dtype = _npfmt.read_array_header_1_0(fh)
        elif version == (2, 0):
            shape, fortran, dtype = _npfmt.read_array_header_2_0(fh)
        else:
            raise ValueError(
                "npy file {}: unsupported .npy format version {}".format(path, version))
    return tuple(int(x) for x in shape), dtype


class BondArchive:
    def __init__(self, path, small, chi_shape, sidecar=None):
        self.path = path
        for k, v in small.items():
            setattr(self, k, v)
        self.chi_shape = chi_shape
        #: for the sidecar layout (issue #205), {member name -> resolved .npy
        #: path}; None (or absent name) means the member lives inside the npz
        self.sidecar = dict(sidecar or {})

    def member(self, name):
        if name in self.sidecar:
            # the sidecar layout returns a memory-mapped array: the frequency
            # batches downstream read only their own bytes, so the member is
            # never fully resident. The whole-array np.isfinite scan is dropped
            # HERE (it would materialise the memmap); finiteness is enforced
            # per frequency batch downstream (PairVertexAccumulator._absorb, and
            # _dress guards the solve). A file that became unreadable between
            # load and use raises the archive-contract error, not a bare one.
            try:
                return np.load(self.sidecar[name], mmap_mode="r")
            except (OSError, ValueError) as exc:
                raise _archive_contract_error(self.path, exc)
        with np.load(self.path) as d:
            arr = np.asarray(d[name])
        if not np.all(np.isfinite(arr)):
            raise ValueError("bond archive {}: member {!r} contains non-finite values".format(self.path, name))
        return arr


def _as_index_array(member, name, path):
    """One integer-valued archive member as ``int64``.

    ``astype(np.int64)`` TRUNCATES, so a float member carrying 0.5 would
    become a DIFFERENT bond topology without a word; the values must be
    exactly integral (and finite) before the cast."""
    arr = np.asarray(member)
    if not np.issubdtype(arr.dtype, np.integer):
        if not np.issubdtype(arr.dtype, np.floating) or not np.all(np.isfinite(arr)) \
                or not np.all(np.mod(arr, 1) == 0):
            raise ValueError("bond archive {}: {} must hold integers, got dtype {} with "
                             "non-integral values".format(path, name, arr.dtype))
    return arr.astype(np.int64)


#: what a bond archive is, named in every "malformed file" refusal
_ARCHIVE_CONTRACT = ("not a valid bond archive (schema 3, written by FLEX with "
                     "longitudinal_bond_channels = true and "
                     "longitudinal_bond_output_full = true)")


def _archive_contract_error(path, exc):
    """The uniform refusal for a truncated / garbage / incomplete archive,
    preserving the underlying failure for the traceback (as ``raise ... from``
    would, so the caller writes ``raise _archive_contract_error(...)``)."""
    err = ValueError("bond archive {}: {}".format(path, _ARCHIVE_CONTRACT))
    err.__cause__ = exc
    err.__suppress_context__ = True
    return err


def _require(d, key, path):
    """One member of an open archive, or the contract ValueError if it is
    missing (bare ``KeyError``) or unreadable (a truncated member surfaces as a
    ``BadZipFile`` / ``EOFError`` / ``OSError`` on lazy access, or as numpy's
    ``ValueError`` when an ``.npy`` member's data body is cut short)."""
    try:
        return d[key]
    except (KeyError, zipfile.BadZipFile, EOFError, OSError, ValueError) as exc:
        raise _archive_contract_error(path, exc)


#: Placement-aware bond archives (issue #232): schema 3 files every declared
#: row on the channel whose kernels act on the bond of its Transfer row;
#: schema 2 put it on the opposite bond.
_BOND_ARCHIVE_SCHEMA = 3


def _placement_sensitive_types(interactions, cell_shape):
    """The two-body types whose declaration is not symmetric under R -> -R
    on the run's grid -- the tables for which a schema-2 archive (#232)
    holds a different Hamiltonian."""
    if not interactions:
        return []
    from hwave.solver.eliashberg.vertex import _offsite_mirror_asymmetry
    # the types the archive's bond channels are built from (an aggregate
    # Coulomb table carries CoulombInter rows)
    return [t for t in ("Coulomb", "CoulombInter", "Hund", "Ising")
            if interactions.get(t)
            and _offsite_mirror_asymmetry(interactions[t], grid=cell_shape) > 0.0]


def _archive_schema(member, path):
    """The schema stamp as an int, refusing anything but one finite, exactly
    integral real scalar (``int()`` would silently truncate 3.9 to 3)."""
    arr = np.asarray(member)
    try:
        if arr.dtype.kind not in "iufc":            # no bool, str or object stamps
            raise ValueError("not numeric")
        if arr.size != 1:
            raise ValueError("not a scalar")
        val = complex(arr.reshape(())[()])
        if val.imag != 0.0 or not (np.isfinite(val.real) and float(val.real).is_integer()):
            raise ValueError("not an integer")
    except (TypeError, ValueError, OverflowError):
        raise ValueError("bond archive {}: malformed bond_archive_schema {!r}".format(path, member))
    return int(val.real)


def _marks_spin_orbital(d, files):
    """True when the archive has a ``spin_orbital`` member whose value is
    true. A marker that is not a one-element numeric or boolean array counts
    as present and true."""
    if "spin_orbital" not in files:
        return False
    try:
        m = np.asarray(d["spin_orbital"])
        if m.size == 1 and m.dtype.kind in "biufc":
            return bool(m.reshape(-1)[0])
    except (TypeError, ValueError, OSError, EOFError, zipfile.BadZipFile):
        pass
    return True


def load_bond_archive(path, *, norb, nmat_expected, cell_shape_expected, beta_expected,
                      interactions=None):
    from hwave.solver.rpa import check_momentum_marker
    if not os.path.exists(path):
        raise ValueError("bond archive not found: {} (post-processing needs a FLEX run with "
                         "longitudinal_bond_channels = true and longitudinal_bond_output_full = true)".format(path))
    try:
        d = np.load(path)
    except (zipfile.BadZipFile, EOFError, OSError, ValueError) as exc:
        raise _archive_contract_error(path, exc)
    with d:
        files = set(d.files)
        schema = (_archive_schema(_require(d, "bond_archive_schema", path), path)
                  if "bond_archive_schema" in files else 0)
        if schema == 4 or _marks_spin_orbital(d, files):
            raise ValueError(
                "bond archive {}: this is a spin-orbital bond archive (written by the "
                "spin-orbital FLEX with bond channels); the non-spin-orbital bond consumers "
                "cannot read it. Set [mode] enable_spin_orbital = true in the input of hwave_sc "
                "to read it.".format(path))
        if schema == 1 or "S_bond" not in files:
            raise ValueError(
                "bond archive {}: schema {} was written by a version without the bond vertices S and C; "
                "re-run FLEX under this version with longitudinal_bond_channels = true and "
                "longitudinal_bond_output_full = true".format(path, schema))
        if schema not in (2, _BOND_ARCHIVE_SCHEMA):
            raise ValueError("bond archive {}: unsupported archive schema {}".format(path, schema))
        if schema == 2:
            sensitive = _placement_sensitive_types(interactions, tuple(cell_shape_expected))
            if sensitive:
                raise ValueError(
                    "bond archive {}: schema 2 was written by a version that put an off-site "
                    "row on the bond opposite its Transfer row (issue #232), and {} declare(s) "
                    "off-site rows that are not symmetric under R -> -R, so the archive "
                    "describes a different Hamiltonian; re-run FLEX under this version with "
                    "longitudinal_bond_channels = true and longitudinal_bond_output_full = "
                    "true".format(path, ", ".join(sensitive)))
        # the on-disk layout (issue #205): "npz" (the default; the two big
        # channel members live inside this file) or "sidecar" (they are raw
        # .npy files named here and read next to the index). An archive written
        # before this field existed has no member and is the npz layout.
        layout = str(d["bond_archive_layout"]) if "bond_archive_layout" in files else "npz"
        if layout not in ("npz", "sidecar"):
            raise ValueError("bond archive {}: unsupported bond_archive_layout {!r}".format(path, layout))
        if layout == "sidecar":
            chi_files = {name: str(_require(d, name + "_file", path))
                         for name in ("chi_s_w", "chi_c_w")}
        else:
            chi_files = None
        index_order = str(_require(d, "index_order", path))
        if index_order != _INDEX_ORDER:
            raise ValueError("bond archive {}: index_order {!r} != {!r}".format(path, index_order, _INDEX_ORDER))
        freq_axis = str(_require(d, "freq_axis", path))
        if freq_axis != _FREQ_AXIS:
            raise ValueError("bond archive {}: freq_axis {!r} != {!r}".format(path, freq_axis, _FREQ_AXIS))
        archive_norb = int(_require(d, "norb", path))
        if archive_norb != int(norb):
            raise ValueError("bond archive {}: norb {} != the geometry's {}".format(path, archive_norb, norb))
        nmat = int(_require(d, "nmat", path))
        if nmat != int(nmat_expected):
            raise ValueError("bond archive {}: nmat {} != this run's Nmat {}".format(path, nmat, nmat_expected))
        cell = tuple(int(x) for x in _require(d, "cell_shape", path))
        if cell != tuple(int(x) for x in cell_shape_expected):
            raise ValueError("bond archive {}: cell_shape {} != this run's {}".format(path, cell, tuple(cell_shape_expected)))
        beta = float(_require(d, "beta", path))
        # every comparison with nan is false, so an archive whose beta is nan
        # would pass the relative check below and the run would proceed on an
        # unknown temperature
        if not np.isfinite(beta) or beta <= 0:
            raise ValueError("bond archive {}: beta must be a finite positive number, got {}"
                             .format(path, beta))
        if not np.isfinite(beta_expected) or beta_expected <= 0:
            raise ValueError("bond archive {}: this run's beta must be a finite positive "
                             "number, got {}".format(path, beta_expected))
        if abs(beta - beta_expected) > 1e-10 * max(1.0, abs(beta_expected)):
            raise ValueError("bond archive {}: beta {} != this run's {}".format(path, beta, beta_expected))
        check_momentum_marker(d, path)
        delta_r = _as_index_array(_require(d, "delta_r", path), "delta_r", path)
        reverse = _as_index_array(_require(d, "reverse", path), "reverse", path)
        types = tuple(str(t) for t in np.asarray(_require(d, "types", path)).ravel())
        S_bond = np.asarray(_require(d, "S_bond", path))
        C_bond = np.asarray(_require(d, "C_bond", path))
    # the rank check comes BEFORE shape[0] is read as the channel count
    if delta_r.ndim != 2 or delta_r.shape[1] != 3 or delta_r.shape[0] < 1:
        raise ValueError("bond archive {}: delta_r must be (B, 3) with delta_r[0] = (0, 0, 0)".format(path))
    B = int(delta_r.shape[0])
    nd = norb * norb
    ND = B * nd
    nvol = int(np.prod(cell))
    if tuple(delta_r[0]) != (0, 0, 0):
        raise ValueError("bond archive {}: delta_r must be (B, 3) with delta_r[0] = (0, 0, 0)".format(path))
    # NOTE: ``types`` holds the INTERACTION TYPE NAMES the bond vertices were
    # built from (CoulombInter / Hund / Ising), not one entry per channel, so
    # its length is unrelated to B and nothing is checked against B here.
    if not types:
        raise ValueError("bond archive {}: types is empty".format(path))
    mod = {tuple(int(x) for x in np.mod(r, cell)) for r in delta_r}
    if len(mod) != B:
        raise ValueError("bond archive {}: two channels of delta_r coincide modulo cell_shape {}".format(path, cell))
    if reverse.shape != (B,) or reverse[0] != 0 or np.any(reverse < 0) or np.any(reverse >= B) \
            or np.any(reverse[reverse] != np.arange(B)) or np.any(delta_r[reverse] != -delta_r):
        raise ValueError("bond archive {}: reverse is not the reversal involution of delta_r".format(path))
    for name, arr in (("S_bond", S_bond), ("C_bond", C_bond)):
        if arr.shape != (nvol, ND, ND) or not np.all(np.isfinite(arr)):
            raise ValueError("bond archive {}: {} must be finite with shape {}, got {}".format(path, name, (nvol, ND, ND), arr.shape))
    sidecar_paths = {}
    base_dir = os.path.dirname(path)
    for name in ("chi_s_w", "chi_c_w"):
        if layout == "sidecar":
            # resolve the sidecar .npy next to the index and read its header
            # WITHOUT loading it; a missing or garbage file is the same refusal
            member_path = chi_files[name] if os.path.isabs(chi_files[name]) \
                else os.path.join(base_dir, chi_files[name])
            try:
                if not os.path.exists(member_path):
                    raise FileNotFoundError(member_path)
                shape, dtype = _npy_header(member_path)
                # the header alone does not prove the data body is present: a
                # truncated payload passes _npy_header but fails only later on
                # the real read. Constructing the memmap validates the file is
                # large enough for the declared array (without reading it), so a
                # short file is refused HERE rather than during pairing setup.
                m = np.load(member_path, mmap_mode="r")
                m._mmap.close()
                del m
            except (OSError, ValueError) as exc:
                raise _archive_contract_error(path, exc)
            sidecar_paths[name] = member_path
        else:
            try:
                shape, dtype = _npz_member_header(path, name)
            except (KeyError, zipfile.BadZipFile, EOFError, OSError) as exc:
                raise _archive_contract_error(path, exc)
        if shape != (nmat, nvol, ND, ND) or np.dtype(dtype) != np.dtype(np.complex128):
            raise ValueError("bond archive {}: {} must be complex128 of shape {}, got {} {}".format(path, name, (nmat, nvol, ND, ND), shape, dtype))
    small = dict(S_bond=S_bond, C_bond=C_bond, delta_r=delta_r, reverse=reverse, types=types, B=B, ND=ND,
                 nmat=nmat, nvol=nvol, cell_shape=cell, beta=beta, norb=int(norb))
    return BondArchive(path, small, (nmat, nvol, ND, ND), sidecar=sidecar_paths)


def _declared_topology_of_archive(arch, interactions, norb, shape, path):
    """The bond topology of the DECLARED interactions on the archive's channel
    set, after checking that its bond vertices are the archive's.

    The archive carries the bond vertices ``S``, ``C`` but not the per-type
    coefficients, which the off-site bare pairing term
    (``eliashberg_bond.offsite_singlet_bare_vertex``) needs; those are read
    from the interaction files. The channels are rebuilt with the archive's
    own producer contract (``bond_channels.gate_bond_topology``) and the
    vertices with the builders the FLEX gate uses, so the files of the FLEX
    run reproduce the archive to the last bit; files that give other vertices
    are refused, or the kernel would mix two models. A shell truncation
    (``longitudinal_bond_max_shells``) only ever drops declared-zero shells
    (the resolver refuses to drop a nonzero one), so the smallest shell count
    that reproduces the archive's channels is used. The comparison is exact,
    so that a change of any coefficient is caught, however small next to the
    others."""
    from hwave.solver.eliashberg.bond import _bond_locality_split, _build_bond_vertices
    from hwave.solver import bond_channels as _bc
    want = np.asarray(arch.delta_r)
    split = _bond_locality_split(interactions)
    for shells in list(range(want.shape[0])) + [None]:
        try:
            topo = _bc.gate_bond_topology(split, norb, max_shells=shells)
        except ValueError:
            continue
        if np.array_equal(np.asarray(topo.delta_r), want):
            break
    else:
        raise ValueError(
            "bond archive {}: its bond channels {} are not the ones the interaction files "
            "declare; the post-processing must read the interaction files of the FLEX run "
            "that wrote the archive".format(path, [tuple(int(x) for x in r) for r in want]))
    S, C = _build_bond_vertices(topo, split, norb, shape)
    for name, mine, theirs in (("S", S, arch.S_bond), ("C", C, arch.C_bond)):
        mine = np.asarray(mine).reshape(np.shape(theirs))
        dev = float(np.abs(mine - theirs).max())
        # EXACT: the same builders on the same files reproduce the archive to
        # the last bit, and any tolerance would let a coupling small next to
        # another one in the same slot change unnoticed
        if not np.array_equal(mine, theirs):
            raise ValueError(
                "bond archive {}: the bond vertex {} built from the interaction files differs "
                "from the archive's (max deviation {:.3e}); the post-processing must read the "
                "interaction files of the FLEX run that wrote the archive".format(path, name, dev))
    return topo


class _ArchiveView:
    """The ``BondSetView`` contract (``delta_r``, ``reverse``, ``n_channels``)
    rebuilt from the archive arrays: the pairing kernel needs only the bond
    topology, and the archive carries it, so post-processing never re-derives
    the shell enumeration from the interaction files (where a different
    ``bond_max_shells`` would silently give a different channel set)."""

    def __init__(self, delta_r, reverse):
        self.delta_r = tuple(tuple(int(x) for x in r) for r in delta_r)
        self.reverse = tuple(int(x) for x in reverse)
        self.n_channels = len(self.delta_r)


def _device_cap(host_cap, where):
    """The device byte cap of an entry-level admission, with the fallback of
    :func:`~hwave.solver.eliashberg.bond_dynamic.device_cap_or_host` and this module's
    logger: the device probe is allowed to have no answer (it returns ``None``
    when the query fails, not only when there is no device), and an admission
    that multiplied that would lose the run to a ``TypeError``."""
    from hwave.solver.eliashberg import bond_dynamic as _eb
    return _eb.device_cap_or_host(host_cap, where, log=logger)


def _frequency_batch(nmat, nvol, ND, host_cap, device_cap=None):
    """Frequency batch size of the vertex build: at least 1, at most ``nmat``.

    One batch is the seven ``nb * nvol * ND**2`` complex workspaces of the
    spec-8 dressing row, and that batch lives on BOTH sides -- the archive
    member is sliced on the host and the slice is transferred to the array
    module (``PairVertexAccumulator.add_channel`` -> ``to_device``), while
    ``estimate_pair_memory`` charges ``dressing_workspace`` to every
    residency's DEVICE need. Sizing ``nb`` from the host cap alone therefore
    oversizes it on a device backend with plenty of host memory, and admission
    then refuses a configuration a smaller ``nb`` would have passed. So the
    batch is the smaller of the two quarter-cap limits, as the FLEX gate does
    (:mod:`~hwave.solver.flex_bond`). ``device_cap=None`` means one address
    space (numpy), where the host limit already covers both.
    """
    per_l = 7 * nvol * ND * ND * 16
    nb = int(0.25 * host_cap // max(1, per_l))
    if device_cap is not None:
        nb = min(nb, int(0.25 * device_cap // max(1, per_l)))
    return max(1, min(int(nmat), nb))


def _pole_header_lines(report):
    """The ``key=value`` header lines of an
    :class:`~hwave.solver.bond_channels.RpaPoleReport` (issue #345); empty
    below the pole or without a report."""
    if report is None:
        return []
    return ["{}={}".format(k, v) for k, v in report.text_members().items()]


def _archive_pole_indicators(arch, member, channel, spatial_shape):
    """The static RPA pole indicator of one channel of a bond archive
    (issue #345), from the dressed static susceptibility ``member``
    (``chi_s_w`` / ``chi_c_w``) at the zero bosonic frequency ``nmat // 2``
    and the archived vertex, through the inversion
    :func:`~hwave.solver.bond_channels.pole_indicator_from_dressed`."""
    from hwave.solver import bond_channels as _bc
    W = arch.S_bond if channel == "spin" else arch.C_bond
    chi0 = np.array(member[int(arch.nmat) // 2])
    return _bc.pole_indicator_from_dressed(chi0, W, channel, spatial_shape)


#: what a dynamic bond solve on an archive past the static RPA pole means
_ARCHIVE_POLE_CONSEQUENCE = (
    "The archive's FLEX state and the pairing vertex built from it here rest on that "
    "susceptibility, so the pairing eigenvalue lambda of this run describes no physical "
    "state; it is still reported (eigen_converged keeps its meaning of eigen-solver "
    "convergence).")


def solve_dynamic_bond(input_dict):
    """Bond-resolved dynamic Eliashberg solve from a FLEX bond archive (spec 6).

    The post-processing entry of ``hwave_sc``: reads the enlarged bond
    vertices and the bond-resolved susceptibilities written by a FLEX run with
    ``[mode.param] longitudinal_bond_channels = true`` and
    ``longitudinal_bond_output_full = true``, builds the pairing vertex from
    them (the two archive members consumed ONE AT A TIME), and solves the
    linearized Eliashberg eigenproblem for ONE pairing channel.

    Returns
    -------
    float
        The leading eigenvalue lambda.
    """
    from hwave.solver.eliashberg.static import reject_spin_orbital_mode
    from hwave.solver.eliashberg.bond import _resolve_bond_topology
    from hwave.solver.eliashberg.io import (_read_interaction_files, _resolve_flex_dir, _load_flex_green)
    from hwave.solver import backend as _bk
    from hwave.solver import bond_channels as _bc
    from hwave.solver.eliashberg import bond_dynamic as _eb
    from hwave.solver.eliashberg import dynamic as _ed
    from hwave.solver import flex_bond as _fb

    from hwave.solver.eliashberg.config import canonicalize_shape_keys
    # CellShape / SubShape are case-insensitive keys (#306)
    input_dict = canonicalize_shape_keys(input_dict)
    # publicly callable, so guard the unsupported mode here too (issue #83)
    reject_spin_orbital_mode(input_dict)
    from hwave.solver.eliashberg.input_keys import canonicalize_eliashberg_keys
    input_dict = canonicalize_eliashberg_keys(input_dict)   # any case (#345)
    from hwave.solver.eliashberg.output import check_dynamic_output_names
    check_dynamic_output_names(input_dict)
    mode_param = input_dict["mode"]["param"]
    T = mode_param["T"]
    from hwave.solver.eliashberg.config import _coerce_run_beta
    beta = _coerce_run_beta(T)
    cell = list(mode_param["CellShape"])
    cell = cell + [1] * (3 - len(cell))
    sub = list(mode_param.get("SubShape", cell))
    sub = sub + [1] * (3 - len(sub))
    if sub != [1, 1, 1]:
        raise ValueError(
            "SubShape (sublattice folding) is not supported by the Eliashberg "
            "module: fold the model into the unit cell yourself, or set "
            "SubShape = [1, 1, 1] explicitly.")
    Nx, Ny, Nz = (int(x) for x in cell)
    nvol = Nx * Ny * Nz
    nmat = int(mode_param.get("Nmat", 1024))

    eli_param = input_dict.get("eliashberg", {})
    pairing_type = str(eli_param.get("pairing_type", "singlet")).lower()
    # ONE channel per hwave_sc run: the outputs keep the on-site file names,
    # so a second channel is a second run with its own path_to_output.
    ctl = PairingControls.from_param(eli_param, pairing_types=(pairing_type,))
    from hwave.solver.rpa import rpa_solve_workers
    rpa_solve_workers()     # refuses a malformed HWAVE_RPA_THREADS here
    use_ir = ctl.matsubara_basis == "ir"
    xp, _gpu_active = _bk.get_backend(_ed._gpu_requested(eli_param), logger=logger,
                                      required=_ed._gpu_required_requested(eli_param))

    geom_info, hr, interactions = _read_interaction_files(input_dict)
    norb = int(geom_info["norb"])
    nd = norb * norb
    # the archive carries the topology but not the per-type coefficients, so
    # the notices read the declared interactions (and the off-site bare
    # pairing terms read them too, once they are checked against the archive:
    # _declared_topology_of_archive)
    topo_decl, _, _ = _resolve_bond_topology(interactions, geom_info, norb, None)
    _bc.warn_pairing_approximations(
        topo_decl, "[eliashberg] bond_channels=true (frequency='dynamic')", log=logger)
    del topo_decl

    # --- the archive (validated before any large member is touched) --------
    flex_dir = _resolve_flex_dir(input_dict)
    arch_name = str(eli_param.get("flex_bond_archive", "longitudinal_bond.npz"))
    arch_path = arch_name if os.path.isabs(arch_name) else os.path.join(flex_dir, arch_name)
    arch = load_bond_archive(arch_path, norb=norb, nmat_expected=nmat,
                             cell_shape_expected=(Nx, Ny, Nz), beta_expected=beta,
                             interactions=interactions)
    logger.info("bond pairing: archive %s (B = %d, ND = %d, nmat = %d)",
                arch_path, arch.B, arch.ND, arch.nmat)
    topo_arch = _declared_topology_of_archive(arch, interactions, norb, (Nx, Ny, Nz),
                                              arch_path)

    green = _load_flex_green(input_dict, norb, Nx, Ny, Nz,
                             interactions=interactions)
    if green is None:
        raise ValueError(
            "dynamic bond Eliashberg requires the dressed green.npz of the same "
            "FLEX run (the pair bubble G2 is built from it); none was found in "
            "{}. Check [file.input] path_to_flex_output / [eliashberg] flex_green."
            .format(flex_dir))
    if green.shape[-1] != nmat:
        raise ValueError("green.npz has nmat = {} but this run uses Nmat = {}"
                         .format(green.shape[-1], nmat))

    view = _ArchiveView(arch.delta_r, arch.reverse)
    kx, ky, kz = (np.linspace(0.0, 2.0 * np.pi, n, endpoint=False) for n in (Nx, Ny, Nz))

    # --- IR axes (optional) -------------------------------------------------
    axF = axB = None
    if use_ir:
        from hwave.solver.eliashberg.vertex import _build_interaction_k
        inter_k = _build_interaction_k(kx, ky, kz, interactions, norb)
        axF, axB = _ed._ir_axes_for_run({"ir_tol": ctl.ir_tol, "ir_wmax": ctl.ir_wmax},
                                        beta, hr, inter_k, norb, mu=mode_param.get("mu"),
                                        filling=mode_param.get("filling"))
    nfreq = axF.n_freq if use_ir else nmat
    L_B = axB.L if use_ir else 0

    # --- admission (spec 8) -------------------------------------------------
    host_cap = (ctl.bond_memory_cap_gb * _eb._GIB) if ctl.bond_memory_cap_gb \
        else 0.8 * _eb._host_available_bytes()
    device_cap = host_cap if xp is np else _device_cap(host_cap, "bond pairing admission")
    nb = _frequency_batch(nmat, nvol, arch.ND, host_cap,
                          device_cap=(None if xp is np else device_cap))
    table = _eb.estimate_pair_memory(
        nmat=nmat, ntau=(axF.n_tau if use_ir else 0), nfreq=nfreq, nvol=nvol, norb=norb,
        B=arch.B, num_eigenvalues=ctl.num_eigenvalues, residency="auto", ir=use_ir,
        L_B=L_B, n_channels=1, in_process=False, nb=nb,
        keep_const=ctl.ir_keep_static_chi and use_ir)
    logger.info("bond pairing admission (post-processing, GiB): %s",
                {k: round(v / _eb._GIB, 3) for k, v in table.rows.items()})
    # raises MemoryError with the full table when nothing fits
    residency = table.choose("host" if xp is np else "auto", host_cap, device_cap,
                             shared=(xp is np))

    with _fb.BondDeviceContext(xp, arch.S_bond, arch.C_bond) as dev:
        acc = _eb.PairVertexAccumulator(
            dev, pairing_types=(pairing_type,), nb=nb, nmat=nmat, nvol=nvol, nd=nd,
            spatial_shape=(Nx, Ny, Nz), ir=((axF, axB) if use_ir else None),
            ir_keep_static=ctl.ir_keep_static_chi, workers=ctl.fft_workers)

        pole_indicators = {}

        def stages(a):
            # one archive member resident at a time (spec 6): the IR residual
            # pass replays this and re-reads each member once more
            for channel, name in (("spin", "chi_s_w"), ("charge", "chi_c_w")):
                arr = arch.member(name)
                if channel not in pole_indicators:
                    # issue #345, on the member already read (first pass only)
                    pole_indicators[channel] = _archive_pole_indicators(
                        arch, arr, channel, (Nx, Ny, Nz))
                a.add_channel(channel, _eb.ArrayBlockSource({name: arr}, nd), name)
                del arr

        stages(acc)
        pole = _bc.check_rpa_pole(
            pole_indicators, where="hwave_sc dynamic bond_channels (archive {})".format(arch_path),
            consequence=_ARCHIVE_POLE_CONSEQUENCE, log=logger)
        vertex = acc.finish(ir_fit_tol=ctl.ir_fit_tol, stage_callable=stages)[pairing_type]
        del acc
        V_inst = _eb.instantaneous_vertex(arch.S_bond, arch.C_bond, nd, pairing_type,
                                          (Nx, Ny, Nz), topo=topo_arch)
        g = _ed._ir_compress(green, axF, nmat, "green") if use_ir else green
        G2 = xp.asarray(_ed.calc_g2_dynamic(g, beta))
        del g
        kernel = _eb.BondPairKernel(
            vertex, G2, view, xp=xp, spatial_shape=(Nx, Ny, Nz), norb=norb, beta=beta,
            nfreq=nfreq, V_inst=V_inst, axF=axF, residency=residency, admission=table,
            host_cap=host_cap, device_cap=device_cap, workers=ctl.fft_workers)
        logger.info("bond pairing kernel residency: %s", kernel.residency)
        phi0, seed_vec = _ed.build_seed(ctl.as_eli_param(), pairing_type, norb, kx, ky, kz,
                                        kernel.gap_shape, use_ir, axF, nmat)
        eig_info = {}
        lam, gap_w, eigenvalues_all, eigenvalue_match, note, leakage, \
            sector_weights, sector_selection, eigenvalue_selection = \
            _ed.run_leading_eigenproblem(
                kernel.matvec, kernel.gap_shape, ctl.as_eli_param(), pairing_type, phi0=phi0,
                seed_vec=seed_vec, use_ir=use_ir, axF=axF, nmat=nmat,
                logger_label="bond pairing kernel", parity_leakage_policy="refuse",
                parity_leakage_tol=ctl.resolved_parity_leakage_tol, info_out=eig_info)
        eigen_converged = bool(eig_info["eigen_converged"])
        residency_used = kernel.residency

    # --- outputs (the on-site dynamic file set plus the bond provenance) ----
    out_dir = input_dict["file"]["output"]["path_to_output"]
    os.makedirs(out_dir, exist_ok=True)
    # the measured parity leakage is recorded in BOTH outputs (spec 4.4), so a
    # run accepted under a raised parity_leakage_tol carries its own evidence
    head = ["bond_channels=true", "residency=" + residency_used]
    if leakage is not None:
        head.append("parity_leakage={:.6e}".format(leakage))
    head += _pole_header_lines(pole)
    _ed.write_eigenvalue_file(
        os.path.join(out_dir, eli_param.get("output_eigenvalue", "eigenvalue.dat")),
        lam, eigenvalues_all, eigenvalue_match, note, header_lines=head,
        sector_weights=sector_weights, selection=sector_selection,
        eigenvalue_selection=eigenvalue_selection, eigen_converged=eigen_converged)
    extra = {"bond_channels": True, "bond_delta_r": arch.delta_r, "bond_reverse": arch.reverse,
             "bond_archive": arch_path, "bond_residency": residency_used,
             "gap_bond_projection": _eb.gap_bond_projection(gap_w, view, (Nx, Ny, Nz))}
    if leakage is not None:
        extra["bond_parity_leakage"] = float(leakage)
    extra.update(pole.npz_members())
    extra.update(_ed.seed_branch_meta(eig_info))
    if use_ir:
        extra.update({"matsubara_basis": "ir", "ir_tol": axF.eps, "ir_wmax": axF.wmax,
                      "ir_L": axF.L, "bond_ir_fit_residual_rel": vertex.fit_residual_rel})
    _ed.write_dynamic_outputs(out_dir, gap_w, lam, T, pairing_type, kx, ky, kz, beta,
                              gap_file=eli_param.get("output_gap", "gap.dat"),
                              extra_meta=extra, sector_weights=sector_weights,
                              selection=sector_selection,
                              eigenvalue_selection=eigenvalue_selection,
                              eigen_converged=eigen_converged)
    return lam


# =============================================================================
# Entry 2: in-process at the end of the FLEX solve (spec 7)
# =============================================================================

def _inprocess_axes(solver):
    """The fermionic and bosonic IR axes of an in-process pairing run.

    ``ir_wmax`` defaults to three times the sum of the full bandwidth and the
    largest interaction matrix element, both read from the solve's OWN objects
    (the diagonalised H0 and the momentum-space interaction), so the auto value
    does not depend on files this entry never reads.
    """
    from hwave.solver import backend as _bk
    from hwave.solver.ir_axis import IRAxis
    ctl = solver._pairing_controls
    beta = 1.0 / solver.T
    wmax = ctl.ir_wmax
    if wmax is None:
        ew = _bk.to_host(solver.H0_eigenvalue)
        band = 2.0 * float(np.abs(ew).max())
        inter = solver.ham_info.ham_inter_q
        u = 0.0 if inter is None else float(np.abs(_bk.to_host(inter)).max())
        wmax = 3.0 * (band + u)
        logger.info("bond pairing IR: auto ir_wmax = %.6g", wmax)
    axF = IRAxis(beta=beta, wmax=float(wmax), eps=ctl.ir_tol, statistics="F")
    axB = IRAxis(beta=beta, wmax=float(wmax), eps=ctl.ir_tol, statistics="B")
    return axF, axB


def pairing_preflight(solver):
    """Solve-entry admission (spec 7): refuse BEFORE the first FLEX map when
    even the streaming residency cannot fit next to the FLEX solve's own
    predicted peak.

    The caps are the section-8 caps measured now MINUS what the bond gate has
    already told us it will hold when the pairing step starts
    (``solver._bond_est``). The table is charged the solve's OWN dressing
    batch (``solver._bond_nb``), because the in-process vertex build re-dresses
    ``chibar`` in batches of exactly that size; the post-SCF admission is
    kernel-only (the vertex is built by then) and charges none. Raises
    ``ValueError``; the post-SCF admission re-measures and is a per-channel
    error there, not an exception.

    A DEVICE block store (issue #275, ``longitudinal_bond_store``) does not
    compete with the kernel: it leaves device memory before the kernel's
    admission (:func:`_release_device_store`), and the re-dressing that runs
    while it is resident is charged by the FLEX device admission
    (``pairing_redress`` row), so the kernel rows here are measured against
    the device without the store.
    """
    from hwave.solver import backend as _bk
    from hwave.solver.eliashberg import bond_dynamic as _eb
    ctl = solver._pairing_controls
    nmat, nvol, norb = solver.nmat, solver.lattice.nvol, solver.norb
    B = solver._bond_view.n_channels
    use_ir = ctl.matsubara_basis == "ir"
    axF, axB = _inprocess_axes(solver) if use_ir else (None, None)
    if use_ir:
        # the vertex is fitted on the Nmat grid and the gap written on it: a
        # grid that is refused must be refused before the FLEX solve
        axB.uniform_matrices(nmat, with_constant=True)
        axF.uniform_matrices(nmat)
    table = _eb.estimate_pair_memory(
        nmat=nmat, ntau=(axF.n_tau if use_ir else 0), nfreq=(axF.n_freq if use_ir else nmat),
        nvol=nvol, norb=norb, B=B, num_eigenvalues=ctl.num_eigenvalues, residency="auto",
        ir=use_ir, L_B=(axB.L if use_ir else 0), n_channels=len(ctl.pairing_types),
        in_process=True, nb=solver._bond_nb,
        keep_const=ctl.ir_keep_static_chi and use_ir)
    host_cap_now = (ctl.bond_memory_cap_gb * _eb._GIB) if ctl.bond_memory_cap_gb \
        else 0.8 * _eb._host_available_bytes()
    # estimate_bond_memory's "peak": 1.25 x (persistent + the largest phase)
    flex_host_peak = float(solver._bond_est["peak"])
    host_cap = host_cap_now - flex_host_peak
    device_cap = host_cap
    if getattr(solver, "use_gpu", False):
        available = _bk.device_available_bytes()
        if available is not None:
            device_need = solver._bond_est.get("device_need")
            if device_need is None:
                # the FLEX device admission runs inside the first map, i.e.
                # after this point; say so rather than implying the 0 below is
                # a measurement
                logger.warning(
                    "longitudinal_bond_pairing preflight: the FLEX device peak is unknown at "
                    "solve entry, charged 0; the post-SCF admission re-measures it and reports "
                    "a shortfall as a per-channel error instead of a refusal here")
                device_need = 0.0
            device_cap = 0.9 * float(available) - float(device_need)
    try:
        residency = table.choose("auto", host_cap, device_cap,
                                 shared=not getattr(solver, "use_gpu", False))
    except MemoryError as exc:
        raise ValueError(
            "longitudinal_bond_pairing: the pairing step would not fit after the FLEX solve "
            "({}); set [eliashberg] matsubara_basis = 'ir' or raise bond_memory_cap_gb"
            .format(exc))
    logger.info("bond pairing preflight at solve entry: residency %s would fit (a device-"
                "resident bond block store is released before the kernel); rows (GiB) %s",
                residency, {k: round(v / _eb._GIB, 3) for k, v in table.rows.items()})


def _record_backstop(green_info, etas, phase, exc):
    """Record a failure the per-phase handlers did not see, without erasing a
    more specific message one of them already stored."""
    msg = "{}: {}: {}".format(phase, type(exc).__name__, exc)
    logger.error("longitudinal_bond_pairing failed outside the per-phase handlers (%s): %s",
                 phase, exc)
    for eta in etas:
        key = "pairing_{}_error".format(eta)
        if key not in green_info:
            green_info[key] = msg


def _requested_types(solver):
    ctl = getattr(solver, "_pairing_controls", None)
    return () if ctl is None else tuple(ctl.pairing_types)


def run_inprocess_pairing(solver, store, dev, green_kw, beta, green_info):
    """The in-process pairing step at the end of the FLEX solve (spec 7).

    NON-THROWING: every ``Exception`` and every device out-of-memory type is
    caught per phase and recorded as ``pairing_<type>_error`` in ``green_info``
    (``KeyboardInterrupt`` / ``SystemExit`` propagate), so a failure here never
    reaches ``_solve_phase_b``'s handler and never costs the FLEX results.
    A failure in a stage SHARED by several channels fails all of them with the
    same root cause; the later per-channel stages fail that channel only.
    """
    # the handler's OWN setup runs inside the guard: an import or a device
    # probe that fails here would otherwise propagate and cost the FLEX
    # results. Python evaluates the ``except`` expression at match time, so
    # rebinding ``caught`` inside the try is what makes the device
    # out-of-memory types part of the match once they are known.
    caught = (Exception,)
    try:
        from hwave.solver import backend as _bk
        caught = (Exception,) + tuple(_bk.oom_error_types())
        _run_inprocess_pairing(solver, store, dev, green_kw, beta, green_info)
    except caught as exc:
        # the phase handlers below cover every failure the design foresees;
        # this is the backstop that keeps the promise for the one it does not
        _record_backstop(green_info, _requested_types(solver), "pairing", exc)


def _release_device_store(store, *, last_group, xp):
    """Give the device memory of a DEVICE block store (issue #275) back
    before the pairing kernel's admission.

    The vertex of this group is built (uniform grid: in the store's ``W``
    slot; IR: as host coefficients), so the kernel reads the store only to
    hoist its blocks. With the store resident the kernel's admission would
    measure the device without the store's slots and fall back to the host
    residency, whose matvecs are several times slower. ``chibar`` is
    released when no later pairing group re-dresses it, the remaining slots
    move to host memory -- exactly the state of a host store, so the kernel
    is built as on the host-store path -- and the pool is emptied. chibar is
    released after the last group also when an earlier group already moved
    the store to the host (or the store was a host store), so it is not
    held through the last kernel and its eigensolver."""
    from hwave.solver import backend as _bk
    if getattr(store, "resident", None) is None:
        return                       # not a BondBlockStore (no residency)
    if last_group:
        # also when an earlier group already moved the store to the host:
        # chibar is not read again (release_slot is idempotent)
        store.release_slot("chibar")
    if store.resident != "device":
        return
    moved = store.nbytes
    store.to_host()
    if xp is not np:
        _bk.free_device_pool()
    logger.info("longitudinal_bond_pairing: the bond block store leaves device memory before "
                "the pairing kernel (%s; %.3f GiB moved to host memory)",
                "chibar released" if last_group else "chibar kept for the next channel",
                moved / float(1024 ** 3))


def _run_inprocess_pairing(solver, store, dev, green_kw, beta, green_info):
    from hwave.solver import backend as _bk
    from hwave.solver import bond_channels as _bc
    from hwave.solver.eliashberg import bond_dynamic as _eb
    from hwave.solver.eliashberg import dynamic as _ed
    from hwave.solver.eliashberg.config import _unconverged_advice
    ctl = solver._pairing_controls
    xp = dev.xp
    nmat, nvol, norb = solver.nmat, solver.lattice.nvol, solver.norb
    nd = norb * norb
    _bc.warn_pairing_approximations(solver._bond_topo, "[mode.param] longitudinal_bond_pairing",
                                    log=logger)
    shape = tuple(int(x) for x in solver.lattice.shape)
    Nx, Ny, Nz = shape
    view = solver._bond_view
    use_ir = ctl.matsubara_basis == "ir"
    types = ctl.pairing_types
    label_state = ("last_map_chi / final_green" if solver.scf_converged
                   else "mixed: last-map chi, final green")
    if not solver.scf_converged:
        logger.warning("longitudinal_bond_pairing: the FLEX solve did not converge; the pairing "
                       "eigenvalues are a diagnostic of a mixed state (%s)", label_state)
    oom = tuple(_bk.oom_error_types())
    caught = (Exception,) + oom

    def clock():
        # device work is queued: wait for it, so that a phase's time is its own.
        # The wait can raise the deferred error of that work, so it is called
        # inside the try block of the phase, which reports it. Only a missing
        # stream interface is harmless: the time is then read without waiting
        if xp is not np:
            try:
                stream = xp.cuda.get_current_stream()
            except AttributeError:
                stream = None
            if stream is not None:
                stream.synchronize()
        return time.perf_counter()

    def fail(etas, phase, exc):
        msg = "{}: {}: {}".format(phase, type(exc).__name__, exc)
        logger.error("longitudinal_bond_pairing (%s) failed in phase %s: %s",
                     ",".join(etas), phase, exc)
        for eta in etas:
            green_info["pairing_{}_error".format(eta)] = msg

    try:
        axF, axB = _inprocess_axes(solver) if use_ir else (None, None)
        # the sc.py Green layout, from the SAME array green.npz carries, so the
        # two entries build G2 from bit-identical data (spec 7, test 10.2.3)
        g_host = _bk.to_host(green_kw)[0].reshape(
            nmat, Nx, Ny, Nz, norb, norb).transpose(4, 5, 1, 2, 3, 0).copy()
        if use_ir:
            g_host = _ed._ir_compress(g_host, axF, nmat, "green")
        G2 = xp.asarray(_ed.calc_g2_dynamic(g_host, beta))
        clock()                         # an error of the transfer concerns every channel
        del g_host
        nfreq = axF.n_freq if use_ir else nmat
    except caught as exc:
        fail(types, "setup", exc)
        return

    # IR carries both channels through ONE accumulator (4.5); the uniform grid
    # builds Gamma in the store's W slot, so one channel at a time
    groups = [types] if use_ir else [(eta,) for eta in types]
    for group in groups:
        vertices = None
        try:
            t_start = clock()
            if use_ir:
                # the IR coefficients replace the W slot rather than joining it
                store.release_slot("W")
            acc = _eb.PairVertexAccumulator(
                dev, pairing_types=group, nb=solver._bond_nb, nmat=nmat, nvol=nvol, nd=nd,
                spatial_shape=shape, ir=((axF, axB) if use_ir else None),
                out_store=(None if use_ir else store), out_slot="W",
                ir_keep_static=ctl.ir_keep_static_chi,
                workers=getattr(solver, "fft_workers", 1),
                # issue #223: the store's half grid (the uniform target is
                # its W slot; the IR fit folds the mirrored slices)
                half_grid=bool(getattr(store, "half_grid", False)))

            def stages(a):
                a.add_dressed(store, cond_tol=_bc._BOND_COND_FLOOR,
                              guard_freqs=solver.longitudinal_bond_guard_freqs,
                              guard_exact=solver.longitudinal_bond_guard_exact)

            stages(acc)
            vertices = acc.finish(ir_fit_tol=ctl.ir_fit_tol, stage_callable=stages)
            del acc
            t_vertex = clock()
            _release_device_store(store, last_group=group is groups[-1], xp=xp)
            logger.info("longitudinal_bond_pairing (%s): pairing vertex built in %.2f s",
                        ",".join(group), t_vertex - t_start)
            if xp is not np:
                logger.info("longitudinal_bond_pairing (%s): device memory released in %.2f s",
                            ",".join(group), clock() - t_vertex)
        except caught as exc:
            fail(group, "vertex", exc)
            continue
        for eta in group:
            K = None
            try:
                t_start = clock()
                # the previous channel's device arrays are gone by now; give
                # them back to the driver so this admission measures the
                # truth. On the numpy backend there is no device pool to give
                # back to, and a cupy installed next to a CPU run belongs to
                # somebody else -- do not touch it.
                if xp is not np:
                    _bk.free_device_pool()
                host_cap = (ctl.bond_memory_cap_gb * _eb._GIB) if ctl.bond_memory_cap_gb \
                    else 0.8 * _eb._host_available_bytes()
                device_cap = host_cap if xp is np else _device_cap(
                    host_cap, "longitudinal_bond_pairing ({}) admission".format(eta))
                table = _eb.estimate_pair_memory(
                    nmat=nmat, ntau=(axF.n_tau if use_ir else 0), nfreq=nfreq, nvol=nvol,
                    norb=norb, B=view.n_channels, num_eigenvalues=ctl.num_eigenvalues,
                    residency="auto", ir=use_ir, L_B=(axB.L if use_ir else 0),
                    n_channels=1, in_process=True,
                    keep_const=ctl.ir_keep_static_chi and use_ir)
                V_inst = _eb.instantaneous_vertex(solver._bond_S, solver._bond_C, nd, eta, shape,
                                                  topo=solver._bond_topo)
                K = _eb.BondPairKernel(
                    vertices[eta], G2, view, xp=xp, spatial_shape=shape, norb=norb, beta=beta,
                    nfreq=nfreq, V_inst=V_inst, axF=axF, residency="auto", admission=table,
                    host_cap=host_cap, device_cap=device_cap,
                    workers=getattr(solver, "fft_workers", 1))
                t_kernel = clock()
                logger.info("longitudinal_bond_pairing (%s): kernel residency %s", eta, K.residency)
                logger.info("longitudinal_bond_pairing (%s): kernel prepared in %.2f s", eta,
                            t_kernel - t_start)
                kx, ky, kz = (np.linspace(0.0, 2.0 * np.pi, n, endpoint=False) for n in shape)
                phi0, seed = _ed.build_seed(ctl.as_eli_param(), eta, norb, kx, ky, kz,
                                            K.gap_shape, use_ir, axF, nmat)
                eig_info = {}
                lam, gap_w, evs, match, note, leakage, sector_weights, \
                    sector_selection, eigenvalue_selection = \
                    _ed.run_leading_eigenproblem(
                        K.matvec, K.gap_shape, ctl.as_eli_param(), eta, phi0=phi0,
                        seed_vec=seed, use_ir=use_ir, axF=axF, nmat=nmat,
                        logger_label="bond pairing kernel ({})".format(eta),
                        parity_leakage_policy="refuse",
                        parity_leakage_tol=ctl.resolved_parity_leakage_tol,
                        info_out=eig_info)
                logger.info("longitudinal_bond_pairing (%s): eigenvalue problem solved in %.2f s",
                            eta, clock() - t_kernel)
                eigen_converged = bool(eig_info["eigen_converged"])
                meta = {"bond_channels": True,
                        "bond_delta_r": np.asarray(view.delta_r, dtype=np.int64),
                        "bond_reverse": np.asarray(view.reverse, dtype=np.int64),
                        "bond_residency": K.residency,
                        "scf_converged": bool(solver.scf_converged),
                        "scf_iterations": int(solver.scf_iterations),
                        "state": label_state,
                        "matsubara_basis": ctl.matsubara_basis,
                        "gap_bond_projection": _eb.gap_bond_projection(gap_w, view, shape),
                        # the SAME two npz keys the file entry writes, so a
                        # reader sees one key set from both entries
                        "gap_sector_weights": np.array(
                            [float(sector_weights[label])
                             for label in _ed._SECTOR_LABELS]),
                        "gap_sector_labels": np.array(_ed._SECTOR_LABELS),
                        "sector_selection": str(sector_selection),
                        # False: the power iteration did not converge, the
                        # eigenvalue is NaN and the gap is NOT an eigenvector
                        "eigen_converged": eigen_converged}
                if eigenvalue_selection is not None:
                    meta["eigenvalue_selection"] = str(eigenvalue_selection)
                if leakage is not None:
                    meta["bond_parity_leakage"] = float(leakage)
                meta.update(_ed.seed_branch_meta(eig_info))
                # issue #345: the FLEX final map's static RPA pole check (the
                # vertex is re-dressed from that map's chibar), only past the
                # pole
                pole = getattr(solver, "_bond_pole", None)
                if pole is not None:
                    meta.update(pole.npz_members())
                if use_ir:
                    meta.update({"ir_tol": axF.eps, "ir_wmax": axF.wmax, "ir_L": axF.L,
                                 "bond_ir_fit_residual_rel": vertices[eta].fit_residual_rel})
                green_info["pairing_{}_eigenvalue".format(eta)] = float(lam)
                green_info["pairing_{}_eigenvalues".format(eta)] = \
                    None if evs is None else np.asarray(evs)
                green_info["pairing_{}_eigenvalue_match".format(eta)] = \
                    None if match is None else np.asarray(match)
                green_info["pairing_{}_gap".format(eta)] = gap_w
                green_info["pairing_{}_meta".format(eta)] = meta
                green_info["pairing_{}_note".format(eta)] = note
                green_info["pairing_{}_eigen_converged".format(eta)] = eigen_converged
                if eigen_converged:
                    logger.info("longitudinal_bond_pairing (%s): leading eigenvalue %.8e (%s)",
                                eta, float(lam), label_state)
                elif eig_info["no_channel_state"]:
                    # the solve itself worked: none of its states is the
                    # channel's (the FLEX results are valid, as below)
                    logger.warning(
                        "longitudinal_bond_pairing (%s): no computed state belongs to the "
                        "channel; the eigenvalue is recorded as NaN with eigen_converged = "
                        "false (the FLEX outputs are unaffected). Raise [eliashberg] "
                        "num_eigenvalues, with solver_mode = \"eigenvalue\" (the in-process "
                        "default).", eta)
                else:
                    # the FLEX results are valid and the run's exit status is
                    # not changed; only this channel's eigenvalue is missing
                    logger.warning(
                        "longitudinal_bond_pairing (%s): the eigen-solver did not converge; "
                        "the eigenvalue is recorded as NaN with eigen_converged = false "
                        "(the FLEX outputs are unaffected). %s.", eta,
                        _unconverged_advice(ctl.solver_mode, ctl.eigenvalue_method))
            except caught as exc:
                fail((eta,), "kernel/solver", exc)
            finally:
                # a FAILED channel must not keep its kernel (and the device
                # blocks it hoisted) alive while the next channel calls
                # free_device_pool and measures what is available
                K = None
        del vertices


def _tmp_name(path):
    """``dir/x.npz`` -> ``dir/.x.<pid>-<token>.tmp.npz``.

    Next to its target (so the publishing rename stays inside one filesystem),
    hidden by the leading dot, and UNIQUE per process and per call: a fixed
    ``x.tmp.npz`` collides whenever two runs share an output directory (a
    parameter sweep, a restarted job), and one run's rename can then publish
    the other's half-written file. The ``.npz`` tail is preserved, so numpy's
    savez suffix rule is still satisfied."""
    head, base = os.path.split(path)
    root, ext = os.path.splitext(base)
    token = secrets.token_hex(4)
    return os.path.join(head, ".{}.{}-{}.tmp{}".format(root, os.getpid(), token, ext))


def write_pairing_outputs(solver, info_outputfile, green_info, path_to_output):
    """The three files of every successful pairing channel (spec 7).

    Called from ``save_results`` AFTER every FLEX artifact. Each channel is
    written under temporary names and then renamed in a fixed order (npz, gap,
    eigenvalue); a write failure removes the temporaries and publishes nothing,
    a rename failure leaves what was already renamed and reports the channel as
    PARTIALLY published. Either way the message lands in
    ``pairing_<type>_error`` and the next channel is still attempted -- this
    function never raises.
    """
    try:
        _write_pairing_outputs(solver, info_outputfile, green_info, path_to_output)
    except Exception as exc:
        _record_backstop(green_info, _requested_types(solver), "outputs", exc)


def _rollback_publication(order, names, tmps, done, backups):
    """Undo a partial publication of one channel, best-effort and never raising.

    Restores every target that had a previous file (from its backup), removes
    any target that was freshly published without a previous file, drops the
    temporaries that were not published, and clears any leftover backups.
    Returns the list of targets that could NOT be put back to their previous
    state (empty on a clean rollback)."""
    could_not_restore = []
    for kind, bak in backups.items():
        try:
            os.replace(bak, names[kind])       # bak -> target, consuming bak
        except OSError:
            could_not_restore.append(kind)
    for kind in done:
        if kind not in backups:
            try:
                os.remove(names[kind])
            except OSError:
                could_not_restore.append(kind)
    for kind in order:
        if kind not in done:
            try:
                os.remove(tmps[kind])
            except OSError:
                pass
    for bak in backups.values():
        if os.path.exists(bak):
            try:
                os.remove(bak)
            except OSError:
                pass
    return could_not_restore


def _write_pairing_outputs(solver, info_outputfile, green_info, path_to_output):
    from hwave.solver.eliashberg import dynamic as _ed
    from hwave.solver import flex_bond as _fb
    ctl = solver._pairing_controls
    shape = tuple(int(x) for x in solver.lattice.shape)
    kx, ky, kz = (np.linspace(0.0, 2.0 * np.pi, n, endpoint=False) for n in shape)
    for eta in ctl.pairing_types:
        if "pairing_{}_error".format(eta) in green_info \
                or "pairing_{}_gap".format(eta) not in green_info:
            continue
        # resolved INSIDE the guard: a name or a result this channel is missing
        # is this channel's failure, not the next channel's
        names, tmps = {}, {}
        try:
            for kind in ("eliashberg_bond", "gap_bond", "eigenvalue_bond"):
                key = "{}_{}".format(kind, eta)
                fn = str(info_outputfile.get(key, _fb._DEFAULT_FILES[key]))
                if kind == "eliashberg_bond" and not fn.endswith(".npz"):
                    fn += ".npz"
                names[kind] = os.path.join(str(path_to_output), fn)
                tmps[kind] = _tmp_name(os.path.abspath(names[kind]))
            for kind in names:
                # a configured name may carry a subdirectory; the temporary
                # lives next to its target, so both need that directory
                os.makedirs(os.path.dirname(tmps[kind]), exist_ok=True)
            meta = green_info["pairing_{}_meta".format(eta)]
            extra = dict(meta)
            evs = green_info.get("pairing_{}_eigenvalues".format(eta))
            if evs is not None:
                extra["eigenvalues_all"] = evs
            _ed.write_dynamic_outputs(
                str(path_to_output), green_info["pairing_{}_gap".format(eta)],
                green_info["pairing_{}_eigenvalue".format(eta)], solver.T, eta,
                kx, ky, kz, 1.0 / solver.T,
                # the ABSOLUTE temporaries: os.path.join(output_dir, abs_path)
                # is abs_path, so a configured name with a subdirectory (or an
                # absolute one) lands where it was asked for and not next to
                # path_to_output under its basename
                gap_file=tmps["gap_bond"], npz_file=tmps["eliashberg_bond"],
                extra_meta=extra)
            _ed.write_eigenvalue_file(
                tmps["eigenvalue_bond"], green_info["pairing_{}_eigenvalue".format(eta)],
                evs, green_info.get("pairing_{}_eigenvalue_match".format(eta)),
                green_info.get("pairing_{}_note".format(eta)),
                header_lines=(
                    ["bond_channels=true",
                     "scf_converged={}".format(str(meta["scf_converged"]).lower()),
                     "state={}".format(meta["state"]),
                     "residency={}".format(meta["bond_residency"])]
                    + (["parity_leakage={:.6e}".format(meta["bond_parity_leakage"])]
                       if "bond_parity_leakage" in meta else [])
                    + _pole_header_lines(getattr(solver, "_bond_pole", None))),
                # the weights travelled here inside meta (they are npz keys);
                # rebuild the dict the header writer takes
                sector_weights=(
                    {str(k): float(v) for k, v in zip(meta["gap_sector_labels"],
                                                      meta["gap_sector_weights"])}
                    if "gap_sector_weights" in meta else None),
                selection=meta.get("sector_selection"),
                eigenvalue_selection=meta.get("eigenvalue_selection"),
                eigen_converged=meta.get("eigen_converged"))
        except Exception as exc:
            for t in tmps.values():
                try:
                    os.remove(t)
                except OSError:
                    pass
            green_info["pairing_{}_error".format(eta)] = \
                "outputs: {}: {}".format(type(exc).__name__, exc)
            logger.error("longitudinal_bond_pairing (%s): writing the outputs failed: %s",
                         eta, exc)
            continue
        # transactional publication: move every pre-existing target aside to a
        # unique backup, replace each temp into its target, and on ANY failure
        # roll the whole channel back so the run never sees a mix of new and
        # old files (all-or-nothing).
        order = ("eliashberg_bond", "gap_bond", "eigenvalue_bond")
        done = []
        backups = {}
        try:
            for kind in order:
                if os.path.exists(names[kind]):
                    bak = "{}.bak-{}-{}".format(names[kind], os.getpid(),
                                                secrets.token_hex(4))
                    os.replace(names[kind], bak)
                    backups[kind] = bak
            for kind in order:
                os.replace(tmps[kind], names[kind])
                done.append(kind)
        except OSError as exc:
            could_not_restore = _rollback_publication(order, names, tmps, done, backups)
            if could_not_restore:
                green_info["pairing_{}_error".format(eta)] = \
                    "outputs: partially published, could not restore {}: {}".format(
                        could_not_restore, exc)
                logger.error("longitudinal_bond_pairing (%s): PARTIALLY published; rollback could "
                             "not restore %s: %s", eta, could_not_restore, exc)
            else:
                green_info["pairing_{}_error".format(eta)] = \
                    "outputs: publication failed, previous outputs restored: {}: {}".format(
                        type(exc).__name__, exc)
                logger.error("longitudinal_bond_pairing (%s): publication failed, previous "
                             "outputs restored: %s", eta, exc)
            continue
        for bak in backups.values():
            try:
                os.remove(bak)
            except OSError:
                pass
        logger.info("save_results: pairing (%s) outputs %s", eta, ", ".join(names.values()))
