"""FLEX-side Hartree-Fock adapter (GitHub issue #181, Tier 3 Phase B; spec
docs/superpowers/specs/2026-09-06-flex-bond-sigma-phase-b-181-design.md,
section 2.2).

The spin-free FLEX density ``rho_ab(r)`` (one spin block, per spin) is
embedded paramagnetically into UHFk's spin-major layout and passed through
the shared kernel (:mod:`hwave.solver.hartree_fock`); the up block of the
result is the static Hartree-Fock self-energy ``Sigma_HF(k)``. Every
accepted interaction entry reaches the kernel (the table builder's
``discarded`` report is turned into a refusal here); a contraction may be
symmetry-zero (PairLift, D12).
"""
import numpy as np

from . import fold as _fold
from . import hartree_fock as _hf
from . import spin_orbital as _so


def build_flex_hf_tables(param_ham, norb, shape):
    """The shared interaction tables for the FLEX HF map. Refuses
    (``ValueError``) when the per-type semantics would drop a declared
    entry, naming the first one, so that D4's "every accepted term" holds."""
    tabs = _hf.build_interaction_tables(param_ham, norb, shape)
    if tabs.discarded:
        t, irvec, orbvec, v = tabs.discarded[0]
        raise ValueError(
            "flex_hartree_fock: the '{}' entry at irvec={}, orbvec={} (value "
            "{!r}) has no Hartree-Fock representation in this solver ({} "
            "entries must be on-site and orbital-diagonal) and would be "
            "silently dropped; remove or correct the declaration ({} "
            "such entries).".format(t, irvec, orbvec, v, t, len(tabs.discarded)))
    return tabs


def hf_map(rho_r, tables, shape, norb, *, block_tol=1e-12, herm_tol=1e-10):
    """``Sigma_HF(k)`` `(nvol, norb, norb)` from the per-spin real-space
    density ``rho_r`` `(nvol, norb, norb)` (spec 2.2): paramagnetic
    embedding ``rho_so[:, s, a, t, b] = delta_st rho_ab``, the kernel with
    the Fock term, then the spin-block checks (up == down, spin-off-
    diagonal zero, both to ``block_tol`` relative -- a violation is a bug
    and is refused) and the k-space Hermiticity check (``herm_tol``).
    Returns an OWNING copy."""
    rho_r = np.asarray(rho_r)
    nvol = rho_r.shape[0]
    rho_so = np.zeros((nvol, 2, norb, 2, norb), dtype=np.complex128)
    rho_so[:, 0, :, 0, :] = rho_r
    rho_so[:, 1, :, 1, :] = rho_r
    out = np.zeros((nvol, 2 * norb, 2 * norb), dtype=np.complex128)
    _hf.accumulate_hf(out, rho_so, tables.inter_table, tables.spin_table,
                      tuple(shape), include_fock=True)
    if not np.all(np.isfinite(out)):
        raise _hf.NonFiniteError("hf_map: non-finite Hartree-Fock term")
    o = out.reshape(nvol, 2, norb, 2, norb)
    scale = max(1.0, float(np.max(np.abs(o))))
    d_blocks = float(np.max(np.abs(o[:, 0, :, 0, :] - o[:, 1, :, 1, :])))
    d_off = float(max(np.max(np.abs(o[:, 0, :, 1, :])), np.max(np.abs(o[:, 1, :, 0, :]))))
    if d_blocks > block_tol * scale or d_off > block_tol * scale:
        raise ValueError(
            "hf_map: the paramagnetic embedding produced unequal spin blocks "
            "({:.3e}) or a spin-off-diagonal term ({:.3e}); this is a "
            "kernel/embedding defect, not a physical signal".format(d_blocks, d_off))
    sigma = np.array(o[:, 0, :, 0, :], copy=True)
    ok, err = _hf.is_hermitian_batch(sigma, herm_tol)
    if not ok:
        raise ValueError(
            "hf_map: Sigma_HF(k) is not Hermitian (relative deviation {:.3e}); "
            "the density matrix violates rho_ab(r) = conj(rho_ba(-r))".format(err))
    return sigma


def hf_map_spin_orbital(rho_r, tables, shape, norb, *, herm_tol=1e-10):
    """``Sigma_HF(k)`` `(nvol, 2 norb, 2 norb)` of the spin-orbital FLEX
    (#83) from the full spin-orbital density ``rho_r`` `(nvol, 2 norb,
    2 norb)` in the spin-block order ``s * norb + a`` of
    :mod:`hwave.solver.spin_orbital`: no embedding, the density IS the
    kernel's ``(nvol, 2, norb, 2, norb)`` layout (the frame UHFk's
    spin-orbital mode runs the same kernel in), and the result comes back
    in that order. The Fock term is included and the k-space Hermiticity
    check (``herm_tol``) applies. Returns an OWNING copy."""
    rho_r = np.asarray(rho_r)
    nvol = rho_r.shape[0]
    if rho_r.shape[1:] != (2 * norb, 2 * norb):
        raise ValueError("hf_map_spin_orbital: expected a (nvol, {0}, {0}) density, got {1}"
                         .format(2 * norb, rho_r.shape))
    rho_so = np.ascontiguousarray(rho_r, dtype=np.complex128).reshape(nvol, 2, norb, 2, norb)
    out = np.zeros((nvol, 2 * norb, 2 * norb), dtype=np.complex128)
    _hf.accumulate_hf(out, rho_so, tables.inter_table, tables.spin_table,
                      tuple(shape), include_fock=True)
    if not np.all(np.isfinite(out)):
        raise _hf.NonFiniteError("hf_map_spin_orbital: non-finite Hartree-Fock term")
    ok, err = _hf.is_hermitian_batch(out, herm_tol)
    if not ok:
        raise ValueError(
            "hf_map_spin_orbital: Sigma_HF(k) is not Hermitian (relative deviation "
            "{:.3e}); the density matrix violates rho_ab(r) = conj(rho_ba(-r))".format(err))
    return out


# =============================================================================
# Self-energy seeds (spec section 2.3)
# =============================================================================

from dataclasses import dataclass as _dataclass
from typing import Optional as _Optional

from . import hf_double_counting as _dc


@_dataclass(frozen=True)
class SigmaSeedEnvelope:
    """An UNVALIDATED self-energy seed as loaded from a ``sigma.npz``:
    every required member materialised and read-only, the convention
    marker (``"split"``, ``"total"`` or ``None`` for a legacy file), the
    IR metadata (``None`` for uniform files) and the file name for
    diagnostics. Semantic validation happens in ``solve`` at refusal
    precedence step 5 (:func:`validate_split_seed`)."""
    sigma: np.ndarray
    sigma_static: object
    sigma_fluct: object
    marker: object
    ir_meta: object
    file_name: str
    # #181 follow-up: the flex_second_order kernel this seed was computed
    # with ("local", or "takimoto", retired by issue #253 but still accepted
    # in a seed) and the version of that provenance block, or None when the
    # archive predates 2.1 or was written by the reduced scheme (which never
    # stamps either). Kept LAST with defaults so every
    # existing positional-adjacent keyword construction of this dataclass
    # stays valid. Both are the RAW arrays as found in the file -- not
    # flattened to an element and not converted: the general path is the one
    # that decides what is a readable value (FLEX.read_init), and it must be
    # able to refuse a member that is not a single canonical one.
    second_order: object = None
    second_order_schema: object = None
    # the double-counting reference ``sigma_static`` is measured from, or
    # None when the file records none
    hf_dc: _Optional[_dc.DoubleCounting] = None


def _readonly(a):
    a = np.array(a, dtype=np.complex128, copy=True)
    a.flags.writeable = False
    return a


def make_seed_envelope(data, file_name, sigma, ir_meta):
    """Build the envelope from an opened npz ``data`` (its ``sigma`` and
    ``ir_meta`` already extracted by the caller). A malformed
    double-counting record, or one without a ``sigma_static``, is refused."""
    marker = None
    if "sigma_convention" in data.files:
        marker = str(np.asarray(data["sigma_convention"]).ravel()[0])
    st = _readonly(data["sigma_static"]) if "sigma_static" in data.files else None
    fl = _readonly(data["sigma_fluct"]) if "sigma_fluct" in data.files else None
    if st is None:
        _dc.refuse_record_without_static(data, file_name)
        record = None
    else:
        record = _dc.read_record(data, file_name, st.shape)
    so = (np.asarray(data["flex_second_order"])
          if "flex_second_order" in data.files else None)
    schema = (np.asarray(data["flex_second_order_schema"])
              if "flex_second_order_schema" in data.files else None)
    return SigmaSeedEnvelope(sigma=_readonly(sigma), sigma_static=st, sigma_fluct=fl,
                             marker=marker, ir_meta=ir_meta, file_name=str(file_name),
                             second_order=so, second_order_schema=schema, hf_dc=record)


def split_tail_diagnostic(fluct, nmat):
    """D11 tail check of a split seed: on the outer 25 % of the positive
    Matsubara window, the pair-even part ``e(n) = [s(n) + s(-n)]/2`` (zero for a
    pure ``1/iw`` tail, constant for a frequency-independent remainder) is
    compared with the pair-odd part ``o(n)``. Returns ``(r, e_max)`` with
    ``r = max_n |e(n)| / max(max_n |o(n)|, 1e-300)``, or ``None`` when
    ``nmat < 32`` (no window)."""
    nmat = int(nmat)
    if nmat < 32:
        return None
    f = np.asarray(fluct)
    n_outer = max(nmat // 8, 1)
    hi = np.arange(nmat - n_outer, nmat)
    lo = nmat - 1 - hi
    e = 0.5 * (f[:, hi] + f[:, lo])
    o = 0.5 * (f[:, hi] - f[:, lo])
    e_max = float(np.max(np.abs(e))) if e.size else 0.0
    o_max = float(np.max(np.abs(o))) if o.size else 0.0
    return e_max / max(o_max, 1e-300), e_max


def validate_split_seed(env, expected_shape, *, sum_tol=1e-12, herm_tol=1e-10):
    """Semantic validation of a ``"split"`` seed (spec 2.3): marker, exact
    shapes, finiteness, singleton frequency axis of ``sigma_static``, the
    sum identity, Hermiticity of ``sigma_static``. Returns the components
    EXACTLY as stored (copies)."""
    f = env.file_name
    if env.marker != "split":
        raise ValueError(
            "sigma_init '{}': sigma_convention must be \"split\" for a run with "
            "flex_hartree_fock=true (got {!r}); convert a total archive with "
            "hwave_sigma_split".format(f, env.marker))
    if env.sigma_static is None or env.sigma_fluct is None:
        raise ValueError("sigma_init '{}': a split archive needs sigma_static and sigma_fluct".format(f))
    expected = tuple(int(x) for x in expected_shape)
    nb, nmat, nvol, n1, n2 = expected
    if tuple(env.sigma.shape) != expected:
        raise ValueError("sigma_init '{}': sigma shape {} != expected {}".format(f, env.sigma.shape, expected))
    if tuple(env.sigma_fluct.shape) != expected:
        raise ValueError("sigma_init '{}': sigma_fluct shape {} != expected {}".format(f, env.sigma_fluct.shape, expected))
    if tuple(env.sigma_static.shape) != (nb, 1, nvol, n1, n2):
        raise ValueError(
            "sigma_init '{}': sigma_static shape {} != {} (it must be frequency independent, "
            "singleton frequency axis)".format(f, env.sigma_static.shape, (nb, 1, nvol, n1, n2)))
    for name, a in (("sigma", env.sigma), ("sigma_static", env.sigma_static), ("sigma_fluct", env.sigma_fluct)):
        if not np.all(np.isfinite(a)):
            raise ValueError("sigma_init '{}': {} has non-finite entries".format(f, name))
    scale = max(1.0, float(np.max(np.abs(env.sigma))))
    dev = float(np.max(np.abs(env.sigma - (env.sigma_static + env.sigma_fluct))))
    if dev > sum_tol * scale:
        raise ValueError(
            "sigma_init '{}': sigma != sigma_static + sigma_fluct (max deviation {:.3e})".format(f, dev))
    ok, err = _hf.is_hermitian_batch(env.sigma_static[:, 0], herm_tol)
    if not ok:
        raise ValueError("sigma_init '{}': sigma_static is not Hermitian (relative deviation {:.3e})".format(f, err))
    return (np.array(env.sigma_static, copy=True), np.array(env.sigma_fluct, copy=True))


# =============================================================================
# hwave_sigma_split converter (spec 2.3)
# =============================================================================

_SPLIT_FIELDS = ("sigma_convention", "sigma_static", "sigma_fluct")
_STATIC_META = ("cell_shape", "momentum_convention", "wavevector_unit", "wavevector_index")


def _spin_reduce(h, norb, label):
    """(nvol, 2 norb, 2 norb) spin-major -> (nvol, norb, norb); refuses a
    spin-mixing or unequal-block matrix (Phase B is spin-free)."""
    nvol = h.shape[0]
    h5 = h.reshape(nvol, 2, norb, 2, norb)
    scale = max(1.0, float(np.max(np.abs(h5))))
    off = max(float(np.max(np.abs(h5[:, 0, :, 1, :]))), float(np.max(np.abs(h5[:, 1, :, 0, :]))))
    diff = float(np.max(np.abs(h5[:, 0, :, 0, :] - h5[:, 1, :, 1, :])))
    if off > 1e-12 * scale or diff > 1e-12 * scale:
        raise ValueError("{}: the spin-major matrix is spin-mixing ({:.3e}) or has unequal spin "
                         "blocks ({:.3e}); a Phase B seed must be spin-free".format(label, off, diff))
    return np.ascontiguousarray(h5[:, 0, :, 0, :])


def _bare_transfer_k(transfer_file, cell_shape, norb):
    """H0_bare(k) from a Transfer input (Wannier90-style text or the .npz
    form) exactly as the k-space reader assembles it (e^{+ikR}, C-order
    momentum layout), (nvol, norb, norb)."""
    nx, ny, nz = (int(x) for x in cell_shape)
    nvol = nx * ny * nz
    if str(transfer_file).endswith(".npz"):
        data = np.load(transfer_file)
        if "Transfer" not in data:
            raise ValueError("--bare-transfer {}: the archive carries no 'Transfer' member"
                             .format(transfer_file))
        tab_r = np.asarray(data["Transfer"], dtype=np.complex128)
        if tab_r.shape not in ((nvol, norb, norb), (nx, ny, nz, norb, norb)):
            raise ValueError("--bare-transfer {}: Transfer shape {} does not match cell {} and "
                             "norb {}".format(transfer_file, tab_r.shape, list(cell_shape), norb))
        tab_r = tab_r.reshape(nx, ny, nz, norb, norb)
    else:
        from hwave.qlmsio.wan90 import read_w90
        table = read_w90(str(transfer_file))
        from hwave.solver.declarations import validate_finite_one_body
        validate_finite_one_body("Transfer", table, source=str(transfer_file))
        tab_r = np.zeros((nx, ny, nz, norb, norb), dtype=np.complex128)
        for (irvec, orbvec), v in table.items():
            if orbvec[0] < norb and orbvec[1] < norb:
                tab_r[(*irvec, *orbvec)] += v
            else:
                raise ValueError("--bare-transfer {}: orbital index {} exceeds norb {} of the "
                                 "total archive (a spin-dependent Transfer file is not a bare "
                                 "one-body transfer)".format(transfer_file, orbvec, norb))
    if not np.all(np.isfinite(tab_r)):
        raise ValueError("--bare-transfer {}: the Transfer table holds a non-finite "
                         "(nan or inf) coefficient".format(transfer_file))
    return (np.fft.ifftn(tab_r, axes=(0, 1, 2)) * nvol).reshape(nvol, norb, norb)


def _check_trans_mod_sublattice(data, tab_r, trans_mod_file, cell_shape, log):
    """Refuse the original-lattice ``trans_mod`` of a UHFk sublattice run
    that breaks the translation symmetry of the original lattice (#294).
    Returns it in spin-major order."""
    markers = [k for k in _fold.UHFK_LATTICE_MARKERS if k in data]
    if "trans_mod_sublattice" not in data and not markers:
        return tab_r
    label = "--uhfk-trans-mod {}".format(trans_mod_file)
    if "trans_mod_sublattice" not in data:
        raise ValueError("{}: missing UHFk member trans_mod_sublattice".format(label))
    full = np.asarray(data["trans_mod_sublattice"], dtype=np.complex128)
    if markers:
        sub, so = _fold.read_uhfk_lattice(data, cellshape=cell_shape, label=label)
        found = [sub]
    else:
        for name, array in (("trans_mod_sublattice", full), ("trans_mod", tab_r)):
            if not np.all(np.isfinite(array)):
                raise ValueError("{}: {} has non-finite elements".format(label, name))
        # Such a file is read in spin-major order, as without a sublattice.
        so = False
        found = _fold.legacy_source_subshapes(
            tab_r, full, cellshape=cell_shape, nd=tab_r.shape[-1], so=so, layouts=(True,),
            member="trans_mod_sublattice", label=label)
        sub = found[0]
        log.warning("%s: no UHFk lattice metadata. The arrays fit SubShape = %s without "
                    "spin-orbital mode.", label, ", ".join(str(list(b)) for b in found))
    subvol = int(np.prod(sub))
    nd = tab_r.shape[-1]
    expected = (tab_r.shape[0] // subvol, nd * subvol, nd * subvol)
    if full.shape != expected:
        raise ValueError("{}: trans_mod_sublattice shape {} does not match expected {}".format(
            label, full.shape, expected))
    ns = 1 if so else 2
    _fold.check_primitive_view(
        tab_r, full, cellshape=cell_shape, subshape=sub,
        norb_orig=nd // ns, ns=ns, hamiltonian=True, label=label, log=log,
        remedy="The Hartree-Fock FLEX has no sublattice (UHFk SubShape {}): it can use only "
               "a mean field with the translation symmetry of the original lattice.".format(
                   " or ".join(str(list(b)) for b in found)))
    return _so.interleaved_to_spinblock(tab_r, nd // 2) if so else tab_r


def _static_from_uhfk_trans_mod(trans_mod_file, transfer_file, cell_shape, norb, log):
    """Delta H = H_mod(k) - H0_bare(k) from a native UHFk ``trans_mod``
    archive (real-space ``(nvol, 2 norb, 2 norb)``, spin-major unless its
    lattice metadata records the spin-orbital mode), with the solver's own Fourier convention
    (``RPA._read_trans_mod``)."""
    data = np.load(trans_mod_file)
    if "trans_mod" not in data:
        raise ValueError("--uhfk-trans-mod {}: no 'trans_mod' member".format(trans_mod_file))
    tab_r = np.asarray(data["trans_mod"], dtype=np.complex128)
    nx, ny, nz = (int(x) for x in cell_shape)
    nvol = nx * ny * nz
    nd = 2 * norb
    if tab_r.shape != (nvol, nd, nd):
        raise ValueError("--uhfk-trans-mod {}: trans_mod shape {} does not match (nvol, 2 norb, "
                         "2 norb) = {} of the total archive (a sublattice run must be converted "
                         "on its deflated cell)".format(trans_mod_file, tab_r.shape, (nvol, nd, nd)))
    tab_r = _check_trans_mod_sublattice(data, tab_r, trans_mod_file, (nx, ny, nz), log)
    h_mod = (np.fft.ifftn(tab_r.reshape(nx, ny, nz, nd, nd), axes=(0, 1, 2)) * nvol
             ).reshape(nvol, nd, nd)
    h_mod = _spin_reduce(h_mod, norb, "--uhfk-trans-mod")
    h0 = _bare_transfer_k(transfer_file, cell_shape, norb)
    return (h_mod - h0)[None, None]


def _static_from_file(static_file, total, norb, nvol, spin_major, log):
    """``(static (1, 1, nvol, norb, norb), record)`` of a ``--static`` file:
    ``record`` is the double-counting reference the file's ``sigma_static``
    is measured from, or ``None``."""
    data = np.load(static_file)
    label = "--static {}".format(static_file)
    if "sigma_static" not in data:
        _dc.refuse_record_without_static(data, label)
    if "sigma_static" in data:
        st = np.asarray(data["sigma_static"])
    elif "sigma" in data:
        log.info("--static {}: no 'sigma_static' member; using 'sigma' as the static correction"
                 .format(static_file))
        st = np.asarray(data["sigma"])
    else:
        raise ValueError("--static {}: neither 'sigma_static' nor 'sigma' is present".format(static_file))
    for key in _STATIC_META:
        if key not in data or key not in total:
            raise ValueError("--static {}: the mandatory metadata member '{}' must be present in "
                             "both the static and the total archive".format(static_file, key))
        a, b = data[key], total[key]
        same = (str(a) == str(b)) if key == "momentum_convention" else (
            np.asarray(a).shape == np.asarray(b).shape and np.array_equal(np.asarray(a), np.asarray(b)))
        if not same:
            raise ValueError("--static {}: metadata '{}' differs from the total archive ({!r} vs "
                             "{!r})".format(static_file, key, a, b))
    if spin_major:
        if st.shape != (nvol, 2 * norb, 2 * norb):
            raise ValueError("--static --uhfk-spin-major: expected shape {} , got {}".format(
                (nvol, 2 * norb, 2 * norb), st.shape))
        st = _spin_reduce(np.asarray(st, dtype=np.complex128), norb, "--static")[None, None]
    elif st.ndim == 4:
        if st.shape != (1, nvol, norb, norb):
            raise ValueError("--static: rank-4 sigma_static must be (1, nvol, norb, norb) = {}, got {}"
                             .format((1, nvol, norb, norb), st.shape))
        st = st[:, None]
    elif st.shape != (1, 1, nvol, norb, norb):
        raise ValueError("--static: sigma_static must be (1, 1, nvol, norb, norb) = {} (or rank 4 "
                         "without the frequency axis), got {}".format((1, 1, nvol, norb, norb), st.shape))
    return (np.array(st, dtype=np.complex128, copy=True),
            _dc.read_record(data, label, (1, 1, nvol, norb, norb)))


#: Default refusal threshold of :func:`sigma_split_convert` for the relative
#: deviation ``max |Sigma(k, i w) - Sigma(k, -i w)^dag| / max |Sigma|`` of the
#: total archive (issue #281). A converged run carries round-off (~1e-14). A
#: run without the solver's Hermitian projection, cold-started past the bare
#: Stoner instability, can leave a slowly decaying remnant (~1e-5 was
#: reported), which symmetrizing removes -- or it can have converged to a
#: symmetry-broken, non-causal branch (relative deviation O(0.1)), which is
#: not the self-energy of the Hermitian problem at all. Symmetrizing such an
#: archive would hide that, so a deviation above 1e-3 is refused; the run
#: has to be repeated with the projection on.
SIGMA_SPLIT_ASYMMETRY_TOL = 1.0e-3


def check_frequency_reversal(members, nfreq, label, log=None):
    """Refuse an archive whose frequency axis is not reversal-symmetric, so
    that reversing axis 1 is ``i w -> -i w`` (issue #281).

    IR-native data is recognised by the canonical discriminator
    :func:`hwave.solver.ir_axis.is_ir_native` (which already refuses an
    incomplete set of sparse-node markers); it must carry fermionic nodes
    with ``ir_freq_n == -ir_freq_n[::-1]``, ``nfreq`` of them, and no
    uniform-grid ``freq_index`` beside them. A uniform archive needs the
    full centred grid ``freq_index == arange(nfreq)`` (what every FLEX
    archive records). An archive with neither (a hand-made one) is taken
    to be on the full centred uniform grid, and that assumption is logged."""
    from hwave.solver.ir_axis import is_ir_native, ir_native_meta
    try:
        native = is_ir_native(members)
    except ValueError as exc:
        raise ValueError("{}: {}".format(label, exc)) from None
    if native:
        if "freq_index" in members:
            raise ValueError(
                "{}: the archive carries both IR-native node metadata and a uniform-grid "
                "freq_index; its frequency axis is ambiguous".format(label))
        try:
            meta = ir_native_meta(members)
        except (ValueError, KeyError) as exc:
            raise ValueError("{}: inconsistent IR-native metadata ({})".format(label, exc)) from None
        if meta["statistics"] != "F":
            raise ValueError("{}: a self-energy needs fermionic IR nodes, the archive records "
                             "ir_statistics={!r}".format(label, meta["statistics"]))
        n = meta["freq_n"]
        if n.size != nfreq or not np.array_equal(n, -n[::-1]):
            raise ValueError(
                "{}: the IR node set ir_freq_n ({} nodes) is not reversal-symmetric for the {} "
                "frequencies of sigma; Sigma(k, -i w) cannot be formed by reversing the "
                "frequency axis".format(label, n.size, nfreq))
        return "ir"
    if "freq_index" in members:
        fi = np.asarray(members["freq_index"]).ravel()
        if not np.array_equal(fi, np.arange(nfreq)):
            raise ValueError(
                "{}: freq_index is not the full centred grid arange({}) (got {} entries); "
                "Sigma(k, -i w) cannot be formed by reversing the frequency axis".format(
                    label, nfreq, fi.size))
        return "uniform"
    if log is not None:
        log.info("%s: no frequency metadata (freq_index / ir_freq_n); the frequency axis is "
                 "taken to be the full centred uniform grid", label)
    return "assumed-uniform"


def sigma_hermitian_check(path, logger=None):
    """``{"asymmetry", "shape", "grid"}`` of the ``sigma`` member of an
    archive (total or split form): the relative deviation
    ``max |Sigma(k, i w) - Sigma(k, -i w)^dag| / max |Sigma|`` (issue #281).
    Used by ``hwave_sigma_split --check`` to audit existing archives."""
    import logging
    log = logger or logging.getLogger(__name__)
    with np.load(path) as npz:
        members = {k: npz[k] for k in npz.files}
    if "sigma" not in members:
        raise ValueError("'{}' has no 'sigma' member".format(path))
    sigma = np.asarray(members["sigma"], dtype=np.complex128)
    if sigma.ndim != 5 or sigma.shape[-1] != sigma.shape[-2]:
        raise ValueError("'{}': sigma must be rank 5 (nblock, nfreq, nvol, n, n), got {}".format(
            path, sigma.shape))
    if not np.all(np.isfinite(sigma)):
        raise ValueError("'{}': sigma is not finite".format(path))
    grid = check_frequency_reversal(members, sigma.shape[1], "'{}'".format(path), log)
    from hwave.solver.flex_mixing import frequency_hermitian_deviation
    return dict(asymmetry=frequency_hermitian_deviation(sigma)[1], shape=sigma.shape, grid=grid)


def sigma_split_convert(total_path, out_path, *, static_path=None, zero_static=False,
                        uhfk_trans_mod=None, bare_transfer=None, uhfk_spin_major=False,
                        force=False, logger=None, asymmetry_tol=SIGMA_SPLIT_ASYMMETRY_TOL):
    """Write a ``"split"`` self-energy archive from a total-form one (spec
    2.3). Exactly one static source: ``static_path`` (the static.npz
    contract), ``zero_static`` or ``uhfk_trans_mod`` + ``bare_transfer``.

    The total self-energy is first symmetrized to
    ``(Sigma(k, i w) + Sigma(k, -i w)^dag) / 2`` (issue #281), the relation
    every self-energy of a Hermitian problem satisfies and the equal-time
    density guard of a ``flex_hartree_fock`` run checks; the relative
    deviation removed is logged and returned as ``asymmetry``. A deviation
    above ``asymmetry_tol`` is refused.

    An IR-native total archive (sparse-ir nodes, no ``freq_index``) is split
    node by node; its IR metadata is carried into the output, which a
    ``flex_hartree_fock`` run on the IR basis accepts as a seed (#400).

    The double-counting record of a ``static_path`` archive is copied with
    its ``sigma_static``; one in the total archive is refused.

    Returns a summary dict; raises ``ValueError`` / ``FileExistsError`` on
    any refusal (nothing is written then)."""
    import logging
    import os
    log = logger or logging.getLogger(__name__)
    n_src = int(static_path is not None) + int(zero_static) + int(uhfk_trans_mod is not None)
    if n_src != 1:
        raise ValueError("exactly one static source is required (--static, --zero-static or "
                         "--uhfk-trans-mod)")
    if (uhfk_trans_mod is not None) != (bare_transfer is not None):
        raise ValueError("--bare-transfer is required with --uhfk-trans-mod and accepted only with it")
    if uhfk_spin_major and static_path is None:
        raise ValueError("--uhfk-spin-major applies to --static only")
    out_path = str(out_path)
    if not out_path.endswith(".npz"):
        out_path += ".npz"          # numpy.savez appends it; check and report the real name
    if os.path.exists(out_path) and not force:
        raise FileExistsError("output '{}' exists; pass --force to overwrite".format(out_path))
    with np.load(total_path) as total_npz:
        total = {k: total_npz[k] for k in total_npz.files}       # materialised; handle closed
    marker = str(total["sigma_convention"]) if "sigma_convention" in total else None
    if marker not in (None, "total"):
        raise ValueError("'{}' carries sigma_convention={!r}; only a total-form archive (no "
                         "marker or \"total\") can be converted".format(total_path, marker))
    for name in _dc.RECORD_MEMBERS:
        if name in total:
            raise ValueError("'{}': a total-form archive cannot carry a double-counting record "
                             "(member {})".format(total_path, name))
    if "sigma" not in total:
        raise ValueError("'{}' has no 'sigma' member".format(total_path))
    sigma = np.asarray(total["sigma"], dtype=np.complex128)
    if sigma.ndim != 5 or sigma.shape[0] != 1 or sigma.shape[-1] != sigma.shape[-2]:
        raise ValueError("'{}': sigma must be rank 5 (1, nmat, nvol, norb, norb), got {}".format(
            total_path, sigma.shape))
    if not np.all(np.isfinite(sigma)):
        raise ValueError("'{}': sigma is not finite".format(total_path))
    _, nmat, nvol, norb, _ = sigma.shape
    check_frequency_reversal(total, nmat, "'{}'".format(total_path), log)
    from hwave.solver.flex_mixing import project_frequency_hermitian
    sigma_sym, (_, asym) = project_frequency_hermitian(sigma, with_deviation=True)
    if not asym <= float(asymmetry_tol):
        raise ValueError(
            "'{}': the self-energy violates Sigma(k, i w) = Sigma(k, -i w)^dag by a relative "
            "deviation of {:.3e} > {:.1e} (max |Sigma(k, i w) - Sigma(k, -i w)^dag| / max "
            "|Sigma|); this is not a rounding-level remnant: a run without "
            "flex_sigma_hermitian_projection can converge to a symmetry-broken, non-causal branch "
            "that is not the self-energy of the Hermitian problem, so the archive is not "
            "symmetrized. Repeat the run with the projection on (or raise --asymmetry-tol to "
            "convert it anyway)".format(
                total_path, asym, float(asymmetry_tol)))
    log.info("'%s': symmetrized to Sigma(k, i w) = Sigma(k, -i w)^dag (relative deviation "
             "removed %.3e)", total_path, asym)
    sigma = sigma_sym
    if "cell_shape" in total:
        cs = tuple(int(x) for x in total["cell_shape"])
        if int(np.prod(cs)) != nvol:
            raise ValueError("'{}': cell_shape {} does not match nvol {}".format(total_path, cs, nvol))
    record = None
    if zero_static:
        static = np.zeros((1, 1, nvol, norb, norb), dtype=np.complex128)
    elif static_path is not None:
        static, record = _static_from_file(static_path, total, norb, nvol, uhfk_spin_major, log)
    else:
        if "cell_shape" not in total:
            raise ValueError("--uhfk-trans-mod needs the cell_shape member of the total archive")
        static = _static_from_uhfk_trans_mod(uhfk_trans_mod, bare_transfer, total["cell_shape"], norb,
                                             log)
    if not np.all(np.isfinite(static)):
        raise ValueError("the static correction is not finite")
    from hwave.solver.hartree_fock import is_hermitian_batch
    ok, err = is_hermitian_batch(static[:, 0], 1e-10)
    if not ok:
        raise ValueError("the static correction is not Hermitian (relative deviation {:.3e})".format(err))
    fluct = sigma - static
    if not np.all(np.isfinite(fluct)):
        raise ValueError("the fluctuation part sigma - sigma_static is not finite")
    # the solver's own seed validation, IN MEMORY, before anything is written
    env = SigmaSeedEnvelope(sigma=_readonly(sigma), sigma_static=_readonly(static),
                            sigma_fluct=_readonly(fluct), marker="split", ir_meta=None,
                            file_name=out_path)
    validate_split_seed(env, sigma.shape)
    members = {k: v for k, v in total.items() if k not in _SPLIT_FIELDS and k != "sigma"}
    members.update(sigma=sigma, sigma_convention=np.str_("split"), sigma_static=static,
                   sigma_fluct=fluct, **_dc.record_members(record))
    np.savez(out_path, **members)
    # read-back check of the written archive
    with np.load(out_path) as data:
        validate_split_seed(make_seed_envelope(data, out_path, data["sigma"], None), sigma.shape)
    from hwave.solver.ir_axis import is_ir_native
    return dict(out=out_path, nmat=nmat, nvol=nvol, norb=norb,
                ir_native=bool(is_ir_native(total)),
                static_max=float(np.max(np.abs(static))), fluct_max=float(np.max(np.abs(fluct))),
                asymmetry=asym)
