"""Bond-resolved, frequency-resolved Eliashberg pairing kernel built from the
FLEX bond gate's own vertices and dressed susceptibilities (design spec
2026-09-17-eliashberg-bond-dynamic-design.md). Array-only: no TOML, no files."""
import logging
from dataclasses import dataclass

import numpy as np

from hwave.solver import backend as _bk
from hwave.solver import bond_channels as _bc
from hwave.solver import flex_bond as _fb
from hwave.solver import matsubara as _ms
from hwave.solver import half_grid as _hg

logger = logging.getLogger("qlms").getChild("eliashberg_bond")

#: The pairing-type coefficients of the fluctuation vertex (spec 4.2):
#: ``Gamma_eta = c_s S chi_s S + c_c C chi_c C``.
COEFF = {"singlet": (1.5, -0.5), "triplet": (-0.5, -0.5)}

_GIB = 1024.0 ** 3


class ArrayBlockSource:
    """Host arrays ``{name: (nmat, nvol, ND, ND)}`` behind the block-source
    contract of :class:`~hwave.solver.flex_bond.BondBlockStore`.

    ``half_grid`` (issue #223): the arrays hold the ``nmat // 2 + 1`` stored
    slices of the half bosonic grid (:mod:`hwave.solver.half_grid`) and
    ``nmat`` (required then) is the full grid's length."""

    def __init__(self, arrays, nd, *, half_grid=False, nmat=None):
        self.nd = int(nd)
        if self.nd <= 0:
            raise ValueError("ArrayBlockSource: nd must be a positive integer, got {}".format(nd))
        self._a = {}
        shape = None
        for k, v in arrays.items():
            v = np.asarray(v)
            if v.ndim != 4 or v.shape[2] != v.shape[3] or v.shape[2] % self.nd != 0:
                raise ValueError("ArrayBlockSource: {!r} must be (nmat, nvol, ND, ND) with ND a "
                                 "multiple of nd = {}, got {}".format(k, self.nd, v.shape))
            if shape is not None and v.shape != shape:
                raise ValueError("ArrayBlockSource: shapes differ: {} vs {}".format(shape, v.shape))
            shape = v.shape
            self._a[k] = v
        if shape is None:
            raise ValueError("ArrayBlockSource: no arrays")
        self.half_grid = bool(half_grid)
        self.nslices = int(shape[0])
        if self.half_grid:
            if nmat is None or _hg.nslices(nmat) != self.nslices:
                raise ValueError("ArrayBlockSource: a half-grid source needs nmat with "
                                 "nmat // 2 + 1 = {} slices, got nmat = {}"
                                 .format(self.nslices, nmat))
            self.nmat = int(nmat)
        else:
            self.nmat = self.nslices
        self.nvol, self.ND = int(shape[1]), int(shape[2])
        self.B = self.ND // self.nd

    @property
    def names(self):
        return tuple(self._a)

    def get_freq_batch(self, name, l0, l1):
        return self._a[name][l0:l1]

    def put_freq_batch(self, name, l0, l1, block):
        self._a[name][l0:l1] = block

    def get_pair(self, name, alpha, beta):
        nd = self.nd
        return self._a[name][:, :, alpha * nd:(alpha + 1) * nd, beta * nd:(beta + 1) * nd]

    def grid_index(self, s0, s1):
        """The grid index ``l`` of the stored slices ``s0 ... s1 - 1``."""
        if self.half_grid:
            return _hg.grid_index(self.nmat, s0, s1)
        return np.arange(int(s0), int(s1), dtype=np.int64)

    def get_pair_full(self, name, alpha, beta, xp=None):
        """The pair block on the FULL grid as a new contiguous host array
        (the contract of :meth:`BondBlockStore.get_pair_full`)."""
        ab = self.get_pair(name, alpha, beta)
        if not self.half_grid:
            full = np.ascontiguousarray(ab)
        else:
            full = _hg.expand(ab, self.nmat, ba=self.get_pair(name, beta, alpha))
        return full if xp is None else _bk.to_device(full, xp)


@dataclass(frozen=True)
class PairVertexUniform:
    """``Gamma`` on the uniform bosonic grid, living in ``source[slot]``."""
    source: object
    slot: str
    B: int
    nd: int
    nmat: int
    nvol: int


@dataclass(frozen=True)
class PairVertexIR:
    """``Gamma`` compressed onto the bosonic IR basis (spec 4.5)."""
    coeffs: np.ndarray              # (L_B, nvol, ND, ND) host
    const: object                   # (nvol, ND, ND) host, only with ir_keep_static
    axB: object
    fit_residual_rel: np.ndarray    # (B, B) componentwise relative residual


class PairVertexAccumulator:
    """Staged, ADDITIVE construction of ``Gamma = c_s S chi_s S + c_c C chi_c C``
    for one or two pairing types (spec 4.2, 4.5, 5.1), so that the spin and the
    charge susceptibility never need to be resident together.

    ``ir is None``: exactly ONE pairing type; the target is
    ``out_store[out_slot]`` (host), zeroed on construction. ``ir = (axF, axB)``:
    one OR two pairing types; the targets are the per-type, per-stage
    coefficient arrays of spec 4.5 and nothing is written to any store.

    ``half_grid`` (issue #223): the sources (and the uniform target) hold
    the ``nmat // 2 + 1`` stored slices ``l(h)`` of the half bosonic grid.
    The pairing vertex obeys ``Gamma(q, nmat - l) = Gamma(q, l)^dagger`` on
    the ``ND x ND`` matrix, as ``chibar`` does (``S`` and ``C`` are
    Hermitian), so only the stored slices are re-dressed and accumulated;
    the uniform target is the half-grid slot, rebuilt by the kernel through
    ``get_pair_full``, and the IR fit folds every paired slice as
    ``fit[l] P(l) + fit[nmat - l] P(l)^dagger`` (the endpoints ``l = 0`` and
    ``nmat / 2`` once). The residual pass compares both members of a pair.
    """

    _STAGES = ("spin", "charge")

    def __init__(self, dev, *, pairing_types, nb, nmat, nvol, nd, spatial_shape, ir=None,
                 out_store=None, out_slot="W", ir_keep_static=False, workers=1,
                 half_grid=False):
        pairing_types = tuple(pairing_types)
        if not pairing_types:
            raise ValueError("PairVertexAccumulator: no pairing type requested")
        for eta in pairing_types:
            if eta not in COEFF:
                raise ValueError("unknown pairing type {!r}".format(eta))
        if len(set(pairing_types)) != len(pairing_types):
            raise ValueError("PairVertexAccumulator: duplicate pairing types {}"
                             .format(pairing_types))
        self.dev, self.xp = dev, dev.xp
        self.pairing_types = pairing_types
        self.nb, self.nmat, self.nvol, self.nd = int(nb), int(nmat), int(nvol), int(nd)
        if self.nb <= 0:
            raise ValueError("PairVertexAccumulator: nb must be positive, got {}".format(self.nb))
        self.shape = tuple(int(x) for x in spatial_shape)
        self.ND = int(dev.S.shape[-1])
        if self.ND % self.nd != 0:
            raise ValueError("PairVertexAccumulator: the vertex pair dimension ND = {} is not a "
                             "multiple of the channel block size nd = {}".format(self.ND, self.nd))
        self.B = self.ND // self.nd
        self.workers = workers
        self.half_grid = bool(half_grid)
        # the frequency slices every source and the uniform target hold
        self.nslices = _hg.nslices(self.nmat) if self.half_grid else self.nmat
        self.ir = ir
        self.ir_keep_static = bool(ir_keep_static)
        self._done = set()
        self._tainted = False
        self._finished = False
        self._resid_mode = False
        self._resid_type = None
        self._resid_seen = set()
        if ir is None:
            if len(self.pairing_types) != 1:
                raise ValueError("PairVertexAccumulator: the uniform grid takes exactly one "
                                 "pairing type, got {}".format(self.pairing_types))
            if out_store is None:
                out_store = ArrayBlockSource(
                    {out_slot: np.zeros((self.nslices, self.nvol, self.ND, self.ND),
                                        np.complex128)},
                    self.nd, half_grid=self.half_grid, nmat=self.nmat)
            else:
                self._check_grid(out_store, "the target store")
                for l0 in range(0, self.nslices, self.nb):
                    l1 = min(self.nslices, l0 + self.nb)
                    out_store.get_freq_batch(out_slot, l0, l1)[...] = 0.0
            self._target, self._slot = out_store, out_slot
        else:
            axF, axB = ir
            self.axF, self.axB = axF, axB
            fit, ev = axB.uniform_matrices(self.nmat, with_constant=True)
            self._fit, self._ev = np.asarray(fit), np.asarray(ev)      # (nmat, L+1), (L, nmat)
            self.L = int(axB.L)
            self._sol = {eta: {st: np.zeros((self.L + 1, self.nvol, self.ND, self.ND),
                                            np.complex128)
                               for st in self._STAGES} for eta in self.pairing_types}
            self._r = {st: np.zeros((self.B, self.B)) for st in self._STAGES}
            self._a = {st: np.zeros((self.B, self.B)) for st in self._STAGES}

    # -- the frequency grid ------------------------------------------------
    def _check_grid(self, source, what):
        """Refuse a source whose frequency layout is not the accumulator's:
        the half-grid flag, and for a half-grid source its full grid ``nmat``
        and its slice count (a half-grid batch of another ``nmat`` would be
        folded at the wrong partners). ``nvol`` and ``ND`` are checked when
        the source carries them. Runs before anything is absorbed."""
        if bool(getattr(source, "half_grid", False)) != self.half_grid:
            raise ValueError("PairVertexAccumulator: {} is {} but the accumulator works on the "
                             "{}".format(what, "a half-grid store" if not self.half_grid
                                         else "a full-grid store",
                                         "half grid" if self.half_grid else "full grid"))
        want = [("nvol", self.nvol), ("ND", self.ND)]
        if self.half_grid:
            want = [("nmat", self.nmat), ("nslices", self.nslices)] + want
        for attr, value in want:
            got = getattr(source, attr, None)
            if (got is not None or attr in ("nmat", "nslices")) and got != value:
                raise ValueError("PairVertexAccumulator: {} has {} = {} but the accumulator "
                                 "works with {} = {}".format(what, attr, got, attr, value))

    def _batches(self):
        """``(s0, s1, ls)`` over the stored slices: ``ls`` the grid index of
        each slice under the half grid, ``None`` on the full grid."""
        for s0 in range(0, self.nslices, self.nb):
            s1 = min(self.nslices, s0 + self.nb)
            yield s0, s1, (_hg.grid_index(self.nmat, s0, s1) if self.half_grid else None)

    def _where(self, s0, s1):
        if self.half_grid:
            return _hg.describe_slices(self.nmat, s0, s1)
        return "[{}, {})".format(s0, s1)

    # -- stages -----------------------------------------------------------
    def _refuse_if_tainted(self):
        """A stage that raised after absorbing some of its batches leaves the
        additive target partially updated; it cannot be un-absorbed cheaply, so
        the only safe recovery is to rebuild the accumulator."""
        if self._tainted:
            raise RuntimeError("PairVertexAccumulator: a previous stage failed partway; "
                               "the partial vertex cannot be reused -- rebuild the accumulator")

    def _check_open(self, stages):
        """Refuse a stage after ``finish`` (the caller already holds the frozen
        vertex) and a stage that was already absorbed (which would double-count
        it silently). Both checks run BEFORE anything is absorbed; the residual
        replay of :meth:`finish` is exempt from the second one, being a
        deliberate second pass over the same stages."""
        self._refuse_if_tainted()
        if self._finished:
            raise RuntimeError("PairVertexAccumulator: finished")
        if self._resid_mode:
            return
        for st in stages:
            if st in self._done:
                raise ValueError("PairVertexAccumulator: the {} stage was already added"
                                 .format(st))

    def add_dressed(self, source, *, cond_tol=_bc._BOND_COND_FLOOR, guard_freqs="all",
                    guard_exact="always"):
        """In-process stage: per frequency batch of ``source['chibar']`` re-dress
        the spin AND the charge channel with :func:`flex_bond._dress` and add
        both contributions for every requested pairing type.

        ``guard_exact`` is the mode of :func:`bond_channels.dress_batch`
        (issue #276): the conditioning diagnostics are not published here, so
        ``"decide"`` loses nothing -- every refusal still rests on the exact
        singular values -- and skips the exact decomposition of the batches
        the device interval already passes (issue #298)."""
        self._check_open(self._STAGES)
        self._check_grid(source, "the chibar source")
        xp, S, C = self.xp, self.dev.S, self.dev.C
        hgd = None
        if self.half_grid:
            # issue #223: the stored slices are re-dressed, and the mirrored
            # ones are guarded under the FLEX map's own rule
            # (flex_bond.HalfGridDressing; this re-dressing refuses on every
            # violation, the "refuse" policy)
            hgd = _fb.HalfGridDressing(
                source.get_freq_batch("chibar", 0, self.nslices), S, C, nmat=self.nmat,
                spatial_shape=self.shape, cond_tol=cond_tol, guard_freqs=guard_freqs,
                guard_policy="refuse")

            def dress(cb, V, channel, ls, guard_only=False):
                return _fb._dress(cb, V, channel, int(ls[0]), self.nmat, self.shape, cond_tol,
                                  None, guard_freqs, workers=self.workers,
                                  guard_exact=guard_exact, ls=ls, guard_only=guard_only)
        try:
            for l0, l1, ls in self._batches():
                cb = _fb.freq_batch_on(source, "chibar", l0, l1, xp)
                if hgd is None:
                    chi_s_b, _ = _fb._dress(cb, S, "spin", l0, self.nmat, self.shape, cond_tol,
                                            None, guard_freqs, workers=self.workers,
                                            guard_exact=guard_exact)
                else:
                    if hgd.mirror_guard:
                        for V_, ch in ((S, "spin"), (C, "charge")):
                            hgd.mirror(dress, cb, ls, V_, ch, None)
                    chi_s_b = hgd.stored(dress, cb, ls, S, "spin", None)
                self._add("spin", S[None] @ chi_s_b @ S[None], l0, l1, ls)
                del chi_s_b
                if hgd is None:
                    chi_c_b, _ = _fb._dress(cb, C, "charge", l0, self.nmat, self.shape, cond_tol,
                                            None, guard_freqs, workers=self.workers,
                                            guard_exact=guard_exact)
                else:
                    chi_c_b = hgd.stored(dress, cb, ls, C, "charge", None)
                self._add("charge", C[None] @ chi_c_b @ C[None], l0, l1, ls)
                del chi_c_b, cb
        except Exception:
            # a batch was absorbed before this raise; the partial vertex cannot
            # be un-absorbed, so refuse any later reuse of the accumulator
            self._tainted = True
            raise
        self._done.update(self._STAGES)

    def add_channel(self, channel, source, name):
        """Post-processing stage: add ``c_s S chi S`` (``channel = "spin"``) or
        ``c_c C chi C`` (``"charge"``) from the already dressed ``source[name]``.
        Called once per channel, with one archive member resident at a time."""
        if channel not in self._STAGES:
            raise ValueError("channel must be 'spin' or 'charge', got {!r}".format(channel))
        self._check_open((channel,))
        self._check_grid(source, "the {!r} source".format(name))
        V = self.dev.S if channel == "spin" else self.dev.C
        try:
            for l0, l1, ls in self._batches():
                chi_b = _fb.freq_batch_on(source, name, l0, l1, self.xp)
                # finiteness of the RAW member batch, before the V @ chi_b @ V
                # contraction (issue #205): the sidecar member() returns a
                # memmap and skips the whole-array scan, so the per-batch scan
                # here is what enforces finiteness on the member itself. The
                # matmul runs only on validated input; _absorb's post-contraction
                # check below still catches values the contraction generates.
                if not bool(self.xp.all(self.xp.isfinite(chi_b))):
                    raise ValueError(
                        "PairVertexAccumulator: non-finite values in the {} channel member {!r}, "
                        "frequency batch {}".format(channel, name, self._where(l0, l1)))
                self._add(channel, V[None] @ chi_b @ V[None], l0, l1, ls)
                del chi_b
        except Exception:
            # a batch was absorbed before this raise; the partial vertex cannot
            # be un-absorbed, so refuse any later reuse of the accumulator
            self._tainted = True
            raise
        self._done.add(channel)

    def _add(self, channel, P, l0, l1, ls):
        """:meth:`_absorb` of one batch; on the full grid (``ls`` None) with
        exactly the call it always had."""
        if ls is None:
            self._absorb(channel, P, l0, l1)
        else:
            self._absorb(channel, P, l0, l1, ls)

    def _absorb(self, channel, P, l0, l1, ls=None):
        """Add the contribution ``P`` of the stored slices ``[l0, l1)`` (grid
        indices ``ls`` under the half grid, ``None`` on the full grid)."""
        xp = self.xp
        if not bool(xp.all(xp.isfinite(P))):
            raise ValueError("PairVertexAccumulator: non-finite {} contribution in the frequency "
                             "batch {}".format(channel, self._where(l0, l1)))
        idx = 0 if channel == "spin" else 1
        tgt_dev = False
        if self.ir is None:
            # a device-resident target (the FLEX device block store, issue
            # #275) takes the contribution on the device, without a host trip
            tgt_dev = _bk.array_module_of(
                self._target.get_freq_batch(self._slot, l0, l0)) is not np
        Ph = P if tgt_dev else _bk.to_host(P)
        Pr, Pm = Ph, None
        if ls is None:
            cols, cols_m = slice(l0, l1), None
        elif self.ir is not None:
            # issue #223: the IR sums run over the FULL grid. Every stored
            # slice contributes at its own l; all but the self-conjugate
            # endpoints l = 0 and nmat / 2 contribute again at the partner
            # nmat - l, as P(l)^dagger (the ND x ND matrix)
            rows, sel, cols_m = _hg.fold_rows(ls, self.nmat)
            cols = ls[rows]
            if rows.size != ls.size:
                Pr = Ph[rows]
            if sel.size:
                Pm = _hg.dagger(Ph[sel])
        else:
            cols, cols_m = None, None
        for eta in self.pairing_types:
            if self._resid_mode and eta != self._resid_type:
                continue
            c = COEFF[eta][idx]
            if self.ir is None:
                # the uniform target is the source's own (half-grid) layout,
                # on the target's module (Ph is P itself for a device target)
                self._target.get_freq_batch(self._slot, l0, l1)[...] += c * Ph
            elif not self._resid_mode:
                sol = self._sol[eta][channel]
                sol += np.einsum("lvij,lc->cvij", c * Pr, self._fit[cols])
                if Pm is not None:
                    # the folded IR sum: fit[nmat - l] P(l)^dagger
                    sol += np.einsum("lvij,lc->cvij", c * Pm, self._fit[cols_m])
            else:
                self._residual(eta, channel, c * Pr, cols)
                if Pm is not None:
                    self._residual(eta, channel, c * Pm, cols_m)

    def _residual(self, eta, channel, G, cols):
        """Componentwise per-block misfit of this stage's own fit against this
        stage's own contribution (spec 4.5): ``eval(sol)`` reconstructs exactly
        what the kernel will use -- the smooth coefficients alone when the
        constant is dropped, plus the constant when it is retained. ``cols``
        are the grid indices of the rows of ``G`` (a slice or an index
        array)."""
        self._resid_seen.add(channel)
        sol = self._sol[eta][channel]
        rec = np.einsum("cvij,cl->lvij", sol[:self.L], self._ev[:, cols])
        if self.ir_keep_static:
            rec = rec + sol[self.L][None]
        nd, B = self.nd, self.B
        for al in range(B):
            for be in range(B):
                sl = (slice(None), slice(None),
                      slice(al * nd, (al + 1) * nd), slice(be * nd, (be + 1) * nd))
                self._r[channel][al, be] = max(self._r[channel][al, be],
                                               float(np.abs(rec[sl] - G[sl]).max()))
                self._a[channel][al, be] = max(self._a[channel][al, be],
                                               float(np.abs(G[sl]).max()))

    # -- finish -------------------------------------------------------------
    def finish(self, *, ir_fit_tol=0.5, stage_callable=None):
        """Close the accumulation. Uniform: a :class:`PairVertexUniform` over the
        target slot. IR: the residual pass of spec 4.5 (replayed through
        ``stage_callable``), the ``ir_fit_tol`` refusal / warning band and the
        frozen :class:`PairVertexIR` per pairing type."""
        self._refuse_if_tainted()
        if self._finished:
            raise RuntimeError("PairVertexAccumulator: finished")
        for st in self._STAGES:
            if st not in self._done:
                raise ValueError("PairVertexAccumulator: the {} stage was never added".format(st))
        if self.ir is None:
            self._finished = True
            return {self.pairing_types[0]: PairVertexUniform(
                source=self._target, slot=self._slot, B=self.B, nd=self.nd,
                nmat=self.nmat, nvol=self.nvol)}
        if ir_fit_tol < 0:
            raise ValueError("ir_fit_tol must be >= 0")
        rel = np.full((self.B, self.B), np.nan)
        if ir_fit_tol > 0:
            if stage_callable is None:
                raise ValueError("PairVertexAccumulator.finish: the IR residual pass needs "
                                 "stage_callable (or ir_fit_tol = 0 to skip it)")
            # the residual pass is evaluated on the FIRST pairing type only: the
            # types differ by the scalar coefficients, which cancel in r / a
            self._resid_mode = True
            self._resid_type = self.pairing_types[0]
            self._resid_seen = set()
            try:
                stage_callable(self)
            finally:
                self._resid_mode = False
            # a callable that replays nothing would leave r = a = 0, which reads
            # as a perfect fit AND disables the constant-vs-scale refusal below
            missing = [st for st in self._STAGES if st not in self._resid_seen]
            if len(missing) == len(self._STAGES):
                raise ValueError("PairVertexAccumulator.finish: stage_callable replayed no "
                                 "stage; the IR residual cannot be evaluated")
            if missing:
                raise ValueError("PairVertexAccumulator.finish: stage_callable did not replay "
                                 "the {} stage; the IR residual cannot be evaluated"
                                 .format(missing[0]))
            rel = np.zeros((self.B, self.B))
            for st in self._STAGES:
                # a stage with a = 0 (identically zero contribution) counts as 0
                q = np.where(self._a[st] > 0, self._r[st] / np.where(self._a[st] > 0,
                                                                    self._a[st], 1.0), 0.0)
                rel = np.maximum(rel, q)
            worst = float(rel.max())
            if worst > ir_fit_tol:
                al, be = np.unravel_index(int(rel.argmax()), rel.shape)
                raise ValueError(
                    "IR fit of the bond pairing vertex: componentwise relative residual {:.3e} in "
                    "block ({}, {}) exceeds ir_fit_tol = {:.1e}; raise ir_wmax, increase Nmat of "
                    "the FLEX run, or set ir_fit_tol = 0 to skip the check"
                    .format(worst, al, be, ir_fit_tol))
            if worst >= 0.1 * ir_fit_tol:
                logger.warning("IR fit of the bond pairing vertex: componentwise relative residual "
                               "%.3e is within a decade of ir_fit_tol = %.1e", worst, ir_fit_tol)
            logger.info("IR fit of the bond pairing vertex: max componentwise relative "
                        "residual %.3e", worst)
        else:
            logger.warning("IR fit of the bond pairing vertex: residual check SKIPPED "
                           "(ir_fit_tol = 0)")
        out = {}
        for eta in self.pairing_types:
            sol = self._sol[eta]["spin"]
            sol += self._sol[eta]["charge"]
            self._sol[eta]["charge"] = None
            const = np.ascontiguousarray(sol[self.L]) if self.ir_keep_static else None
            cmax = float(np.abs(sol[self.L]).max())
            if ir_fit_tol > 0:
                scale = float(max(self._a["spin"].max(), self._a["charge"].max()))
                if not self.ir_keep_static and cmax > scale > 0:
                    raise ValueError(
                        "IR compress of the bond pairing vertex ({}): the discarded frequency-"
                        "independent component ({:.3e}) exceeds the data scale ({:.3e}); lower "
                        "ir_wmax, increase Nmat, or set [eliashberg] ir_keep_static_chi = true"
                        .format(eta, cmax, scale))
            logger.info("IR compress of the bond pairing vertex (%s): frequency-independent "
                        "component %.3e %s", eta, cmax,
                        "retained" if self.ir_keep_static else "discarded")
            out[eta] = PairVertexIR(coeffs=np.ascontiguousarray(sol[:self.L]), const=const,
                                    axB=self.axB, fit_residual_rel=rel)
        self._finished = True
        return out


# =============================================================================
# Memory model and admission (spec 8)
# =============================================================================

@dataclass
class AdmissionTable:
    """The incremental byte rows of the pairing step and the per-residency
    ``(host, device)`` needs derived from them (spec 8)."""
    rows: dict
    residency_need: dict          # residency -> (host_bytes, device_bytes)
    requested: str

    def need(self, residency):
        return self.residency_need[residency]

    def choose(self, requested, host_cap, device_cap, shared=False):
        """Pick the residency that fits the caps.

        ``shared = True`` says the host rows and the device rows are drawn
        from ONE pool (the numpy backend, where "device" memory is the same
        RAM): a residency then fits only if ``host + device <= host_cap``,
        and ``device_cap`` is ignored. With two real address spaces
        (``shared = False``) the two needs are checked independently."""
        order = ("device", "host", "stream") if requested == "auto" else (requested,)
        for r in order:
            h, d = self.residency_need[r]
            if (h + d <= host_cap) if shared else (h <= host_cap and d <= device_cap):
                return r
        raise MemoryError(
            "bond pairing kernel: no residency fits{} (requested {}; host cap {:.3f} GiB, device "
            "cap {:.3f} GiB); needs host/device GiB: {}; rows (GiB): {}".format(
                " (shared host/device pool)" if shared else "",
                requested, host_cap / _GIB, device_cap / _GIB,
                {r: (round(h / _GIB, 3), round(d / _GIB, 3))
                 for r, (h, d) in self.residency_need.items()},
                {k: round(v / _GIB, 3) for k, v in self.rows.items()}))


def estimate_pair_memory(*, nmat, ntau, nfreq, nvol, norb, B, num_eigenvalues, residency, ir,
                         L_B, n_channels, in_process, nb=0, keep_const=False):
    """The spec-8 incremental memory table of the pairing step. ``L_B`` is the
    bosonic coefficient count (``0`` on the uniform grid), ``n_channels``
    (1 or 2) the number of pairing types whose IR coefficient rows are alive,
    ``nb`` the dressing batch size of the vertex build (``0`` for a
    kernel-only admission, where no dressing batch is allocated), and
    ``keep_const`` whether the IR vertex retains its frequency-independent
    component (``ir_keep_static_chi``), which the kernel then hoists as
    ``B**2`` constant blocks alongside the frequency blocks."""
    nd = norb * norb
    ND = B * nd
    S = ntau if ir else nmat
    vec = nd * nvol * nfreq * 16
    blk = S * nvol * nd * nd * 16
    ncv = 2 * int(num_eigenvalues) + 1
    rows = {
        "vertex_slot": 0 if (ir or in_process) else nmat * nvol * ND * ND * 16,
        "coefficients_build": (2 * (L_B + 1) * nvol * ND * ND * 16 * n_channels) if ir else 0,
        "coefficients": ((L_B + 1) * nvol * ND * ND * 16 * n_channels) if ir else 0,
        # one dressing batch on the device during the vertex build (the FLEX
        # dressing row); the post-processing entry holds one archive member
        # on the host while it feeds that build
        "dressing_workspace": 7 * int(nb) * nvol * ND * ND * 16,
        "source_member": 0 if in_process else nmat * nvol * ND * ND * 16,
        "G2": norb ** 4 * nvol * nfreq * 16,
        "gap_work": (3 + B) * vec,
        "hoisted_blocks": B * B * blk,
        # the retained IR constant blocks: B**2 blocks WITHOUT a frequency axis
        "const_blocks": (B * B * nvol * nd * nd * 16) if (ir and keep_const) else 0,
        # the spatially transformed bare vertex, always resident on the device
        "vinst_block": nvol * nd * nd * 16,
        "stream_workspace": 3 * blk,
        "eigen_vectors": (ncv + 2) * vec,
    }
    build_host = max(rows["vertex_slot"], rows["coefficients_build"]) + rows["source_member"]
    # the dressing batch is a BUILD-phase device peak, so it is part of every
    # residency's device need, not only the streaming one
    dev_common = (rows["G2"] + rows["gap_work"] + rows["stream_workspace"]
                  + rows["dressing_workspace"] + rows["vinst_block"])
    # the constant blocks follow the residency of the frequency blocks: on the
    # device for "device", on the host for "host" AND "stream" (they carry no
    # frequency axis, so even the streaming residency keeps them resident)
    cb = rows["const_blocks"]
    need = {
        "device": (int(1.25 * (build_host + rows["eigen_vectors"])),
                   int(1.25 * (dev_common + rows["hoisted_blocks"] + cb))),
        "host": (int(1.25 * (build_host + rows["hoisted_blocks"] + rows["eigen_vectors"] + cb)),
                 int(1.25 * dev_common)),
        "stream": (int(1.25 * (build_host + rows["eigen_vectors"] + cb)),
                   int(1.25 * dev_common)),
    }
    return AdmissionTable(rows=rows, residency_need=need, requested=residency)


# =============================================================================
# The pairing kernel on the uniform grid (spec 3, 4.1-4.4)
# =============================================================================

def instantaneous_vertex(S, C, nd, pairing_type, spatial_shape, *, topo):
    """The frequency-INDEPENDENT pairing vertex of spec 4.2.

    ``0.5 (S_0 + C_0)`` (singlet) / ``0.5 (C_0 - S_0)`` (triplet) built from the
    CHANNEL-0 blocks of the enlarged bond vertices and crossed into the on-site
    ``(l1, l2, l3, l4)`` layout by the shared
    :func:`~hwave.solver.eliashberg.dynamic._instantaneous_vertex` (which
    evaluates ``vertex._compute_vertices_flex`` at ``chi_s = chi_c = 0``), so the
    bond path and the on-site path carry bit-identical bare terms; plus, in the
    singlet channel, the bare pairing of the off-site ``Exchange`` and
    ``PairHop`` rows of ``topo`` (:func:`offsite_singlet_bare_vertex`), which
    the channel-0 blocks do not contain.

    Parameters
    ----------
    S, C : ndarray, shape (nvol, ND, ND)
        The enlarged bond spin/charge vertices; only the channel-0 block
        ``[:, :nd, :nd]`` is read.
    nd : int
        ``norb**2``.
    pairing_type : {"singlet", "triplet"}
    spatial_shape : tuple
        ``(Nx, Ny, Nz)``.
    topo : bond_channels.BondTopology or None
        The topology ``S`` and ``C`` were built on. Keyword-only and required,
        so that no caller drops the off-site bare terms by omission; ``None``
        states that there are no off-site Exchange or PairHop rows.

    Returns
    -------
    ndarray, shape ``(norb, norb, norb, norb, Nx, Ny, Nz)``
    """
    from hwave.solver.eliashberg import dynamic as _ed
    nx, ny, nz = (int(x) for x in spatial_shape)
    norb = int(round(nd ** 0.5))
    S0 = np.asarray(S)[:, :nd, :nd].reshape(nx, ny, nz, nd, nd)
    C0 = np.asarray(C)[:, :nd, :nd].reshape(nx, ny, nz, nd, nd)
    V = _ed._instantaneous_vertex({}, norb, nx, ny, nz, pairing_type=pairing_type,
                                  convention="myo", sc_matrices=(S0, C0))
    if pairing_type == "singlet" and topo is not None:
        V = V + offsite_singlet_bare_vertex(topo, norb, spatial_shape)
    return V


def offsite_singlet_bare_vertex(topo, norb, spatial_shape):
    """The first-order SINGLET pairing vertex of the off-site ``Exchange`` and
    ``PairHop`` rows of ``topo``, in the layout of :func:`instantaneous_vertex`
    (``(a, b, c, d)`` with the gap ``Delta_ad(r) = -sum_bc V_abcd(r) F_bc(r)``,
    momentum ``q`` on the spatial axes).

    Neither type has density (Hartree) content, so the channel-0 blocks of the
    bond vertices carry none of their pairing. Both act on a pair as a
    displacement-diagonal (``q``-convolution) term:

    * ``Exchange`` row ``(R, a, b)`` moves the pair ``(a up at 0, b down at R)``
      out of ``(b up at R, a down at 0)``; on a singlet amplitude
      (``F_ba(-R) = F_ab(R)``) that is the ``(aa, bb)`` element at the pair
      displacement ``-R``, i.e. at ``delta_r[m]`` of the channel the row is
      filed on;
    * ``PairHop`` row ``(R, a, b)`` moves an on-site ``b`` pair into an on-site
      ``a`` pair one bond away: the ``(ab, ba)`` element at zero displacement.

    In the equal-spin triplet channel both vanish (a spin flip and a pair
    transfer have no equal-spin pairing). Validated against an independent
    spin-orbital first-order construction (tests/test_sc_bond_pairing_oracle.py)
    at ``norb = 1`` and on an inter-orbital, mirror-asymmetric ``norb = 2``
    chain, for both orientations of the declared row. The coefficients must be
    real to the tolerance ``bond_channels.build_sc_bond_channel`` applies;
    their real part is used, as there."""
    nx, ny, nz = (int(x) for x in spatial_shape)
    Vr = np.zeros((norb, norb, norb, norb, nx, ny, nz), dtype=complex)
    delta_r = np.asarray(topo.delta_r)
    ex = topo.coeffs.get("Exchange")
    ph = topo.coeffs.get("PairHop")
    if ex is None and ph is None:
        return Vr
    from hwave.solver.bond_channels import is_real_coefficient
    for t, arr in (("Exchange", ex), ("PairHop", ph)):
        if arr is not None:
            bad = [v for v in np.asarray(arr).ravel() if not is_real_coefficient(v)]
            if bad:
                raise ValueError(
                    "offsite_singlet_bare_vertex: the off-site {} coefficient {} is complex; only "
                    "real off-site coefficients are supported".format(t, bad[0]))
    a = np.arange(norb)[:, None]
    b = np.arange(norb)[None, :]
    for m in range(1, len(delta_r)):
        if ex is not None:
            x, y, z = (int(v) % n for v, n in zip(delta_r[m], (nx, ny, nz)))
            Vr[a, a, b, b, x, y, z] += np.asarray(ex[m]).real
        if ph is not None:
            Vr[a, b, b, a, 0, 0, 0] += np.asarray(ph[m]).real
    return np.fft.fftn(Vr, axes=(4, 5, 6))


def _vinst_as_block(V_inst, nd, nvol):
    """``(norb,)*4 x (Nx, Ny, Nz)`` -> ``(nvol, nd, nd)`` pair-matrix form
    (row pair ``(a, b)``, column pair ``(c, d)``) -- the layout the vertex
    blocks live in, so the bare term can be added to the channel-0 block."""
    return np.ascontiguousarray(
        np.asarray(V_inst).transpose(4, 5, 6, 0, 1, 2, 3).reshape(nvol, nd, nd))


def block_to_rtau_uniform(blk, spatial_shape, norb, workers, xp):
    """One ``(alpha, beta)`` vertex block ``(nmat, nvol, nd, nd)`` on the uniform
    bosonic grid -> ``(a, b, c, d, x, y, z, tau)`` on the module ``xp``.

    The same two transforms the on-site vertex leg
    (:func:`~hwave.solver.eliashberg.dynamic.vertex_qw_to_rt`) applies -- boson
    -> tau on the frequency axis, ``ifftn`` (which carries the single spatial
    fold's ``1/N``) on the spatial axes -- written for the block's own axis
    order and transposed into the kernel's ``(a, b, c, d, x, y, z, t)`` layout.
    """
    nx, ny, nz = spatial_shape
    nmat = blk.shape[0]
    nvol = nx * ny * nz
    nd = norb * norb
    b = _bk.to_device(np.ascontiguousarray(blk) if _bk.array_module_of(blk) is np else blk, xp)
    bt = _ms.boson_to_tau(b.reshape(nmat, nvol * nd * nd), axis=0)
    br = _bk.spatial_ifftn(bt.reshape(nmat, nx, ny, nz, nd * nd), axes=(1, 2, 3),
                           workers=workers)
    return xp.ascontiguousarray(
        br.reshape(nmat, nx, ny, nz, norb, norb, norb, norb).transpose(4, 5, 6, 7, 1, 2, 3, 0))


def _host_available_bytes():
    """Host memory the admission model may spend (the shared probe)."""
    from hwave.solver.eliashberg import dynamic as _ed
    return _ed._available_ram_bytes()


def device_cap_or_host(host_cap, where, log=None):
    """The device byte cap of an admission: ``0.9 x`` the device probe, or
    ``host_cap`` when the probe has no answer.

    :func:`backend.device_available_bytes` returns ``None`` whenever cupy or
    the device is unavailable OR the query itself fails -- the last case can
    happen on a perfectly working device (a busy driver, a container without
    the management interface). Multiplying that ``None`` would end the run
    with a ``TypeError`` that says nothing about what went wrong, so every
    caller that budgets device bytes goes through here instead: the host cap
    stands in for the device cap, and the WARNING says the model is a fallback
    rather than a measurement.

    That stand-in is a LOOSE upper bound, not a conservative one: host RAM
    normally EXCEEDS device memory, so on a real device whose probe failed the
    admission may accept a device residency the device cannot hold. The run
    then ends in a device out-of-memory error from the allocation itself
    instead of an admission refusal with the memory table. Set
    ``bond_memory_cap_gb`` to bound both sides explicitly when the probe on a
    given machine is known to fail.

    ``where`` names the call site in that warning; ``log`` is the caller's
    logger, so the message appears under the module the user is watching."""
    available = _bk.device_available_bytes()
    if available is None:
        (log or logger).warning(
            "%s: the device memory probe returned no value; the admission falls back to the "
            "host cap (%.3f GiB) for the device rows", where, float(host_cap) / _GIB)
        return float(host_cap)
    return 0.9 * float(available)


class BondPairKernel:
    r"""The bond-resolved, frequency-resolved linearized Eliashberg operator
    (spec 3, 4.1-4.4) as a ``matvec`` on a flat gap.

    The gap is ``(norb, norb, Nx, Ny, Nz, nfreq)``; the bond channel index is
    INTERNAL (summed over, never part of the gap). One matvec is

    .. code-block:: text

        F(k, n)        = sum G2(k, n) phi(k, n)                 (orbital pair)
        F_alpha(r, tau) = roll(ifft F(r, tau), +R_alpha)
        P_beta         = - sum_alpha Gamma_{alpha beta}(r, tau) F_alpha(r, tau)
        out(k, n)      = tau->freq fft sum_beta roll(P_beta, +R_beta)

    i.e. ``2B`` rolls and ``B**2`` real-space multiply-accumulates per matvec.
    The roll convention is spec 4.3: ``e^{+ik.R} f(k)`` is ``f(r + R)``, which
    on the FFT grid is ``xp.roll(f, -R, axis=(2, 3, 4))``; the pair legs here
    carry ``e^{-ik.R}``, i.e. ``xp.roll(f, +R)``.

    Pair-leg geometry (issue #232). In momentum space one matvec is

    .. code-block:: text

        out_{a d}(k) = -(1/N) sum_{alpha, beta} e^{-ik.R_beta}
            sum_{k'} Gamma_{alpha beta; a b c d}(k - k') e^{-ik'.R_alpha} F_{b c}(k')

    with ``Gamma_{alpha beta; a b c d}`` the ph-layout block (row pair
    ``(alpha; a, b)``, column pair ``(beta; c, d)``). The ROW channel
    ``alpha`` carries the INPUT phase and the COLUMN channel ``beta`` the
    OUTPUT phase, and both phases are ``e^{-ik.R}``, because channel ``m``'s slot ``(a, b)`` is the bond with orbital ``a``
    in the origin cell and ``b`` in the cell at ``-R_m`` -- the bond the
    two-body rows declared at ``-R_m`` act on, which is where
    ``resolve_bond_topology`` stores them. This is the bond of the Transfer
    row with the same ``(R, a, b)`` as the declared two-body row (Wannier90
    / RESPACK convention). The second-order vertex of an inter-orbital,
    mirror-asymmetric CoulombInter model built this way equals an
    independent spin-orbital second-order calculation to round-off, and the
    opposite placement misses by O(1)
    (``tests/test_bond_pairing_placement.py``). The previous leg assignment
    (row channel on the output, column channel on the input, both
    ``e^{+ik.R}``) reproduced neither placement.

    The frequency-independent bare vertex ``V_inst`` (spec 4.2) is added to the
    CHANNEL-0 block at every bosonic frequency: on the dense uniform tau grid
    that is exactly the ``delta(tau)`` its Fourier transform represents.

    Normalization follows the on-site uniform kernel
    (:func:`~hwave.solver.eliashberg.dynamic.eliashberg_kernel_dynamic`): the
    ``1/beta`` lives inside ``G2``, the ``-(1/N)`` in the single ``ifftn``, and
    no explicit ``beta`` is applied. The IR branch follows
    :func:`~hwave.solver.eliashberg.dynamic.eliashberg_kernel_ir` instead (the
    IR transforms are physical, so the operator carries one explicit ``beta``).

    Parameters
    ----------
    vertex : PairVertexUniform or PairVertexIR
        The pairing vertex ``Gamma_eta`` (:class:`PairVertexAccumulator`).
    G2 : ndarray
        Pair bubble ``(norb, norb, norb, norb, Nx, Ny, Nz, nfreq)`` on the
        fermionic axis (uniform grid: ``eliashberg_dynamic.calc_g2_dynamic``).
    view : BondSetView
        The bond topology (``n_channels``, ``delta_r``).
    xp : module
        Array backend the matvec runs on (``numpy`` or ``cupy``).
    residency : {"auto", "device", "host", "stream"}
        Where the ``B**2`` transformed vertex blocks live. ``"device"`` and
        ``"host"`` hoist them once; ``"stream"`` rebuilds one block at a time
        inside every matvec. On the numpy backend there is no separate device,
        so ``"auto"`` and ``"device"`` both resolve to ``"host"`` and the
        device cap is the host cap.
    """

    def __init__(self, vertex, G2, view, *, xp, spatial_shape, norb, beta, nfreq, V_inst=None,
                 axF=None, residency="auto", admission=None, host_cap=None, device_cap=None,
                 workers=1):
        self.xp = xp
        self.shape = tuple(int(x) for x in spatial_shape)
        nx, ny, nz = self.shape
        self.nvol = nx * ny * nz
        self.norb, self.nd = int(norb), int(norb) ** 2
        self.beta, self.nfreq, self.workers = float(beta), int(nfreq), workers
        self.view = view
        self.B = int(view.n_channels)
        self.delta_r = [tuple(int(x) for x in r) for r in view.delta_r]
        self.vertex = vertex
        self.is_ir = isinstance(vertex, PairVertexIR)
        self.axF = axF
        if self.is_ir and axF is None:
            raise ValueError("BondPairKernel: the IR vertex needs the fermionic axis axF")
        self.G2 = xp.asarray(G2)
        self.gap_shape = (self.norb, self.norb, nx, ny, nz, self.nfreq)
        self.V_inst = None if V_inst is None else np.asarray(V_inst)
        self._Vinst_rt = None
        self._const_rt = None

        # -- shapes (before admission) ---------------------------------------
        # every quantity the matvec contracts is checked here, where the
        # message can still NAME it; the same mismatch inside matvec is an
        # opaque einsum or broadcast failure
        ND = self.B * self.nd
        if len(view.delta_r) != self.B:
            raise ValueError("BondPairKernel: view.delta_r has {} entries but view.n_channels "
                             "is {}".format(len(view.delta_r), self.B))
        if self.is_ir:
            want = (self.nvol, ND, ND)
            if tuple(vertex.coeffs.shape[1:]) != want:
                raise ValueError("BondPairKernel: vertex.coeffs must be (L_B,) + {}, got {}"
                                 .format(want, tuple(vertex.coeffs.shape)))
            if vertex.const is not None and tuple(vertex.const.shape) != want:
                raise ValueError("BondPairKernel: vertex.const must be {}, got {}"
                                 .format(want, tuple(vertex.const.shape)))
        elif isinstance(vertex, PairVertexUniform):
            for name, got, want in (("vertex.B", int(vertex.B), self.B),
                                    ("vertex.nd", int(vertex.nd), self.nd),
                                    ("vertex.nvol", int(vertex.nvol), self.nvol),
                                    ("vertex.nmat", int(vertex.nmat), self.nfreq)):
                if got != want:
                    raise ValueError("BondPairKernel: {} is {} but this kernel needs {}"
                                     .format(name, got, want))
        g2_want = (self.norb,) * 4 + (nx, ny, nz, self.nfreq)
        if tuple(self.G2.shape) != g2_want:
            raise ValueError("BondPairKernel: G2 must have shape {}, got {}"
                             .format(g2_want, tuple(self.G2.shape)))
        if self.V_inst is not None:
            v_want = (self.norb,) * 4 + (nx, ny, nz)
            if tuple(self.V_inst.shape) != v_want:
                raise ValueError("BondPairKernel: V_inst must have shape {}, got {}"
                                 .format(v_want, tuple(self.V_inst.shape)))

        # -- admission (spec 8) --------------------------------------------
        if admission is None:
            admission = estimate_pair_memory(
                nmat=0 if self.is_ir else self.nfreq,
                ntau=(len(axF.tau) if self.is_ir else 0), nfreq=self.nfreq, nvol=self.nvol,
                norb=self.norb, B=self.B, num_eigenvalues=10, residency=residency,
                ir=self.is_ir, L_B=(int(vertex.coeffs.shape[0]) if self.is_ir else 0),
                n_channels=1, in_process=False,
                keep_const=(self.is_ir and vertex.const is not None))
        if host_cap is None:
            host_cap = 0.8 * _host_available_bytes()
        req = residency
        if xp is np:
            # no separate device: "auto"/"device" mean the hoisted host blocks,
            # and the device rows are budgeted against the host cap
            if req in ("auto", "device"):
                req = "host"
            device_cap = host_cap
        elif device_cap is None:
            device_cap = device_cap_or_host(host_cap, "BondPairKernel admission")
        self.residency = admission.choose(req, host_cap, device_cap, shared=(xp is np))
        self.admission = admission

        # -- hoisting -------------------------------------------------------
        self._blocks = None
        if self.residency in ("device", "host"):
            mod = xp if self.residency == "device" else np
            self._blocks = {(a, b): self._block_rtau(a, b, mod)
                            for a in range(self.B) for b in range(self.B)}
        if self.is_ir:
            if self.V_inst is not None:
                self._Vinst_rt = xp.asarray(_bk.spatial_ifftn(
                    self.V_inst.astype(complex), axes=(4, 5, 6), workers=workers))
            if vertex.const is not None:
                # same module rule as _blocks: the array module only for the
                # "device" residency, the host for "host" and "stream"
                cmod = xp if self.residency == "device" else np
                self._const_rt = {(a, b): self._const_block_r(a, b, cmod)
                                  for a in range(self.B) for b in range(self.B)}

    # -- block builders ------------------------------------------------------
    def _raw_block_uniform(self, a, b):
        """The ``(a, b)`` vertex block on the bosonic grid, with the bare term
        added to the channel-0 block at every frequency (spec 4.2)."""
        source = self.vertex.source
        if getattr(source, "half_grid", False):
            # issue #223: the stored slices of (a, b) and the mirror of those of
            # (b, a), Gamma_ab(l) = Gamma_ba(nmat - l)^dagger, as a NEW
            # full-grid array (the bare term is added to it below)
            blk = source.get_pair_full(self.vertex.slot, a, b)
        else:
            # a copy on the source's own module (a device block store keeps
            # its vertex on the device, issue #275); the bare term below must
            # not reach the source
            src = source.get_pair(self.vertex.slot, a, b)
            xs = _bk.array_module_of(src)
            blk = np.array(src, copy=True) if xs is np else xs.ascontiguousarray(
                xs.array(src, copy=True))
        if a == 0 and b == 0 and self.V_inst is not None:
            blk += _bk.to_device(_vinst_as_block(self.V_inst, self.nd, self.nvol),
                                 _bk.array_module_of(blk))[None]
        return blk

    def _block_rtau(self, a, b, mod):
        """The ``(a, b)`` block in ``(r, tau)`` on module ``mod``."""
        if not self.is_ir:
            return block_to_rtau_uniform(self._raw_block_uniform(a, b), self.shape,
                                         self.norb, self.workers, mod)
        nd = self.nd
        nx, ny, nz = self.shape
        co = self.vertex.coeffs[:, :, a * nd:(a + 1) * nd, b * nd:(b + 1) * nd]  # (L,nvol,nd,nd)
        co = np.moveaxis(co, 0, -1)                                    # (nvol, nd, nd, L)
        vt = self.vertex.axB.eval_to_tau_points(co, self.axF.tau)      # (nvol, nd, nd, ntau)
        vr = _bk.spatial_ifftn(vt.reshape(nx, ny, nz, nd, nd, -1), axes=(0, 1, 2),
                               workers=self.workers)
        arr = vr.reshape(nx, ny, nz, self.norb, self.norb, self.norb,
                         self.norb, -1).transpose(3, 4, 5, 6, 0, 1, 2, 7)
        return mod.ascontiguousarray(mod.asarray(arr))

    def _const_block_r(self, a, b, mod):
        """The retained frequency-independent IR component of the ``(a, b)``
        block, spatially transformed to ``r`` (spec 4.5)."""
        nd = self.nd
        nx, ny, nz = self.shape
        cb = self.vertex.const[:, a * nd:(a + 1) * nd,
                               b * nd:(b + 1) * nd].reshape(nx, ny, nz, nd, nd)
        cr = _bk.spatial_ifftn(cb, axes=(0, 1, 2), workers=self.workers)
        return mod.asarray(cr.reshape(nx, ny, nz, self.norb, self.norb, self.norb,
                                      self.norb).transpose(3, 4, 5, 6, 0, 1, 2))

    def _get_block(self, a, b):
        if self._blocks is not None:
            return self.xp.asarray(self._blocks[(a, b)])
        return self._block_rtau(a, b, self.xp)

    # -- matvec ---------------------------------------------------------------
    def matvec(self, phi_flat):
        """Apply the kernel to a flat HOST gap; returns a flat host array."""
        xp = self.xp
        ax = (2, 3, 4)
        phi = xp.asarray(np.asarray(phi_flat).reshape(self.gap_shape))
        F = xp.einsum("iljmxyzn,lmxyzn->ijxyzn", self.G2, phi)
        F0_r = None
        if self.is_ir:
            F_coeff = self.axF.fit_from_freq(F)
            F_rt = _bk.spatial_ifftn(self.axF.eval_to_tau(F_coeff), axes=ax,
                                     workers=self.workers)
            if self._Vinst_rt is not None or self._const_rt is not None:
                # the delta(tau) terms' tau integral (the bare vertex and the
                # retained IR constant): the UNREGULARIZED Matsubara sum
                # (1/beta) sum_n F(i w_n), i.e. the MIDPOINT 0.5 (F(0^+) +
                # F(0^-)) of the tau = 0 jump, evaluated exactly through the
                # fermionic basis. NOT u_zero_plus -- see
                # eliashberg_dynamic.eliashberg_kernel_ir.
                u0 = xp.asarray(self.axF.u_matsubara_sum)
                F0_r = _bk.spatial_ifftn(F_coeff @ u0, axes=ax, workers=self.workers)
        else:
            F_rt = _bk.spatial_ifftn(_ms.fermion_to_tau(F, axis=-1), axes=ax,
                                     workers=self.workers)
        # Pair legs (issue #232): the block (alpha, beta) takes its INPUT pair
        # from the row channel alpha and hands its OUTPUT pair to the column
        # channel beta, both with the phase e^{-ik.R} (a roll by +R): channel
        # m's slot (a, b) is the bond with orbital a in the origin cell and b
        # at -R_m, the bond its two-body rows (declared at -R_m) act on. See
        # the class docstring.
        acc = [None] * self.B
        acc0 = [None] * self.B
        for a in range(self.B):
            Ra = self.delta_r[a]
            F_a = F_rt if Ra == (0, 0, 0) else xp.roll(F_rt, Ra, axis=ax)
            F0_a = None
            if self._const_rt is not None:
                F0_a = F0_r if Ra == (0, 0, 0) else xp.roll(F0_r, Ra, axis=ax)
            for b in range(self.B):
                G_ab = self._get_block(a, b)
                P = -xp.einsum("abcdxyzt,bcxyzt->adxyzt", G_ab, F_a)
                acc[b] = P if acc[b] is None else acc[b] + P
                del G_ab, P
                if F0_a is not None:
                    P0 = -xp.einsum("abcdxyz,bcxyz->adxyz",
                                    xp.asarray(self._const_rt[(a, b)]), F0_a)
                    acc0[b] = P0 if acc0[b] is None else acc0[b] + P0
            del F_a, F0_a
        out_rt = None
        out0_r = None
        for b in range(self.B):
            Rb = self.delta_r[b]
            t = acc[b] if Rb == (0, 0, 0) else xp.roll(acc[b], Rb, axis=ax)
            out_rt = t if out_rt is None else out_rt + t
            if acc0[b] is not None:
                t0 = acc0[b] if Rb == (0, 0, 0) else xp.roll(acc0[b], Rb, axis=ax)
                out0_r = t0 if out0_r is None else out0_r + t0
        if self.is_ir:
            out = self.axF.tau_to_freq(_bk.spatial_fftn(out_rt, axes=ax, workers=self.workers))
            if self._Vinst_rt is not None:
                inst_r = -xp.einsum("abcdxyz,bcxyz->adxyz", self._Vinst_rt, F0_r)
                out = out + _bk.spatial_fftn(inst_r, axes=ax, workers=self.workers)[..., None]
            if out0_r is not None:
                out = out + _bk.spatial_fftn(out0_r, axes=ax, workers=self.workers)[..., None]
            out = self.beta * out
        else:
            out = _ms.tau_to_fermion(_bk.spatial_fftn(out_rt, axes=ax, workers=self.workers),
                                     axis=-1)
        return _bk.to_host(out).ravel()

    def memory_table(self):
        """The admission rows (bytes) plus the residency actually chosen."""
        return dict(self.admission.rows, residency=self.residency)


def gap_bond_projection(gap_w, view, spatial_shape):
    """Project a gap onto the bond form factors: ``psi_m = (1/N) sum_k
    e^{-i k . R_m} Delta(k)`` for every channel ``m`` (spec 4.4, 5.1).

    Convention. With the gap's Fourier convention ``Delta_ab(k) = sum_R
    e^{+ik.R} Delta_ab(R)`` (the pairing term ``sum_k Delta_ab(k) c+_{k a}
    c+_{-k b}``, the same convention the kernels act in), ``psi_m[a, b, n] =
    Delta_ab(+R_m)`` is the real-space gap amplitude of the pair with
    orbital ``a`` in the origin cell and orbital ``b`` in the cell at
    ``+R_m`` (``R_m = view.delta_r[m]``), i.e. on the bond of the Transfer
    row ``(+R_m, a, b)`` -- the bond the two-body rows DECLARED at ``+R_m``
    act on. These rows live in channel ``reverse[m]`` of the vertex (channel
    ``m`` holds the rows declared at ``-R_m``, issue #232), so ``psi_m`` is
    NOT the pair amplitude on the bond of vertex channel ``m``'s slot
    ``(a, b)`` (``a`` at the origin, ``b`` at ``-R_m``); that one is
    ``psi_{reverse[m]}[a, b]``.
    Pinned against an independent real-space reference in
    ``tests/test_bond_pairing_placement.py``.

    Parameters
    ----------
    gap_w : ndarray, shape (norb, norb, Nx, Ny, Nz, nfreq)
    view : BondSetView
    spatial_shape : tuple

    Returns
    -------
    ndarray, shape ``(B, norb, norb, nfreq)``
    """
    spatial = tuple(spatial_shape)
    if len(spatial) != 3 or not all(
            float(x).is_integer() and int(x) > 0
            for x in spatial):
        raise ValueError("gap_bond_projection: spatial_shape must be three positive integers, "
                         "got {}".format(spatial_shape))
    nx, ny, nz = (int(x) for x in spatial)
    gap = np.asarray(gap_w)
    if gap.ndim != 6:
        raise ValueError("gap_bond_projection: gap_w must be 6-D (norb, norb, Nx, Ny, Nz, nfreq), "
                         "got shape {}".format(gap.shape))
    if tuple(int(x) for x in gap.shape[2:5]) != (nx, ny, nz):
        raise ValueError("gap_bond_projection: gap_w spatial axes {} do not match spatial_shape "
                         "{}".format(tuple(gap.shape[2:5]), (nx, ny, nz)))
    n_channels = int(view.n_channels)
    if n_channels < 1 or n_channels != len(view.delta_r):
        raise ValueError("gap_bond_projection: view.n_channels ({}) must equal len(view.delta_r) "
                         "({}) and be at least 1".format(view.n_channels, len(view.delta_r)))
    kx = 2 * np.pi * np.arange(nx) / nx
    ky = 2 * np.pi * np.arange(ny) / ny
    kz = 2 * np.pi * np.arange(nz) / nz
    KX, KY, KZ = np.meshgrid(kx, ky, kz, indexing="ij")
    out = np.empty((int(view.n_channels),) + gap.shape[:2] + gap.shape[5:], complex)
    for m, R in enumerate(view.delta_r):
        ph = np.exp(-1j * (KX * R[0] + KY * R[1] + KZ * R[2]))
        out[m] = np.einsum("xyz,abxyzn->abn", ph, gap) / (nx * ny * nz)
    return out
