"""The spin-orbital bond kernels on either array module.

``so_bond.channel0_block``, ``inverse_per_sector``, ``so_bond_w_batch``
(with ``_w_kernel_dense``) and ``p_b`` compute on the array module of their
inputs, and ``PackedArrays`` holds its three sector blocks on ONE module
(numpy or CuPy). These tests run everywhere on the strict fake CuPy of
``tests/strict_device.py``: its arrays are not ``ndarray``s and, in strict
mode, any numpy function reaching one raises ``TypeError`` -- so a device
branch that still calls ``np.*`` (or converts a device array implicitly)
fails here.

* ``TestStrictFake``: the fake refuses what it must and admits what the
  allow-list or the lenient mode admits.
* ``TestNumpyUnchanged``: the host results of the four kernels are
  bitwise those of the code before the kernels became module-generic.
  The pure copies (``channel0_block``, ``p_b``) are pinned by the sha256 of
  their outputs on fixed inputs: they do no arithmetic, so their bytes do
  not depend on the numpy version or the BLAS. ``so_bond_w_batch``
  (complex matrix products) and ``inverse_per_sector`` (LAPACK inverse)
  depend on the BLAS / LAPACK numpy is linked to, so they are compared
  bitwise with a frozen copy of the earlier numpy code (:func:`_frozen_w_batch`,
  :func:`_frozen_inverse_per_sector`), run in the same process on the same
  library: platform independent, on every numpy.
* ``TestStrictDevice``: on strict device inputs every kernel returns
  device arrays equal to the host results (the same numpy arithmetic),
  ``PackedArrays`` keeps one module, ``_may_share`` answers on the device
  (also through its pointer-range fallback) and the refusal texts are the
  host ones.

Tests must run from the repository root.
"""
import hashlib
import types
import unittest

import numpy as np

from hwave.solver import backend, so_bond
from hwave.solver.hartree_fock import NonFiniteError
from hwave.solver.so_bond import PackedArrays
from tests.so_bond_fixtures import (chain_gamma, chain_plan, chain_sector_map, chain_setup,
                                    exact, random_packed)
from tests.so_bond_oracles import FIXTURE_II, FIXTURE_SZ_RING
from tests.strict_device import StrictFakeCupy, allow_numpy, is_device, strict_fake_cupy

NB = 2
NUMPY2 = int(np.__version__.split(".")[0]) >= 2

#: sha256 of the pure-copy kernel outputs (recorded on the code before the
#: kernels became module-generic; the recipe is :func:`_kernel_outputs`)
KERNEL_SHA = {
    "ii/dense/channel0_block": "6be53d3cb11353806223deb7b7e601ab2d233c202c5033c4c2d1b297d2192d96",
    "ii/dense/p_b": "8320038084a317f6b7392b1bb7bcbc18a0fa6057efaaffe4ed2718433f6c3bf4",
    "ii/dense/p_b_out": "8320038084a317f6b7392b1bb7bcbc18a0fa6057efaaffe4ed2718433f6c3bf4",
    "ring/dense/channel0_block":
        "4b87122e67fa40cfd40540520b34a10119511009354ef77a4252bf09719f1fea",
    "ring/dense/p_b": "d42617f918e3df1ec101bc26d1b4ca6c407f6465e69236561ad21c94da85c191",
    "ring/dense/p_b_out": "d42617f918e3df1ec101bc26d1b4ca6c407f6465e69236561ad21c94da85c191",
    "ring/sz_packed/channel0_block":
        "254c5a1f3af6a828898427c84dda57cd253ae2bebc46c68d6f13d3080dce5a85",
    "ring/sz_packed/p_b": "55ef5b2249988fb4e10cbacf4103e6657fe20fb068d7fa7e1566ee4972e068d8",
    "ring/sz_packed/p_b_out": "55ef5b2249988fb4e10cbacf4103e6657fe20fb068d7fa7e1566ee4972e068d8",
}
#: the kernels whose bytes depend on the BLAS / LAPACK (see the module
#: docstring): compared with the frozen copies below
BLAS_DEPENDENT = ("so_bond_w_batch", "inverse_per_sector")

#: (label, fixture, layouts); FIXTURE_II does not conserve S_z (dense only)
CASES = (("ring", FIXTURE_SZ_RING, ("dense", "sz_packed")), ("ii", FIXTURE_II, ("dense",)))


def _sha(a):
    h = hashlib.sha256()
    for b in (a.blocks if isinstance(a, PackedArrays) else (a,)):
        b = np.ascontiguousarray(b)
        h.update(str(b.dtype).encode())
        h.update(repr(b.shape).encode())
        h.update(b.tobytes())
    return h.hexdigest()


def _rand(rng, shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def _inputs(fx, layout, seed=7):
    """``(plan, gamma_b, X, Y, nd)`` of a fixture: the production vertex and
    two seeded random batches of ``NB`` slices."""
    _, topo, _ = chain_setup(fx)
    B, nd, nvol = len(topo.delta_r), fx.nd, fx.nvol
    ND = B * nd * nd
    plan = chain_plan(fx, layout, ("flex_scf",), 4, nb=NB)
    gamma = chain_gamma(fx, layout)
    if layout == "dense":
        rng = np.random.default_rng(seed)
        X, Y = _rand(rng, (NB, nvol, ND, ND)), _rand(rng, (NB, nvol, ND, ND))
    else:
        sm = chain_sector_map(fx)
        X, Y = random_packed(sm, (NB, nvol), seed), random_packed(sm, (NB, nvol), seed + 1)
    return plan, gamma, X, Y, nd


def _block_diag(fx, seed=9):
    """An S_z block-diagonal ``(NB, nvol, 2n, 2n)`` stack, well conditioned."""
    n = fx.norb_phys
    rng = np.random.default_rng(seed)
    A = np.zeros((NB, fx.nvol, 2 * n, 2 * n), dtype=np.complex128)
    A[..., :n, :n] = _rand(rng, (NB, fx.nvol, n, n)) + 3 * np.eye(n)
    A[..., n:, n:] = _rand(rng, (NB, fx.nvol, n, n)) + 3 * np.eye(n)
    return A


def _empty_like(X, xp=np):
    if isinstance(X, PackedArrays):
        return PackedArrays.zeros(X.sector_map, X.lead_shape, xp=xp)
    return xp.empty(X.shape, dtype=np.complex128)


def _kernel_outputs():
    """``{key: output}`` of the four kernels on the fixed inputs."""
    out = {}
    for label, fx, layouts in CASES:
        for layout in layouts:
            plan, gamma, X, Y, nd = _inputs(fx, layout)
            key = label + "/" + layout
            out[key + "/channel0_block"] = so_bond.channel0_block(X, nd=nd)
            out[key + "/so_bond_w_batch"] = so_bond.so_bond_w_batch(X, Y, gamma, plan=plan)
            out[key + "/p_b"] = so_bond.p_b(X, nd)
            o = _empty_like(X)
            assert so_bond.p_b(X, nd, out=o) is o
            out[key + "/p_b_out"] = o
        out[label + "/inverse_per_sector"] = so_bond.inverse_per_sector(_block_diag(fx),
                                                                        fx.norb_phys)
    return out


def _blocks(a):
    return a.blocks if isinstance(a, PackedArrays) else (a,)


# ---------------------------------------------------------------------------
# Frozen copies of the numpy kernels before they became module-generic
# (quoted from so_bond.py at caa18cd7: _w_kernel_dense, the numpy branches of
# p_b / _p_b_packed, inverse_per_sector; argument checks left out). They
# run on the BLAS of this process, so a bitwise comparison with the current
# kernels holds on every platform.
# ---------------------------------------------------------------------------

def _frozen_w_kernel_dense(X, Y, gamma_b, half):
    t = np.multiply(X, -half)
    np.add(t, Y, out=t)                                  # Y - half X
    m = np.matmul(gamma_b[None], t)
    np.matmul(m, gamma_b[None], out=t)
    return t


def _frozen_p_b(M, nd):
    npair = nd * nd
    if isinstance(M, PackedArrays):
        sm = M.sector_map
        lead = M.lead_shape
        out = PackedArrays(sm, tuple(np.empty(lead + (n, n), dtype=np.complex128)
                                     for n in sm.sizes))
        cm = so_bond._consumer_map("w_cross", sm)
        for s, cross in enumerate(cm.pb_cross):
            src = M.blocks[cm.sigmas.index(cross.source)]
            dst = out.blocks[s]
            perm = cross.perm
            slices = range(src.shape[0]) if src.ndim > 2 else (Ellipsis,)
            work = np.empty(src.shape[1:] if src.ndim > 2 else src.shape, dtype=np.complex128)
            for i in slices:
                np.take(src[i], perm, axis=-2, out=work, mode="clip")
                np.take(work, perm, axis=-1, out=dst[i], mode="clip")
            del work
        return out
    out = np.empty(M.shape, dtype=np.complex128)
    lead = M.shape[:-2]
    split = lead + (M.shape[-1] // npair, nd, nd) * 2
    src = M.reshape(split).swapaxes(-5, -4).swapaxes(-2, -1)
    np.copyto(out.reshape(split), src)
    return out


def _frozen_w_batch(X, Y, gamma_b, nd):
    """``so_bond_w_batch`` before the change: ``p_b`` of ``_w_kernel``."""
    if isinstance(X, PackedArrays):
        M = PackedArrays(X.sector_map, tuple(
            _frozen_w_kernel_dense(x, y, g, 0.5)
            for x, y, g in zip(X.blocks, Y.blocks, gamma_b.blocks)))
    else:
        M = _frozen_w_kernel_dense(X, Y, gamma_b, 0.5)
    return _frozen_p_b(M, nd)


def _frozen_inverse_per_sector(A, n):
    up, dn = slice(0, n), slice(n, 2 * n)
    out = np.zeros(A.shape, dtype=np.complex128)
    out[..., up, up] = np.linalg.inv(A[..., up, up])
    out[..., dn, dn] = np.linalg.inv(A[..., dn, dn])
    return out


def _frozen_outputs():
    """``{key: output}`` of the frozen copies of the BLAS-dependent kernels
    on the inputs of :func:`_kernel_outputs`."""
    out = {}
    for label, fx, layouts in CASES:
        for layout in layouts:
            _, gamma, X, Y, nd = _inputs(fx, layout)
            out[label + "/" + layout + "/so_bond_w_batch"] = _frozen_w_batch(X, Y, gamma, nd)
        out[label + "/inverse_per_sector"] = _frozen_inverse_per_sector(_block_diag(fx),
                                                                         fx.norb_phys)
    return out


def _same_bits(a, b):
    return all(x.shape == y.shape and x.dtype == y.dtype and x.tobytes() == y.tobytes()
               for x, y in zip(_blocks(a), _blocks(b)))


class TestStrictFake(unittest.TestCase):

    def test_refuses_numpy_functions(self):
        xp = StrictFakeCupy()
        d = xp.asarray(np.eye(2) + 1j)
        i = xp.asarray(np.array([1, 0]))
        self.assertEqual(type(d).__module__.split(".")[0], "cupy")
        self.assertFalse(isinstance(d, np.ndarray))
        calls = {"isfinite": lambda: np.isfinite(d),
                 "matmul": lambda: np.matmul(d, d),
                 "linalg.solve": lambda: np.linalg.solve(d, d),
                 "take": lambda: np.take(d, i, mode="clip"),
                 "asarray": lambda: np.asarray(d),
                 "shares_memory": lambda: np.shares_memory(d, d),
                 "shape": lambda: np.shape(d),
                 "ndim": lambda: np.ndim(d)}
        for name, call in calls.items():
            with self.subTest(name=name):
                with self.assertRaises(TypeError) as cm:
                    call()
                if name != "asarray":
                    self.assertIn("np." + name, str(cm.exception))
        with allow_numpy("shape"):
            self.assertEqual(np.shape(d), (2, 2))
            for name in ("ndim", "isfinite", "take", "asarray"):
                with self.subTest(allowed="shape", name=name):
                    with self.assertRaises(TypeError):
                        calls[name]()
        with self.assertRaises(TypeError):
            np.shape(d)                                   # the context is closed
        # operators, methods and the module work on the device data
        self.assertTrue(is_device(d @ d) and is_device(d * 2) and is_device(-d.conj().T))
        self.assertTrue(np.array_equal(xp.asnumpy(xp.linalg.inv(d)),
                                       np.linalg.inv(np.eye(2) + 1j)))
        self.assertTrue(xp.asnumpy(xp.all(xp.isfinite(d))))
        # host operands are refused everywhere
        h = np.ones((2, 2))
        for name, call in (("operator", lambda: d + h), ("module", lambda: xp.matmul(d, h)),
                           ("assignment", lambda: d.__setitem__(0, h[0])),
                           ("index", lambda: d[np.array([0])])):
            with self.subTest(host=name):
                with self.assertRaises(TypeError):
                    call()
        with self.assertRaises(TypeError):
            xp.take(d, i, mode="clip")                    # cupy.take has no mode
        self.assertEqual([t[0] for t in xp.transfers], ["h2d", "h2d", "d2h", "d2h"])

    def test_zero_d_results_stay_on_device(self):
        """Scalar indexing, iteration and full reductions give 0-d DEVICE
        arrays (as CuPy's), so no host value leaks out of them."""
        for strict in (True, False):
            xp = StrictFakeCupy(strict=strict)
            d = xp.asarray(np.array([1.0, 2.0, 3.0]))
            parts = {"index": d[0], "iteration": list(d)[1], "xp.max": xp.max(d),
                     "method sum": d.sum(), "method all": d.all(),
                     "linalg.norm": xp.linalg.norm(d)}
            for name, v in parts.items():
                with self.subTest(strict=strict, result=name):
                    self.assertTrue(is_device(v), type(v))
                    self.assertEqual(v.ndim, 0)
            host = np.ones(3)
            refused = {"np.array(list(d))": lambda: np.array(list(d)),
                       "host * xp.max(d)": lambda: host * xp.max(d),
                       "xp.max(d) * host": lambda: xp.max(d) * host}
            if strict:
                refused["np.isfinite(d[0])"] = lambda: np.isfinite(d[0])
            else:
                self.assertTrue(is_device(np.isfinite(d[0])))
            for name, call in refused.items():
                with self.subTest(strict=strict, refused=name):
                    with self.assertRaises(TypeError):
                        call()
            self.assertEqual(float(xp.asnumpy(xp.max(d))), 3.0)

    def test_host_pulls(self):
        """``item``, ``tolist``, ``tobytes`` and the scalar conversions copy
        device data to the host: refused in strict mode unless allow-listed
        by name, recorded as device-to-host transfers otherwise."""
        pulls = {"__float__": lambda v: float(v), "__int__": lambda v: int(v),
                 "__complex__": lambda v: complex(v), "__bool__": lambda v: bool(v),
                 "__index__": lambda v: [0, 1][v], "item": lambda v: v.item(),
                 "tolist": lambda v: v.tolist(), "tobytes": lambda v: v.tobytes()}
        for name, pull in pulls.items():
            with self.subTest(mode="strict", pull=name):
                xp = StrictFakeCupy()
                v = xp.asarray(np.array(1))
                xp.reset()
                with self.assertRaises(TypeError) as cm:
                    pull(v)
                self.assertIn(name, str(cm.exception))
                other = next(n for n in pulls if n != name)
                with allow_numpy(other), self.assertRaises(TypeError):
                    pull(v)
                with allow_numpy(name):
                    self.assertEqual(pull(v), pull(np.array(1)))
                self.assertEqual(xp.transfers, [("d2h", (), 8)])
            with self.subTest(mode="lenient", pull=name):
                xp = StrictFakeCupy(strict=False)
                v = xp.asarray(np.array(1))
                xp.reset()
                self.assertEqual(pull(v), pull(np.array(1)))
                self.assertEqual((xp.transfers, xp.to_host), ([("d2h", (), 8)], 1))

    def test_ufunc_allow_list_keys_on_the_method(self):
        xp = StrictFakeCupy()
        d = xp.asarray(np.arange(3.0))
        with allow_numpy("add"):
            self.assertTrue(is_device(np.add(d, d)))
            for call in (lambda: np.add.reduce(d), lambda: np.add.outer(d, d)):
                with self.assertRaises(TypeError) as cm:
                    call()
                self.assertIn("np.add.", str(cm.exception))
        with allow_numpy("add.reduce"):
            self.assertTrue(is_device(np.add.reduce(d)))
            with self.assertRaises(TypeError):
                np.add(d, d)

    def test_numpy_scalar_on_the_left(self):
        """Strict mode refuses a numpy scalar left of a device array (it
        reaches ``__array_ufunc__``); a Python scalar, or the device array
        first, is accepted. Lenient mode forwards it."""
        xp = StrictFakeCupy()
        d = xp.asarray(np.arange(3.0))
        with self.assertRaises(TypeError):
            np.float64(2.0) * d
        self.assertTrue(is_device(2.0 * d) and is_device(d * np.float64(2.0)))
        lenient = StrictFakeCupy(strict=False)
        self.assertTrue(is_device(np.float64(2.0) * lenient.asarray(np.arange(3.0))))

    def test_attribute_allow_list(self):
        """Only the listed ``ndarray`` methods reach the device data through
        attribute access; the attributes that hand out host data (``flat``,
        ``dumps``, ``dump``, ``tofile``, ``ctypes``, ...) and every unknown
        name are refused (``AttributeError``) in both modes."""
        for strict in (True, False):
            xp = StrictFakeCupy(strict=strict)
            d = xp.asarray(np.arange(6.0).reshape(2, 3))
            xp.reset()
            for name in ("flat", "dumps", "dump", "tofile", "ctypes", "base",
                         "__array_interface__", "setflags", "byteswap", "no_such_name"):
                with self.subTest(strict=strict, refused=name):
                    with self.assertRaises(AttributeError) as cm:
                        getattr(d, name)
                    self.assertFalse(hasattr(d, name))
                    if not name.startswith("__"):
                        self.assertIn("allow-list", str(cm.exception))
            for name, call in (("sum", lambda: d.sum(axis=0)), ("max", lambda: d.max()),
                               ("min", lambda: d.min(axis=1)), ("all", lambda: d.all()),
                               ("any", lambda: d.any()), ("argmin", lambda: d.argmin()),
                               ("ravel", lambda: d.ravel()), ("squeeze", lambda: d.squeeze())):
                with self.subTest(strict=strict, allowed=name):
                    self.assertTrue(is_device(call()))
            self.assertEqual(xp.transfers, [])

    def test_host_index_arrays(self):
        """A host integer index array is refused, also in lenient mode;
        ``allow_numpy("host_index")`` admits it as CuPy does (an implicit
        host -> device copy of the index, recorded)."""
        for strict in (True, False):
            xp = StrictFakeCupy(strict=strict)
            d = xp.asarray(np.arange(6.0))
            idx = np.array([4, 1])
            xp.reset()
            with self.subTest(strict=strict):
                with self.assertRaises(TypeError):
                    d[idx]
                with allow_numpy("host_index"):
                    got = d[idx]
                    with self.assertRaises(TypeError):
                        d + np.ones(6)                    # only indices are admitted
                self.assertTrue(is_device(got))
                self.assertEqual(float(xp.asnumpy(got)[0]), 4.0)
                self.assertEqual(xp.transfers[0], ("h2d", (2,), 16))
                self.assertTrue(is_device(d[xp.asarray(idx)]))

    def test_lenient_asnumpy_of_host_input_counts(self):
        xp = StrictFakeCupy(strict=False)
        xp.asnumpy(np.ones(2))
        self.assertEqual((xp.to_host, xp.transfers), (1, []))

    def test_lenient_forwards(self):
        xp = StrictFakeCupy(strict=False)
        a = np.eye(2) + 1j
        d = xp.asarray(a)
        i = xp.asarray(np.array([1, 0]))
        self.assertTrue(is_device(np.isfinite(d)))
        self.assertTrue(np.array_equal(xp.asnumpy(np.matmul(d, d)), a @ a))
        self.assertTrue(np.array_equal(xp.asnumpy(np.linalg.solve(d, d)),
                                       np.linalg.solve(a, a)))
        self.assertTrue(np.array_equal(xp.asnumpy(np.take(d, i, axis=0, mode="clip")),
                                       a[[1, 0]]))
        self.assertTrue(np.shares_memory(d, d))
        self.assertEqual(np.shape(d), (2, 2))
        with self.assertRaises(TypeError):
            np.asarray(d)
        with self.assertRaises(TypeError):
            np.matmul(d, np.ones((2, 2)))

    def test_patches_the_backend(self):
        with strict_fake_cupy() as xp:
            self.assertIs(backend.get_backend(True)[0], xp)
            d = xp.zeros((2,), dtype=np.complex128)
            self.assertIs(backend.array_module_of(d), xp)
            self.assertTrue(np.array_equal(backend.to_host(d), np.zeros(2)))
            host = np.empty(2, dtype=np.complex128)
            d.get(out=host)
            d.set(np.ones(2, dtype=np.complex128))
        self.assertEqual([t[0] for t in xp.transfers], ["d2h", "d2h", "h2d"])


class TestNumpyUnchanged(unittest.TestCase):

    def test_pure_copy_rows(self):
        """The pure copies (channel 0, ``p_b``) against their recorded
        sha256: no arithmetic, so the same bytes on every numpy and BLAS."""
        got = _kernel_outputs()
        rows = {k for k in got if k.split("/")[-1] not in BLAS_DEPENDENT}
        self.assertEqual(sorted(rows), sorted(KERNEL_SHA))
        for key, want in KERNEL_SHA.items():
            with self.subTest(key=key):
                self.assertEqual(_sha(got[key]), want)

    def test_blas_rows_equal_the_frozen_numpy_code(self):
        """``so_bond_w_batch`` and ``inverse_per_sector`` bitwise equal to the
        frozen copy of the earlier numpy code, on the same BLAS."""
        got = _kernel_outputs()
        want = _frozen_outputs()
        self.assertEqual(sorted(want),
                         sorted(k for k in got if k.split("/")[-1] in BLAS_DEPENDENT))
        for key, w in want.items():
            with self.subTest(key=key):
                self.assertTrue(_same_bits(got[key], w), key)

    def test_the_frozen_comparison_sees_a_reassociation(self):
        """Non-vacuity: ``Gamma ((Y - X/2) Gamma)`` instead of ``(Gamma (Y -
        X/2)) Gamma`` changes the bytes of ``so_bond_w_batch``."""
        from unittest import mock

        def reassociated(X, Y, gamma_b, half):
            t = np.multiply(X, -half)
            np.add(t, Y, out=t)
            return np.matmul(gamma_b[None], np.matmul(t, gamma_b[None]))
        want = _frozen_outputs()
        with mock.patch.object(so_bond, "_w_kernel_dense", reassociated):
            got = _kernel_outputs()
        changed = [k for k in want if k.endswith("so_bond_w_batch")
                   and not _same_bits(got[k], want[k])]
        self.assertTrue(changed, "the reassociation left every w_batch row bitwise equal")


class TestStrictDevice(unittest.TestCase):

    def _same(self, got, want, *, exact_bits=True):
        """``got`` (device) equals ``want`` (host): bitwise; for the rows with
        matrix products (``exact_bits=False``) on numpy < 2 to 1e-14
        relative, a margin kept for the OpenBLAS builds of that CI leg (the
        fake and the host run the same numpy code on differently allocated
        operands)."""
        self.assertEqual(isinstance(got, PackedArrays), isinstance(want, PackedArrays))
        for g, w in zip(_blocks(got), _blocks(want)):
            self.assertTrue(is_device(g), type(g))
            h = backend.to_host(g)
            if exact_bits or NUMPY2:
                self.assertTrue(np.array_equal(h, w))
            else:
                scale = max(float(np.max(np.abs(w))), 1.0) if w.size else 1.0
                self.assertLessEqual(float(np.max(np.abs(h - w))) if w.size else 0.0,
                                     1e-14 * scale)

    def test_kernels_match_host(self):
        for label, fx, layouts in CASES:
            for layout in layouts:
                with self.subTest(fixture=label, layout=layout):
                    plan, gamma, X, Y, nd = _inputs(fx, layout)
                    want_c0 = so_bond.channel0_block(X, nd=nd)
                    want_w = so_bond.so_bond_w_batch(X, Y, gamma, plan=plan)
                    want_pb = so_bond.p_b(X, nd)
                    with strict_fake_cupy() as xp:
                        Xd, Yd, Gd = (so_bond.on_module(a, xp) for a in (X, Y, gamma))
                        self._same(so_bond.channel0_block(Xd, nd=nd), want_c0)
                        self._same(so_bond.so_bond_w_batch(Xd, Yd, Gd, plan=plan), want_w,
                                   exact_bits=False)
                        o = _empty_like(X, xp)
                        self.assertIs(so_bond.so_bond_w_batch(Xd, Yd, Gd, plan=plan, out=o), o)
                        self._same(o, want_w, exact_bits=False)
                        self._same(so_bond.p_b(Xd, nd), want_pb)
                        o = _empty_like(X, xp)
                        self.assertIs(so_bond.p_b(Xd, nd, out=o), o)
                        self._same(o, want_pb)
                        if layout == "dense":
                            # a non-contiguous out (the strided branch)
                            big = xp.zeros(X.shape[:-1] + (2 * X.shape[-1],),
                                           dtype=np.complex128)
                            view = big[..., ::2]
                            so_bond.p_b(Xd, nd, out=view)
                            self.assertTrue(np.array_equal(backend.to_host(view), want_pb))
                        # the inputs stay on the device and unchanged
                        for d, h in ((Xd, X), (Yd, Y), (Gd, gamma)):
                            for db, hb in zip(_blocks(d), _blocks(h)):
                                self.assertTrue(np.array_equal(backend.to_host(db), hb))
            with self.subTest(fixture=label, kernel="inverse_per_sector"):
                A = _block_diag(fx)
                want = so_bond.inverse_per_sector(A, fx.norb_phys)
                with strict_fake_cupy() as xp:
                    Ad = xp.asarray(A)
                    self._same(so_bond.inverse_per_sector(Ad, fx.norb_phys), want,
                               exact_bits=False)
                    self.assertTrue(np.array_equal(xp.asnumpy(Ad), A))

    def test_packed_device_p_b_caches_the_permutation(self):
        plan, gamma, X, Y, nd = _inputs(FIXTURE_SZ_RING, "sz_packed")
        with strict_fake_cupy() as xp:
            Xd = so_bond.on_module(X, xp)
            xp.reset()
            so_bond.p_b(Xd, nd)
            first = list(xp.transfers)
            so_bond.p_b(Xd, nd)
            so_bond.channel0_block(Xd)
            second = list(xp.transfers[len(first):])
        # the permutations go to the device once per (sector map, module);
        # the channel-0 index once; no array of the payload's size moves
        self.assertTrue(all(t[0] == "h2d" and len(t[1]) == 1 for t in first + second))
        self.assertEqual(len(first), 3)
        self.assertEqual(len(second), 3)                 # the channel-0 prefixes only

    def test_device_index_cache_device_id_and_release(self):
        """The cached device index arrays are per (sector map, module,
        current device); ``release_device_indices(xp)`` drops those of the
        module (and only those), so the next use transfers again."""
        plan, gamma, X, Y, nd = _inputs(FIXTURE_SZ_RING, "sz_packed")
        with strict_fake_cupy() as xp:
            other = StrictFakeCupy()
            Xd, Xo = so_bond.on_module(X, xp), so_bond.on_module(X, other)
            so_bond.p_b(Xd, nd)
            so_bond.p_b(Xo, nd)
            device = [0]
            xp.cuda.runtime.getDevice = lambda: device[0]
            xp.reset()
            so_bond.p_b(Xd, nd)
            self.assertEqual(len(xp.transfers), 3)        # the key now carries device 0
            xp.reset()
            so_bond.p_b(Xd, nd)
            self.assertEqual(xp.transfers, [])
            device[0] = 1
            so_bond.p_b(Xd, nd)
            self.assertEqual(len(xp.transfers), 3)        # another device: transferred again
            dropped = so_bond.release_device_indices(xp)
            self.assertEqual(dropped, 8 * sum(X.sector_map.sizes))
            self.assertEqual(so_bond.release_device_indices(xp), 0)
            xp.reset()
            so_bond.p_b(Xd, nd)
            self.assertEqual(len(xp.transfers), 3)
            other.reset()
            so_bond.p_b(Xo, nd)
            self.assertEqual(other.transfers, [])         # the other module kept its copies
            so_bond.release_device_indices(xp)
            so_bond.release_device_indices(other)

    def test_refusals_on_device(self):
        plan, gamma, X, Y, nd = _inputs(FIXTURE_SZ_RING, "dense")
        with strict_fake_cupy() as xp:
            Xd, Yd, Gd = (so_bond.on_module(a, xp) for a in (X, Y, gamma))
            with self.assertRaisesRegex(ValueError, exact("p_b: out shares memory with M")):
                so_bond.p_b(Xd, nd, out=Xd)
            with self.assertRaisesRegex(ValueError, exact(
                    "p_b: out is on the array module numpy, M on cupy")):
                so_bond.p_b(Xd, nd, out=np.empty(X.shape, dtype=np.complex128))
            with self.assertRaisesRegex(ValueError, exact(
                    "so_bond_w_batch: Y is on the array module numpy, X on cupy")):
                so_bond.so_bond_w_batch(Xd, Y, Gd, plan=plan)
            with self.assertRaisesRegex(ValueError, exact(
                    "so_bond_w_batch: out shares memory with Y")):
                so_bond.so_bond_w_batch(Xd, Yd, Gd, plan=plan, out=Yd)
            bad = Xd.copy()
            bad[0, 0, 0, 0] = np.nan
            with self.assertRaisesRegex(NonFiniteError, exact(
                    "so_bond_w_batch: X has non-finite entries")):
                so_bond.so_bond_w_batch(bad, Yd, Gd, plan=plan)
            with self.assertRaisesRegex(ValueError, "^p_b: M must be a complex128 .* got "
                                                    r"complex64 \(2,"):
                so_bond.p_b(Xd.astype(np.complex64), nd)
        plan, gamma, X, Y, nd = _inputs(FIXTURE_SZ_RING, "sz_packed")
        with strict_fake_cupy() as xp:
            Xd, Gd = so_bond.on_module(X, xp), so_bond.on_module(gamma, xp)
            with self.assertRaisesRegex(ValueError, exact(
                    "so_bond_w_batch: Y is on the array module numpy, X on cupy")):
                so_bond.so_bond_w_batch(Xd, Y, Gd, plan=plan)
            with self.assertRaisesRegex(ValueError, exact(
                    "p_b: out is on the array module numpy, M on cupy")):
                so_bond.p_b(Xd, nd, out=PackedArrays.zeros(X.sector_map, X.lead_shape))
            with self.assertRaisesRegex(ValueError, exact("p_b: out shares memory with M")):
                so_bond.p_b(Xd, nd, out=Xd)

    def test_packed_arrays_module_rules(self):
        sm = chain_sector_map(FIXTURE_SZ_RING)
        host = random_packed(sm, (2,), 3)
        self.assertIs(host.xp, np)
        with strict_fake_cupy() as xp:
            dev = so_bond.on_module(host, xp)
            self.assertIs(dev.xp, xp)
            self.assertTrue(all(is_device(b) for b in dev.blocks))
            self.assertEqual(dev.nbytes, host.nbytes)
            self.assertEqual(dev.lead_shape, (2,))
            with self.assertRaisesRegex(ValueError, exact(
                    "PackedArrays: blocks on different array modules (numpy, cupy)")):
                PackedArrays(sm, (host.blocks[0], dev.blocks[1], host.blocks[2]))
            with self.assertRaisesRegex(ValueError, exact(
                    "PackedArrays: blocks on different array modules (cupy, numpy)")):
                PackedArrays(sm, (dev.blocks[0], dev.blocks[1], host.blocks[2]))
            with self.assertRaisesRegex(ValueError, exact(
                    "PackedArrays: block 1 (sector '+1') must be a complex128 ndarray, got "
                    "complex64")):
                PackedArrays(sm, (dev.blocks[0], dev.blocks[1].astype(np.complex64),
                                  dev.blocks[2]))
            z = PackedArrays.zeros(sm, (2,), xp=xp)
            self.assertIs(z.xp, xp)
            self.assertTrue(all(is_device(b) and not xp.asnumpy(xp.any(b)) for b in z.blocks))
            want = host.to_dense()
            got = dev.to_dense()
            self.assertTrue(is_device(got))
            self.assertTrue(np.array_equal(backend.to_host(got), want))
            out = xp.full(want.shape, 5.0 + 0j)
            self.assertIs(dev.to_dense(out=out), out)
            self.assertTrue(np.array_equal(backend.to_host(out), want))
            with self.assertRaisesRegex(ValueError, "^PackedArrays.to_dense: out must be a "
                                                    "complex128 array of shape"):
                dev.to_dense(out=np.zeros(want.shape, dtype=np.complex128))
            back = so_bond.on_module(dev, np)
            self.assertIs(back.xp, np)
            self.assertTrue(all(np.array_equal(b, h) for b, h in zip(back.blocks,
                                                                      host.blocks)))
            dense = xp.asarray(want)
            self.assertIs(so_bond.on_module(dense, xp), dense)
            self.assertTrue(np.array_equal(so_bond.on_module(dense, np), want))
        self.assertIs(so_bond.on_module(want, np), want)
        self.assertIs(PackedArrays.zeros(sm, (1,)).xp, np)

    def test_inverse_leak_text_on_device(self):
        A = _block_diag(FIXTURE_SZ_RING)
        A[0, 0, 0, -1] = 1e-3
        n = FIXTURE_SZ_RING.norb_phys
        with self.assertRaises(ValueError) as host:
            so_bond.inverse_per_sector(A, n)
        self.assertIn("inverse_per_sector: off-sector leak", str(host.exception))
        with strict_fake_cupy() as xp:
            with self.assertRaises(ValueError) as dev:
                so_bond.inverse_per_sector(xp.asarray(A), n)
        self.assertEqual(str(dev.exception), str(host.exception))

    def test_flex_sector_inverse_on_device(self):
        from hwave.solver.flex import FLEX
        fx = FIXTURE_SZ_RING
        A = _block_diag(fx)
        me = types.SimpleNamespace(norb=fx.norb_phys, _so_dyson_where="the test")
        want = FLEX._so_sector_inverse(me, A)
        bad = A.copy()
        bad[0, 0, -1, 0] = 2e-3
        with self.assertRaises(ValueError) as host:
            FLEX._so_sector_inverse(me, bad)
        with strict_fake_cupy() as xp:
            self._same(FLEX._so_sector_inverse(me, xp.asarray(A)), want, exact_bits=False)
            with self.assertRaises(ValueError) as dev:
                FLEX._so_sector_inverse(me, xp.asarray(bad))
        self.assertEqual(str(dev.exception), str(host.exception))

    def test_may_share(self):
        a = np.zeros((4, 4), dtype=np.complex128)
        self.assertTrue(so_bond._may_share(a, a[1:]))
        self.assertFalse(so_bond._may_share(a, a.copy()))
        with strict_fake_cupy() as xp:
            d = xp.asarray(a)
            other = xp.zeros((4, 4), dtype=np.complex128)
            self.assertFalse(so_bond._may_share(d, a))   # different modules
            for label, fn in (("module", None), ("not implemented", "raise"),
                              ("absent", "absent")):
                with self.subTest(shares_memory=label):
                    if fn == "raise":
                        def refuse(*_a, **_k):
                            raise NotImplementedError("bounded")
                        xp.shares_memory = refuse
                    elif fn == "absent":
                        xp.shares_memory = None
                    self.assertTrue(so_bond._may_share(d, d[1:]))
                    self.assertTrue(so_bond._may_share(d[:, 1], d[::-1]))
                    self.assertFalse(so_bond._may_share(d, other))
                    self.assertFalse(so_bond._may_share(d[:2], d[2:]))
                    self.assertFalse(so_bond._may_share(d[:0], d))


if __name__ == "__main__":
    unittest.main()
