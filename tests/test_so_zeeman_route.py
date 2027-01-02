"""Spin-polarized states through the spin-orbital path (issue #88, PR 0).

A Zeeman field ``h`` (spin up shifted by ``+h``, spin down by ``-h``) can
reach a spin-orbital calculation (``[mode] enable_spin_orbital = true``)
along two routes:

* **Route 1 ("transfer")** -- the field is written into the Transfer file
  as on-site entries on the interleaved spin-orbital indices
  ``2a+1`` (``+h``) and ``2a+2`` (``-h``);
* **Route 2 ("extern")** -- an ``Extern`` file in PHYSICAL orbital indices
  ``1..norb_phys``, scaled by ``[mode.param] coeff_extern``; the spin sign
  comes from ``sigma^z``.

What this module pins:

* :class:`TestRPARoutes` -- the two routes give the same RPA chi0q and chiq
  (gate 0-E1); a spin-orbital RPA chi0 equals the non-spin-orbital
  spin-diagonal one block by block (0-E2), and so does chi for an on-site
  ``CoulombInter`` model; an Extern index outside ``1..norb_phys`` (or an
  Extern file whose header declares another orbital count) is refused
  instead of being dropped without a word.
* :class:`TestFlexRoutes` -- the spin-orbital Hartree-Fock FLEX accepts
  Extern (0-F1): one map and the converged state agree with the Transfer
  route; the keys are case-insensitive through ``hwave.qlms.run``; the
  non-spin-orbital Hartree-Fock FLEX still refuses an external field.
* :class:`TestScBand` -- the spin-orbital Eliashberg front end (``hwave_sc``)
  accepts Extern: its epsilon(k) equals the spinful RPA H0(k) with Extern;
  the two routes add (with a WARNING); a zero ``coeff_extern`` gives the
  Transfer band; the keys are case-insensitive; a bad Extern index or
  header is refused in calc, load and flex modes before any heavy work; the
  dynamic solver issues no false "Extern is ignored" WARNING and agrees
  between the routes.
* :class:`TestScSpectrum` -- a Zeeman field without spin-orbit coupling
  conserves S_z: the static spectrum is the union of the three pair-S_z
  sector spectra (gate 0-S1), and the two routes give the same spectrum.
* :class:`TestFieldLimit` -- the weak-field limit (gate 0-S3): along
  h = 0 .. 4e-3 every tracked eigenvalue moves as ``a h + b h^2``; among the
  leading isolated clusters an SU(2) triplet splits into slopes ``0`` and
  ``+-a`` and a singlet does not move at first order.
* :class:`TestSzReport` -- the S_z weights of a gap sum to 1, are one-hot on
  pure up-up / down-down / singlet / S_z = 0 triplet gaps, and refine the
  psi/d weights (0-S4); the S_z-conservation residual is exactly 0 for a
  Zeeman field without spin-orbit coupling, and with it the WARNING fires
  once; the report reaches the log and the static and dynamic archives.
* :class:`TestGeneralExtern` -- a general Extern table (R != 0 with its
  Hermitian partner at -R, off-diagonal, complex, orbital dependent,
  ``coeff_extern = 0.7``, on a 4 x 3 lattice) gives the same band in
  hwave_sc, the RPA and the Hartree-Fock FLEX, and equals the Transfer rows
  ``+-coeff_extern H_ab(R)`` on ``2a + s + 1`` built independently in the
  test.
* :class:`TestFlexToScExternEndToEnd` -- FLEX archives of either route are
  accepted by hwave_sc in flex mode (static and dynamic) on the same route;
  the routes give the same eigenvalues and S_z weights, the gap archive
  records the FLEX mu, and a consumer on the other route is refused.
* :class:`TestEpsilonKNotInPlace` -- adding the field leaves the stored band
  and a caller's ``trans_mod`` untouched; a repeated call gives the same
  H0(k).

Every run goes through the public entry :func:`hwave.qlms.run` (or, for the
Eliashberg chi0, :func:`hwave.sc._calc_chi0q_internal`), with fixtures
written to a temporary directory.
"""
import contextlib
import logging
import os
import shutil
import tempfile
import unittest
from unittest import mock

import numpy as np

import hwave.qlmsio.wan90 as wan90
import tests.test_sc_spin_orbital as S        # the shared two-orbital model
from hwave.solver.eliashberg import static as sc_static
from tests import so_zero_field
from tests.bit_identity import assert_same_values
from tests.so_run_compare import assignment_max
from tests.solver_checks import solver_checks_only

_HERE = os.path.dirname(os.path.abspath(__file__))
_SPIN_DIR = os.path.join(_HERE, "equivalence_input", "spin")

#: Zeeman field of every fixture
_H = 0.1


@contextlib.contextmanager
def _quiet():
    prev = logging.root.manager.disable
    logging.disable(logging.WARNING)
    try:
        yield
    finally:
        logging.disable(prev)


# ---------------------------------------------------------------- file I/O

def _read_w90_rows(path):
    """``(header_dim, nrpts, ndegen_lines, rows)`` of a sparse W90-like file;
    each row is ``(Rx, Ry, Rz, i, j, re, im)`` with 1-based ``i, j``."""
    with open(path) as f:
        lines = [s.strip() for s in f.readlines()]
    dim, nr = int(lines[1]), int(lines[2])
    nskip = -(-nr // 15)
    deg = lines[3:3 + nskip]
    rows = []
    for ln in lines[3 + nskip:]:
        if not ln:
            continue
        v = ln.split()
        rows.append(tuple(int(x) for x in v[:5]) + (float(v[5]), float(v[6])))
    return dim, nr, deg, rows


def _write_w90_file(path, header_dim, rows, head="generated"):
    """Write ``rows`` in the sparse W90-like format (degeneracy 1 for every
    distinct R vector, in order of first appearance)."""
    rvecs = []
    for r in rows:
        if r[:3] not in rvecs:
            rvecs.append(r[:3])
    nr = max(1, len(rvecs))
    with open(path, "w") as f:
        f.write("{}\n{}\n{}\n".format(head, header_dim, nr))
        for i in range(0, nr, 15):
            f.write(" ".join(["1"] * min(15, nr - i)) + "\n")
        for r in rows:
            f.write("  %d %d %d %d %d  %.12f  %.12f\n" % r)
    return path


def _write_w90(d, header_dim, rows, name="extern.dat"):
    """An Extern-style file in ``d``; returns its path."""
    return _write_w90_file(os.path.join(d, name), header_dim, rows, head="Extern")


def _write_geom(path, centers):
    with open(path, "w") as f:
        f.write("1.0 0.0 0.0\n0.0 1.0 0.0\n0.0 0.0 1.0\n%d\n" % len(centers))
        for c in centers:
            f.write("%.12f %.12f %.12f\n" % tuple(c))


def _read_geom_centers(path):
    with open(path) as f:
        lines = [s.strip() for s in f.readlines()]
    n = int(lines[3])
    return [tuple(float(x) for x in lines[4 + i].split()) for i in range(n)]


def _interleave_rows(rows):
    """Physical-orbital rows -> the spin-diagonal spin-orbital copy on the
    interleaved 1-based file index ``2a + s + 1``."""
    out = []
    for (rx, ry, rz, i, j, re, im) in rows:
        for s in (0, 1):
            out.append((rx, ry, rz, 2 * (i - 1) + s + 1, 2 * (j - 1) + s + 1, re, im))
    return out


def _zeeman_transfer_rows(norb_phys, h):
    """Route 1: the on-site +h (up) / -h (down) rows of every orbital."""
    rows = []
    for a in range(norb_phys):
        rows.append((0, 0, 0, 2 * a + 1, 2 * a + 1, h, 0.0))
        rows.append((0, 0, 0, 2 * a + 2, 2 * a + 2, -h, 0.0))
    return rows


# ---------------------------------------------------------------- runners

def _run(d, mode, param, interaction, output, enable_spin_orbital, extra_mode=None):
    """One ``hwave.qlms.run`` call; returns the loaded output archives (and
    ``"status"``, the value ``run`` returns)."""
    import hwave.qlms as qlms
    out_dir = os.path.join(d, "output")
    mode_tbl = {"mode": mode, "enable_spin_orbital": enable_spin_orbital,
                "param": dict(param)}
    mode_tbl.update(extra_mode or {})
    inter = {"path_to_input": d}
    inter.update(interaction)
    inp = {"log": {"print_level": 0},
           "mode": mode_tbl,
           "file": {"input": {"path_to_input": d, "interaction": inter},
                    "output": dict(output, path_to_output=out_dir)}}
    with _quiet():
        status = qlms.run(input_dict=inp)
    res = {"status": status}
    for key, fname in output.items():
        with np.load(os.path.join(out_dir, fname)) as z:
            res[key] = np.array(z[key])
    return res


def _so_1orb_fixture(d, route, h=_H, extern_rows=None, extern_header_dim=1,
                     u=1.0, extern_key="Extern"):
    """The 0-E1 fixture: ``transfer_spinful.dat`` (one physical orbital,
    complex SOC 0.35+0.15i) on ``geom_so.dat``, CoulombIntra ``u``.

    ``route = "transfer"`` appends the +-h rows to the Transfer file (the
    file has no on-site diagonal rows to collide with); ``"extern"`` writes
    an Extern file in physical indices (``extern_rows`` default: ``H_11(0) =
    h``). Returns the interaction table of the run."""
    dim, _nr, _deg, rows = _read_w90_rows(os.path.join(_SPIN_DIR, "transfer_spinful.dat"))
    assert dim == 2 and not any(r[:3] == (0, 0, 0) and r[3] == r[4] for r in rows)
    if route == "transfer":
        rows = rows + _zeeman_transfer_rows(1, h)
    _write_w90_file(os.path.join(d, "transfer.dat"), dim, rows, head="Transfer")
    shutil.copy(os.path.join(_SPIN_DIR, "geom_so.dat"), os.path.join(d, "geom.dat"))
    _write_w90_file(os.path.join(d, "coulombintra.dat"), 1,
                    [(0, 0, 0, 1, 1, u, 0.0)], head="CoulombIntra")
    inter = {"Geometry": "geom.dat", "Transfer": "transfer.dat",
             "CoulombIntra": "coulombintra.dat"}
    if route == "extern":
        if extern_rows is None:
            extern_rows = [(0, 0, 0, 1, 1, h, 0.0)]
        _write_w90(d, extern_header_dim, extern_rows)
        inter[extern_key] = "extern.dat"
    else:
        assert route == "transfer", route
    return inter


def _so_2orb_fixture(d, route, types=("CoulombIntra",)):
    """The 0-E2 fixture, in the spin-orbital encoding: a generated
    4-spin-orbital geometry (the centres of ``tests/equivalence_input/spin/
    geom.dat``, each twice) and an interleaved copy of its 2-orbital
    ``transfer.dat``; the field is ``extern_zeeman.dat`` (route "extern",
    ``H_aa(0) = 0.1``) or the equivalent Transfer rows. No SOC."""
    centers = _read_geom_centers(os.path.join(_SPIN_DIR, "geom.dat"))
    _write_geom(os.path.join(d, "geom.dat"), [c for c in centers for _s in (0, 1)])
    dim, _nr, _deg, rows = _read_w90_rows(os.path.join(_SPIN_DIR, "transfer.dat"))
    rows = _interleave_rows(rows)
    if route == "transfer":
        rows = rows + _zeeman_transfer_rows(dim, _H)
    _write_w90_file(os.path.join(d, "transfer.dat"), 2 * dim, rows, head="Transfer")
    inter = {"Geometry": "geom.dat", "Transfer": "transfer.dat"}
    if route == "extern":
        shutil.copy(os.path.join(_SPIN_DIR, "extern_zeeman.dat"), os.path.join(d, "extern.dat"))
        inter["Extern"] = "extern.dat"
    _add_2orb_interactions(d, inter, types)
    return inter


def _add_2orb_interactions(d, inter, types):
    src = {"CoulombIntra": "coulombintra.dat", "CoulombInter": "onsite_inter.dat"}
    for t in types:
        shutil.copy(os.path.join(_SPIN_DIR, src[t]), os.path.join(d, src[t]))
        inter[t] = src[t]


_E1_PARAM = {"T": 0.5, "filling": 0.4, "Nmat": 16,
             "matsubara_frequency": "all", "coeff_extern": 1.0}
_E2_PARAM = {"T": 1.0, "filling": 0.4, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
             "Nmat": 16, "matsubara_frequency": "all", "coeff_extern": 1.0}


class _TmpDirs:
    """Fresh temporary directories, removed at exit of the ``with`` block."""

    def __init__(self):
        self.dirs = []

    def new(self):
        d = tempfile.mkdtemp(prefix="so_zeeman_")
        self.dirs.append(d)
        return d

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        for d in self.dirs:
            shutil.rmtree(d, ignore_errors=True)


def _rpa_so(route, extern_rows=None, cell=(4, 1, 1), sub_shape=None,
            extern_header_dim=1, assert_no_sublattice=False, extern_key="Extern"):
    """Spin-orbital RPA (general, ring) on the 0-E1 fixture through
    ``hwave.qlms.run``; returns ``{"chi0q", "chiq"}``. ``sub_shape = None``
    omits ``SubShape`` (no sublattice); ``extern_header_dim`` is written
    verbatim as line 2 of the Extern file (a string writes a malformed
    header); ``extern_key`` spells the ``[file.input.interaction]`` key."""
    if assert_no_sublattice:
        assert sub_shape is None, "assert_no_sublattice needs sub_shape=None"
    param = dict(_E1_PARAM, CellShape=list(cell))
    if sub_shape is not None:
        param["SubShape"] = list(sub_shape)
    with _TmpDirs() as t:
        d = t.new()
        inter = _so_1orb_fixture(d, route, extern_rows=extern_rows,
                                 extern_header_dim=extern_header_dim,
                                 extern_key=extern_key)
        return _run(d, "RPA", param, inter, {"chi0q": "chi0q.npz", "chiq": "chiq.npz"},
                    True, {"calc_scheme": "general", "calc_type": "ring"})


def _sc_chi0_general(route):
    """The spin-orbital chi0 of the Eliashberg front end on the 0-E2 fixture:
    ``hwave.sc._calc_chi0q_internal(chi0q_tensor="general")``, shape
    ``(nmat, nvol, nd, nd, nd, nd)`` in spin-block order (``nd = 4``)."""
    from hwave.solver.eliashberg import io as sc_io
    with _TmpDirs() as t:
        d = t.new()
        inter = _so_2orb_fixture(d, route)
        inter["path_to_input"] = d
        inp = {"log": {"print_level": 0},
               "mode": {"mode": "RPA", "enable_spin_orbital": True, "param": dict(_E2_PARAM)},
               "file": {"input": {"path_to_input": d, "interaction": inter}}}
        with _quiet():
            return np.asarray(sc_io._calc_chi0q_internal(inp, chi0q_tensor="general"))


def _sc_chi_general(route, types=("CoulombIntra",), spinful=True):
    """The spin-orbital RPA chiq (general, ring) on the 0-E2 fixture
    (``hwave.qlms.run``), shape ``(nmat, nvol, nd, nd, nd, nd)`` in
    spin-block order (``nd = 4``).

    ``spinful = True`` forces the spinful path (``RPA._keep_spinful``, as the
    Eliashberg front end does, ``hwave.sc._calc_chi0q_internal``): without
    SOC the RPA would otherwise resolve the band to ``spin-diag`` and solve
    exactly the non-spin-orbital problem. ``spinful = False`` keeps that
    default resolution (a check of the spin-orbital ENCODING only)."""
    import hwave.solver.rpa as rpa_mod
    with _TmpDirs() as t:
        d = t.new()
        inter = _so_2orb_fixture(d, route, types=types)
        with mock.patch.object(rpa_mod.RPA, "_keep_spinful", spinful, create=True):
            res = _run(d, "RPA", _E2_PARAM, inter, {"chiq": "chiq.npz"}, True,
                       {"calc_scheme": "general", "calc_type": "ring"})
    chiq = res["chiq"]
    assert chiq.ndim == 6, chiq.shape
    return chiq


def _rpa_non_so_spin_diag(types=("CoulombIntra",)):
    """The non-spin-orbital spin-diagonal RPA (general, ring) on
    ``tests/equivalence_input/spin`` (2 orbitals + ``extern_zeeman.dat``):
    ``{"chi0q": (2, nmat, nvol, n, n, n, n), "chiq": (nmat, nvol, 2n, 2n, 2n,
    2n)}`` (chiq couples the spins, in spin-block order)."""
    with _TmpDirs() as t:
        d = t.new()
        for f in ("geom.dat", "transfer.dat", "extern_zeeman.dat"):
            shutil.copy(os.path.join(_SPIN_DIR, f), os.path.join(d, f))
        inter = {"Geometry": "geom.dat", "Transfer": "transfer.dat",
                 "Extern": "extern_zeeman.dat"}
        _add_2orb_interactions(d, inter, types)
        return _run(d, "RPA", _E2_PARAM, inter, {"chi0q": "chi0q.npz", "chiq": "chiq.npz"},
                    False, {"calc_scheme": "general", "calc_type": "ring"})


def _ssss_slots(chi, s, n=2):
    """The all-spin-``s`` block of a spin-block 4-index tensor
    ``(..., nd, nd, nd, nd)`` with ``nd = 2 n``."""
    sl = slice(s * n, (s + 1) * n)
    return chi[..., sl, sl, sl, sl]


def _cross_spin_slots(chi, n=2):
    """Every entry of a spin-block 4-index tensor whose four spins are not
    all equal (flattened)."""
    nd = 2 * n
    spin = np.arange(nd) // n
    s1, s2, s3, s4 = np.meshgrid(spin, spin, spin, spin, indexing="ij")
    mask = ~((s1 == s2) & (s2 == s3) & (s3 == s4))
    return chi[..., mask]


_F1_PARAM = {"T": 0.5, "filling": 0.4, "CellShape": [4, 1, 1], "SubShape": [1, 1, 1],
             "Nmat": 16, "Mix": 0.5, "mixing_scheme": "linear",
             "flex_hartree_fock": True}


def _flex_so_one_map(route, key="Extern", coeff_key="coeff_extern", iteration_max=1, eps=12,
                     coeff=1.0):
    """Spin-orbital Hartree-Fock FLEX on the 0-E1 fixture through
    ``hwave.qlms.run``: ``{"sigma", "green", "chiq", "scf_tol"}`` after
    ``iteration_max`` maps. ``key`` / ``coeff_key`` spell the Extern file key
    and ``coeff_extern`` (case-insensitivity), ``coeff`` its value."""
    param = dict(_F1_PARAM, IterationMax=iteration_max, EPS=eps)
    param.pop("coeff_extern", None)
    param[coeff_key] = coeff
    with _TmpDirs() as t:
        d = t.new()
        inter = _so_1orb_fixture(d, route, extern_key=key)
        res = _run(d, "FLEX", param, inter,
                   {"sigma": "sigma.npz", "green": "green.npz", "chiq": "chiq.npz"},
                   True, {"calc_scheme": "general"})
    res["scf_tol"] = 10.0 ** (-eps)
    res["scf_converged"] = res["status"]["scf_converged"]
    return res


def _flex_so(route):
    """The converged spin-orbital Hartree-Fock FLEX of the 0-E1 fixture."""
    return _flex_so_one_map(route, iteration_max=200, eps=10)


def _flex_non_so_hf_with_extern():
    """Non-spin-orbital Hartree-Fock FLEX with an Extern file (refused)."""
    with _TmpDirs() as t:
        d = t.new()
        for f in ("geom.dat", "transfer.dat", "extern_zeeman.dat", "coulombintra.dat"):
            shutil.copy(os.path.join(_SPIN_DIR, f), os.path.join(d, f))
        inter = {"Geometry": "geom.dat", "Transfer": "transfer.dat",
                 "Extern": "extern_zeeman.dat", "CoulombIntra": "coulombintra.dat"}
        param = dict(_E2_PARAM, IterationMax=1, flex_hartree_fock=True)
        _run(d, "FLEX", param, inter, {"green": "green.npz"}, False,
             {"calc_scheme": "general"})


# ---------------------------------------------------------------- tests

class TestRPASpinScale(unittest.TestCase):
    """A one-site spin splitting of 8 T is resolvable at any energy origin."""

    def _response(self, temperature, origin=0., mixing=False):
        # H = origin * I + 4 T sigma_z (or sigma_x), mu = origin.
        # T * chi_pm is dimensionless and U/T is fixed. Use the public
        # archive so the check includes the choice of spin representation.
        with tempfile.TemporaryDirectory() as d:
            _write_geom(os.path.join(d, "geom.dat"), [(0., 0., 0.)] * 2)
            h = 4 * temperature
            if mixing:
                rows = [(0, 0, 0, 1, 2, h, 0.), (0, 0, 0, 2, 1, h, 0.)]
            else:
                rows = [(0, 0, 0, 1, 1, origin + h, 0.),
                        (0, 0, 0, 2, 2, origin - h, 0.)]
            _write_w90_file(os.path.join(d, "transfer.dat"), 2, rows)
            _write_w90_file(os.path.join(d, "u.dat"), 1,
                            [(0, 0, 0, 1, 1, temperature / 2, 0.)])
            interaction = dict(Geometry="geom.dat", Transfer="transfer.dat",
                               CoulombIntra="u.dat")
            param = dict(T=temperature, mu=origin, Nmat=64, coeff_tail=1.,
                         matsubara_frequency="all",
                         CellShape=[1, 1, 1], SubShape=[1, 1, 1])
            result = _run(d, "RPA", param, interaction,
                          {"chi0q": "chi0q.npz", "chiq": "chiq.npz"}, True,
                          {"calc_scheme": "general", "calc_type": "ring+ladder"})
            with np.load(os.path.join(d, "output", "chiq.npz")) as z:
                return result["chi0q"].shape, temperature * z["chiq_pm"]

    def test_common_offset_preserves_spin_splitting(self):
        # At origin=1 the two levels differ by less than allclose's rtol.
        shape, ref = self._response(1.e-6)
        self.assertEqual(shape, (2, 64, 1, 1, 1, 1, 1))
        self.assertGreater(abs(ref[32]).max(), 0.1)
        shifted, got = self._response(1.e-6, origin=1.)
        self.assertEqual(shifted, shape)
        np.testing.assert_allclose(got, ref, rtol=0, atol=1.e-10)

    def test_spin_structure_is_judged_against_the_temperature(self):
        # (splitting, mixing) in units of T -> spin mode, warning
        from types import SimpleNamespace
        from hwave.solver.rpa import RPA
        for T in (1.e-6, 1., 1.e6):
            for split, mix, mode, warns in (
                    (0.9e-8, 0.9e-8, "spin-free", False),
                    (1.1e-8, 0.9e-8, "spin-diag", True),
                    (0.9e-8, 1.1e-8, "spinful", True),
                    (1.e-3, 0., "spin-diag", False),
                    (0., 1.e-3, "spinful", False)):
                with self.subTest(T=T, split=split, mix=mix):
                    r = RPA.__new__(RPA)
                    r.lattice = SimpleNamespace(nvol=1)
                    r.ham_info = SimpleNamespace(ham_extern_q=None)
                    r.ns, r.norb, r.T = 2, 1, T
                    band = np.array([[split, mix], [mix, 0.]], complex) * T
                    with self.assertLogs("hwave.solver.rpa", level="INFO") as logs:
                        logging.getLogger("hwave.solver.rpa").info("start")
                        r._calc_epsilon_k({"trans_mod": band[None]})
                    self.assertEqual(r.spin_mode, mode)
                    self.assertEqual(any("only weakly" in m for m in logs.output), warns)

    def test_non_finite_band_is_refused(self):
        from types import SimpleNamespace
        from hwave.solver.rpa import RPA
        r = RPA.__new__(RPA)
        r.lattice = SimpleNamespace(nvol=2)
        r.ham_info = SimpleNamespace(ham_extern_q=None)
        r.ns, r.norb, r.T = 2, 1, 1.
        for s, t in np.ndindex(2, 2):
            band = np.zeros((2, 2, 2), complex)
            band[1, s, t] = np.nan
            with self.subTest(s=s, t=t), self.assertRaisesRegex(ValueError, "non-finite"):
                r._calc_epsilon_k({"trans_mod": band})

    def test_change_of_energy_units_preserves_spin_mixing(self):
        # At T=1e-9 the off-diagonal field falls below allclose's atol.
        shape, ref = self._response(1., mixing=True)
        self.assertEqual(shape, (64, 1, 2, 2, 2, 2))
        scaled, got = self._response(1.e-9, mixing=True)
        self.assertEqual(scaled, shape)
        np.testing.assert_allclose(got, ref, rtol=0, atol=1.e-13)


class TestRPARoutes(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="so_zeeman_")
        self.addCleanup(shutil.rmtree, self.d, True)

    def test_extern_equals_transfer_zeeman(self):                       # 0-E1
        a, b = _rpa_so(route="extern"), _rpa_so(route="transfer")
        for key in ("chi0q", "chiq"):
            with self.subTest(key=key):
                self.assertGreater(np.abs(b[key]).max(), 1e-3)          # anti-vacuity
                np.testing.assert_allclose(a[key], b[key], rtol=0,
                                           atol=1e-12 * np.abs(b[key]).max())
        # the field is load-bearing: without it chi0 differs
        c = _rpa_so(route="extern", extern_rows=[(0, 0, 0, 1, 1, 0.0, 0.0)])
        self.assertGreater(np.abs(c["chi0q"] - b["chi0q"]).max(), 1e-4)

    def test_spinful_chi0_matches_non_so_spin_diag(self):              # 0-E2
        chi0_so = _sc_chi0_general(route="extern")
        chi0_ns = _rpa_non_so_spin_diag()["chi0q"]
        self.assertEqual(chi0_so.shape[-4:], (4, 4, 4, 4))
        self.assertEqual(chi0_ns.shape[0], 2)
        # the two spin blocks differ (the field polarizes)
        self.assertGreater(np.abs(chi0_ns[0] - chi0_ns[1]).max(), 1e-4)
        for s in (0, 1):
            with self.subTest(spin=s):
                np.testing.assert_allclose(_ssss_slots(chi0_so, s), chi0_ns[s], rtol=0,
                                           atol=1e-12 * np.abs(chi0_ns).max())
        self.assertGreater(np.abs(_cross_spin_slots(chi0_so)).max(), 1e-3)

    def test_coulombinter_chi_matches_non_so(self):                     # 0-E2 (chi, CoulombInter)
        """The SPINFUL spin-orbital chi (path forced, as hwave_sc does) per
        all-``s`` spin block equals the non-spin-orbital spin-diagonal chi.
        Compared for ``CoulombInter`` only: the non-spin-orbital
        spin-diagonal solve has no on-site exchange crossing for the other
        types (the spinful antisymmetrized vertex does)."""
        chi_so = _sc_chi_general(route="extern", types=("CoulombInter",))
        chi_ns = _rpa_non_so_spin_diag(types=("CoulombInter",))["chiq"]
        self.assertEqual(chi_so.shape, chi_ns.shape)
        # the spinful path was taken: the transverse (spin-flip) slots,
        # which the spin-diagonal layout leaves at zero, are populated
        n = 2
        sp = np.arange(2 * n) // n
        s1, s2, s3, s4 = np.meshgrid(sp, sp, sp, sp, indexing="ij")
        transverse = ~((s1 == s2) & (s3 == s4))
        self.assertEqual(np.abs(chi_ns[..., transverse]).max(), 0.0)
        self.assertGreater(np.abs(chi_so[..., transverse]).max(), 1e-3)
        for s in (0, 1):
            with self.subTest(spin=s):
                self.assertGreater(np.abs(_ssss_slots(chi_ns, s)).max(), 1e-3)
                np.testing.assert_allclose(_ssss_slots(chi_so, s), _ssss_slots(chi_ns, s),
                                           rtol=0, atol=1e-12)

    def test_so_encoding_spin_diag_equals_non_so(self):
        """Encoding check: without SOC and without forcing the spinful path,
        the spin-orbital input resolves to the spin-diagonal solve and its
        chi equals the non-spin-orbital one entry by entry, except for the
        spin-flip pairs, which only the spin-orbital input computes
        (#335)."""
        chi_so = _sc_chi_general(route="extern", types=("CoulombInter",), spinful=False)
        chi_ns = _rpa_non_so_spin_diag(types=("CoulombInter",))["chiq"]
        nd = chi_so.shape[-1]
        spin = np.arange(nd) // (nd // 2)
        same = np.equal.outer(spin, spin)
        pairs = np.multiply.outer(same, same)
        np.testing.assert_allclose(chi_so[..., pairs], chi_ns[..., pairs], rtol=0, atol=1e-12)
        self.assertGreater(np.abs(chi_so[..., ~pairs]).max(), 1e-2)
        self.assertFalse(chi_ns[..., ~pairs].any())

    def test_extern_index_out_of_range_no_sublattice(self):            # silently dropped before
        with self.assertRaisesRegex(ValueError, r"Extern file '.*extern\.dat': orbital index 2 "
                                    r"is outside 1\.\.1\."):
            _rpa_so(route="extern", extern_rows=[(0, 0, 0, 2, 2, 0.1, 0.0)], sub_shape=None,
                    assert_no_sublattice=True)

    def test_extern_index_out_of_range_sublattice(self):
        with self.assertRaisesRegex(ValueError, r"outside 1\.\.1\. In spin-orbital mode Extern "
                                    r"uses PHYSICAL"):
            _rpa_so(route="extern", extern_rows=[(0, 0, 0, 2, 2, 0.1, 0.0)], cell=(4, 1, 1),
                    sub_shape=(2, 1, 1))

    def test_extern_header_dimension_refused(self):                    # rows all in range
        for sub, key in ((None, "Extern"), ((2, 1, 1), "Extern"), (None, "EXTERN")):
            with self.subTest(sublattice=sub, key=key), \
                    self.assertRaisesRegex(ValueError, r"Extern file '.*extern\.dat': its header "
                                           r"declares 2 orbitals, but norb_phys = 1\. In "
                                           r"spin-orbital mode Extern uses PHYSICAL"):
                _rpa_so(route="extern", extern_header_dim=2,
                        extern_rows=[(0, 0, 0, 1, 1, 0.1, 0.0)], cell=(4, 1, 1), sub_shape=sub,
                        extern_key=key)

    def test_extern_malformed_header_refused(self):
        """The reader stores no dimension for a malformed line 2; the
        spin-orbital Extern check re-reads it and names the problem."""
        for key in ("Extern", "EXTERN"):
            with self.subTest(key=key), \
                    self.assertRaisesRegex(ValueError, r"extern\.dat: line 2 must be the number "
                                           r"of orbitals \(a positive integer\), got 'abc'"):
                _rpa_so(route="extern", extern_header_dim="abc", extern_key=key)

    def test_non_so_malformed_header_accepted_as_before(self):
        """Without spin-orbital mode a malformed line 2 (ignored by
        ``read_w90``) is still accepted, with the same result."""
        import hwave.qlmsio.read_input_k as read_input_k
        res = {}
        for line2 in ("2", "abc"):
            with _TmpDirs() as t:
                d = t.new()
                for f in ("geom.dat", "transfer.dat", "coulombintra.dat"):
                    shutil.copy(os.path.join(_SPIN_DIR, f), os.path.join(d, f))
                p = os.path.join(d, "coulombintra.dat")
                with open(p) as f:
                    lines = f.readlines()
                lines[1] = line2 + "\n"
                with open(p, "w") as f:
                    f.writelines(lines)
                inter = {"Geometry": "geom.dat", "Transfer": "transfer.dat",
                         "CoulombIntra": "coulombintra.dat"}
                with _quiet():
                    reader = read_input_k.QLMSkInput(
                        {"path_to_input": d, "interaction": dict(inter, path_to_input=d)})
                dims = reader.get_param("ham").source_dimensions
                self.assertEqual(dims["coulombintra"], None if line2 == "abc" else 2)
                res[line2] = _run(d, "RPA", _E2_PARAM, inter, {"chiq": "chiq.npz"}, False,
                                  {"calc_scheme": "general", "calc_type": "ring"})["chiq"]
        assert_same_values(res["abc"], res["2"])

    def test_header_dim_reader_contract(self):
        path = _write_w90(self.d, header_dim=2, rows=[(0, 0, 0, 1, 1, 0.1, 0.0)])
        self.assertEqual(wan90.read_w90_header_dim(path), 2)
        self.assertEqual(wan90.read_w90(path), {((0, 0, 0), (0, 0)): 0.1 + 0j})


class TestExternIndexChecker(unittest.TestCase):
    """:func:`hwave.solver.spin_orbital.check_extern_indices` directly."""

    def test_message_text(self):
        from hwave.solver.spin_orbital import check_extern_indices
        with self.assertRaises(ValueError) as cm:
            check_extern_indices({((0, 0, 0), (0, 2)): 0.1}, 2, "x/ext.dat")
        self.assertEqual(str(cm.exception), (
            "Extern file 'x/ext.dat': orbital index 3 is outside 1..2. In spin-orbital "
            "mode Extern uses PHYSICAL orbital indices (norb_phys = 2), while the Transfer "
            "file uses the 2·norb_phys = 4 spin-orbital indices; write the field per "
            "physical orbital (the sign per spin comes from σ^z)."))

    def test_in_range_and_header(self):
        from hwave.solver.spin_orbital import check_extern_indices
        tbl = {((0, 0, 0), (0, 1)): 0.1, ((1, 0, 0), (1, 0)): 0.2}
        check_extern_indices(tbl, 2, "e.dat")                      # no header: fine
        check_extern_indices(tbl, 2, "e.dat", declared_norb=2)     # matching header
        with self.assertRaisesRegex(ValueError, r"^Extern file 'e\.dat': its header declares 4 "
                                    r"orbitals, but norb_phys = 2\. In spin-orbital mode "
                                    r"Extern uses PHYSICAL orbital indices \(norb_phys = 2\), "
                                    r"while the Transfer file uses the 2·norb_phys = 4 "
                                    r"spin-orbital indices; write the field per physical "
                                    r"orbital \(the sign per spin comes from σ\^z\)\.$"):
            check_extern_indices(tbl, 2, "e.dat", declared_norb=4)
        with self.assertRaisesRegex(ValueError, r"orbital index 0 is outside 1\.\.2\."):
            check_extern_indices({((0, 0, 0), (-1, 0)): 0.1}, 2, "e.dat")

    def test_header_dim_reader_refuses_malformed(self):
        d = tempfile.mkdtemp(prefix="so_zeeman_")
        self.addCleanup(shutil.rmtree, d, True)
        for line2 in ("", "abc", "0", "-2", "2.0"):
            with self.subTest(line2=line2):
                p = os.path.join(d, "bad.dat")
                with open(p, "w") as f:
                    f.write("comment\n{}\n1\n1\n 0 0 0 1 1 0.1 0.0\n".format(line2))
                with self.assertRaisesRegex(ValueError, r"bad\.dat: line 2 must be the number "
                                            r"of orbitals \(a positive integer\), got "):
                    wan90.read_w90_header_dim(p)
        p = os.path.join(d, "short.dat")
        with open(p, "w") as f:
            f.write("only a comment\n")
        with self.assertRaisesRegex(ValueError, r"short\.dat: line 2 must be"):
            wan90.read_w90_header_dim(p)


class TestFlexRoutes(unittest.TestCase):
    def test_extern_equals_transfer_zeeman_one_map(self):              # 0-F1
        a, b = _flex_so_one_map("extern"), _flex_so_one_map("transfer")
        off = _flex_so_one_map("extern", coeff=0.0)          # control: no field
        for key in ("sigma", "green", "chiq"):
            with self.subTest(key=key):
                scale = np.abs(b[key]).max()
                self.assertGreater(scale, 1e-3)
                np.testing.assert_allclose(a[key], b[key], rtol=0, atol=1e-12 * scale)
                self.assertGreater(np.abs(off[key] - b[key]).max(), 1e-3 * scale)

    def test_converged_agree(self):
        a, b = _flex_so("extern"), _flex_so("transfer")
        self.assertTrue(a["scf_converged"] and b["scf_converged"])
        np.testing.assert_allclose(a["green"], b["green"], rtol=0, atol=10 * a["scf_tol"])

    def test_mixed_case_keys(self):
        assert_same_values(
            _flex_so_one_map("extern", key="EXTERN", coeff_key="Coeff_Extern")["green"],
            _flex_so_one_map("extern")["green"])

    def test_non_so_hf_flex_still_refuses_extern(self):
        with self.assertRaisesRegex(ValueError, "does not support an external field"):
            _flex_non_so_hf_with_extern()


# ------------------------------------------------- the Eliashberg front end
#
# The two-orbital square-lattice model of tests/test_sc_spin_orbital.py
# (``S._write_model``; on-site SU(2) interaction set, optional Rashba-like
# spin-orbit hopping ``soc``), with a Zeeman field along either route.


class _Stop(Exception):
    """Ends a run once the array under test has been captured."""


@contextlib.contextmanager
def _quiet_info(level=logging.INFO):
    """Silence ``level`` and below (default INFO: WARNINGs still reach
    ``assertLogs``)."""
    prev = logging.root.manager.disable
    logging.disable(level)
    try:
        yield
    finally:
        logging.disable(prev)


def _sc_model(d, soc=0.0, transfer_zeeman=0.0, extern=None, extern_rows=None,
              extern_header_dim=S.NP, key="Extern", types=S._SU2_TYPES):
    """Write the model into ``d``; returns the interaction file map.

    ``transfer_zeeman = h`` adds ``+h`` / ``-h`` to the on-site up / down
    Transfer entries of every orbital (Route 1); ``extern = h`` writes an
    Extern file ``H_aa(0) = h`` in physical indices (Route 2), or
    ``extern_rows`` verbatim (1-based), under the key ``key`` with line 2
    ``extern_header_dim``."""
    files = S._write_model(d, so=True, soc=soc, types=types)
    if transfer_zeeman:
        path = os.path.join(d, "transfer.dat")
        dim, _nr, _deg, rows = _read_w90_rows(path)
        # 1-based interleaved file index 2a + s + 1 -> the sign of the field
        onsite = {2 * a + s + 1: (1 if s == 0 else -1)
                  for a in range(S.NP) for s in (0, 1)}
        hit = set()
        new_rows = []
        for r in rows:
            if r[:3] == (0, 0, 0) and r[3] == r[4] and r[3] in onsite:
                r = r[:5] + (r[5] + onsite[r[3]] * transfer_zeeman, r[6])
                hit.add(r[3])
            new_rows.append(r)
        assert hit == set(onsite), hit          # every on-site row exists
        S._wfile(path, "Transfer", dim, new_rows)
    if extern is not None or extern_rows is not None:
        if extern_rows is None:
            extern_rows = [(0, 0, 0, a + 1, a + 1, extern, 0.0) for a in range(S.NP)]
        _write_w90(d, extern_header_dim, extern_rows)
        files = dict(files, **{key: "extern.dat"})
    return files


def _sc_input(d, files, eli=None, coeff_extern=1.0, coeff_key="coeff_extern", **kw):
    inp = S._input(d, files, True,
                   dict({"chi0q_mode": "calc", "solver_mode": "eigenvalue"}, **(eli or {})),
                   **kw)
    if coeff_extern is not None:
        inp["mode"]["param"][coeff_key] = coeff_extern
    return inp


def _capture_sc_band(soc=0.0, transfer_zeeman=0.0, extern=None, coeff_extern=1.0,
                     key="Extern", coeff_key="coeff_extern", silence=logging.INFO):
    """The spin-block epsilon(k) ``(nd, nd, Nx, Ny, Nz)`` the static
    spin-orbital hwave_sc run diagonalizes (``chi0q_mode = "calc"``);
    log records up to ``silence`` are dropped."""
    import hwave.sc as sc
    from hwave.solver.eliashberg import static as sc_static
    seen = {}

    def spy_eig(eps, *a, **kw):
        seen["eps"] = np.array(eps, copy=True)
        raise _Stop()

    with _TmpDirs() as t:
        d = t.new()
        files = _sc_model(d, soc=soc, transfer_zeeman=transfer_zeeman, extern=extern, key=key)
        inp = _sc_input(d, files, coeff_extern=coeff_extern, coeff_key=coeff_key)
        with _quiet_info(silence), mock.patch.object(sc_static, "_calc_eigenvalues",
                                                     side_effect=spy_eig):
            try:
                sc.calc_eliashberg(inp)
            except _Stop:
                pass
    return seen["eps"]


def _to_rpa_layout(eps):
    """``(nd, nd, Nx, Ny, Nz)`` -> the RPA ``(nvol, nd, nd)`` layout."""
    nd = eps.shape[0]
    return np.moveaxis(eps.reshape(nd, nd, -1), -1, 0)


def _capture_sc_and_rpa_band(extern, soc):
    """``(epsilon_k of hwave_sc, H0(k) of the spin-orbital RPA)`` with the
    Extern route; the RPA band must be the spinful one (``soc != 0``)."""
    import hwave.qlms as qlms
    import hwave.solver.rpa as rpa_mod
    eps = _capture_sc_band(soc=soc, extern=extern)
    seen = {}
    real_eps = rpa_mod.RPA._calc_epsilon_k

    def spy_rpa(self_, green_info):
        real_eps(self_, green_info)
        seen["H0"] = np.array(self_.H0_k, copy=True)
        seen["spin_mode"] = self_.spin_mode
        raise _Stop()

    with _TmpDirs() as t:
        d = t.new()
        files = _sc_model(d, soc=soc, extern=extern)
        inp = _sc_input(d, files, out="out_rpa")
        inp["mode"]["calc_scheme"] = "general"
        inp["file"]["input"]["path_to_input"] = d
        del inp["eliashberg"]
        inp["log"] = {"print_level": 0}
        with _quiet(), mock.patch.object(rpa_mod.RPA, "_calc_epsilon_k", autospec=True,
                                         side_effect=spy_rpa):
            try:
                qlms.run(input_dict=inp)
            except _Stop:
                pass
    assert seen["spin_mode"] == "spinful", seen["spin_mode"]
    nd = eps.shape[0]
    return eps, seen["H0"].reshape(-1, nd, nd)


_HEAVY_MOCKS = ("_build_bond_green", "_calc_chi0q_internal", "_load_chi0q",
                "_load_flex_so", "_so_static_vertex", "_so_rpa_vertex",
                "_calc_eigenvalues")


def _run_sc(mode, extern_rows, extern_header_dim=S.NP, key="Extern"):
    """A static spin-orbital hwave_sc run in ``chi0q_mode = mode`` with the
    given Extern file; every heavy step raises, so a refusal must come
    first. Raises what the run raises."""
    import hwave.sc as sc
    with _TmpDirs() as t:
        d = t.new()
        files = _sc_model(d, extern_rows=extern_rows, extern_header_dim=extern_header_dim,
                          key=key)
        inp = _sc_input(d, files, eli={"chi0q_mode": mode})
        with contextlib.ExitStack() as st:
            st.enter_context(_quiet())
            # the static entry reads every heavy step from
            # hwave.solver.eliashberg.static
            for name in _HEAVY_MOCKS:
                st.enter_context(mock.patch.object(
                    sc_static, name, side_effect=AssertionError("heavy work reached: " + name)))
            try:
                sc.calc_eliashberg(inp)
            finally:
                out = inp["file"]["output"]["path_to_output"]
                assert not (os.path.exists(out) and os.listdir(out)), os.listdir(out)


def _run_sc_dynamic_calc(extern=None, transfer_zeeman=0.0, transfer_onsite_symmetric=True,
                         soc=0.3):
    """A full spin-orbital DYNAMIC hwave_sc run (``chi0q_mode = "calc"``,
    Nmat = 8); returns the eigenvalues it found. Logging is not silenced
    (callers check the WARNINGs). ``transfer_onsite_symmetric`` asserts the
    Transfer file has no spin-dependent on-site entry (Route 1 off)."""
    import hwave.sc as sc
    from hwave.solver.eliashberg import so_solve as sc_so
    assert transfer_onsite_symmetric == (transfer_zeeman == 0.0)
    cap = {}
    real_solve = sc_so._so_solve_eigenvalue

    def solve(*a, **kw):
        out = real_solve(*a, **kw)
        cap["vals"] = np.array(out[0])
        return out

    with _TmpDirs() as t:
        d = t.new()
        files = _sc_model(d, soc=soc, transfer_zeeman=transfer_zeeman, extern=extern)
        inp = _sc_input(d, files, eli={"frequency": "dynamic", "num_eigenvalues": 4,
                                       "spectral_shift": "auto"}, nmat=8)
        with _quiet_info(), mock.patch.object(sc_so, "_so_solve_eigenvalue", side_effect=solve):
            sc.calc_eliashberg(inp)
    return cap["vals"]


class TestScBand(unittest.TestCase):
    def test_epsilon_k_equals_rpa_with_extern(self):                   # soc != 0: spinful RPA
        eps_sc, h0_rpa = _capture_sc_and_rpa_band(extern=0.1, soc=0.35)
        np.testing.assert_allclose(_to_rpa_layout(eps_sc), h0_rpa, rtol=0, atol=1e-12)
        # spin-mixing hopping present, and the field is in the band
        n = S.NP
        self.assertGreater(np.abs(h0_rpa[:, :n, n:]).max(), 0.1)
        no_field = _to_rpa_layout(_capture_sc_band(soc=0.35))
        diff = h0_rpa - no_field
        np.testing.assert_allclose(diff[:, :n, :n], np.broadcast_to(0.1 * np.eye(n), diff[:, :n, :n].shape),
                                   rtol=0, atol=1e-14)
        np.testing.assert_allclose(diff[:, n:, n:], -diff[:, :n, :n], rtol=0, atol=1e-14)

    def test_routes_add_and_warn(self):
        with self.assertLogs("hwave_sc", "WARNING") as cm:
            both = _capture_sc_band(transfer_zeeman=0.1, extern=0.1)
        self.assertTrue(any("the two fields add" in m for m in cm.output), cm.output)
        self.assertTrue(any("orbital 1" in m for m in cm.output), cm.output)
        np.testing.assert_allclose(both, _capture_sc_band(transfer_zeeman=0.2), rtol=0, atol=1e-14)

    def test_all_zero_extern_file_is_no_second_field(self):
        """An Extern file of zeros next to a Transfer splitting: one field
        only, so neither the WARNING nor the sign of an Extern field."""
        with self.assertLogs("hwave_sc", "INFO") as cm:
            got = _capture_sc_band(transfer_zeeman=0.1, extern=0.0, silence=logging.DEBUG)
        text = "\n".join(cm.output)
        self.assertNotIn("the two fields add", text)
        self.assertNotIn("Zeeman sign", text)
        assert_same_values(got, _capture_sc_band(transfer_zeeman=0.1))

    def test_single_route_does_not_warn_and_states_sign(self):
        for kw in ({"extern": 0.1}, {"transfer_zeeman": 0.1}):
            with self.subTest(**kw), self.assertLogs("hwave_sc", "INFO") as cm:
                _capture_sc_band(silence=logging.DEBUG, **kw)
            self.assertFalse(any("the two fields add" in m for m in cm.output))
            sign = [m for m in cm.output
                    if "Zeeman sign: +h raises spin-up (favours spin-down occupation)" in m]
            self.assertEqual(len(sign), 1 if "extern" in kw else 0, cm.output)

    def test_extern_and_transfer_routes_same_band(self):
        np.testing.assert_allclose(_capture_sc_band(extern=0.1),
                                   _capture_sc_band(transfer_zeeman=0.1), rtol=0, atol=1e-14)

    def test_zero_coeff_extern_equals_transfer_band(self):
        assert_same_values(_capture_sc_band(extern=0.1, coeff_extern=0.0),
                           _capture_sc_band())
        # and an absent coeff_extern defaults to 0.0
        assert_same_values(_capture_sc_band(extern=0.1, coeff_extern=None),
                           _capture_sc_band())

    def test_mixed_case_keys(self):
        ref = _capture_sc_band(extern=0.1)
        self.assertGreater(np.abs(ref - _capture_sc_band()).max(), 0.05)
        assert_same_values(
            _capture_sc_band(extern=0.1, key="EXTERN", coeff_key="Coeff_Extern"), ref)

    def test_extern_index_out_of_range_load_and_flex(self):
        for mode in ("calc", "load", "flex"):
            for key in ("Extern", "EXTERN"):
                with self.subTest(mode=mode, key=key), self.assertRaisesRegex(
                        ValueError, r"Extern file '.*extern\.dat': orbital index 3 is outside "
                                    r"1\.\.2\. In spin-orbital mode"):
                    _run_sc(mode, extern_rows=[(0, 0, 0, 3, 3, 0.1, 0.0)], key=key)
            with self.subTest(mode=mode, header=4), self.assertRaisesRegex(
                    ValueError, r"Extern file '.*extern\.dat': its header declares 4 orbitals, "
                                r"but norb_phys = 2\. In spin-orbital mode"):
                _run_sc(mode, extern_header_dim=4, extern_rows=[(0, 0, 0, 1, 1, 0.1, 0.0)])
            with self.subTest(mode=mode, header="abc"), self.assertRaisesRegex(
                    ValueError, r"extern\.dat: line 2 must be the number of orbitals"):
                _run_sc(mode, extern_header_dim="abc", extern_rows=[(0, 0, 0, 1, 1, 0.1, 0.0)])

    def test_no_false_ignored_warning_dynamic(self):
        # the only WARNING is the S_z-conservation one (soc != 0 breaks S_z)
        with self.assertLogs(level="WARNING") as cm:
            lam_ext = _run_sc_dynamic_calc(extern=0.1, transfer_onsite_symmetric=True)
        self.assertEqual(len(cm.output), 1, cm.output)
        self.assertIn("S_z is not conserved (residual", cm.output[0])
        lam_tr = _run_sc_dynamic_calc(transfer_zeeman=0.1, transfer_onsite_symmetric=False)
        lam_0 = _run_sc_dynamic_calc()
        self.assertLessEqual(assignment_max(lam_ext, lam_tr), 1e-10 * np.abs(lam_tr).max())
        # the field reaches the dynamic solve
        self.assertGreater(assignment_max(lam_ext, lam_0), 1e-6)

    def test_no_false_ignored_warning_static_flex(self):
        """The static chi0q_mode = "flex" path issues no "Extern is ignored"
        WARNING either (the spin-orbital FLEX band includes Extern); the run
        is stopped where the FLEX archives would be read."""
        import hwave.sc as sc
        from hwave.solver.eliashberg import static as sc_static
        with _TmpDirs() as t:
            d = t.new()
            files = _sc_model(d, soc=0.3, extern=0.1)
            inp = _sc_input(d, files, eli={"chi0q_mode": "flex"})
            with self.assertNoLogs(level="WARNING"), _quiet_info(), \
                    mock.patch.object(sc_static, "_load_flex_so", side_effect=_Stop()):
                with self.assertRaises(_Stop):
                    sc.calc_eliashberg(inp)


_SPECTRA = {}


def _sc_static_dense(h, soc=0.0, route="extern"):
    """The production static spin-orbital run (dense branch, every
    eigenvalue of the antisymmetric space) with a field ``h``:
    ``{"evs", "M", "shape"}`` -- the eigenvalues it reports and the dense
    matrix of the kernel operator it built. Cached per arguments."""
    import hwave.sc as sc
    from hwave.solver.eliashberg import static as sc_static
    key = (h, soc, route)
    if key in _SPECTRA:
        return _SPECTRA[key]
    cap = {}
    real_solve = sc_static._so_solve_eigenvalue

    def solve(A, basis, *a, **kw):
        cap["A"] = A
        out = real_solve(A, basis, *a, **kw)
        cap["evs"] = np.array(out[0])
        return out

    Nx, Ny, Nz = S.CELL
    shape = (S.ND, S.ND, Nx, Ny, Nz)
    n = int(np.prod(shape))
    with _TmpDirs() as t:
        d = t.new()
        kw = {"extern": h} if route == "extern" else {"transfer_zeeman": h}
        files = _sc_model(d, soc=soc, **kw)
        inp = _sc_input(d, files, eli={"num_eigenvalues": n}, nmat=32)
        with _quiet(), mock.patch.object(sc_static, "_so_solve_eigenvalue", side_effect=solve):
            sc.calc_eliashberg(inp)
    M = cap["A"].matmat(np.eye(n, dtype=complex))
    _SPECTRA[key] = {"evs": cap["evs"], "M": M, "shape": shape}
    return _SPECTRA[key]


def _sc_static_full_spectrum(h, soc=0.0):
    out = _sc_static_dense(h, soc)
    dim = np.linalg.matrix_rank(S._dense_P(out["shape"]))
    assert out["evs"].size == dim, (out["evs"].size, dim)    # every eigenvalue
    return out["evs"]


def _sector_spectrum(p, h, soc=0.0):
    """Eigenvalues of the kernel compressed onto the antisymmetric gaps of
    pair-``S_z = p`` (``p = +1``: up-up, ``0``: up-down and down-up, ``-1``:
    down-down), from an orthonormal basis of ``P Pi_p`` built here."""
    out = _sc_static_dense(h, soc)
    shape = out["shape"]
    nd = shape[0]
    spin = np.arange(nd) // (nd // 2)              # spin-block order: 0 = up
    sz = (1 - 2 * spin)[:, None] + (1 - 2 * spin)[None, :]     # 2 * (s_z + t_z)
    mask = np.broadcast_to((sz == 2 * p)[:, :, None, None, None], shape).ravel()
    P = S._dense_P(shape)
    Pi = np.diag(mask.astype(float))
    w, U = np.linalg.eigh(Pi @ P @ Pi)
    Q = U[:, w > 0.5]
    return np.linalg.eigvals(Q.conj().T @ out["M"] @ Q)


def _sc_eigs(route, h=_H, soc=0.35):
    return _sc_static_dense(h, soc, route)["evs"]


class TestScSpectrum(unittest.TestCase):                                # 0-S1
    def test_zeeman_spectrum_is_union_of_pair_sz_sectors(self):
        lam = _sc_static_full_spectrum(h=0.1, soc=0.0)
        sectors = {p: _sector_spectrum(p, h=0.1) for p in (+1, 0, -1)}
        expect = np.concatenate([sectors[p] for p in (+1, 0, -1)])
        self.assertLessEqual(assignment_max(lam, expect), 1e-8 * max(1, np.abs(lam).max()))
        # the field splits the equal-spin sectors (without it they coincide)
        self.assertGreater(assignment_max(sectors[+1], sectors[-1]), 1e-4)
        z = {p: _sector_spectrum(p, h=0.0) for p in (+1, -1)}
        self.assertLessEqual(assignment_max(z[+1], z[-1]), 1e-10 * max(1, np.abs(lam).max()))

    def test_spin_orbit_coupling_breaks_the_union(self):
        """Control of the test above: with spin-orbit coupling the sectors
        couple, and their spectra are not the spectrum of the kernel."""
        lam = _sc_static_full_spectrum(h=0.1, soc=0.35)
        union = np.concatenate([_sector_spectrum(p, h=0.1, soc=0.35) for p in (+1, 0, -1)])
        self.assertGreater(assignment_max(lam, union), 1e-3 * np.abs(lam).max())

    def test_extern_and_transfer_routes_same_spectrum(self):
        a, b = _sc_eigs("extern"), _sc_eigs("transfer")
        self.assertEqual(a.size, b.size)
        self.assertLessEqual(assignment_max(a, b), 1e-12 * max(1, np.abs(b).max()))
        self.assertGreater(assignment_max(a, _sc_eigs("extern", h=0.0)), 1e-6)



class _LogCapture(logging.Handler):
    def __init__(self):
        super().__init__(logging.INFO)
        self.records = []

    def emit(self, record):
        self.records.append(record)

    def text(self, level=logging.INFO):
        return "\n".join(r.getMessage() for r in self.records if r.levelno >= level)


@contextlib.contextmanager
def _capture_logs():
    """Every INFO+ record of the run (the hwave_sc and solver loggers), with
    nothing printed."""
    root = logging.getLogger()
    cap = _LogCapture()
    prev_level, prev_disable = root.level, logging.root.manager.disable
    prev_handlers = root.handlers[:]
    root.handlers = [cap]
    root.setLevel(logging.INFO)
    logging.disable(logging.NOTSET)
    try:
        yield cap
    finally:
        root.handlers = prev_handlers
        root.setLevel(prev_level)
        logging.disable(prev_disable)


class _ScRun:
    """``npz`` (the loaded gap archive), ``stdout`` (the INFO log of the run,
    which is what the command line prints) and ``log`` (WARNING and above)."""

    def __init__(self, npz, stdout, log):
        self.npz, self.stdout, self.log = npz, stdout, log


def _run_sc_archive(h, soc, eli, npz_name, nmat=16):
    import hwave.sc as sc
    with _TmpDirs() as t:
        d = t.new()
        files = _sc_model(d, soc=soc, extern=h)
        inp = _sc_input(d, files, eli=eli, nmat=nmat)
        with _capture_logs() as cap:
            sc.calc_eliashberg(inp)
        out = inp["file"]["output"]["path_to_output"]
        with np.load(os.path.join(out, npz_name)) as z:
            npz = {k: z[k] for k in z.files}
    return _ScRun(_NpzView(npz), cap.text(logging.INFO), cap.text(logging.WARNING))


class _NpzView(dict):
    @property
    def files(self):
        return list(self.keys())


def _run_sc_static(h, soc, solver_mode="eigenvalue"):
    eli = {"solver_mode": solver_mode, "num_eigenvalues": 4}
    if solver_mode in ("iteration", "both"):
        eli.update({"init_gap": "cos", "max_iter": 300, "spectral_shift": "auto"})
    return _run_sc_archive(h, soc, eli, "gap.npz")


def _run_sc_dynamic(h, soc=0.0):
    return _run_sc_archive(h, soc, {"frequency": "dynamic", "num_eigenvalues": 2,
                                    "spectral_shift": "auto"}, "gap_dynamic.npz", nmat=8)


def _random_gap(n, seed=7):
    rng = np.random.default_rng(seed)
    shape = (2 * n, 2 * n, 3, 2, 1)
    return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)


class TestSzReport(unittest.TestCase):                                  # 0-S4
    def test_weights_sum_one_hot_and_match_psi_d(self):
        from hwave.solver import so_pairing
        n = 2
        upup = np.zeros((2 * n, 2 * n, 3))
        upup[0, 1, :] = 1.0
        upup[1, 0, :] = -1.0
        w_up = so_pairing.so_sz_decomposition(upup, n)
        self.assertAlmostEqual(w_up["upup"], 1.0, delta=1e-12)
        dndn = np.zeros_like(upup)
        dndn[n, n + 1, :] = 1.0
        self.assertAlmostEqual(so_pairing.so_sz_decomposition(dndn, n)["dndn"], 1.0,
                               delta=1e-12)
        kx = np.linspace(0, 2 * np.pi, 4, endpoint=False)
        ky, kz = kx, np.zeros(1)
        singlet = so_pairing.so_initial_gap("cos", n, kx, ky, kz)
        self.assertAlmostEqual(so_pairing.so_sz_decomposition(singlet, n)["singlet0"], 1.0,
                               delta=1e-12)
        triplet = so_pairing.so_initial_gap("p_x", n, kx, ky, kz)
        self.assertAlmostEqual(so_pairing.so_sz_decomposition(triplet, n)["triplet0"], 1.0,
                               delta=1e-12)
        for seed in range(4):                    # any gap: the identity holds elementwise
            g = _random_gap(n, seed)
            w = so_pairing.so_sz_decomposition(g, n)
            v = so_pairing.so_spin_decomposition(g, n)
            self.assertEqual(tuple(w), so_pairing.SZ_COMPONENTS)
            self.assertAlmostEqual(sum(w.values()), 1.0, delta=1e-12)
            self.assertAlmostEqual(w["singlet0"], v["psi"], delta=1e-12)
            self.assertAlmostEqual(w["triplet0"], v["dz"], delta=1e-12)
            self.assertAlmostEqual(w["upup"] + w["dndn"], v["dx"] + v["dy"], delta=1e-12)
            # phase and normalization do not matter
            w2 = so_pairing.so_sz_decomposition(3.0 * np.exp(0.4j) * g, n)
            for c in so_pairing.SZ_COMPONENTS:
                self.assertAlmostEqual(w2[c], w[c], delta=1e-12)
        zero = so_pairing.so_sz_decomposition(np.zeros((2 * n, 2 * n, 2)), n)
        self.assertTrue(all(np.isnan(x) for x in zero.values()))

    def test_off_sector_index_and_residual_definition(self):
        from hwave.solver import so_pairing
        n = 2
        nd = 2 * n
        idx = so_pairing.sz_off_sector_index(n)
        # test-side enumeration of the rule
        spin = [a // n for a in range(nd)]
        expect = {t for t in np.ndindex(nd, nd, nd, nd)
                  if spin[t[0]] + spin[t[3]] != spin[t[1]] + spin[t[2]]}
        self.assertEqual(set(idx), expect)
        self.assertEqual(len(idx), len(expect))
        self.assertEqual(len(idx), 10 * n ** 4)
        rng = np.random.default_rng(3)
        V = rng.standard_normal((nd,) * 4 + (3, 2)) + 0j
        G = rng.standard_normal((nd, nd, 3, 2, 5)) + 0j
        # residual = the per-tuple definition of the brief
        r_v = max(np.abs(V[t]).max() for t in idx) / np.abs(V).max()
        self.assertAlmostEqual(so_pairing.sz_conservation_residual(V=V, norb_phys=n),
                               r_v, delta=1e-15)
        r_g = max(np.abs(G[:n, n:]).max(), np.abs(G[n:, :n]).max()) / np.abs(G).max()
        self.assertAlmostEqual(so_pairing.sz_conservation_residual(green=G, norb_phys=n),
                               r_g, delta=1e-15)
        self.assertAlmostEqual(
            so_pairing.sz_conservation_residual(V=V, green=G, norb_phys=n),
            max(r_v, r_g), delta=1e-15)
        # a conserving pair is exactly 0; None and zero arrays contribute 0
        Vc = V.copy()
        for t in idx:
            Vc[t] = 0.0
        Gc = G.copy()
        Gc[:n, n:] = 0.0
        Gc[n:, :n] = 0.0
        self.assertEqual(so_pairing.sz_conservation_residual(V=Vc, green=Gc, norb_phys=n), 0.0)
        self.assertEqual(so_pairing.sz_conservation_residual(norb_phys=n), 0.0)
        self.assertEqual(so_pairing.sz_conservation_residual(V=0 * V, norb_phys=n), 0.0)
        # one off-sector entry is seen; non-contiguous input is read as is
        Vc[0, 0, 0, n] = 0.5
        self.assertGreater(so_pairing.sz_conservation_residual(V=Vc, norb_phys=n), 0.0)
        Gt = np.swapaxes(Gc, 2, 4)
        self.assertEqual(so_pairing.sz_conservation_residual(green=Gt, norb_phys=n), 0.0)

    def test_residual_refuses_non_finite_input(self):
        # a NaN or Inf would otherwise drop out of max() and read as conserving
        from hwave.solver import so_pairing
        n = 2
        nd = 2 * n
        off_v = (0, 0, 0, n)        # S(a)+S(d) != S(b)+S(c)
        on_v = (0, 0, 0, 0)
        for bad in (np.nan, np.inf):
            for slot in (off_v, on_v):
                with self.subTest(member="V", value=bad, slot=slot):
                    V = np.zeros((nd,) * 4 + (2,), dtype=complex)
                    V[slot] = bad
                    with self.assertRaisesRegex(ValueError, "non-finite"):
                        so_pairing.sz_conservation_residual(V=V, norb_phys=n)
            for slot in ((0, n), (0, 0)):
                with self.subTest(member="green", value=bad, slot=slot):
                    G = np.zeros((nd, nd, 3), dtype=complex)
                    G[slot] = bad
                    with self.assertRaisesRegex(ValueError, "non-finite"):
                        so_pairing.sz_conservation_residual(green=G, norb_phys=n)

    def test_residual_and_warning(self):
        r0 = _run_sc_static(h=0.1, soc=0.0)
        self.assertLessEqual(float(r0.npz["sz_conservation_residual"]), 1e-12)
        self.assertTrue(r0.npz["sz_conserved"])
        self.assertEqual(r0.npz["sz_conserved"].dtype, np.bool_)
        self.assertNotIn("S_z is not conserved", r0.log)
        r1 = _run_sc_static(h=0.1, soc=0.3)
        self.assertGreater(float(r1.npz["sz_conservation_residual"]), 1e-12)
        self.assertFalse(r1.npz["sz_conserved"])
        self.assertIn("S_z is not conserved (residual", r1.log)
        self.assertEqual(r1.log.count("S_z is not conserved"), 1)
        self.assertIn("not separate pairing channels.", r1.log)
        for r in (r0, r1):
            ws = np.stack([r.npz["sz_weight_" + c] for c in
                           ("upup", "dndn", "singlet0", "triplet0")])
            self.assertEqual(ws.dtype, np.float64)
            self.assertEqual(ws.shape[1], r.npz["eigenvalues"].shape[0])
            np.testing.assert_allclose(ws.sum(axis=0), 1.0, rtol=0, atol=1e-12)
            # the stored weights are those of the stored eigenvectors
            ev = r.npz["eigenvector_spin_weights"]
            np.testing.assert_allclose(ws[2], ev[:, 0], rtol=0, atol=1e-12)
            np.testing.assert_allclose(ws[3], ev[:, 3], rtol=0, atol=1e-12)

    def test_stdout_line_and_iteration_mode(self):
        r = _run_sc_static(h=0.1, soc=0.0, solver_mode="iteration")
        self.assertRegex(
            r.stdout, r"S_z decomposition of eigenvector 0: up-up = \d\.\d{6}, down-down = "
                      r"\d\.\d{6}, S_z=0 singlet = \d\.\d{6}, S_z=0 triplet = \d\.\d{6} "
                      r"\(the four sum to 1\)")
        self.assertNotIn("eigenvector 1:", r.stdout)
        self.assertEqual(r.npz["sz_weight_upup"].shape, (1,))
        from hwave.solver import so_pairing
        w = so_pairing.so_sz_decomposition(r.npz["gap"], S.NP)
        for c in so_pairing.SZ_COMPONENTS:
            self.assertAlmostEqual(float(r.npz["sz_weight_" + c][0]), w[c], delta=1e-12)

    def test_dynamic_archive_keys(self):
        d = _run_sc_dynamic(h=0.1)
        for key in ("sz_weight_upup", "sz_weight_dndn", "sz_weight_singlet0",
                    "sz_weight_triplet0", "sz_conservation_residual", "sz_conserved"):
            self.assertIn(key, d.npz.files)
        self.assertEqual(d.npz["sz_weight_upup"].shape, d.npz["eigenvalues"].shape)
        self.assertLessEqual(float(d.npz["sz_conservation_residual"]), 1e-12)
        self.assertTrue(d.npz["sz_conserved"])
        self.assertIn("S_z decomposition of eigenvector 1:", d.stdout)
        d1 = _run_sc_dynamic(h=0.1, soc=0.3)
        self.assertGreater(float(d1.npz["sz_conservation_residual"]), 1e-12)
        self.assertIn("S_z is not conserved (residual", d1.log)
        # iteration mode: the one gap is eigenvector 0
        di = _run_sc_archive(0.1, 0.0, {"frequency": "dynamic", "solver_mode": "iteration",
                                        "spectral_shift": "auto", "init_gap": "cos"},
                             "gap_dynamic.npz", nmat=8)
        self.assertEqual(di.npz["sz_weight_upup"].shape, (1,))
        self.assertIn("S_z decomposition of eigenvector 0:", di.stdout)
        self.assertNotIn("eigenvector 1:", di.stdout)
        self._assert_weights_of(di.npz, [di.npz["gap"]])

    def _assert_weights_of(self, npz, gaps):
        """The archived S_z weights are those of ``gaps``, in this order."""
        from hwave.solver import so_pairing
        for i, g in enumerate(gaps):
            w = so_pairing.so_sz_decomposition(g, S.NP)
            for c in so_pairing.SZ_COMPONENTS:
                self.assertEqual(npz["sz_weight_" + c].shape, (len(gaps),))
                self.assertAlmostEqual(float(npz["sz_weight_" + c][i]), w[c], delta=1e-12)

    def test_solver_mode_both_reports_the_listed_eigenvectors(self):
        """``solver_mode = "both"``: the S_z lines and weights belong to the
        eigenvectors of the eigenvalue analysis, not to the iterated gap."""
        from hwave.solver import so_pairing
        r = _run_sc_static(h=0.1, soc=0.0, solver_mode="both")
        self.assertEqual(len(r.npz["eigenvectors"]), 4)
        self._assert_weights_of(r.npz, r.npz["eigenvectors"])
        self.assertEqual(r.stdout.count("S_z decomposition of eigenvector"), 4)
        # the dynamic solver runs the eigenvalue analysis alone and says so
        d = _run_sc_archive(0.1, 0.0, {"frequency": "dynamic", "solver_mode": "both",
                                       "num_eigenvalues": 2, "spectral_shift": "auto"},
                            "gap_dynamic.npz", nmat=8)
        self.assertEqual(d.npz["sz_weight_upup"].shape, d.npz["eigenvalues"].shape)
        self.assertEqual(d.stdout.count("S_z decomposition of eigenvector"), 2)
        self.assertIn("runs the eigenvalue leg only", d.log)
        w0 = so_pairing.so_sz_decomposition(d.npz["gap"], S.NP)
        for c in so_pairing.SZ_COMPONENTS:
            self.assertAlmostEqual(float(d.npz["sz_weight_" + c][0]), w0[c], delta=1e-12)

    def _run_with_residual_input(self, change, frequency):
        """A field-only run (S_z conserved) whose S_z residual sees the arrays
        ``change(name, copy)`` leaves; the kernel itself is not touched."""
        from hwave.solver import so_pairing
        real = so_pairing.sz_conservation_residual
        seen = []

        def residual(V=None, green=None, *, norb_phys):
            arrays = {}
            for name, a in (("V", V), ("green", green)):
                if a is not None:
                    seen.append(name)
                    arrays[name] = change(name, np.array(a))
            return real(norb_phys=norb_phys, **arrays)

        with mock.patch.object(so_pairing, "sz_conservation_residual", side_effect=residual):
            run = _run_sc_static(0.1, 0.0) if frequency == "static" else _run_sc_dynamic(0.1)
        self.assertEqual(sorted(seen), ["V", "green"])
        return run

    #: a spin-flip entry of each array: S(a) + S(d) != S(b) + S(c), G_up,down
    _SPIN_FLIP = {"V": (0, 0, 0, S.NP), "green": (0, S.NP)}

    def test_residual_covers_the_vertex_and_the_green_function(self):
        """The archived residual is ``max(r_V, r_G)``: a violation in either
        array alone is reported with its own size."""
        for frequency in ("static", "dynamic"):
            for broken, size in (("V", 0.25), ("green", 0.125)):
                def change(name, a):
                    if name == broken:
                        a[self._SPIN_FLIP[name]] = size * np.abs(a).max()
                    return a
                with self.subTest(frequency=frequency, broken=broken):
                    r = self._run_with_residual_input(change, frequency)
                    self.assertAlmostEqual(float(r.npz["sz_conservation_residual"]), size,
                                           delta=1e-12)
                    self.assertFalse(r.npz["sz_conserved"])

    def test_non_finite_vertex_or_green_stops_the_run(self):
        """A NaN in what the S_z residual reads ends the run before a gap
        archive is written."""
        import hwave.sc as sc
        from hwave.solver import so_pairing
        real = so_pairing.sz_conservation_residual
        for frequency, eli in (("static", {}),
                               ("dynamic", {"frequency": "dynamic", "spectral_shift": "auto"})):
            for broken in ("V", "green"):
                injected = []

                def residual(V=None, green=None, *, norb_phys):
                    arrays = {"V": V, "green": green}
                    if arrays[broken] is not None:
                        arrays[broken] = np.array(arrays[broken])
                        arrays[broken][self._SPIN_FLIP[broken]] = np.nan
                        injected.append(broken)
                    return real(norb_phys=norb_phys, **arrays)
                with self.subTest(frequency=frequency, broken=broken), _TmpDirs() as t:
                    d = t.new()
                    inp = _sc_input(d, _sc_model(d, extern=0.1),
                                    eli=dict(eli, num_eigenvalues=2), nmat=8)
                    with _quiet(), mock.patch.object(
                            so_pairing, "sz_conservation_residual", side_effect=residual), \
                            self.assertRaisesRegex(ValueError, "non-finite"):
                        sc.calc_eliashberg(inp)
                    self.assertTrue(injected)
                    out = inp["file"]["output"]["path_to_output"]
                    written = os.listdir(out) if os.path.exists(out) else []
                    self.assertEqual([f for f in written if f.startswith("gap")], [])


# ---------------------------------------------------------------------------
# 0-S3: the weak-field limit h -> 0 (design amendment A-1)
# ---------------------------------------------------------------------------

#: the field sequence of the h -> 0 gate (solved in this order)
_H_SEQ = (0.0, 0.5e-3, 1e-3, 2e-3, 4e-3)
#: pinned fixture: the SU(2) two-orbital model, no spin-orbit coupling, 4 x 4,
#: filling 0.35 (not particle-hole symmetric), the field in Transfer
_FL_FILLING = 0.35
_FL_DIM = 120


def _sc_dense_operator(h, filling):
    """The dense kernel operator the production static spin-orbital run
    builds (field ``h`` in Transfer, ``filling``), and its gap shape."""
    import hwave.sc as sc
    from hwave.solver.eliashberg import static as sc_static
    cap = {}
    real_solve = sc_static._so_solve_eigenvalue

    def solve(A, basis, *a, **kw):
        cap["A"] = A
        return real_solve(A, basis, *a, **kw)

    Nx, Ny, Nz = S.CELL
    shape = (S.ND, S.ND, Nx, Ny, Nz)
    n = int(np.prod(shape))
    with _TmpDirs() as t:
        d = t.new()
        files = _sc_model(d, transfer_zeeman=h)
        inp = _sc_input(d, files, eli={"num_eigenvalues": n}, nmat=32, filling=filling)
        with _quiet(), mock.patch.object(sc_static, "_so_solve_eigenvalue", side_effect=solve):
            sc.calc_eliashberg(inp)
    return cap["A"].matmat(np.eye(n, dtype=complex)), shape


def _sc_full_spectra(H, filling=_FL_FILLING):
    """Every eigenvalue of the kernel on the antisymmetric gaps at each field
    of ``H`` (rows, in the order of ``H``), and the eigenvectors (columns, in
    the full gap space) at ``H[0]``, the gap shape and the reduced kernels
    (one per field). One orthonormal basis of range(P), built here from the
    dense projector, serves every field."""
    lams, vecs0, Q, Ks = [], None, None, []
    for k, h in enumerate(H):
        M, shape = _sc_dense_operator(h, filling)
        if Q is None:
            P = S._dense_P(shape)
            assert np.abs(P @ P - P).max() <= 1e-14, "P is not a projector"
            w, U = np.linalg.eigh(P)
            Q = U[:, w > 0.5]
        K = Q.conj().T @ M @ Q
        vals, vecs = np.linalg.eig(K)
        lams.append(vals)
        Ks.append(K)
        if k == 0:
            vecs0 = Q @ vecs
    return np.array(lams), vecs0, shape, Ks


class TestFieldLimit(unittest.TestCase):                                # 0-S3
    """Without spin-orbit coupling a weak Zeeman field splits each pairing
    eigenvalue linearly: an SU(2) triplet (degeneracy 3m) into m slopes near
    zero (S_z = 0) and m pairs of opposite slopes (up-up / down-down), while
    a singlet does not move at first order. Assertions 1, 3 and 4 apply to
    the leading isolated clusters; 2 and 5 are global. The measures and the
    isolation rule are those of ``tests/so_zero_field.py``."""

    def test_linear_triplet_splitting(self):
        H = _H_SEQ
        lams, vecs0, shape, Ks = _sc_full_spectra(H)
        self.assertEqual(lams.shape, (len(H), _FL_DIM))
        m = so_zero_field.zero_field_measures(lams, vecs0, shape, S.NP, H, kernels=Ks[:2])
        so_zero_field.assert_zero_field(self, m)
        # the conditions on singlets and triplets are not met by an empty selection
        kinds = [k for k, _ in m["selected"]]
        self.assertGreaterEqual(kinds.count("singlet"), 4, m)
        self.assertGreaterEqual(kinds.count("triplet"), 2, m)


# ------------------------------------------------- a general Extern table
#
# Every fixture above is on-site, diagonal and orbital-uniform, so a sign
# flip R -> -R, a transpose [a, b] -> [b, a] or an orbital permutation of the
# Extern table would pass them. The table below has R != 0 entries (each with
# its Hermitian partner at -R), off-diagonal and complex entries, and differs
# between the orbitals; the 4 x 3 lattice distinguishes R from -R along both
# axes.

#: the general Extern table, physical 0-based orbitals: {R: 2 x 2 block}
_GEN_B = np.array([[0.12 + 0.05j, -0.08 + 0.11j], [0.06 - 0.04j, -0.09 + 0.03j]])
_GEN_C = np.array([[0.04 - 0.07j, 0.10 + 0.02j], [-0.05 + 0.06j, 0.07j]])
_GEN_EXTERN = {(1, 0, 0): _GEN_B, (-1, 0, 0): _GEN_B.conj().T,
               (0, 1, 0): _GEN_C, (0, -1, 0): _GEN_C.conj().T,
               (0, 0, 0): np.array([[0.15, 0.05 + 0.03j], [0.05 - 0.03j, -0.10]])}
_GEN_COEFF = 0.7
_GEN_CELL = [4, 3, 1]
_GEN_SOC = 0.35


def _gen_extern_rows():
    """``_GEN_EXTERN`` as 1-based Extern file rows."""
    return [R + (a + 1, b + 1, v.real, v.imag)
            for R, blk in _GEN_EXTERN.items()
            for (a, b), v in np.ndenumerate(blk)]


def _gen_add_to_transfer(path, coeff):
    """Write ``coeff * sigma^z_s * H_ab(R)`` of ``_GEN_EXTERN`` into the
    Transfer file at the interleaved 1-based index ``2a + s + 1`` (s = 0 up
    with +, s = 1 down with -), added to any row already there."""
    dim, _nr, _deg, rows = _read_w90_rows(path)
    table = {r[:5]: complex(r[5], r[6]) for r in rows}
    assert len(table) == len(rows)
    for R, blk in _GEN_EXTERN.items():
        for (a, b), v in np.ndenumerate(blk):
            for s, sign in ((0, 1.0), (1, -1.0)):
                key = R + (2 * a + s + 1, 2 * b + s + 1)
                table[key] = table.get(key, 0.0) + coeff * sign * v
    S._wfile(path, "Transfer", dim,
             [k + (v.real, v.imag) for k, v in table.items()])


def _gen_model(d, route, types=S._SU2_TYPES):
    """The two-orbital model (``soc = _GEN_SOC``) with the general field
    along ``route`` ("extern", "transfer" or None)."""
    files = _sc_model(d, soc=_GEN_SOC, types=types)
    if route == "extern":
        _write_w90(d, S.NP, _gen_extern_rows())
        files = dict(files, Extern="extern.dat")
    elif route == "transfer":
        _gen_add_to_transfer(os.path.join(d, "transfer.dat"), _GEN_COEFF)
    else:
        assert route is None, route
    return files


def _gen_sc_band(route):
    """hwave_sc epsilon(k) of the general model, RPA layout ``(nvol, nd, nd)``."""
    import hwave.sc as sc
    from hwave.solver.eliashberg import static as sc_static
    seen = {}

    def spy_eig(eps, *a, **kw):
        seen["eps"] = np.array(eps, copy=True)
        raise _Stop()

    with _TmpDirs() as t:
        d = t.new()
        files = _gen_model(d, route)
        inp = _sc_input(d, files, coeff_extern=_GEN_COEFF, CellShape=list(_GEN_CELL))
        with _quiet(), mock.patch.object(sc_static, "_calc_eigenvalues", side_effect=spy_eig):
            try:
                sc.calc_eliashberg(inp)
            except _Stop:
                pass
    return _to_rpa_layout(seen["eps"])


def _gen_solver_band(route, mode):
    """H0(k) ``(nvol, nd, nd)`` of the spin-orbital RPA or Hartree-Fock FLEX
    (general scheme, through ``hwave.qlms.run``) on the general model."""
    import hwave.qlms as qlms
    import hwave.solver.rpa as rpa_mod
    seen = {}
    real_eps = rpa_mod.RPA._calc_epsilon_k

    def spy(self_, green_info):
        real_eps(self_, green_info)
        seen["H0"] = np.array(self_.H0_k, copy=True)
        seen["spin_mode"] = self_.spin_mode
        raise _Stop()

    types = S._SU2_TYPES if mode == "RPA" else ("CoulombIntra",)
    with _TmpDirs() as t:
        d = t.new()
        files = _gen_model(d, route, types=types)
        inp = _sc_input(d, files, coeff_extern=_GEN_COEFF, out="out_" + mode,
                        CellShape=list(_GEN_CELL))
        inp["mode"]["mode"] = mode
        inp["mode"]["calc_scheme"] = "general"
        if mode == "FLEX":
            inp["mode"]["param"].update(flex_hartree_fock=True, IterationMax=1)
        inp["file"]["input"]["path_to_input"] = d
        del inp["eliashberg"]
        inp["log"] = {"print_level": 0}
        with _quiet(), mock.patch.object(rpa_mod.RPA, "_calc_epsilon_k", autospec=True,
                                         side_effect=spy):
            try:
                qlms.run(input_dict=inp)
            except _Stop:
                pass
    assert seen["spin_mode"] == "spinful", seen["spin_mode"]
    return seen["H0"].reshape(-1, S.ND, S.ND)


class TestGeneralExtern(unittest.TestCase):
    """A general Extern table (R != 0, off-diagonal, complex, orbital
    dependent, coeff_extern = 0.7) reaches hwave_sc, the RPA and the FLEX
    band as the Transfer rows ``+-coeff_extern H_ab(R)`` on ``2a + s + 1``
    written independently here."""

    @classmethod
    def setUpClass(cls):
        cls.sc_ext = _gen_sc_band("extern")
        cls.sc_tr = _gen_sc_band("transfer")
        cls.sc_0 = _gen_sc_band(None)

    def test_field_is_general(self):
        n = S.NP
        diff = self.sc_tr - self.sc_0
        up = diff[:, :n, :n]
        self.assertGreater(np.abs(up[:, 0, 1]).max(), 0.1)              # off-diagonal
        self.assertGreater(np.abs(up[:, 0, 0] - up[:, 1, 1]).max(), 0.1)  # orbital dependent
        self.assertGreater(np.ptp(up[:, 0, 0].real), 0.1)              # k dependent (R != 0)
        self.assertGreater(np.abs(up - up.transpose(0, 2, 1)).max(), 0.1)   # not symmetric

    def test_sc_extern_equals_transfer_route(self):
        np.testing.assert_allclose(self.sc_ext, self.sc_tr, rtol=0, atol=1e-13)

    def test_sc_band_equals_rpa(self):
        np.testing.assert_allclose(self.sc_ext, _gen_solver_band("extern", "RPA"),
                                   rtol=0, atol=1e-13)

    def test_rpa_extern_equals_transfer_route(self):
        np.testing.assert_allclose(_gen_solver_band("extern", "RPA"), self.sc_tr,
                                   rtol=0, atol=1e-13)

    def test_flex_extern_equals_transfer_route(self):
        ext = _gen_solver_band("extern", "FLEX")
        np.testing.assert_allclose(ext, _gen_solver_band("transfer", "FLEX"),
                                   rtol=0, atol=1e-13)
        np.testing.assert_allclose(ext, self.sc_tr, rtol=0, atol=1e-13)


class TestCoeffExternValidation(unittest.TestCase):
    """In spin-orbital mode RPA, FLEX and hwave_sc accept or refuse the same
    coeff_extern values, with the same message."""

    MSG = r"^\[mode\.param\] coeff_extern must be a finite real number, got {}$"

    def _rpa(self, value, mode="RPA"):
        param = dict(_E1_PARAM, CellShape=[4, 1, 1], coeff_extern=value)
        extra = {"calc_scheme": "general"}
        if mode == "RPA":
            extra["calc_type"] = "ring"
        else:
            param.update(SubShape=[1, 1, 1], flex_hartree_fock=True, IterationMax=1)
        with _TmpDirs() as t:
            d = t.new()
            inter = _so_1orb_fixture(d, "extern")
            _run(d, mode, param, inter, {"green": "green.npz"}, True, extra)

    def _sc(self, value):
        with _TmpDirs() as t:
            d = t.new()
            files = _sc_model(d, extern=0.1)
            with _quiet():
                import hwave.sc as sc
                sc.calc_eliashberg(_sc_input(d, files, coeff_extern=value))

    @solver_checks_only()
    def test_bool_and_non_finite_refused_alike(self):
        import re
        for value, shown in ((True, "True"), (float("nan"), "nan"), ("1.0", "'1.0'")):
            pattern = self.MSG.format(re.escape(shown))
            for name, run in (("RPA", lambda v: self._rpa(v)),
                              ("FLEX", lambda v: self._rpa(v, "FLEX")),
                              ("hwave_sc", self._sc)):
                with self.subTest(value=value, solver=name), \
                        self.assertRaisesRegex(ValueError, pattern):
                    run(value)


class TestEpsilonKNotInPlace(unittest.TestCase):
    """Adding the Extern field to H0(k) leaves the stored band and a
    caller's ``trans_mod`` untouched, so a repeated call gives the same
    H0(k)."""

    def test_repeated_call(self):
        import hwave.qlmsio as qlmsio
        import hwave.solver.rpa as rpa_mod
        with _TmpDirs() as t:
            d = t.new()
            inter = _so_1orb_fixture(d, "extern")
            inter["path_to_input"] = d
            mode = {"mode": "RPA", "enable_spin_orbital": True, "calc_scheme": "general",
                    "calc_type": "ring", "param": dict(_E1_PARAM, CellShape=[4, 1, 1])}
            with _quiet():
                ham = qlmsio.read_input_k.QLMSkInput(
                    {"path_to_input": d, "interaction": inter}).get_param("ham")
                solver = rpa_mod.RPA(ham, {"print_level": 0}, mode)
                stored = solver.ham_info.ham_trans_q
                before = stored.tobytes()
                solver._calc_epsilon_k({})
                first = np.array(solver.H0_k, copy=True)
                solver._calc_epsilon_k({})
                second = np.array(solver.H0_k, copy=True)
                self.assertEqual(solver.ham_info.ham_trans_q.tobytes(), before)
                self.assertIs(solver.ham_info.ham_trans_q, stored)
                np.testing.assert_array_equal(first, second)
                no_field = stored.reshape(first.shape)
                self.assertGreater(np.abs(first - no_field).max(), 0.05)   # field applied
                trans_mod = np.array(stored, copy=True)
                tm_before = trans_mod.tobytes()
                solver._calc_epsilon_k({"trans_mod": trans_mod})
                self.assertEqual(trans_mod.tobytes(), tm_before)
                np.testing.assert_array_equal(solver.H0_k, first)


def _e2e_input(d, route):
    """The 0-E1 fixture (complex SOC, ``h = _H``) in ``route`` written into
    ``d``, as the input description of the ``tests.test_so_provenance``
    runners."""
    inter = _so_1orb_fixture(d, route)
    param = dict(_E1_PARAM, CellShape=[4, 1, 1], SubShape=[1, 1, 1])
    return {"dir": d, "inter": inter, "param": param, "cell": (4, 1, 1),
            "sub_shape": (1, 1, 1)}


def _flex_e2e(inp):
    """The converged spin-orbital Hartree-Fock FLEX of ``inp`` through
    ``hwave.qlms.run``, writing chiq, chi0q, green, sigma and energy.dat into
    ``<dir>/output_FLEX``; returns ``(status, mu)`` with ``mu`` the
    ChemicalPotential of energy.dat."""
    import hwave.qlms as qlms
    d = inp["dir"]
    out = os.path.join(d, "output_FLEX")
    param = dict(_F1_PARAM, IterationMax=200, EPS=10, coeff_extern=1.0)
    run_inp = {"log": {"print_level": 0},
               "mode": {"mode": "FLEX", "enable_spin_orbital": True, "param": param,
                        "calc_scheme": "general"},
               "file": {"input": {"path_to_input": d,
                                  "interaction": dict(inp["inter"], path_to_input=d)},
                        "output": {"chiq": "chiq.npz", "chi0q": "chi0q.npz",
                                   "green": "green.npz", "sigma": "sigma.npz",
                                   "energy": "energy.dat", "path_to_output": out}}}
    with _quiet():
        status = qlms.run(input_dict=run_inp)
    mu = None
    with open(os.path.join(out, "energy.dat")) as f:
        for line in f:
            if line.split("=")[0].strip() == "ChemicalPotential":
                mu = float(line.split("=")[1])
    return status, mu


class TestFlexToScExternEndToEnd(unittest.TestCase):
    """The Zeeman field from FLEX to hwave_sc: a spin-orbital Hartree-Fock
    FLEX run with the field as Extern (``coeff_extern = 1``) or as on-site
    Transfer rows, whose chiq / chi0q / green / sigma archives hwave_sc
    then reads (``chi0q_mode = "flex"``, static and dynamic) on the same
    route. The archives are accepted, the two routes give the same
    eigenvalues and S_z weights (which sum to 1), the gap archive records
    the FLEX chemical potential, and a consumer on the other route is
    refused by the band check."""

    _SZ_KEYS = ("sz_weight_upup", "sz_weight_dndn", "sz_weight_singlet0",
                "sz_weight_triplet0")

    @classmethod
    def setUpClass(cls):
        import tests.test_so_provenance as P
        cls.P = P
        cls.tmp = _TmpDirs()
        cls.inp, cls.flex, cls.gap = {}, {}, {}
        for route in ("extern", "transfer"):
            inp = _e2e_input(cls.tmp.new(), route)
            cls.inp[route] = inp
            cls.flex[route] = _flex_e2e(inp)
            for freq in ("static", "dynamic"):
                cls.gap[route, freq] = P._sc("flex", inp, frequency=freq).npz

    @classmethod
    def tearDownClass(cls):
        cls.tmp.__exit__(None, None, None)

    def test_flex_converged(self):
        for route in ("extern", "transfer"):
            status, mu = self.flex[route]
            self.assertTrue(status["scf_converged"], route)
            self.assertIsNotNone(mu, route)
        self.assertAlmostEqual(self.flex["extern"][1], self.flex["transfer"][1], delta=1e-10)

    def test_routes_same_eigenvalues(self):
        for freq in ("static", "dynamic"):
            a = self.gap["extern", freq]["eigenvalues"]
            b = self.gap["transfer", freq]["eigenvalues"]
            self.assertEqual(a.shape, (2,))
            self.assertLessEqual(assignment_max(a, b), 1e-10 * np.abs(b).min(), freq)

    def test_sz_weights_agree_and_sum_to_one(self):
        for freq in ("static", "dynamic"):
            for route in ("extern", "transfer"):
                g = self.gap[route, freq]
                total = sum(np.asarray(g[k]) for k in self._SZ_KEYS)
                np.testing.assert_allclose(total, 1.0, atol=1e-10,
                                           err_msg=(route, freq))
            for k in self._SZ_KEYS:
                np.testing.assert_allclose(self.gap["extern", freq][k],
                                           self.gap["transfer", freq][k],
                                           atol=1e-10, err_msg=(k, freq))

    def test_extern_field_is_logged(self):
        """Both solvers build the field band in ``chi0q_mode = "flex"`` too,
        and state its sign on the Extern route only."""
        for freq in ("static", "dynamic"):
            for route in ("extern", "transfer"):
                with self.subTest(frequency=freq, route=route):
                    # _sc silences the run itself
                    with _capture_logs() as cap, \
                            mock.patch.object(self.P, "_quiet", contextlib.nullcontext):
                        self.P._sc("flex", self.inp[route], frequency=freq)
                    self.assertEqual(cap.text().count("Zeeman sign: +h raises spin-up"),
                                     1 if route == "extern" else 0)
                    self.assertNotIn("the two fields add", cap.text())

    def test_gap_records_flex_mu(self):
        for (route, freq), g in self.gap.items():
            mu = self.flex[route][1]
            self.assertAlmostEqual(float(g["state_mu"]), mu, delta=1e-12,
                                   msg=(route, freq))
            self.assertEqual(bool(g["prov_extern_present"]), route == "extern")
            # the closure density is recomputed on hwave_sc's own band: it
            # closes to the filling target only if that band carries the field
            self.assertAlmostEqual(float(g["state_density"]),
                                   float(g["state_target"]), delta=1e-8,
                                   msg=(route, freq))

    def test_cross_route_consumer_refused(self):
        """FLEX archives produced on the Transfer route, hwave_sc on the
        Extern route: the band check refuses them."""
        src = os.path.join(self.inp["transfer"]["dir"], "output_FLEX")
        for freq in ("static", "dynamic"):
            with self.assertRaisesRegex(ValueError, r"\(written by .*band differs: "):
                self.P._sc("flex", self.inp["extern"], src=src, frequency=freq)


if __name__ == "__main__":
    unittest.main()
