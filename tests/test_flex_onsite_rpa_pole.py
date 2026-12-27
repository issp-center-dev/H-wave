"""The static RPA pole of the on-site FLEX path and of the dynamic
Eliashberg solver fed by it (issue #397).

A numerically converged on-site FLEX solution can lie past the static RPA
pole of its spin (or charge) channel: the final Stoner factor
``max_q eig[-chi0(q, 0) W]`` is 1 or more, so the dressed susceptibility
describes no stable state, yet ``scf_status.dat`` says ``converged = true``
and ``hwave_sc`` reports a pairing eigenvalue with ``eigen_converged =
true``. As on the bond paths (issue #345), the final result now gets ONE
WARNING and, past the pole only, the provenance keys ``rpa_past_pole``,
``rpa_pole_indicator_<channel>`` and ``rpa_pole_q_<channel>``:

* FLEX: in the chiq archives (``chiq_s``, ``chiq_c``, ``chiq``), for the
  FINAL iterate only (an early crossing that recovers is not reported);
* the dynamic ``hwave_sc`` run: ``eigenvalue.dat`` and ``gap_dynamic.npz``
  (``chi0q_mode = "flex"``, and ``"calc"`` on the spin-orbital path).

The convergence flags and every number are unchanged; a run below the pole
writes exactly what it wrote before (checked against a run with the check
stubbed out).
"""
import contextlib
import copy
import logging
import os
import re
import shutil
import tempfile
import unittest
from unittest import mock

import numpy as np

from hwave import qlms, sc
from hwave.solver import bond_channels
from tests.bit_identity import gap_sign, same_values

POLE_TEXT = "past its pole"
POLE_KEYS = ("rpa_past_pole", "rpa_pole_indicator_", "rpa_pole_q_")


class _Records(logging.Handler):
    def __init__(self):
        super().__init__(level=logging.INFO)
        self.records = []

    def emit(self, record):
        self.records.append(record)


@contextlib.contextmanager
def _captured():
    root = logging.getLogger()
    h = _Records()
    level = root.level
    root.addHandler(h)
    root.setLevel(logging.INFO)
    try:
        yield h.records
    finally:
        root.removeHandler(h)
        root.setLevel(level)


def _pole_warnings(records):
    return [r for r in records if r.levelno == logging.WARNING
            and POLE_TEXT in r.getMessage()]


@contextlib.contextmanager
def _stubbed():
    """The pole check replaced by one that never reports: the outputs of
    the code before the check."""
    with mock.patch.object(bond_channels, "check_rpa_pole",
                           lambda indicators, **kw: bond_channels.RpaPoleReport({})):
        yield


def _npz(path):
    with np.load(path) as z:
        return {k: z[k] for k in z.files}


def _is_pole_key(k):
    return k.startswith(POLE_KEYS)


#: two runs of the same input may differ in the last bits on some builds
#: (threaded FFT / BLAS reductions); the check itself is read-only
RTOL = 1e-10


def _assert_npz_equal(test, a, b, ignore_pole=False):
    """The same member set, and the same values: bitwise for non-float
    members, to round-off (:data:`RTOL`) for float and complex ones."""
    ka = {k for k in a if not (ignore_pole and _is_pole_key(k))}
    kb = {k for k in b if not (ignore_pole and _is_pole_key(k))}
    test.assertEqual(ka, kb)
    for k in ka:
        x, y = np.asarray(a[k]), np.asarray(b[k])
        if k == "gap":
            x = gap_sign(x, y) * x
        if x.dtype.kind in "fc":
            scale = float(np.nanmax(np.abs(y))) if y.size else 0.0
            # eigenvectors converge to the eigen-solver's tolerance, and
            # round-off measures (pauli_leakage ~ 1e-15) to round-off
            np.testing.assert_allclose(x, y, rtol=RTOL, atol=max(1e-9 * scale, 1e-12),
                                       err_msg=k, equal_nan=True)
        else:
            np.testing.assert_array_equal(x, y, err_msg=k)


def _assert_text_equal(test, a, b):
    """The same text, numeric tokens to round-off (the last printed digit
    of a ``%.8e`` value can flip between two runs on some builds)."""
    la, lb = a.splitlines(), b.splitlines()
    test.assertEqual(len(la), len(lb))
    for x, y in zip(la, lb):
        tx, ty = x.split(), y.split()
        test.assertEqual(len(tx), len(ty), (x, y))
        for u, v in zip(tx, ty):
            ku, _, nu = u.rpartition("=")
            kv, _, nv = v.rpartition("=")
            test.assertEqual(ku, kv, (x, y))
            try:
                fu, fv = float(nu), float(nv)
            except ValueError:
                test.assertEqual(u, v, (x, y))
                continue
            test.assertTrue(fu == fv or abs(fu - fv) <= 1e-7 * max(1.0, abs(fv)),
                            (x, y))


def _assert_same_layout(test, text, text2, gap, gap2):
    """The outputs of a run past the pole and of the stubbed run: the same
    lines and members apart from the pole keys. Values are not compared
    (the spin-orbital outputs carry digests of the Green function, which
    differ between two runs on builds whose reductions are not bitwise
    reproducible)."""
    def heads(t):
        return [ln.split("=")[0].split(":")[0].strip() for ln in t.splitlines()
                if ln.startswith("#")]
    test.assertEqual(heads(_strip_pole_lines(text)), heads(text2))
    test.assertEqual({k for k in gap if not _is_pole_key(k)}, set(gap2))


def _strip_pole_lines(text):
    return "".join(ln for ln in text.splitlines(True)
                   if not ln.lstrip("# ").startswith(POLE_KEYS))


# ---------------------------------------------------------------------------
# the issue's one-orbital fixture (4 x 4, T = 0.05, fixed mu = -2)
# ---------------------------------------------------------------------------

def _config(d, U, scheme="general", **param):
    src = os.path.join("tests", "rpa", "input")
    for name in ("geom.dat", "transfer.dat", "coulombintra.dat"):
        with open(os.path.join(src, name)) as f:
            text = f.read()
        if name == "coulombintra.dat":
            text = text.replace("4.000000000000", "{:.12f}".format(U))
        with open(os.path.join(d, name), "w") as f:
            f.write(text)
    p = dict(CellShape=[4, 4, 1], SubShape=[1, 1, 1], T=0.05, mu=-2.0,
             Nmat=64, Mix=0.1, mixing_scheme="anderson", anderson_depth=10,
             IterationMax=70, fft_workers=1)
    p.update(param)
    h = dict(path_to_input=d, Geometry="geom.dat", Transfer="transfer.dat",
             CoulombIntra="coulombintra.dat")
    files = dict(input=dict(path_to_input=d, interaction=h),
                 output=dict(path_to_output=d, chi0q="chi0q", chiq_s="chiq_s",
                             chiq_c="chiq_c", green="green", energy="energy.dat"))
    pair = dict(frequency="dynamic", chi0q_mode="flex", pairing_type="singlet",
                flex_chi_s="chiq_s.npz", flex_chi_c="chiq_c.npz",
                flex_green="green.npz", solver_mode="eigenvalue",
                spectral_shift="auto", num_eigenvalues=6, fft_workers=1)
    return dict(mode=dict(mode="FLEX", calc_scheme=scheme, param=p),
                file=files, eliashberg=pair, log={"print_level": 0})


def _config_2orb(d, U, scheme="reduced", **param):
    """The two-orbital model of tests/rpa/input_2orb: CoulombIntra ``U``,
    on-site inter-orbital ``U' = U / 2`` and Hund ``J = U / 4``."""
    cfg = _config(d, U, scheme, **param)
    src = os.path.join("tests", "rpa", "input_2orb")
    for name, old, new in (("geom.dat", None, None), ("transfer.dat", None, None),
                           ("coulombintra.dat", "4.000000000000", U),
                           ("onsite_inter.dat", "0.700000000000", 0.5 * U),
                           ("hund_onsite.dat", "1.000000000000", 0.25 * U)):
        with open(os.path.join(src, name)) as f:
            text = f.read()
        if old is not None:
            assert old in text
            text = text.replace(old, "{:.12f}".format(new))
        with open(os.path.join(d, name), "w") as f:
            f.write(text)
    cfg["file"]["input"]["interaction"].update(CoulombInter="onsite_inter.dat",
                                               Hund="hund_onsite.dat")
    return cfg


def _run_flex(cfg):
    with _captured() as rec:
        res = qlms.run(input_dict=copy.deepcopy(cfg))
    return res, rec


@contextlib.contextmanager
def _pinned_rng():
    """scipy's ARPACK draws its start vector from a fresh
    ``numpy.random.default_rng()`` (OS entropy) on every call; pin it so
    that two solves of the same operator return the same vector (as in
    tests/test_eliashberg_dynamic_refactor.py)."""
    real = np.random.default_rng

    def pinned(seed=None):
        return real(20261216 if seed is None else seed)

    np.random.default_rng = pinned
    try:
        yield
    finally:
        np.random.default_rng = real


def _run_sc(cfg, frequency="dynamic"):
    """hwave_sc on the FLEX outputs of ``cfg``: ``(lambda, eigenvalue.dat
    text, gap_dynamic.npz members (dynamic) or the gap.dat text (static),
    log records)``."""
    d = cfg["file"]["output"]["path_to_output"]
    with open(os.path.join(d, "energy.dat")) as f:
        energy = dict(s.split(" = ", 1) for s in f.read().splitlines() if " = " in s)
    eli = copy.deepcopy(cfg)
    eli["mode"]["param"].pop("mu")
    norb = 2 if "Hund" in cfg["file"]["input"]["interaction"] else 1
    eli["mode"]["param"]["filling"] = float(energy["NCond"]) / (2 * norb * 4 * 4)
    eli["eliashberg"]["frequency"] = frequency
    with _captured() as rec, _pinned_rng():
        lam = sc.calc_eliashberg(eli)
    with open(os.path.join(d, "eigenvalue.dat")) as f:
        text = f.read()
    if frequency == "dynamic":
        return lam, text, _npz(os.path.join(d, "gap_dynamic.npz")), rec
    with open(os.path.join(d, "gap.dat")) as f:
        return lam, text, f.read(), rec


def _header(text):
    """``{key: value}`` of the ``# key=value`` lines of an eigenvalue file."""
    out = {}
    for ln in text.splitlines():
        if ln.startswith("# ") and "=" in ln:
            k, _, v = ln[2:].partition("=")
            out[k.strip()] = v.strip()
    return out


class _Dirs(unittest.TestCase):

    def _dir(self):
        d = tempfile.mkdtemp(prefix="flex_pole_")
        self.addCleanup(shutil.rmtree, d, True)
        return d


class TestFlexPastPole(_Dirs):
    """U = 0.89: FLEX converges to a state past the static spin pole
    (final Stoner factor 1.228 at q = 0)."""

    def test_flag_warning_and_unchanged_numbers(self):
        for scheme in ("general", "reduced"):
            with self.subTest(scheme=scheme):
                d = self._dir()
                cfg = _config(d, 0.89, scheme)
                res, rec = _run_flex(cfg)
                self.assertTrue(res["scf_converged"])
                self.assertIs(res.get("rpa_past_pole"), True)
                warns = _pole_warnings(rec)
                self.assertEqual(len(warns), 1, [w.getMessage() for w in warns])
                msg = warns[0].getMessage()
                self.assertIn("the spin channel", msg)
                self.assertIn("at q = (0, 0, 0)", msg)
                self.assertNotIn("cond_tol", msg)
                self.assertEqual(warns[0].name, "hwave.solver.flex")
                for name in ("chiq_s.npz", "chiq_c.npz"):
                    z = _npz(os.path.join(d, name))
                    self.assertIs(bool(z["rpa_past_pole"]), True)
                    self.assertEqual(z["rpa_past_pole"].dtype, np.bool_)
                    self.assertAlmostEqual(float(z["rpa_pole_indicator_spin"]), 1.228113,
                                           places=5)
                    np.testing.assert_array_equal(z["rpa_pole_q_spin"], [0.0, 0.0, 0.0])
                    self.assertLess(float(z["rpa_pole_indicator_charge"]), 1.0)
                    self.assertEqual(z["rpa_pole_q_charge"].shape, (3,))
                for name in ("green.npz", "chi0q.npz"):
                    self.assertFalse([k for k in _npz(os.path.join(d, name))
                                      if _is_pole_key(k)])
                # the convergence record keeps its format and its meaning
                with open(os.path.join(d, "scf_status.dat")) as f:
                    status = f.read()
                self.assertIn("converged = true", status)
                self.assertNotIn("pole", status)

                # every number equals that of the run without the check
                d2 = self._dir()
                with _stubbed():
                    res2, rec2 = _run_flex(_config(d2, 0.89, scheme))
                self.assertEqual(_pole_warnings(rec2), [])
                self.assertNotIn("rpa_past_pole", res2)
                for name in ("chiq_s.npz", "chiq_c.npz", "green.npz", "chi0q.npz"):
                    _assert_npz_equal(self, _npz(os.path.join(d, name)),
                                      _npz(os.path.join(d2, name)), ignore_pole=True)
                with open(os.path.join(d2, "scf_status.dat")) as f:
                    _assert_text_equal(self, f.read(), status)

    def test_dynamic_eliashberg_carries_the_flag(self):
        d = self._dir()
        cfg = _config(d, 0.89)
        _run_flex(cfg)
        lam, text, gap, rec = _run_sc(cfg)
        self.assertAlmostEqual(lam, 1.503106, places=5)
        warns = _pole_warnings(rec)
        self.assertEqual(len(warns), 1)
        self.assertIn("hwave_sc dynamic", warns[0].getMessage())
        head = _header(text)
        self.assertEqual(head["eigen_converged"], "true")
        self.assertEqual(head["rpa_past_pole"], "true")
        self.assertAlmostEqual(float(head["rpa_pole_indicator_spin"]), 1.228113, places=5)
        self.assertEqual(head["rpa_pole_q_spin"], "(0, 0, 0)")
        self.assertIn("rpa_pole_indicator_charge", head)
        self.assertIs(bool(gap["rpa_past_pole"]), True)
        self.assertIs(bool(gap["eigen_converged"]), True)
        self.assertAlmostEqual(float(gap["rpa_pole_indicator_spin"]), 1.228113, places=5)
        np.testing.assert_array_equal(gap["rpa_pole_q_spin"], [0.0, 0.0, 0.0])
        # the hwave_sc value is recomputed from the archived dressed chi and
        # equals the one FLEX recorded
        chis = _npz(os.path.join(d, "chiq_s.npz"))
        self.assertAlmostEqual(float(gap["rpa_pole_indicator_spin"]),
                               float(chis["rpa_pole_indicator_spin"]), places=8)

        # lambda, eigen_converged and every other output are unchanged
        with _stubbed():
            lam2, text2, gap2, rec2 = _run_sc(cfg)
        self.assertEqual(_pole_warnings(rec2), [])
        self.assertAlmostEqual(lam2, lam, delta=RTOL * abs(lam))
        _assert_text_equal(self, _strip_pole_lines(text), text2)
        _assert_npz_equal(self, gap, gap2, ignore_pole=True)


class TestStableControl(_Dirs):
    """U = 0.2 (final Stoner factor 0.236): no flag, no WARNING, and every
    output identical to a run without the check."""

    def test_no_flag_and_identical_outputs(self):
        d = self._dir()
        cfg = _config(d, 0.2)
        res, rec = _run_flex(cfg)
        self.assertTrue(res["scf_converged"])
        # checked and below the pole: False (absent only when not checked)
        self.assertIs(res.get("rpa_past_pole"), False)
        lam, text, gap, rec_sc = _run_sc(cfg)
        self.assertEqual(_pole_warnings(rec + rec_sc), [])
        self.assertNotIn("rpa_", text)
        self.assertFalse([k for k in gap if _is_pole_key(k)])
        outs = {n: _npz(os.path.join(d, n))
                for n in ("chiq_s.npz", "chiq_c.npz", "green.npz", "chi0q.npz")}
        for z in outs.values():
            self.assertFalse([k for k in z if _is_pole_key(k)])

        d2 = self._dir()
        cfg2 = _config(d2, 0.2)
        with _stubbed():
            _run_flex(cfg2)
            lam2, text2, gap2, _ = _run_sc(cfg2)
        self.assertAlmostEqual(lam2, lam, delta=RTOL * abs(lam))
        _assert_text_equal(self, text2, text)
        _assert_npz_equal(self, gap, gap2)
        for n, z in outs.items():
            _assert_npz_equal(self, z, _npz(os.path.join(d2, n)))
        for n in ("scf_status.dat", "energy.dat", "gap.dat"):
            with open(os.path.join(d, n)) as f1, open(os.path.join(d2, n)) as f2:
                _assert_text_equal(self, f1.read(), f2.read())


class TestEarlyCrossingRecovers(_Dirs):
    """Half filling, U = 5, T = 0.5 (calc_mu): the cold start's first
    iteration has the Stoner factor 1.18, the converged state 0.73. Only
    the final iterate counts: no flag, no WARNING."""

    def test_no_flag(self):
        d = self._dir()
        cfg = _config(d, 5.0, T=0.5, Mix=0.3, mixing_scheme="linear",
                      IterationMax=100)
        p = cfg["mode"]["param"]
        p.pop("mu")
        p["Ncond"] = 16.0
        seen = []
        from hwave.solver import flex_diagnostics as diag
        real = diag.ScfMonitor.record

        def record(mon, iteration, step, stoner, last):
            seen.append(stoner["spin"][0])
            return real(mon, iteration, step, stoner, last)

        with mock.patch.object(diag.ScfMonitor, "record", record):
            res, rec = _run_flex(cfg)
        self.assertTrue(res["scf_converged"])
        self.assertGreaterEqual(seen[0], 1.0)        # the early crossing
        self.assertLess(seen[-1], 1.0)               # recovered
        self.assertIs(res.get("rpa_past_pole"), False)
        self.assertEqual(_pole_warnings(rec), [])
        for n in ("chiq_s.npz", "chiq_c.npz"):
            self.assertFalse([k for k in _npz(os.path.join(d, n)) if _is_pole_key(k)])


class TestFinalIterateNotConverged(_Dirs):
    """The flag follows the final iterate also when it is not converged,
    and on the flex_hartree_fock path: IterationMax = 1 from the cold start
    at U = 0.89 (first Stoner factor 1.045)."""

    def test_hartree_fock_path(self):
        d = self._dir()
        cfg = _config(d, 0.89, IterationMax=1, flex_hartree_fock=True)
        res, rec = _run_flex(cfg)
        self.assertFalse(res["scf_converged"])
        self.assertIs(res.get("rpa_past_pole"), True)
        self.assertEqual(len(_pole_warnings(rec)), 1)
        z = _npz(os.path.join(d, "chiq_s.npz"))
        self.assertGreaterEqual(float(z["rpa_pole_indicator_spin"]), 1.0)


def _toml_value(v):
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, str):
        return '"{}"'.format(v)
    if isinstance(v, (list, tuple)):
        return "[{}]".format(", ".join(_toml_value(x) for x in v))
    return repr(v)


def _write_toml(path, cfg, prefix=""):
    lines = []

    def table(name, d):
        scalars = [(k, v) for k, v in d.items() if not isinstance(v, dict)]
        if name:
            lines.append("[{}]".format(name))
        lines.extend("{} = {}".format(k, _toml_value(v)) for k, v in scalars)
        for k, v in d.items():
            if isinstance(v, dict):
                table("{}.{}".format(name, k) if name else k, v)

    table(prefix, cfg)
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


class TestResultsReaders(_Dirs):
    """hwave.results exposes the flag in ``meta`` (past the pole only)."""

    def _run(self, U):
        d = self._dir()
        cfg = _config(d, U)
        _run_flex(cfg)
        _run_sc(cfg)
        eli = copy.deepcopy(cfg)
        eli["mode"]["param"].pop("mu")
        eli["mode"]["param"]["filling"] = 0.5
        toml = os.path.join(d, "input.toml")
        _write_toml(toml, eli)
        return toml

    def test_meta(self):
        from hwave.results import (read_pairing_eigenvalues, read_pairing_gap,
                                   read_spin_charge)
        toml = self._run(0.89)
        ev = read_pairing_eigenvalues(toml)
        gap = read_pairing_gap(toml)
        chi = read_spin_charge(toml)
        for meta in (ev.meta, gap.meta, chi.meta):
            self.assertIs(meta["rpa_past_pole"], True)
            self.assertEqual(set(meta["rpa_pole"]), {"spin", "charge"})
            self.assertAlmostEqual(meta["rpa_pole"]["spin"]["indicator"], 1.228113,
                                   places=5)
            self.assertEqual(tuple(meta["rpa_pole"]["spin"]["q"]), (0.0, 0.0, 0.0))
        self.assertFalse([n for n in ev.notes if "rpa_pole" in n])
        self.assertTrue(ev.converged)

        toml = self._run(0.2)
        for meta in (read_pairing_eigenvalues(toml).meta, read_pairing_gap(toml).meta,
                     read_spin_charge(toml).meta):
            self.assertNotIn("rpa_past_pole", meta)
            self.assertNotIn("rpa_pole", meta)


def _rewrite_npz(path, update=None, drop=()):
    z = _npz(path)
    for k in drop:
        z.pop(k, None)
    z.update(update or {})
    np.savez(path, **z)


class TestArchivePreference(_Dirs):
    """hwave_sc prefers the keys the FLEX run recorded; it recomputes only
    without them, and says so when the two disagree."""

    def test_recorded_value_is_reported_and_a_mismatch_warned(self):
        d = self._dir()
        cfg = _config(d, 0.89)
        _run_flex(cfg)
        for name in ("chiq_s.npz", "chiq_c.npz"):
            _rewrite_npz(os.path.join(d, name),
                         {"rpa_pole_indicator_spin": np.float64(1.5)})
        lam, text, gap, rec = _run_sc(cfg)
        self.assertEqual(float(gap["rpa_pole_indicator_spin"]), 1.5)
        self.assertEqual(_header(text)["rpa_pole_indicator_spin"], "1.5")
        msgs = [r.getMessage() for r in rec if r.levelno == logging.WARNING]
        diff = [m for m in msgs if "differs from the one the FLEX run recorded" in m]
        self.assertEqual(len(diff), 1, msgs)
        self.assertIn("recorded 1.5 at q = (0, 0, 0), recomputed 1.228113", diff[0])
        self.assertEqual(len(_pole_warnings(rec)), 1)

    def test_matching_record_gives_no_mismatch(self):
        d = self._dir()
        cfg = _config(d, 0.89)
        _run_flex(cfg)
        _, _, _, rec = _run_sc(cfg)
        self.assertFalse([r for r in rec if "recorded in" in r.getMessage()])

    def test_archive_without_keys_is_recomputed(self):
        """An archive written before the check (no keys): the indicator is
        recovered from the dressed susceptibility."""
        d = self._dir()
        cfg = _config(d, 0.89)
        _run_flex(cfg)
        for name in ("chiq_s.npz", "chiq_c.npz"):
            z = _npz(os.path.join(d, name))
            _rewrite_npz(os.path.join(d, name), drop=[k for k in z if _is_pole_key(k)])
        lam, text, gap, rec = _run_sc(cfg)
        self.assertEqual(len(_pole_warnings(rec)), 1)
        self.assertAlmostEqual(float(gap["rpa_pole_indicator_spin"]), 1.228113, places=5)

    def test_malformed_keys_are_ignored(self):
        d = self._dir()
        cfg = _config(d, 0.89)
        _run_flex(cfg)
        _rewrite_npz(os.path.join(d, "chiq_s.npz"),
                     {"rpa_pole_q_spin": np.zeros(2)})
        _, _, gap, rec = _run_sc(cfg)
        self.assertTrue([r for r in rec if "malformed" in r.getMessage()])
        # chiq_c still carries well-formed keys: they are used
        self.assertAlmostEqual(float(gap["rpa_pole_indicator_spin"]), 1.228113, places=5)


def _differs(rec):
    return [r for r in rec if r.levelno == logging.WARNING
            and "differs from the one the FLEX run recorded" in r.getMessage()]


def _malformed(rec):
    return [r for r in rec if r.levelno == logging.WARNING and "malformed" in r.getMessage()]


class TestArchiveSchema(_Dirs):
    """A recorded block that is not the writer's is ignored as a whole, with
    one WARNING, and the run recomputes and completes (static and
    dynamic)."""

    def _past(self):
        d = self._dir()
        cfg = _config(d, 0.89)
        _run_flex(cfg)
        return d, cfg

    def _check_recomputed(self, cfg, frequency):
        lam, text, out, rec = _run_sc(cfg, frequency)
        self.assertEqual(len(_malformed(rec)), 2)          # chiq_s and chiq_c
        self.assertEqual(len(_pole_warnings(rec)), 1)
        self.assertEqual(_differs(rec), [])
        self.assertIn("rpa_pole_indicator_spin", text)
        self.assertNotIn("bogus", text)
        self.assertNotIn("orphan", text)
        if frequency == "dynamic":
            self.assertAlmostEqual(float(out["rpa_pole_indicator_spin"]), 1.228113, places=5)
            self.assertFalse([k for k in out if "bogus" in k or "orphan" in k])
        self.assertTrue(np.isfinite(lam))

    def test_unknown_channel(self):
        for frequency in ("dynamic", "static"):
            with self.subTest(frequency=frequency):
                d, cfg = self._past()
                for name in ("chiq_s.npz", "chiq_c.npz"):
                    _rewrite_npz(os.path.join(d, name),
                                 {"rpa_pole_indicator_bogus": np.float64(1.5),
                                  "rpa_pole_q_bogus": np.zeros(3)})
                self._check_recomputed(cfg, frequency)

    def test_orphan_q(self):
        for frequency in ("dynamic", "static"):
            with self.subTest(frequency=frequency):
                d, cfg = self._past()
                for name in ("chiq_s.npz", "chiq_c.npz"):
                    _rewrite_npz(os.path.join(d, name),
                                 {"rpa_pole_indicator_spin": np.float64(1.7),
                                  "rpa_pole_q_orphan": np.zeros(3)})
                # 1.7 would be reported if the block were used
                self._check_recomputed(cfg, frequency)

    def test_block_rules(self):
        """The flag must be a True scalar and some indicator >= 1; members
        without the flag are refused too. Each case ignores the block."""
        d = self._dir()
        good = {"rpa_past_pole": np.bool_(True),
                "rpa_pole_indicator_spin": np.float64(1.2),
                "rpa_pole_q_spin": np.array([0.5, 0.5, 0.0])}
        path = os.path.join(d, "a.npz")
        np.savez(path, **good)
        with _captured() as rec:
            got = bond_channels.archived_pole_indicators(path)
        self.assertEqual(got, {"spin": (1.2, (0.5, 0.5, 0.0), 1.2)})
        self.assertEqual(_malformed(rec), [])
        cases = (("flag false", dict(good, rpa_past_pole=np.bool_(False)), "not the value True"),
                 ("flag int", dict(good, rpa_past_pole=np.int64(1)), "not the value True"),
                 ("below", dict(good, rpa_pole_indicator_spin=np.float64(0.9)),
                  "no indicator is >= 1"),
                 ("no flag", {k: v for k, v in good.items() if k != "rpa_past_pole"},
                  "without rpa_past_pole"),
                 ("spinful in on-site", {"rpa_past_pole": np.bool_(True),
                                         "rpa_pole_indicator_spinful": np.float64(1.2),
                                         "rpa_pole_q_spinful": np.zeros(3)},
                  "not in the archive's schema"))
        for tag, members, msg in cases:
            with self.subTest(tag):
                np.savez(path, **members)
                with _captured() as rec:
                    self.assertEqual(bond_channels.archived_pole_indicators(path), {})
                warns = _malformed(rec)
                self.assertEqual(len(warns), 1)
                self.assertIn(msg, warns[0].getMessage())
        np.savez(path, **{"rpa_past_pole": np.bool_(True),
                          "rpa_pole_indicator_spinful": np.float64(1.2),
                          "rpa_pole_q_spinful": np.zeros(3)})
        self.assertEqual(set(bond_channels.archived_pole_indicators(
            path, bond_channels.SPINFUL_CHANNELS)), {"spinful"})


class TestResolveRules(unittest.TestCase):
    """The comparison of the recorded and the recomputed indicators."""

    def _resolve(self, archived, recomputed):
        with _captured() as rec:
            rep = bond_channels.resolve_archive_pole(
                archived, recomputed, archive="chiq_s.npz", where="test",
                consequence="", continues=bond_channels.ONSITE_CONTINUES)
        return rep, rec

    def test_same_value_other_q_warns(self):
        rep, rec = self._resolve({"spin": (1.2, (0.5, 0.5, 0.0), 1.2)},
                                 {"spin": (1.2, (0.0, 0.5, 0.0), 1.2)})
        self.assertEqual(len(_differs(rec)), 1)
        self.assertEqual(rep.indicators["spin"][1], (0.5, 0.5, 0.0))

    def test_tolerance(self):
        """``1e-8 * max(1, |recorded|)`` on the value."""
        q = (0.5, 0.5, 0.0)
        for rec_val, warn in ((1.2 + 0.5e-8, False), (1.2 + 2e-8, True)):
            with self.subTest(rec_val):
                _, rec = self._resolve({"spin": (1.2, q, 1.2)}, {"spin": (rec_val, q, rec_val)})
                self.assertEqual(len(_differs(rec)), int(warn))

    def test_non_positive_channels_are_not_compared(self):
        _, rec = self._resolve({"spin": (1.2, (0.5, 0.5, 0.0), 1.2),
                                "charge": (-0.04, (0.5, 0.0, 0.0), -0.04)},
                               {"spin": (1.2, (0.5, 0.5, 0.0), 1.2),
                                "charge": (0.0, (0.0, 0.0, 0.0), 0.0)})
        self.assertEqual(_differs(rec), [])

    def test_channel_only_recomputed_past_the_pole_is_reported(self):
        rep, rec = self._resolve({"spin": (1.2, (0.5, 0.5, 0.0), 1.2)},
                                 {"spin": (1.2, (0.5, 0.5, 0.0), 1.2),
                                  "charge": (1.1, (0.0, 0.0, 0.0), 1.1)})
        self.assertIn("charge", rep.indicators)
        self.assertEqual(rep.indicators["charge"][0], 1.1)
        msgs = [r.getMessage() for r in rec if r.levelno == logging.WARNING]
        self.assertTrue([m for m in msgs if "does not record the channel(s) charge" in m], msgs)


class TestReducedTwoOrbital(_Dirs):
    """The reduced two-orbital archive: the charge indicator recomputed from
    it is 0 where the recorded one is negative; the skip rule keeps this
    from a spurious "differs" WARNING."""

    def test_no_spurious_mismatch(self):
        d = self._dir()
        cfg = _config_2orb(d, 3.0, mu=0.5, IterationMax=1)
        res, _ = _run_flex(cfg)
        self.assertIs(res.get("rpa_past_pole"), True)
        z = _npz(os.path.join(d, "chiq_c.npz"))
        self.assertLess(float(z["rpa_pole_indicator_charge"]), 0.0)
        _, _, gap, rec = _run_sc(cfg)
        self.assertEqual(_differs(rec), [])
        self.assertEqual(float(gap["rpa_pole_indicator_charge"]),
                         float(z["rpa_pole_indicator_charge"]))


class TestTwoArchivesDisagree(_Dirs):

    def test_keys_in_one_archive_only(self):
        """FLEX writes the keys into both channel files when it flags, so a
        block in only one of them is a disagreement: one WARNING, the block
        still used, the solve and its numbers unchanged."""
        d = self._dir()
        cfg = _config(d, 0.89)
        _run_flex(cfg)
        lam0, _, gap0, _ = _run_sc(cfg)
        path = os.path.join(d, "chiq_c.npz")
        _rewrite_npz(path, drop=[k for k in _npz(path) if _is_pole_key(k)])
        lam, text, gap, rec = _run_sc(cfg)
        msgs = [r.getMessage() for r in rec if r.levelno == logging.WARNING]
        hits = [m for m in msgs if "record different static RPA pole keys" in m]
        self.assertEqual(len(hits), 1, msgs)
        self.assertIn("no usable pole-key block in", hits[0])
        self.assertIn("chiq_c.npz", hits[0])
        self.assertEqual(len(_pole_warnings(rec)), 1)
        self.assertTrue(same_values(lam, lam0))
        self.assertIs(bool(gap["eigen_converged"]), bool(gap0["eigen_converged"]))
        self.assertEqual(float(gap["rpa_pole_indicator_spin"]),
                         float(gap0["rpa_pole_indicator_spin"]))

        # the reverse, and nothing to recompute against: still warned
        _run_flex(cfg)
        path = os.path.join(d, "chiq_s.npz")
        _rewrite_npz(path, drop=[k for k in _npz(path) if _is_pole_key(k)])
        with _captured() as rec:
            block, src = bond_channels.merge_archived_poles(
                [(os.path.join(d, n), bond_channels.archived_pole_indicators(
                    os.path.join(d, n))) for n in ("chiq_s.npz", "chiq_c.npz")],
                None, where="test")
        self.assertEqual(src, os.path.join(d, "chiq_c.npz"))
        self.assertIn("spin", block)
        self.assertEqual(len([r for r in rec if "no usable pole-key block in" in r.getMessage()]), 1)

    def test_malformed_block_not_reported_as_absent(self):
        """A malformed block in one archive keeps its own WARNING; the
        disagreement entry for it does not claim that the keys are absent."""
        d = self._dir()
        cfg = _config(d, 0.89)
        _run_flex(cfg)
        path = os.path.join(d, "chiq_c.npz")
        _rewrite_npz(path, update={"rpa_pole_indicator_bogus": np.array(1.5),
                                   "rpa_pole_q_bogus": np.zeros(3)})
        with _captured() as rec:
            block, src = bond_channels.merge_archived_poles(
                [(os.path.join(d, n), bond_channels.archived_pole_indicators(
                    os.path.join(d, n))) for n in ("chiq_s.npz", "chiq_c.npz")],
                None, where="test")
        msgs = [r.getMessage() for r in rec if r.levelno == logging.WARNING]
        self.assertEqual(src, os.path.join(d, "chiq_s.npz"))
        self.assertIn("spin", block)
        self.assertNotIn("bogus", block)
        self.assertTrue(any("malformed" in m for m in msgs), msgs)
        self.assertFalse(any("no pole keys" in m for m in msgs), msgs)
        self.assertEqual(len([m for m in msgs if "no usable pole-key block in" in m]), 1)

    def test_union_checked_against_recomputed(self):
        d = self._dir()
        cfg = _config(d, 0.89)
        _run_flex(cfg)
        _rewrite_npz(os.path.join(d, "chiq_c.npz"),
                     {"rpa_pole_indicator_spin": np.float64(1.5)})
        _, text, gap, rec = _run_sc(cfg)
        msgs = [r.getMessage() for r in rec if r.levelno == logging.WARNING]
        self.assertEqual(len([m for m in msgs if "record different static RPA pole keys"
                              in m]), 1, msgs)
        # the chiq_s value agrees with the recomputed one and is kept
        self.assertAlmostEqual(float(gap["rpa_pole_indicator_spin"]), 1.228113, places=5)
        self.assertEqual(_differs(rec), [])

        _rewrite_npz(os.path.join(d, "chiq_s.npz"),
                     {"rpa_pole_indicator_spin": np.float64(1.5)})
        _rewrite_npz(os.path.join(d, "chiq_c.npz"),
                     {"rpa_pole_indicator_spin": np.float64(1.2281134796632822)})
        _, _, gap, rec = _run_sc(cfg)
        self.assertAlmostEqual(float(gap["rpa_pole_indicator_spin"]), 1.228113, places=5)


class TestStaticOnSite(_Dirs):
    """frequency = "static", chi0q_mode = "flex" (not spin-orbital): the
    keys in eigenvalue.dat (gap.dat keeps its single column header)."""

    def test_past_and_below(self):
        d = self._dir()
        cfg = _config(d, 0.89)
        _run_flex(cfg)
        lam, text, gap_dat, rec = _run_sc(cfg, "static")
        warns = _pole_warnings(rec)
        self.assertEqual(len(warns), 1)
        self.assertIn("hwave_sc static (chi0q_mode = flex", warns[0].getMessage())
        self.assertIn("# rpa_past_pole = true", text)
        self.assertIn("# rpa_pole_q_spin = (0, 0, 0)", text)
        self.assertNotIn("rpa_", gap_dat)
        with _stubbed():
            lam2, text2, gap2, _ = _run_sc(cfg, "static")
        self.assertAlmostEqual(lam2, lam, delta=RTOL * max(1.0, abs(lam)))
        _assert_text_equal(self, _strip_pole_lines(text), text2)
        _assert_text_equal(self, gap_dat, gap2)

        d = self._dir()
        cfg = _config(d, 0.2)
        _run_flex(cfg)
        _, text, _, rec = _run_sc(cfg, "static")
        self.assertEqual(_pole_warnings(rec), [])
        self.assertNotIn("rpa_", text)

    def test_reader(self):
        from hwave.results import read_pairing_eigenvalues, read_pairing_gap
        d = self._dir()
        cfg = _config(d, 0.89)
        _run_flex(cfg)
        _run_sc(cfg, "static")
        eli = copy.deepcopy(cfg)
        eli["mode"]["param"].pop("mu")
        eli["mode"]["param"]["filling"] = 0.5
        eli["eliashberg"]["frequency"] = "static"
        toml = os.path.join(d, "input.toml")
        _write_toml(toml, eli)
        ev = read_pairing_eigenvalues(toml)
        self.assertIs(ev.meta["rpa_past_pole"], True)
        self.assertNotIn("rpa_past_pole", read_pairing_gap(toml).meta)


class TestReaderChecks(_Dirs):
    """The readers refuse pole keys that are not the writers' and files of
    different runs."""

    def _past_run(self):
        d = self._dir()
        cfg = _config(d, 0.89)
        _run_flex(cfg)
        _run_sc(cfg)
        eli = copy.deepcopy(cfg)
        eli["mode"]["param"].pop("mu")
        eli["mode"]["param"]["filling"] = 0.5
        toml = os.path.join(d, "input.toml")
        _write_toml(toml, eli)
        return d, toml

    def _edit(self, path, old, new):
        """Replace the line that starts with the key of ``old`` (its value
        differs in the last digits between builds)."""
        with open(path) as f:
            text = f.read()
        key = old.split("=")[0] + "="
        lines = text.splitlines(True)
        hit = [i for i, ln in enumerate(lines) if ln.startswith(key)]
        self.assertEqual(len(hit), 1, key)
        lines[hit[0]] = new + "\n"
        with open(path, "w") as f:
            f.write("".join(lines))

    def test_malformed_text(self):
        from hwave.results import read_pairing_eigenvalues
        from hwave.results.errors import UnsupportedLayoutError
        cases = (("# rpa_pole_indicator_spin=1.2281134796632822",
                  "# rpa_pole_indicator_spin=0.5", "no rpa_pole_indicator_* is >= 1"),
                 ("# rpa_pole_q_spin=(0, 0, 0)", "# rpa_pole_q_spin=(0, 0)",
                  "is not '(qx, qy, qz)'"),
                 ("# rpa_pole_q_spin=(0, 0, 0)", "# rpa_pole_q_spin=(nan, 0, 0)",
                  "is not '(qx, qy, qz)'"),
                 ("# rpa_past_pole=true", "# rpa_past_pole=false",
                  "written only with rpa_past_pole = true"))
        for old, new, msg in cases:
            with self.subTest(new=new):
                d, toml = self._past_run()
                self._edit(os.path.join(d, "eigenvalue.dat"), old, new)
                with self.assertRaisesRegex(UnsupportedLayoutError, re.escape(msg)):
                    read_pairing_eigenvalues(toml)

    def test_malformed_npz(self):
        from hwave.results import read_pairing_gap, read_spin_charge
        from hwave.results.errors import UnsupportedLayoutError
        cases = (({"rpa_pole_indicator_spin": np.float64(0.5)}, "no rpa_pole_indicator"),
                 ({"rpa_pole_q_spin": np.array([0.0, np.nan, 0.0])}, "is not finite"),
                 ({"rpa_pole_indicator_spin": np.float64(np.inf)}, "not a finite number"),
                 ({"rpa_past_pole": np.bool_(False)}, "must be the value True"))
        for upd, msg in cases:
            with self.subTest(update=sorted(upd)):
                d, toml = self._past_run()
                _rewrite_npz(os.path.join(d, "gap_dynamic.npz"), upd)
                with self.assertRaisesRegex(UnsupportedLayoutError, msg):
                    read_pairing_gap(toml)
                for name in ("chiq_s.npz", "chiq_c.npz"):
                    _rewrite_npz(os.path.join(d, name), upd)
                with self.assertRaisesRegex(UnsupportedLayoutError, msg):
                    read_spin_charge(toml)

    def test_different_runs(self):
        from hwave.results import read_pairing_gap, read_spin_charge
        from hwave.results.errors import UnsupportedLayoutError
        d, toml = self._past_run()
        _rewrite_npz(os.path.join(d, "chiq_c.npz"),
                     {"rpa_pole_indicator_spin": np.float64(1.3)})
        with self.assertRaisesRegex(UnsupportedLayoutError,
                                    "carry different static RPA pole keys"):
            read_spin_charge(toml)
        z = _npz(os.path.join(d, "gap_dynamic.npz"))
        _rewrite_npz(os.path.join(d, "gap_dynamic.npz"),
                     drop=[k for k in z if _is_pole_key(k)])
        with self.assertRaisesRegex(UnsupportedLayoutError, "static RPA pole keys"):
            read_pairing_gap(toml)


class TestExactAndReadOnly(_Dirs):
    """The check reads its inputs only, and a stable run's outputs are the
    same bytes with the check on and off."""

    def test_check_does_not_mutate_its_inputs(self):
        from hwave.solver import flex_diagnostics as diag
        from hwave.solver.eliashberg import dynamic as dyn
        rng = np.random.default_rng(7)
        nvol, n = 8, 4
        a = rng.normal(size=(nvol, n, n)) + 1j * rng.normal(size=(nvol, n, n))
        c = -(a @ np.conj(np.swapaxes(a, 1, 2)))
        w = rng.normal(size=(nvol, n, n))
        c0, w0 = c.copy(), w.copy()
        bond_channels.stoner_pole_indicator(c, w, (nvol, 1, 1))
        diag.static_instability(c, w, (nvol, 1, 1))
        self.assertEqual(c.tobytes(), c0.tobytes())
        self.assertEqual(w.tobytes(), w0.tobytes())
        chi = c.reshape(2, 4, 1, n, n)
        static = {"spin": chi.copy(), "charge": chi.copy()}
        S = w.reshape(2, 4, 1, n, n)
        S0 = S.copy()
        with _captured():
            dyn.check_archive_pole(static, (S, S), (2, 4, 1), "test")
        for v in static.values():
            self.assertEqual(v.tobytes(), chi.tobytes())
        self.assertEqual(S.tobytes(), S0.tobytes())

    def test_stable_outputs_bitwise(self):
        """Single-threaded: the outputs of a stable run are the same bytes
        with the check on and off. Skipped on a build whose two runs of the
        same input are not bitwise reproducible."""
        def run(stub):
            d = self._dir()
            cfg = _config(d, 0.2)
            ctx = _stubbed() if stub else contextlib.nullcontext()
            with ctx:
                _run_flex(cfg)
                _run_sc(cfg)
            out = {}
            for n in sorted(os.listdir(d)):
                p = os.path.join(d, n)
                if n.endswith(".npz"):
                    out[n] = {k: (v.dtype.str, v.shape, v.tobytes())
                              for k, v in _npz(p).items()}
                elif n.endswith((".dat",)):
                    with open(p, "rb") as f:
                        out[n] = f.read()
            return out

        try:
            from threadpoolctl import threadpool_limits
            limits = threadpool_limits(1)
        except ImportError:
            limits = contextlib.nullcontext()
        with limits:
            off1, off2, on = run(True), run(True), run(False)
        if off1 != off2:
            self.skipTest("two runs of the same input are not bitwise reproducible here")
        self.assertEqual(set(on), set(off1))
        for n in on:
            self.assertEqual(on[n], off1[n], n)


class TestFlexMinor(_Dirs):

    def test_uncomputable_final_indicator_is_warned(self):
        from hwave.solver import flex_diagnostics as diag
        d = self._dir()
        with mock.patch.object(diag, "static_slice", side_effect=RuntimeError("x")):
            res, rec = _run_flex(_config(d, 0.89))
        self.assertNotIn("rpa_past_pole", res)
        msgs = [r.getMessage() for r in rec if r.levelno == logging.WARNING]
        self.assertTrue([m for m in msgs if "FLEX (final iterate)" in m
                         and "could not be computed" in m], msgs)

    def test_no_static_node_is_not_checked(self):
        from hwave.solver import flex_diagnostics as diag
        d = self._dir()
        real = diag.static_boson_index
        with mock.patch.object(diag, "static_boson_index",
                               side_effect=lambda s: (real(s)[0], False)):
            res, rec = _run_flex(_config(d, 0.89))
        self.assertNotIn("rpa_past_pole", res)
        self.assertEqual(_pole_warnings(rec), [])
        self.assertTrue([r for r in rec if "no i nu = 0 node" in r.getMessage()])
        self.assertFalse([k for k in _npz(os.path.join(d, "chiq_s.npz"))
                          if _is_pole_key(k)])

    def test_run_result_covers_the_bond_map(self):
        from hwave.solver.flex import FLEX
        obj = FLEX.__new__(FLEX)
        self.assertFalse(obj.rpa_past_pole)
        obj._bond_pole = bond_channels.RpaPoleReport({"spin": (1.2, (0.0, 0.0, 0.0), 1.2)})
        self.assertTrue(obj.rpa_past_pole)

    def test_pole_status(self):
        """``rpa_pole_status``: True past the pole, False when every channel
        of the final state was checked and is below it, None when nothing
        was checked or an indicator is missing (it could be past there)."""
        from hwave.solver.flex import FLEX
        R = bond_channels.RpaPoleReport
        below = (0.4, (0.0, 0.0, 0.0), 0.4)
        above = (1.2, (0.5, 0.5, 0.0), 1.2)
        nan = bond_channels.POLE_UNAVAILABLE
        cases = [
            ((None, None), None),
            ((R({}), None), None),
            ((R({"spin": below, "charge": below}), None), False),
            ((None, R({"spin": below, "charge": below})), False),
            ((R({"spin": below, "charge": nan}), None), None),
            ((R({"spin": above, "charge": nan}), None), True),
            ((R({"spin": below}), R({"spin": above})), True),
            ((R({"spin": below}), R({"spin": nan})), None),
        ]
        for (onsite, bond), want in cases:
            with self.subTest(onsite=onsite and onsite.indicators,
                              bond=bond and bond.indicators):
                obj = FLEX.__new__(FLEX)
                obj._onsite_pole = onsite
                obj._bond_pole = bond
                self.assertIs(obj.rpa_pole_status, want)
                self.assertIs(obj.rpa_past_pole, want is True)

    def test_zero_iterations_not_checked(self):
        d = self._dir()
        res, rec = _run_flex(_config(d, 0.89, IterationMax=0))
        self.assertNotIn("rpa_past_pole", res)
        self.assertEqual(_pole_warnings(rec), [])


# ---------------------------------------------------------------------------
# the spin-orbital path (one physical orbital with Rashba hopping)
# ---------------------------------------------------------------------------

class TestSpinOrbital(_Dirs):

    def _model(self, U):
        import tests.test_sc_spin_orbital as S
        d = self._dir()
        files = S._write_one_orbital(d, soc=0.1, U=U)
        return S, d, files

    def _flex(self, S, d, files, iteration_max):
        inp = S._input(d, files, True, {}, T=0.05, nmat=16, out="flex")
        inp["mode"]["mode"] = "FLEX"
        inp["mode"]["calc_scheme"] = "general"
        p = inp["mode"]["param"]
        p.update({"IterationMax": iteration_max, "Mix": 0.1,
                  "mixing_scheme": "anderson", "flex_hartree_fock": True})
        inp["file"]["input"]["path_to_input"] = d
        inp["file"]["output"].update({"chiq": "chiq", "green": "green",
                                      "chi0q": "chi0q", "sigma": "sigma"})
        del inp["eliashberg"]
        inp["log"] = {"print_level": 0}
        res, rec = _run_flex(inp)
        return res, rec, os.path.join(d, "flex")

    def _sc(self, S, d, files, eli, flex_dir=None, out="sc", frequency="dynamic"):
        e = {"frequency": frequency, "solver_mode": "eigenvalue",
             "num_eigenvalues": 4}
        e.update(eli)
        if flex_dir is None:
            inp = S._input(d, files, True, e, T=0.05, nmat=16, out=out)
        else:
            inp = S._flex_input(d, files, flex_dir, e, out=out)
            inp["mode"]["param"].update({"T": 0.05, "Nmat": 16})
        with _captured() as rec, _pinned_rng():
            lam = sc.calc_eliashberg(inp)
        od = os.path.join(d, out)
        with open(os.path.join(od, "eigenvalue.dat")) as f:
            text = f.read()
        gap = "gap_dynamic.npz" if frequency == "dynamic" else "gap.npz"
        return lam, text, _npz(os.path.join(od, gap)), rec

    def test_static_flex_carries_the_archive_keys(self):
        """frequency = "static", chi0q_mode = "flex": the archive's keys in
        eigenvalue.dat and gap.npz, one WARNING; nothing below the pole."""
        S, d, files = self._model(2.0)
        _, _, flex = self._flex(S, d, files, iteration_max=1)
        z = _npz(os.path.join(flex, "chiq.npz"))
        lam, text, gap, rec = self._sc(S, d, files, {"chi0q_mode": "flex"}, flex,
                                       frequency="static")
        warns = _pole_warnings(rec)
        self.assertEqual(len(warns), 1)
        self.assertIn("hwave_sc static spin-orbital (chi0q_mode = flex)",
                      warns[0].getMessage())
        self.assertIn("# rpa_past_pole = true", text)
        self.assertIs(bool(gap["rpa_past_pole"]), True)
        self.assertEqual(float(gap["rpa_pole_indicator_spinful"]),
                         float(z["rpa_pole_indicator_spinful"]))
        with _stubbed():
            lam2, text2, gap2, _ = self._sc(S, d, files, {"chi0q_mode": "flex"}, flex,
                                            out="sc2", frequency="static")
        self.assertAlmostEqual(lam2, lam, delta=1e-8 * abs(lam))
        _assert_same_layout(self, text, text2, gap, gap2)

        S, d, files = self._model(0.5)
        _, _, flex = self._flex(S, d, files, iteration_max=50)
        lam, text, gap, rec = self._sc(S, d, files, {"chi0q_mode": "flex"}, flex,
                                       frequency="static")
        self.assertEqual(_pole_warnings(rec), [])
        self.assertNotIn("rpa_", text)
        self.assertFalse([k for k in gap if _is_pole_key(k)])

    def test_flex_final_iterate_past_pole(self):
        S, d, files = self._model(2.0)
        res, rec, flex = self._flex(S, d, files, iteration_max=1)
        self.assertIs(res.get("rpa_past_pole"), True)
        self.assertEqual(len(_pole_warnings(rec)), 1)
        z = _npz(os.path.join(flex, "chiq.npz"))
        self.assertIs(bool(z["rpa_past_pole"]), True)
        self.assertGreaterEqual(float(z["rpa_pole_indicator_spinful"]), 1.0)
        self.assertEqual(z["rpa_pole_q_spinful"].shape, (3,))
        self.assertFalse([k for k in z if k.startswith("rpa_pole_indicator_s")
                          and k != "rpa_pole_indicator_spinful"])

        # chi0q_mode = "flex" on that archive: the same value, from the
        # archived bubble
        lam, text, gap, rec_sc = self._sc(S, d, files, {"chi0q_mode": "flex"}, flex)
        self.assertEqual(len(_pole_warnings(rec_sc)), 1)
        self.assertIn("# rpa_past_pole = true", text)
        self.assertIn("# rpa_pole_indicator_spinful = ", text)
        self.assertIs(bool(gap["rpa_past_pole"]), True)
        self.assertAlmostEqual(float(gap["rpa_pole_indicator_spinful"]),
                               float(z["rpa_pole_indicator_spinful"]), places=8)
        with _stubbed():
            lam2, text2, gap2, _ = self._sc(S, d, files, {"chi0q_mode": "flex"}, flex,
                                            out="sc2")
        self.assertAlmostEqual(lam2, lam, delta=1e-8 * abs(lam))
        _assert_same_layout(self, text, text2, gap, gap2)

    def test_flex_stable_and_calc_modes(self):
        S, d, files = self._model(0.5)
        res, rec, flex = self._flex(S, d, files, iteration_max=50)
        self.assertTrue(res["scf_converged"])
        self.assertIs(res.get("rpa_past_pole"), False)
        self.assertEqual(_pole_warnings(rec), [])
        self.assertFalse([k for k in _npz(os.path.join(flex, "chiq.npz"))
                          if _is_pole_key(k)])
        lam, text, gap, rec_sc = self._sc(S, d, files, {"chi0q_mode": "flex"}, flex)
        self.assertEqual(_pole_warnings(rec_sc), [])
        self.assertNotIn("rpa_", text)
        self.assertFalse([k for k in gap if _is_pole_key(k)])

        # chi0q_mode = "calc": the RPA of the bare bubble, past the pole at
        # U = 2 and below it at U = 0.5
        for U, past in ((0.5, False), (2.0, True)):
            with self.subTest(U=U):
                S, d, files = self._model(U)
                lam, text, gap, rec_sc = self._sc(S, d, files, {"chi0q_mode": "calc"})
                self.assertEqual(len(_pole_warnings(rec_sc)), int(past))
                self.assertEqual("# rpa_past_pole = true" in text, past)
                self.assertEqual("rpa_past_pole" in gap, past)
                with _stubbed():
                    lam2, text2, gap2, _ = self._sc(S, d, files, {"chi0q_mode": "calc"},
                                                    out="sc2")
                self.assertAlmostEqual(lam2, lam, delta=1e-8 * abs(lam))
                _assert_same_layout(self, text, text2, gap, gap2)


# ---------------------------------------------------------------------------
# the indicator itself
# ---------------------------------------------------------------------------

class TestIndicator(unittest.TestCase):

    def test_equals_flex_stoner_rule_and_static_pole_indicator(self):
        rng = np.random.default_rng(3)
        nvol, n = 6, 3
        a = rng.normal(size=(nvol, n, n))
        c = -(a @ np.swapaxes(a, 1, 2))          # negative definite bubble
        w = rng.normal(size=(n, n))
        w = np.broadcast_to(w + w.T, (nvol, n, n)).copy()
        from hwave.solver import flex_diagnostics as diag
        ref = diag.static_instability(c, w, (nvol, 1, 1))
        got = bond_channels.stoner_pole_indicator(c, w, (nvol, 1, 1))
        self.assertAlmostEqual(got[0], ref[0], places=12)
        self.assertEqual(got[1], ref[1])
        # spin: W handed to the RPA solve is -S
        s = bond_channels.static_pole_indicator(c, -w, "spin", (nvol, 1, 1))
        self.assertAlmostEqual(s[0], got[0], places=12)
        # an on-site vertex given once for every q
        one = bond_channels.stoner_pole_indicator(c, w[:1], (nvol, 1, 1))
        self.assertEqual(one, got)
        self.assertEqual(bond_channels.stoner_pole_indicator(
            c * np.nan, w, (nvol, 1, 1)), bond_channels.POLE_UNAVAILABLE)


if __name__ == "__main__":
    unittest.main()
