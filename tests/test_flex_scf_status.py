"""``scf_status.dat`` of FLEX: the convergence status file that UHFr and UHFk
write (format version 1), written by FLEX too.

* Plain FLEX (neither ``flex_hartree_fock`` nor
  ``longitudinal_bond_channels``): ``residual`` is ``|dSigma|/|Sigma|`` of the
  last step (``residual_definition = relative_frobenius:flex_sigma``).
* Runs with ``flex_hartree_fock`` or ``longitudinal_bond_channels``:
  ``residual`` is the largest of the three residuals of the last map
  (``flex_max_sigma_green_component``); ``converged`` and ``iterations`` are
  the ones the archives record.
* A plain run of zero steps (#381) writes the status file only; a run with
  ``flex_hartree_fock`` writes the status and its start-state files.
* The file is written only after every refusal of ``save_results``, and only
  for a solve of the same object that completed; after steps, it is written
  after every other output, so a writer that fails leaves no status file.
* Every other output file is byte-identical with the status file on and off.
"""
import copy
import logging
import os
import shutil
import tempfile
import unittest
import warnings
from pathlib import Path
from unittest import mock

import numpy as np
import tomli

from hwave import qlms
from hwave.input_spec import InputError
from hwave.solver.flex import FLEX
from tests.test_uhf_scf_status import check_invariants, read_status
from tests.solver_checks import solver_checks_only

_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_CASE = os.path.join(_REPO, "docs", "tutorial", "Hubbard", "FLEX", "1orb")

_PLAIN = "relative_frobenius:flex_sigma"
_SPLIT = "flex_max_sigma_green_component"
_STATUS = "scf_status.dat"
_LOGGER = "hwave.solver.flex"


def _plain_input(out, **param):
    """The 1-orbital FLEX tutorial (CellShape [4, 4, 1], Nmat 32), with
    absolute input paths, ``energy = "energy.dat"`` and the output in
    ``out``."""
    with open(os.path.join(_CASE, "input.toml"), "rb") as f:
        inp = tomli.load(f)
    inp["log"]["print_level"] = 0
    inp["mode"]["param"].update(CellShape=[4, 4, 1], Nmat=32)
    inp["mode"]["param"].update(param)
    inp["file"]["input"]["path_to_input"] = _CASE
    inp["file"]["input"]["interaction"]["path_to_input"] = _CASE
    inp["file"]["output"]["path_to_output"] = out
    inp["file"]["output"]["energy"] = "energy.dat"
    return inp


def _split_input(out, **param):
    """:func:`_plain_input` with ``flex_hartree_fock`` (general scheme)."""
    inp = _plain_input(out, flex_hartree_fock=True, **param)
    inp["mode"]["calc_scheme"] = "general"
    return inp


def _bond_input(work, out, **param):
    """The ``flex_bond`` fixture config of tests/results_fixtures.py with
    ``IterationMax = 5``, inputs copied to ``work``."""
    from tests.results_fixtures import _flex_bond_config
    config = _flex_bond_config(Path(work), iteration_max=5)
    config["mode"]["param"].update(param)
    config["file"]["input"]["path_to_input"] = work
    config["file"]["input"]["interaction"]["path_to_input"] = work
    config["file"]["output"]["path_to_output"] = out
    return config


class _Base(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.mkdtemp()
        self._level = logging.getLogger().level
        logging.getLogger().setLevel(logging.ERROR)

    def tearDown(self):
        logging.getLogger().setLevel(self._level)
        shutil.rmtree(self.d, ignore_errors=True)

    def _out(self, name):
        return os.path.join(self.d, name)

    def _run(self, inp):
        return qlms.run(input_dict=copy.deepcopy(inp))

    def _status(self, out, name=_STATUS):
        table, raw = read_status(os.path.join(out, name))
        check_invariants(self, table)
        return table, raw

    def _solve_captured(self, inp):
        """Run ``inp`` through ``qlms.run`` and return the solver, its
        ``green_info`` and its ``[file.output]`` mapping (even when the
        solve raises: the exception is re-raised with them attached)."""
        captured = {}
        real_solve = FLEX.solve
        real_save = FLEX.save_results

        def spy_solve(solver, green_info, path_to_output):
            captured.update(solver=solver, green_info=green_info)
            return real_solve(solver, green_info, path_to_output)

        def spy_save(solver, info_outputfile, green_info):
            captured["info"] = info_outputfile
            return real_save(solver, info_outputfile, green_info)

        with mock.patch.object(FLEX, "solve", spy_solve), \
                mock.patch.object(FLEX, "save_results", spy_save):
            try:
                self._run(inp)
            except Exception as exc:
                exc.captured = captured
                raise
        return captured

    def _differing(self, a, b, skip=(_STATUS,)):
        """The names of the files of ``a`` (except ``skip``) whose bytes
        differ from the file of the same name in ``b``."""
        out = []
        for name in sorted(set(os.listdir(a)) - set(skip)):
            with open(os.path.join(a, name), "rb") as fa, \
                    open(os.path.join(b, name), "rb") as fb:
                if fa.read() != fb.read():
                    out.append(name)
        return out

    def _assert_close(self, a, b, names):
        """The files ``names`` of ``a`` and ``b`` hold the same members with
        the same shapes and dtypes, and values equal to rounding."""
        for name in names:
            pa, pb = os.path.join(a, name), os.path.join(b, name)
            if name.endswith((".npz", ".npy")):
                da, db = np.load(pa), np.load(pb)
                if name.endswith(".npy"):
                    da, db = {"": da}, {"": db}
                    keys = [""]
                else:
                    keys = da.files
                    self.assertEqual(da.files, db.files, name)
                for k in keys:
                    x, y = da[k], db[k]
                    self.assertEqual((x.shape, x.dtype), (y.shape, y.dtype), (name, k))
                    if x.dtype.kind in "fc":
                        np.testing.assert_allclose(x, y, rtol=1e-10, atol=1e-13,
                                                   err_msg="{} {}".format(name, k))
                    else:
                        np.testing.assert_array_equal(x, y, err_msg="{} {}".format(name, k))
            else:
                with open(pa) as fa, open(pb) as fb:
                    la, lb = fa.read().splitlines(), fb.read().splitlines()
                self.assertEqual(len(la), len(lb), name)
                for x, y in zip(la, lb):
                    kx, _, vx = x.partition(" = ")
                    ky, _, vy = y.partition(" = ")
                    self.assertEqual(kx, ky, name)
                    np.testing.assert_allclose(float(vx), float(vy), rtol=1e-10,
                                               atol=1e-13, err_msg=name)

    def _assert_file_sets(self, on, off):
        files_on = set(os.listdir(on))
        files_off = set(os.listdir(off))
        self.assertIn(_STATUS, files_on)
        self.assertNotIn(_STATUS, files_off)
        self.assertEqual(files_on - {_STATUS}, files_off)
        self.assertTrue(files_off)

    def assertStatusOnlyDifference(self, make):
        """``make(out)`` run with the status file on and with ``scf_status =
        ""``: the file sets differ by the status file only, and every other
        file is byte-equal.

        Two comparisons:

        * the results of ONE solve saved twice (on, then off): byte-equal
          everywhere;
        * two separate runs (on, off): byte-equal with numpy 2. With numpy
          1.26 the solver does not reproduce its own outputs bit for bit
          from run to run on every machine (seen on macOS, on the base
          revision too: chi0q differs at 1e-16), so there the files are
          compared to rounding."""
        on, saved_off, off = self._out("on"), self._out("saved_off"), self._out("off")
        captured = self._solve_captured(make(on))
        os.makedirs(saved_off)
        info = dict(captured["info"], path_to_output=saved_off, scf_status="")
        captured["solver"].save_results(info, captured["green_info"])
        self._assert_file_sets(on, saved_off)
        self.assertEqual(self._differing(on, saved_off), [])

        inp = make(off)
        inp["file"]["output"]["scf_status"] = ""
        self._run(inp)
        self._assert_file_sets(on, off)
        differ = self._differing(on, off)
        if np.lib.NumpyVersion(np.__version__) >= "2.0.0":
            self.assertEqual(differ, [])
        else:
            if differ:
                # say which branch ran, in the warnings summary of the run
                warnings.warn("numpy {}: two separate FLEX runs differ in {}; "
                              "compared to rounding (the one-solve comparison "
                              "above is byte-exact)".format(np.__version__, differ))
            self._assert_close(on, off, differ)


class TestPlain(_Base):

    def test_plain_converged(self):
        out = self._out("o")
        ret = self._run(_plain_input(out))
        t, _ = self._status(out)
        self.assertEqual(t["format_version"], "1")
        self.assertEqual(t["solver"], "FLEX")
        self.assertEqual(t["converged"], "true")
        self.assertTrue(ret["scf_converged"])
        self.assertEqual(int(t["iterations"]), ret["scf_iterations"])
        self.assertLess(float(t["residual"]), float(t["eps"]))
        self.assertEqual(t["eps"], repr(1e-6))
        self.assertEqual(t["residual_definition"], _PLAIN)
        self.assertEqual(t["iteration_max"], "100")
        self.assertEqual(t["note"], "")

    def test_plain_not_converged(self):
        out = self._out("o")
        ret = self._run(_plain_input(out, IterationMax=3))
        t, _ = self._status(out)
        self.assertEqual(t["converged"], "false")
        self.assertFalse(ret["scf_converged"])
        self.assertEqual(t["iterations"], "3")
        self.assertEqual(t["iteration_max"], "3")
        residual = float(t["residual"])
        self.assertTrue(np.isfinite(residual))
        self.assertGreaterEqual(residual, float(t["eps"]))
        self.assertEqual(t["residual_definition"], _PLAIN)
        self.assertEqual(t["note"], "")

    def test_plain_residual_is_the_last_step(self):
        # the residual written is the value of the convergence test of the
        # last step, bit for bit (two solver-produced values compared)
        out = self._out("o")
        seen = []
        real = FLEX._calc_convergence

        def spy(solver, sigma_old, sigma_new):
            value = real(solver, sigma_old, sigma_new)
            seen.append(value)
            return value

        with mock.patch.object(FLEX, "_calc_convergence", spy):
            self._run(_plain_input(out, IterationMax=3))
        t, _ = self._status(out)
        self.assertEqual(len(seen), 3)
        self.assertEqual(t["residual"], repr(float(seen[-1])))
        self.assertNotEqual(t["residual"], repr(float(seen[-2])))

    def test_plain_zero_steps(self):
        # #381: IterationMax = 0 with chi0q / green / sigma configured used
        # to fail with KeyError 'chi0q' in save_results
        for key in ("IterationMax", "iterationmax"):
            with self.subTest(key=key):
                out = self._out("o_" + str(key == "IterationMax"))
                inp = _plain_input(out)
                del inp["mode"]["param"]["IterationMax"]
                inp["mode"]["param"][key] = 0
                for name in ("chi0q", "green", "sigma"):
                    self.assertIn(name, inp["file"]["output"])
                with self.assertLogs(_LOGGER, level="WARNING") as logs:
                    ret = self._run(inp)
                self.assertEqual(ret, {"scf_converged": False, "scf_iterations": 0})
                self.assertEqual(os.listdir(out), [_STATUS])
                t, _ = self._status(out)
                self.assertEqual(t["iterations"], "0")
                self.assertEqual(t["iteration_max"], "0")
                self.assertEqual(t["residual"], "nan")
                self.assertEqual(t["converged"], "false")
                self.assertEqual(t["note"], "no SCF step performed")
                messages = [r.getMessage() for r in logs.records
                            if r.levelno >= logging.WARNING]
                self.assertIn("FLEX did not converge after 0 iterations "
                              "(diff=inf, eps=1.000e-06)", messages)
                self.assertIn("FLEX IterationMax=0: no SCF step performed; no result "
                              "other than the convergence status is written.", messages)
                self.assertFalse([m for m in messages if "no physics data" in m],
                                 messages)
                self.assertFalse([m for m in messages if "no results stored" in m],
                                 messages)

    def test_zero_steps_disabled(self):
        # scf_status = "": nothing is written, and no message claims a file
        out = self._out("o")
        inp = _plain_input(out, IterationMax=0)
        inp["file"]["output"]["scf_status"] = ""
        with self.assertLogs(_LOGGER, level="INFO") as logs:
            self._run(inp)
        self.assertEqual(os.listdir(out), [])
        messages = [r.getMessage() for r in logs.records]
        self.assertIn("save_results: no SCF step was performed; nothing is written "
                      "([file.output] scf_status is disabled).", messages)
        self.assertFalse([m for m in messages if "only the convergence status" in m],
                         messages)

    def test_disabled(self):
        out = self._out("o")
        inp = _plain_input(out, IterationMax=3)
        inp["file"]["output"]["scf_status"] = ""
        self._run(inp)
        self.assertNotIn(_STATUS, os.listdir(out))
        self.assertIn("energy.dat", os.listdir(out))

    def test_custom_name(self):
        out = self._out("o")
        inp = _plain_input(out, IterationMax=3)
        inp["file"]["output"]["scf_status"] = "conv.txt"
        self._run(inp)
        self.assertNotIn(_STATUS, os.listdir(out))
        t, _ = self._status(out, "conv.txt")
        self.assertEqual(t["iterations"], "3")

    def test_key_case_variant(self):
        # [file.output] keys are read in any case
        out = self._out("o")
        inp = _plain_input(out, IterationMax=3)
        inp["file"]["output"]["SCF_status"] = "x.dat"
        self._run(inp)
        t, _ = self._status(out, "x.dat")
        self.assertEqual(t["iterations"], "3")

    def test_run_return_unchanged(self):
        out = self._out("o")
        ret = self._run(_plain_input(out, IterationMax=3))
        # rpa_past_pole: the static RPA pole check of the final iterate
        # (issue #397), False below the pole
        self.assertEqual(set(ret), {"scf_converged", "scf_iterations", "rpa_past_pole"})
        self.assertEqual(ret, {"scf_converged": False, "scf_iterations": 3,
                               "rpa_past_pole": False})


class TestSplit(_Base):

    def _check_against_archive(self, out, t):
        with np.load(os.path.join(out, "sigma.npz")) as z:
            stored = [float(z[k]) for k in ("scf_sigma_residual", "scf_green_residual",
                                            "scf_component_residual")]
            converged = bool(z["scf_converged"])
            iterations = int(z["scf_iterations"])
        self.assertEqual(t["residual"], repr(max(stored)))
        self.assertEqual(t["converged"], "true" if converged else "false")
        self.assertEqual(int(t["iterations"]), iterations)
        self.assertEqual(t["residual_definition"], _SPLIT)
        self.assertEqual(t["solver"], "FLEX")

    def test_split_converged(self):
        out = self._out("o")
        ret = self._run(_split_input(out))
        t, _ = self._status(out)
        self.assertTrue(ret["scf_converged"])
        self.assertEqual(t["converged"], "true")
        self.assertEqual(t["iteration_max"], "100")
        self._check_against_archive(out, t)

    def test_split_not_converged(self):
        out = self._out("o")
        ret = self._run(_split_input(out, IterationMax=3))
        t, _ = self._status(out)
        self.assertFalse(ret["scf_converged"])
        self.assertEqual(t["converged"], "false")
        self.assertEqual(t["iterations"], "3")
        self._check_against_archive(out, t)

    def test_split_zero_steps(self):
        self.assertStatusOnlyDifference(lambda out: _split_input(out, IterationMax=0))
        on = self._out("on")
        self.assertEqual(sorted(os.listdir(on)),
                         ["energy.dat", "green.npz", _STATUS, "sigma.npz"])
        t, _ = self._status(on)
        self.assertEqual(t["iterations"], "0")
        self.assertEqual(t["residual"], "nan")
        self.assertEqual(t["note"], "no SCF step performed")
        self.assertEqual(t["residual_definition"], _SPLIT)


class TestRefusals(_Base):

    def _refused(self, inp, needle):
        """By ``hwave``, and by the solver itself."""
        out = inp["file"]["output"]["path_to_output"]
        with self.assertRaises(ValueError) as cm:
            self._run(inp)
        if isinstance(cm.exception, InputError):
            self.assertFalse(os.path.exists(out))
        with mock.patch.object(FLEX, "solve") as solve, solver_checks_only(), \
                self.assertRaisesRegex(ValueError, needle):
            self._run(inp)
        solve.assert_not_called()
        self.assertEqual(os.listdir(out), [])

    def test_artifact_list_covers_every_default_output(self):
        # a FLEX output added to flex_bond._DEFAULT_FILES must also enter
        # the collision check of the status file
        from hwave.solver import flex_bond
        listed = {"chiq_s", "chiq_c", "longitudinal_bond"} | set(FLEX._PAIRING_OUTPUTS)
        self.assertEqual(listed, set(flex_bond._DEFAULT_FILES))

    def test_non_string_refused_before_solve(self):
        inp = _plain_input(self._out("o"))
        inp["file"]["output"]["scf_status"] = 3
        self._refused(inp, "must be a file name")

    def test_name_clash_refused_before_solve(self):
        inp = _plain_input(self._out("a"))
        inp["file"]["output"]["sigma"] = "sigma"
        inp["file"]["output"]["scf_status"] = "sigma.npz"
        self._refused(inp, "same file")

        # chiq_s is written under its default name when not configured
        inp = _plain_input(self._out("b"))
        inp["file"]["output"].pop("chiq_s", None)
        inp["file"]["output"]["scf_status"] = "chiq_s.npz"
        self._refused(inp, "same file")

        # names that differ in case only
        inp = _plain_input(self._out("c"))
        inp["file"]["output"]["scf_status"] = "Energy.dat"
        self._refused(inp, "same file")

        work = self._out("bond_in")
        inp = _bond_input(work, self._out("d"),
                          longitudinal_bond_output_layout="sidecar")
        inp["file"]["output"]["scf_status"] = "longitudinal_bond_chi_s_w.npy"
        self._refused(inp, "same file")

        work = self._out("pair_in")
        inp = _bond_input(work, self._out("e"), longitudinal_bond_pairing="singlet")
        inp["eliashberg"] = {"solver_mode": "eigenvalue", "num_eigenvalues": 3}
        inp["file"]["output"]["scf_status"] = "gap_bond_singlet.dat"
        self._refused(inp, "same file")

    @solver_checks_only()
    def test_non_string_name_clash_refused(self):
        # a non-string output name is written under str(name): a status file
        # of that name is the same file
        work = self._out("pair_in")
        inp = _bond_input(work, self._out("o"), longitudinal_bond_pairing="singlet")
        inp["eliashberg"] = {"solver_mode": "eigenvalue", "num_eigenvalues": 3}
        inp["file"]["output"]["gap_bond_singlet"] = 5
        inp["file"]["output"]["scf_status"] = "5"
        self._refused(inp, "same file")

    def test_backstop_refusal_writes_nothing(self):
        # a direct caller changes [file.output] between solve and save: only
        # the backstop path validation of save_results sees the collision
        out = self._out("o")
        captured = self._solve_captured(_split_input(out, IterationMax=3, ))
        shutil.rmtree(out)
        os.makedirs(out)
        info = dict(captured["info"])
        info["green"] = "sigma"
        with self.assertRaisesRegex(ValueError, "resolve to the same file"):
            captured["solver"].save_results(info, captured["green_info"])
        self.assertEqual(os.listdir(out), [])


class TestIterationMax(_Base):
    """``IterationMax`` must be an integer >= 0 in every FLEX run (#381)."""

    MESSAGE = "[mode.param] IterationMax must be an integer >= 0, got {!r}"

    @solver_checks_only()
    def test_refused_before_any_work(self):
        from hwave.solver.rpa import RPA
        for make in (_plain_input, _split_input):
            for key in ("IterationMax", "iterationmax"):
                for value in ("0", "2", 0.5, 2.0, False, True, -1):
                    with self.subTest(make=make.__name__, key=key, value=value):
                        out = self._out("refused")
                        inp = make(out)
                        del inp["mode"]["param"]["IterationMax"]
                        inp["mode"]["param"][key] = value
                        with mock.patch.object(RPA, "__init__") as init, \
                                mock.patch.object(FLEX, "solve") as solve, \
                                self.assertRaises(ValueError) as cm:
                            self._run(inp)
                        self.assertEqual(str(cm.exception), self.MESSAGE.format(value))
                        init.assert_not_called()
                        solve.assert_not_called()
                        self.assertFalse(os.path.isdir(out) and os.listdir(out))

    def test_one_step_runs(self):
        for key in ("IterationMax", "iterationmax"):
            with self.subTest(key=key):
                out = self._out("one_" + str(key == "IterationMax"))
                inp = _plain_input(out)
                del inp["mode"]["param"]["IterationMax"]
                inp["mode"]["param"][key] = 1
                self.assertEqual(self._run(inp)["scf_iterations"], 1)
                t, _ = self._status(out)
                self.assertEqual((t["iterations"], t["iteration_max"]), ("1", "1"))


class TestSolveScope(_Base):

    def _save_again(self, captured, out):
        info = {"path_to_output": out, "energy": "energy.dat"}
        captured["solver"].save_results(info, captured["green_info"])

    def test_failed_solve_writes_no_status(self):
        from hwave.solver import hartree_fock as _hf
        # runs with flex_hartree_fock: one map raises
        out = self._out("split")
        with mock.patch.object(FLEX, "_calc_self_energy_general",
                               side_effect=_hf.NonFiniteError("injected")):
            with self.assertRaises(_hf.NonFiniteError) as cm:
                self._solve_captured(_split_input(out, IterationMax=3))
        captured = cm.exception.captured
        self.assertFalse(captured["solver"]._scf_record_valid)
        self._save_again(captured, out)
        self.assertNotIn(_STATUS, os.listdir(out))

        # plain FLEX: the chemical-potential search raises, after a solve of
        # the same object that completed
        out = self._out("plain")
        captured = self._solve_captured(_plain_input(out, IterationMax=3))
        solver = captured["solver"]
        self.assertTrue(solver._scf_record_valid)
        out2 = self._out("plain2")
        os.makedirs(out2)
        with mock.patch.object(FLEX, "_find_mu_dressed",
                               side_effect=RuntimeError("injected")):
            with self.assertRaises(RuntimeError):
                solver.solve(captured["green_info"], out2)
        self.assertFalse(solver._scf_record_valid)
        self._save_again(captured, out2)
        self.assertNotIn(_STATUS, os.listdir(out2))
        # with every output of the run configured: still no status file
        out3 = self._out("plain3")
        os.makedirs(out3)
        solver.save_results(dict(captured["info"], path_to_output=out3),
                            captured["green_info"])
        self.assertNotIn(_STATUS, os.listdir(out3))

    def test_failed_phase_b_resolve_clears_the_flag(self):
        # runs with flex_hartree_fock: a completed solve, then a failed
        # re-solve of the same object
        from hwave.solver import hartree_fock as _hf
        out = self._out("split")
        captured = self._solve_captured(_split_input(out, IterationMax=3))
        solver = captured["solver"]
        self.assertTrue(solver._scf_record_valid)
        out2 = self._out("split2")
        os.makedirs(out2)
        with mock.patch.object(FLEX, "_calc_self_energy_general",
                               side_effect=_hf.NonFiniteError("injected")):
            with self.assertRaises(_hf.NonFiniteError):
                solver.solve(captured["green_info"], out2)
        self.assertFalse(solver._scf_record_valid)
        self._save_again(captured, out2)
        self.assertNotIn(_STATUS, os.listdir(out2))

    def test_stub_writes_no_status(self):
        # a FLEX built with __new__ (no solve) saves exactly as before
        flex = FLEX.__new__(FLEX)
        flex._init_wavevec = lambda: None
        flex.nmat = 4
        flex.freq_index = np.arange(4)
        flex.kvec = np.eye(3)
        flex.wavenum_table = np.zeros((2, 3))
        flex._flex_general = False
        out = self._out("o")
        os.makedirs(out)
        flex.save_results({"path_to_output": out, "chi0q": "chi0q"},
                          {"chi0q": np.zeros((4, 2, 2, 2), dtype=np.complex128)})
        self.assertEqual(os.listdir(out), ["chi0q.npz"])


class TestWriteOrder(_Base):
    """After steps, the status file is the last file ``save_results``
    writes: a writer that fails before it leaves no status file. A plain
    run of zero steps writes the status file and nothing else."""

    def _failing_save(self, make):
        out = self._out("o")
        captured = self._solve_captured(make(out))
        self.assertIn(_STATUS, os.listdir(out))
        out2 = self._out("o2")
        os.makedirs(out2)
        info = dict(captured["info"], path_to_output=out2)
        with mock.patch("numpy.savez", side_effect=OSError("injected")):
            with self.assertRaisesRegex(OSError, "injected"):
                captured["solver"].save_results(info, captured["green_info"])
        files = os.listdir(out2)
        self.assertNotIn(_STATUS, files)
        # the text output before the first archive was written
        self.assertIn("energy.dat", files)

    def test_plain_writer_failure(self):
        self._failing_save(lambda out: _plain_input(out, IterationMax=3))

    def test_split_writer_failure(self):
        self._failing_save(lambda out: _split_input(out, IterationMax=3))


class TestBitwiseUnchanged(_Base):
    """Every output but the status file is byte-identical with the status
    file on and off."""

    def _compare(self, make):
        self.assertStatusOnlyDifference(make)

    def test_bitwise_plain_converged(self):
        self._compare(lambda out: _plain_input(out))

    def test_bitwise_plain_not_converged(self):
        self._compare(lambda out: _plain_input(out, IterationMax=3))

    def test_bitwise_split(self):
        self._compare(lambda out: _split_input(out, IterationMax=3))

    def test_bitwise_bond(self):
        work = self._out("bond_in")
        self._compare(lambda out: _bond_input(work + os.path.basename(out), out))


if __name__ == "__main__":
    unittest.main()
