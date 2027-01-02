"""hwave_sc and [mode] enable_spin_orbital (issue #83).

Before the guard, a spin-orbital config RAN to completion and printed
eigenvalues built on four internal inconsistencies (interleaved chi0q
against spin-block consumers -- 27% off; interaction files read at the
spin-orbital dimension; paramagnetic S/C rules on spin-orbital indices;
norb never halved) -- a silent wrong result.

The static entry (calc_eliashberg, frequency = "static") now solves the
spin-orbital gap equation (tests/test_sc_spin_orbital.py), and so does the
on-site dynamic solver (frequency = "dynamic", issue #284,
tests/test_eliashberg_dynamic_so.py); both refuse only their unsupported
combinations, before any work. The entry that does not support spin-orbital
models (the dynamic bond path) keeps refusing it outright through
reject_spin_orbital_mode. The temperature sweep runs both supported entries
(tests/test_tsweep_e2e.py) and refuses the rest in its preflight.
"""

import os
import shutil
import subprocess
import sys
import tempfile
import unittest

import hwave.sc as sc
from hwave.solver.eliashberg import config as sc_config
from hwave.solver.eliashberg import io as sc_io
from tests.solver_checks import solver_checks_only


class TestSpinOrbitalGuardUnit(unittest.TestCase):

    def test_truthy_forms_are_rejected(self):
        for label, mode in (("bool", {"enable_spin_orbital": True}),
                            ("string", {"enable_spin_orbital": "true"}),
                            ("cased_key", {"Enable_Spin_Orbital": True})):
            with self.subTest(form=label):
                with self.assertRaises(ValueError) as cm:
                    sc.reject_spin_orbital_mode({"mode": mode})
                self.assertIn("enable_spin_orbital", str(cm.exception))
                self.assertIn("#83", str(cm.exception))

    def test_unrecognized_forms_are_rejected_not_read_as_false(self):
        """A user who misspells 'true' expecting SO must not silently get
        a non-SO run that then misreads their spin-orbital inputs."""
        for label, value in (("misspelled", "ture"), ("garbage", "garbage"),
                             ("int2", 2), ("list", [True]),
                             ("none_explicit", None)):
            with self.subTest(form=label):
                with self.assertRaises(ValueError):
                    sc.reject_spin_orbital_mode(
                        {"mode": {"enable_spin_orbital": value}})

    def test_recognized_false_is_normalized_for_downstream(self):
        """The resolver, not raw truthiness: a string "false" previously
        activated the SO branch of the chi0q convention check and diverged
        inside RPA (truthiness vs == True)."""
        self.assertFalse(sc_config._resolve_spin_orbital_flag(
            {"mode": {"enable_spin_orbital": "false"}}))
        self.assertTrue(sc_config._resolve_spin_orbital_flag(
            {"mode": {"Enable_Spin_Orbital": "on"}}))

    def test_loader_forwards_the_resolved_boolean(self):
        """Plumbing pin: _load_chi0q must hand validate_chi0q_index_convention
        the resolved boolean False for a string 'false', not the raw truthy
        string (which activated the SO validation branch)."""
        import numpy as np
        from unittest import mock
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        d = tmp.name
        np.savez(os.path.join(d, "chi0q.npz"),
                 chi0q=np.zeros((2, 1, 1, 1), dtype=complex), momentum_convention="e_plus_ikR")
        inp = {"mode": {"enable_spin_orbital": "false",
                        "param": {"Nmat": 2}},
               "file": {"input": {"path_to_flex_output": d},
                        "output": {"path_to_output": d}}}
        seen = []
        real = sc_io.validate_chi0q_index_convention

        def spy(data, flag, file_name=""):
            seen.append(flag)
            return real(data, flag, file_name)

        with mock.patch.object(sc_io, "validate_chi0q_index_convention",
                               side_effect=spy):
            try:
                sc_io._load_chi0q(inp)
            except ValueError:
                pass  # shape/metadata checks past the spy may still fire
        self.assertEqual(seen, [False])

    def test_falsy_and_absent_forms_pass(self):
        for label, mode in (("absent", {}),
                            ("false", {"enable_spin_orbital": False}),
                            ("string_false",
                             {"enable_spin_orbital": "false"}),
                            ("string_off", {"enable_spin_orbital": "off"})):
            with self.subTest(form=label):
                sc.reject_spin_orbital_mode({"mode": mode})

    def test_guard_survives_python_O(self):
        """Explicit raise, not an assert (bare-assert -O defect class)."""
        code = (
            "import hwave.sc as sc\n"
            "try:\n"
            "    sc.reject_spin_orbital_mode("
            "{'mode': {'enable_spin_orbital': True}})\n"
            "except ValueError:\n"
            "    print('RAISED')\n")
        env = dict(os.environ)
        src = os.path.join(os.path.dirname(os.path.dirname(
            os.path.abspath(__file__))), "src")
        if os.path.isdir(src):
            env["PYTHONPATH"] = src + os.pathsep + env.get("PYTHONPATH", "")
        out = subprocess.run([sys.executable, "-O", "-c", code],
                             capture_output=True, text=True, env=env)
        self.assertIn("RAISED", out.stdout)


class TestSpinOrbitalGuardPublicEntries(unittest.TestCase):

    def _static_input(self, d, eli):
        with open(os.path.join(d, "geom.dat"), "w") as f:
            f.write("  1.0 0.0 0.0\n  0.0 1.0 0.0\n  0.0 0.0 1.0\n"
                    "2\n 0.0 0.0 0.0\n 0.0 0.0 0.0\n")
        with open(os.path.join(d, "transfer.dat"), "w") as f:
            f.write("Transfer\n2\n2\n 1 1\n"
                    "   1    0    0    1    1   1.000000   0.0\n"
                    "  -1    0    0    1    1   1.000000   0.0\n"
                    "   1    0    0    2    2   1.000000   0.0\n"
                    "  -1    0    0    2    2   1.000000   0.0\n")
        with open(os.path.join(d, "coulombintra.dat"), "w") as f:
            f.write("CoulombIntra\n1\n1\n 1\n"
                    "   0    0    0    1    1   2.000000   0.0\n")
        out = os.path.join(d, "out")
        os.makedirs(out, exist_ok=True)
        return out, {
            "mode": {"enable_spin_orbital": True,
                     "param": {"T": 2.0, "filling": 0.5,
                               "CellShape": [4, 4, 1],
                               "SubShape": [1, 1, 1], "Nmat": 8}},
            "file": {"input": {"path_to_input": d,
                               "interaction": {"path_to_input": d,
                                               "Geometry": "geom.dat",
                                               "Transfer": "transfer.dat",
                                               "CoulombIntra":
                                                   "coulombintra.dat"}},
                     "output": {"path_to_output": out}},
            "eliashberg": eli,
        }

    def test_static_entry_runs_spin_orbital(self):
        """The supported combination runs and writes its results."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        out, inp = self._static_input(tmp.name, {
            "chi0q_mode": "calc", "frequency": "static",
            "solver_mode": "eigenvalue", "num_eigenvalues": 2})
        sc.calc_eliashberg(inp)
        self.assertIn("eigenvalue.dat", os.listdir(out))

    def test_static_entry_refuses_unsupported_before_any_work(self):
        """An unsupported combination (here an explicit pairing_type) is
        refused before any output is produced."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        out, inp = self._static_input(tmp.name, {
            "chi0q_mode": "calc", "frequency": "static",
            "pairing_type": "singlet", "solver_mode": "eigenvalue",
            "num_eigenvalues": 1})
        with self.assertRaises(ValueError) as cm:
            sc.calc_eliashberg(inp)
        self.assertIn("enable_spin_orbital", str(cm.exception))
        self.assertIn("pairing_type", str(cm.exception))
        self.assertEqual(os.listdir(out), [])

    @solver_checks_only()
    def test_static_entry_config_guard_is_the_first_operation(self):
        """A mode and an eliashberg section suffice: the configuration guard
        fires before any required key (mode.param, files) is even read -- a
        guard moved after expensive work would raise KeyError here."""
        for eli in ({"frequency": "dynamic"},
                    {"frequency": "dynamic", "matsubara_basis": "ir"},
                    {"Frequency": "dynamic", "Bond_Channels": True},
                    {"eigenvalue_method": "subspace"}):
            with self.subTest(eli=eli):
                with self.assertRaises(ValueError) as cm:
                    sc.calc_eliashberg({"mode": {"Enable_Spin_Orbital": True},
                                        "eliashberg": eli})
                self.assertIn("enable_spin_orbital", str(cm.exception))
        # bond_channels = true with frequency = "static" passes the guard (the
        # static spin-orbital bond path): the run goes on to read [mode.param]
        with self.assertRaises(KeyError) as cm:
            sc.calc_eliashberg({"mode": {"Enable_Spin_Orbital": True},
                                "eliashberg": {"Bond_Channels": True}})
        self.assertEqual(cm.exception.args, ("param",))

    @solver_checks_only()
    def test_dynamic_entry_rejects_first(self):
        """solve_dynamic is publicly callable; in spin-orbital mode it reaches
        the spin-orbital dynamic solver, whose configuration guard fires before
        any other configuration is read (a minimal dict suffices: the default
        chi0q_mode = "load" is refused)."""
        from hwave.solver.eliashberg import dynamic as eliashberg_dynamic
        with self.assertRaises(ValueError) as cm:
            eliashberg_dynamic.solve_dynamic(
                {"mode": {"enable_spin_orbital": True}})
        self.assertIn("enable_spin_orbital", str(cm.exception))


class TestSpinOrbitalGuardTsweep(unittest.TestCase):
    """hwave_tsweep must refuse what the spin-orbital solvers do not support
    in preflight, before any FLEX rung."""

    def _base(self, so_mode, run_eli=True):
        base = {"mode": dict(so_mode, mode="FLEX", calc_scheme="general",
                             param={"CellShape": [2, 2, 1], "SubShape": [1, 1, 1],
                                    "Nmat": 8, "filling": 0.5,
                                    "flex_hartree_fock": True}),
                "eliashberg": {"solver_mode": "eigenvalue", "chi0q_mode": "flex"},
                "file": {"input": {"interaction": {"Geometry": "geom.dat",
                                                   "Transfer": "transfer.dat"}}, "output": {
                    k: k for k in ("chiq", "chi0q", "green", "sigma")}}}
        cont = {"run_eliashberg": run_eli}
        return base, cont

    def test_preflight_refuses_unsupported_so_settings(self):
        import hwave.tsweep as ts
        dyn = {"frequency": "dynamic", "chi0q_mode": "flex"}
        for eli, key in (({"pairing_type": "singlet"}, "pairing_type"),
                         ({"eigenvalue_method": "subspace"}, "eigenvalue_method"),
                         ({"frequency": "dynamic", "chi0q_mode": "load"}, "chi0q_mode"),
                         ({"chi0q_mode": "load"}, "chi0q_mode"),
                         (dict(dyn, bond_channels=True), "bond_channels"),
                         (dict(dyn, Zero_Chi_S=True), "zero_chi_s")):
            for so in ({"enable_spin_orbital": True}, {"Enable_Spin_Orbital": "true"}):
                with self.subTest(eli=eli, so=so):
                    base, cont = self._base(so)
                    cont["warm_start"] = False
                    base["eliashberg"].update(eli)
                    with self.assertRaises(ValueError) as cm:
                        ts.preflight(base, cont)
                    self.assertIn("enable_spin_orbital", str(cm.exception))
                    self.assertIn(key, str(cm.exception))

    def test_preflight_refuses_so_bond_sweeps(self):
        """No rung's Green function reaches the static bond path, so both
        bond switches are refused before the first rung (FLEX-only sweeps of
        the bond FLEX stay allowed)."""
        import hwave.tsweep as ts
        for key in ("longitudinal_bond_channels", "bond_channels"):
            with self.subTest(key=key):
                base, cont = self._base({"enable_spin_orbital": True})
                cont["warm_start"] = False
                table = (base["eliashberg"] if key == "bond_channels"
                         else base["mode"]["param"])
                table[key] = False
                ts.preflight(base, cont)
                table[key] = True
                with self.assertRaisesRegex(ValueError, key + " = true"):
                    ts.preflight(base, cont)
                cont["run_eliashberg"] = False
                ts.preflight(base, cont)
                del cont["run_eliashberg"]
                ts.preflight(base, dict(cont, Run_Eliashberg=False))

    def test_preflight_checks_the_handover_of_each_rung(self):
        """The Eliashberg step must use the FLEX solution of its own rung and
        find its four archives; otherwise every FLEX would run in vain."""
        import hwave.tsweep as ts
        so = {"enable_spin_orbital": True}
        for table, key, value, message in (
                ("output", "sigma", None, r"set \[file.output\] sigma"),
                ("output", "chi0q", None, r"set \[file.output\] chi0q"),
                ("output", "chiq", "mychiq", "flex_chiq"),
                ("eliashberg", "Flex_Green", "/elsewhere/green.npz", "flex_green"),
                ("eliashberg", "chi0q_mode", None, "chi0q_mode"),
                ("param", "Ncond", 4, "filling")):
            with self.subTest(key=key):
                base, cont = self._base(so)
                cont["warm_start"] = False
                target = {"output": base["file"]["output"], "eliashberg": base["eliashberg"],
                          "param": base["mode"]["param"]}[table]
                if value is None:
                    del target[key]
                else:
                    target[key] = value
                if key == "Ncond":
                    del target["filling"]
                with self.assertRaisesRegex(ValueError, message):
                    ts.preflight(base, cont)
                cont["run_eliashberg"] = False
                ts.preflight(base, cont)
        # the FLEX step writes an output whatever the case of its key
        base, cont = self._base(so)
        cont["warm_start"] = False
        base["file"]["output"]["Chiq"] = base["file"]["output"].pop("chiq")
        ts.preflight(base, cont)
        # matching names are accepted, with or without the extension
        base, cont = self._base(so)
        cont["warm_start"] = False
        base["file"]["output"]["chiq"] = "mychiq"
        base["eliashberg"]["flex_chiq"] = "mychiq.npz"
        ts.preflight(base, cont)
        # "calc" ignores the FLEX solution: allowed, with a warning
        base["eliashberg"]["chi0q_mode"] = "calc"
        with self.assertLogs("qlms", level="WARNING") as cm:
            ts.preflight(base, cont)
        self.assertIn("does not use the FLEX solution", "".join(cm.output))

    def test_preflight_keeps_the_archives_of_the_rungs_apart(self):
        """A name outside the rung directory is one file for every
        temperature, also when both steps agree on it."""
        import hwave.tsweep as ts
        def check(names, message=None):
            base, cont = self._base({"enable_spin_orbital": True})
            cont["warm_start"] = False
            for key, name in names.items():
                base["file"]["output"][key] = name
                base["eliashberg"]["flex_" + key] = name + ".npz"
            if message is None:
                return ts.preflight(base, cont)
            with self.assertRaisesRegex(ValueError, message):
                ts.preflight(base, cont)
        for key in ("chiq", "chi0q", "green", "sigma"):
            for name in ("/shared/x", "../x", "sub/../../x"):
                with self.subTest(key=key, name=name):
                    check({key: name}, r"\[file.output\] %s = .* outside" % key)
            for name in ("sub/x", "./sub/x", "sub/../x"):
                # never created: the FLEX step would fail after its solve
                with self.subTest(key=key, name=name):
                    check({key: name}, r"\[file.output\] %s = .* subdirectory" % key)
        for names in ({"chiq": "x", "green": "x"}, {"chi0q": "./x", "sigma": "x"},
                      {"green": "sigma"}):
            with self.subTest(names=names):
                check(names, "is the same file as")
        for names in ({"chiq": ".//chiq", "green": "./green"}, {"sigma": "..sigma"}):
            with self.subTest(names=names):
                check(names)

    def test_preflight_allows_supported_so_sweeps(self):
        import hwave.tsweep as ts
        for eli in ({"chi0q_mode": "flex"}, {"chi0q_mode": "calc"},
                    {"frequency": "dynamic", "chi0q_mode": "flex"},
                    {"frequency": "dynamic", "chi0q_mode": "calc"},
                    {"frequency": "dynamic", "chi0q_mode": "flex",
                     "matsubara_basis": "ir"}):
            with self.subTest(eli=eli):
                base, cont = self._base({"enable_spin_orbital": True})
                cont["warm_start"] = False
                base["eliashberg"].update(eli)
                ts.preflight(base, cont)

    def test_colliding_output_names_are_refused_before_the_first_rung(self):
        """The check of the dynamic solver on its output names, made in the
        output directory of every rung before the first FLEX step; the
        configured path_to_output is not used."""
        import hwave.tsweep as ts
        with tempfile.TemporaryDirectory() as d:
            rung1 = os.path.join(d, "tsweep", "001_T0.1", "output")
            shared = os.path.join(d, "shared")
            for names, refused in (
                    ({"output_gap": "same.dat", "Output_Eigenvalue": "same.dat"}, True),
                    ({"output_gap": "gap_dynamic.npz"}, True),
                    ({"output_eigenvalue": os.path.join("sub", "..", "gap.dat")}, True),
                    ({"output_gap": os.path.join(rung1, "gap_dynamic.npz")}, True),
                    # one file for both temperatures
                    ({"output_gap": os.path.join(shared, "gap_dynamic.npz")}, True),
                    ({"output_gap": "g.dat", "output_eigenvalue": "e.dat"}, False)):
                with self.subTest(names=names):
                    base, cont = self._base({"enable_spin_orbital": True})
                    cont.update(warm_start=False, output_dir="tsweep", temperatures=[0.2, 0.1])
                    base["continuation"] = cont
                    base["file"]["output"]["path_to_output"] = shared
                    base["eliashberg"].update(names, frequency="dynamic")
                    if refused:
                        with self.assertRaisesRegex(ValueError, "resolve to the same file"):
                            ts.run(base, base_dir=d)
                        self.assertFalse(os.path.exists(os.path.join(d, "tsweep")))
                    else:
                        ts.run(base, base_dir=d, dry_run=True)
                        shutil.rmtree(os.path.join(d, "tsweep"))

    def test_output_name_of_a_flex_archive_is_refused(self):
        import hwave.tsweep as ts
        with tempfile.TemporaryDirectory() as d:
            for key, name, archive in (("output_gap", "sigma.npz", "sigma"),
                                       ("output_gap", "Sigma.npz", "sigma"),
                                       ("output_eigenvalue", "./green.npz", "green")):
                with self.subTest(key=key, name=name):
                    base, cont = self._base({"enable_spin_orbital": True})
                    cont.update(warm_start=False, output_dir="tsweep", temperatures=[0.2, 0.1])
                    base["continuation"] = cont
                    base["eliashberg"].update({key: name, "frequency": "dynamic"})
                    with self.assertRaisesRegex(
                            ValueError, "%s = .* would overwrite the %s archive" % (key, archive)):
                        ts.run(base, base_dir=d)
                    self.assertFalse(os.path.exists(os.path.join(d, "tsweep")))

    def test_flex_archive_named_as_the_gap_archive_is_refused(self):
        import hwave.tsweep as ts
        with tempfile.TemporaryDirectory() as d:
            for key, name in (("sigma", "gap_dynamic.npz"), ("chi0q", "./gap_dynamic.npz"),
                              ("chiq", "Gap_Dynamic.npz")):
                for dry_run in (False, True):
                    with self.subTest(key=key, name=name, dry_run=dry_run):
                        base, cont = self._base({"enable_spin_orbital": True})
                        cont.update(warm_start=False, output_dir="tsweep",
                                    temperatures=[0.2, 0.1])
                        base["continuation"] = cont
                        base["eliashberg"].update({"frequency": "dynamic",
                                                   "flex_" + key: name})
                        base["file"]["output"][key] = name
                        with self.assertRaisesRegex(
                                ValueError, r"\[file.output\] %s = .* would overwrite" % key):
                            ts.run(base, base_dir=d, dry_run=dry_run)
                        self.assertFalse(os.path.exists(os.path.join(d, "tsweep")))

    def test_fingerprint_records_only_spin_orbital_mode(self):
        import hwave.tsweep as ts
        def fp(so):
            return ts.config_fingerprint(self._base(so)[0], True)
        self.assertEqual(fp({}), fp({"enable_spin_orbital": "off"}))
        self.assertNotEqual(fp({}), fp({"enable_spin_orbital": True}))
        self.assertEqual(fp({"enable_spin_orbital": True}),
                         fp({"Enable_Spin_Orbital": "on"}))

    def test_preflight_allows_flex_only_and_non_so_sweeps(self):
        import hwave.tsweep as ts
        # a FLEX-only spin-orbital sweep runs every rung from the bare state
        base, cont = self._base({"enable_spin_orbital": True}, run_eli=False)
        cont["warm_start"] = False
        ts.preflight(base, cont)
        base, cont = self._base({"enable_spin_orbital": "false"})
        ts.preflight(base, cont)

    def test_preflight_rejects_a_warm_started_spin_orbital_sweep(self):
        """The spin-orbital FLEX accepts no sigma_init seed (#83), so the
        warm start (also the default) would refuse rung 1 after rung 0 had
        run; the preflight names the setting instead."""
        import hwave.tsweep as ts
        for warm, run_eli in ((True, False), (None, False), (None, True)):
            with self.subTest(warm_start=warm, run_eliashberg=run_eli):
                base, cont = self._base({"enable_spin_orbital": True}, run_eli=run_eli)
                if warm is not None:
                    cont["warm_start"] = warm
                with self.assertRaisesRegex(ValueError, "warm_start = false"):
                    ts.preflight(base, cont)


if __name__ == "__main__":
    unittest.main()
