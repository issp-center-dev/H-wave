"""Settings that used to be looked at too late or not at all (#376):

* an unknown ``[mode] mode`` ended the program with exit status 0;
* the UHF solvers accepted any ``Ncond`` (a negative one, or more electrons
  than states) and any fixed ``2Sz``;
* a ``[file.output]`` name that is not a string failed only when the results
  were written, after the whole calculation.
"""
import copy
import logging
import os
import pathlib
import tempfile
import unittest
from unittest import mock

import hwave.qlms as qlms
from hwave.input_spec import InputError
from hwave.solver import rpa as sol_rpa
from hwave.solver.flex import FLEX
from hwave.solver.rpa import RPA
from hwave.solver.uhfk import UHFk
from hwave.solver.uhfr import UHFr
from tests.solver_checks import solver_checks_only

AXES = "1.0 0.0 0.0\n0.0 1.0 0.0\n0.0 0.0 1.0\n"
CENTER = "0.0 0.0 0.0\n"
TRANSFER = ("transfer\n1\n2\n 1 1\n"
            "  1  0  0  1  1  -1.0  0.0\n -1  0  0  1  1  -1.0  0.0\n")
COULOMB = "coulombintra\n1\n1\n 1\n0 0 0 1 1 4.0 0.0\n"
TRANS_R = ("====\nNTransfer 16\n====\n====\n====\n" + "".join(
    "{} {} {} {} -1.0 0.0\n".format(i, s, (i + d) % 4, s)
    for i in range(4) for s in (0, 1) for d in (1, 3)))
COULOMB_R = "====\nNCoulombIntra 4\n====\n====\n====\n" + "".join(
    "{} 4.0\n".format(i) for i in range(4))

SOLVERS = {"UHFr": UHFr, "UHFk": UHFk, "RPA": RPA, "FLEX": FLEX}


class _Stop(Exception):
    """Raised in place of the calculation."""


class EarlyInputChecks(unittest.TestCase):

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name
        for name, text in (("geom.dat", AXES + "1\n" + CENTER),
                           ("geom_so.dat", AXES + "2\n" + 2 * CENTER),
                           ("transfer.dat", TRANSFER),
                           ("coulombintra.dat", COULOMB),
                           ("trans_r.def", TRANS_R),
                           ("coulomb_r.def", COULOMB_R)):
            with open(os.path.join(self.dir, name), "w") as f:
                f.write(text)

    def _input(self, mode, param=None, output=None):
        """A 4-site chain (8 states) at half filling for each solver."""
        params = {"T": 1.0, "IterationMax": 2, "EPS": 6}
        if mode == "UHFr":
            params.update(Nsite=4, Ncond=4)
            interaction = {"Trans": "trans_r.def", "CoulombIntra": "coulomb_r.def"}
            files = {"path_to_input": "", "interaction": {
                k: os.path.join(self.dir, v) for k, v in interaction.items()}}
        else:
            params.update(CellShape=[4, 1, 1], SubShape=[1, 1, 1], Ncond=4)
            if mode in ("RPA", "FLEX"):
                params["Nmat"] = 16
            files = {"path_to_input": "", "interaction": {
                "path_to_input": self.dir, "Geometry": "geom.dat",
                "Transfer": "transfer.dat", "CoulombIntra": "coulombintra.dat"}}
        params.update(param or {})
        out = {"path_to_output": os.path.join(self.dir, "output")}
        out.update(output or {})
        return {"log": {"print_level": 0}, "mode": {"mode": mode, "param": params},
                "file": {"input": files, "output": out}}

    def _reaches_solve(self, mode, params):
        """Whether the run gets as far as ``solve`` (which is not executed)."""
        with mock.patch.object(SOLVERS[mode], "solve", side_effect=_Stop):
            try:
                qlms.run(input_dict=params)
            except _Stop:
                return True
        return False

    # --- [mode] mode -------------------------------------------------------

    def test_unknown_mode_is_refused(self):
        for name in ("bogus", "uhfk"):
            params = self._input("UHFk")
            params["mode"]["mode"] = name
            text = "mode is incorrect: mode=" + name
            with self.subTest(name=name, run="qlms.run"), \
                    self.assertRaisesRegex(InputError, text):
                qlms.run(input_dict=copy.deepcopy(params))
            with self.subTest(name=name, run="rpa.run"), \
                    self.assertRaisesRegex(InputError, text):
                sol_rpa.run(input_dict=copy.deepcopy(params))

    # --- Ncond and 2Sz of the UHF solvers ----------------------------------

    def _assert_refused(self, mode, param, text, drop=()):
        params = self._input(mode, param)
        for key in drop:
            del params["mode"]["param"][key]
        with self.assertLogs("qlms", logging.ERROR) as log, \
                self.assertRaises(SystemExit) as cm:
            self._reaches_solve(mode, params)
        self.assertEqual(cm.exception.code, 1)
        self.assertIn(text, "\n".join(log.output))

    @solver_checks_only()
    def test_ncond_out_of_range_refused(self):
        for mode in ("UHFr", "UHFk"):
            for ncond in (-1, 9, 1000):
                with self.subTest(mode=mode, ncond=ncond):
                    self._assert_refused(
                        mode, {"Ncond": ncond},
                        "0 <= Ncond <= Nstate (8): Ncond={}".format(ncond))
            with self.subTest(mode=mode, key="Nelec"):
                self._assert_refused(mode, {"Nelec": 9}, "Ncond=9", drop=("Ncond",))

    def test_fixed_2sz_out_of_range_refused(self):
        for mode in ("UHFr", "UHFk"):
            # more up spins than electrons; more up spins than sites
            for ncond, two_sz in ((2, 4), (2, -4), (6, 4), (8, 2)):
                with self.subTest(mode=mode, ncond=ncond, two_sz=two_sz):
                    self._assert_refused(mode, {"Ncond": ncond, "2Sz": two_sz},
                                         "|2Sz| <= min(Ncond, Nstate - Ncond)")

    def test_limits_accepted(self):
        for mode in ("UHFr", "UHFk"):
            for param in ({"Ncond": 1}, {"Ncond": 8}, {"Ncond": 8, "2Sz": 0},
                          {"Ncond": 4, "2Sz": 4}, {"Ncond": 4, "2Sz": -4},
                          {"Ncond": 6, "2Sz": 2}, {"Ncond": 5, "2Sz": 3}):
                with self.subTest(mode=mode, param=param):
                    self.assertTrue(self._reaches_solve(mode, self._input(mode, param)))
            for filling in (0.0, 1.0):
                with self.subTest(mode=mode, filling=filling):
                    params = self._input(mode, {"filling": filling})
                    del params["mode"]["param"]["Ncond"]
                    self.assertTrue(self._reaches_solve(mode, params))

    def test_parity_of_2sz_uses_the_electrons_from_filling(self):
        # 3 electrons in 8 states
        for mode in ("UHFr", "UHFk"):
            for two_sz, accepted in ((1, True), (-3, True), (0, False), (2, False)):
                param = {"filling": 0.375, "2Sz": two_sz}
                with self.subTest(mode=mode, two_sz=two_sz):
                    if accepted:
                        params = self._input(mode, param)
                        del params["mode"]["param"]["Ncond"]
                        self.assertTrue(self._reaches_solve(mode, params))
                    else:
                        self._assert_refused(mode, param, "2Sz must be even(odd)",
                                             drop=("Ncond",))

    @solver_checks_only()
    def test_fractional_electrons_with_fixed_2sz_refused(self):
        # 3.5 electrons: neither spin sector can hold its share
        filling = {"filling": 0.4375, "Ncond_round_mode": "as-is"}
        for mode in ("UHFr", "UHFk"):
            for param, drop in ((filling, ("Ncond",)), ({"Ncond": 3.5}, ())):
                for relaxed in (False, True):
                    with self.subTest(mode=mode, param=param, relaxed=relaxed):
                        self._assert_refused(
                            mode, dict(param, trustme_interaction_range=relaxed,
                                       **{"2Sz": 0}),
                            "Ncond must be an integer when 2Sz is fixed", drop=drop)
                with self.subTest(mode=mode, param=param, two_sz="free"):
                    params = self._input(mode, param)
                    for key in drop:
                        del params["mode"]["param"][key]
                    self.assertTrue(self._reaches_solve(mode, params))
            for ncond in (float("nan"), float("inf")):
                with self.subTest(mode=mode, ncond=ncond):
                    self._assert_refused(mode, {"Ncond": ncond, "2Sz": 0},
                                         "Ncond must be an integer")

    @solver_checks_only()
    def test_2sz_that_is_not_an_integer_refused(self):
        # 1.5 leaves the same remainder as 3.5 electrons do
        filling = {"filling": 0.4375, "Ncond_round_mode": "as-is"}
        for mode in ("UHFr", "UHFk"):
            for param, drop in ((filling, ("Ncond",)), ({"Ncond": 3.5}, ()),
                                ({"Ncond": 4}, ())):
                for two_sz in (1.5, -0.5, float("nan"), float("inf"), "0", True):
                    for relaxed in (False, True):
                        with self.subTest(mode=mode, param=param, two_sz=two_sz,
                                          relaxed=relaxed):
                            self._assert_refused(
                                mode, dict(param, trustme_interaction_range=relaxed,
                                           **{"2Sz": two_sz}),
                                "2Sz must be an integer", drop=drop)

    def test_integral_floats_accepted(self):
        for mode in ("UHFr", "UHFk"):
            with self.subTest(mode=mode):
                self.assertTrue(self._reaches_solve(
                    mode, self._input(mode, {"Ncond": 4.0, "2Sz": 2.0})))

    def test_rounding_does_not_hide_a_fractional_count(self):
        # 3.0000000000000004 electrons: Ncond - 2Sz rounds to 4.0
        filling = 0.37500000000000006
        self.assertEqual(8 * filling + 1, 4.0)
        for mode in ("UHFr", "UHFk"):
            for two_sz in (-1, 1):
                with self.subTest(mode=mode, two_sz=two_sz):
                    self._assert_refused(
                        mode, {"filling": filling, "Ncond_round_mode": "as-is",
                               "2Sz": two_sz},
                        "Ncond must be an integer", drop=("Ncond",))

    def test_states_are_counted_in_the_whole_cell_with_a_sublattice(self):
        param = {"SubShape": [2, 1, 1]}
        self.assertTrue(self._reaches_solve(
            "UHFk", self._input("UHFk", dict(param, Ncond=8))))
        self._assert_refused("UHFk", dict(param, Ncond=9), "Nstate (8)")

    def test_relaxed_checks_only_warn(self):
        for mode in ("UHFr", "UHFk"):
            with self.subTest(mode=mode), \
                    self.assertLogs("qlms", logging.WARNING) as log:
                self.assertTrue(self._reaches_solve(mode, self._input(
                    mode, {"Ncond": 9, "trustme_interaction_range": True})))
            self.assertIn("Ncond=9", "\n".join(log.output))

    def test_spin_orbital_states_are_not_doubled(self):
        # two spin-orbitals per cell: 8 states, not 16
        for ncond, accepted in ((8, True), (9, False)):
            params = self._input("UHFk", {"Ncond": ncond})
            params["mode"]["enable_spin_orbital"] = True
            params["file"]["input"]["interaction"]["Geometry"] = "geom_so.dat"
            with self.subTest(ncond=ncond):
                if accepted:
                    self.assertTrue(self._reaches_solve("UHFk", params))
                else:
                    with self.assertRaises(SystemExit) as cm:
                        self._reaches_solve("UHFk", params)
                    self.assertEqual(cm.exception.code, 1)

    # --- [file.output] names -----------------------------------------------

    @solver_checks_only()
    def test_output_name_that_is_not_a_string_refused_before_solve(self):
        for mode, cls in SOLVERS.items():
            for key in cls._output_name_keys:
                # the bond archive name is used only with this switch
                param = ({"flex_hartree_fock": True, "longitudinal_bond_channels": True,
                          "longitudinal_bond_output_full": True}
                         if key == "longitudinal_bond" else None)
                for value in (3, True, ["a"]):
                    with self.subTest(mode=mode, key=key, value=value), \
                            self.assertRaisesRegex(ValueError, key + " = "):
                        params = self._input(mode, param, {key: value})
                        if param:
                            params["mode"]["calc_scheme"] = "general"
                        self._reaches_solve(mode, params)

    @solver_checks_only()
    def test_unused_bond_archive_name_is_not_looked_at(self):
        self.assertTrue(self._reaches_solve("FLEX", self._input(
            "FLEX", output={"longitudinal_bond": False})))
        # no archive is written after zero steps
        params = self._input("FLEX", {
            "flex_hartree_fock": True, "longitudinal_bond_channels": True,
            "longitudinal_bond_output_full": True, "IterationMax": 0},
            {"longitudinal_bond": False})
        params["mode"]["calc_scheme"] = "general"
        self.assertTrue(self._reaches_solve("FLEX", params))

    @solver_checks_only()
    def test_every_bad_name_is_reported(self):
        with self.assertRaisesRegex(ValueError, r"chiq = 1, chi0q = 2"):
            self._reaches_solve("RPA", self._input("RPA", output={"chi0q": 2, "chiq": 1}))

    @solver_checks_only()
    def test_rpa_module_run_refuses_before_solve(self):
        with mock.patch.object(RPA, "solve", side_effect=_Stop), \
                self.assertRaisesRegex(ValueError, "chiq = 3"):
            sol_rpa.run(input_dict=self._input("RPA", output={"chiq": 3}))

    def test_rpa_module_run_checks_the_names(self):
        """It is another entry to the solver, with the rules of ``hwave``."""
        output = os.path.join(self.dir, "output")
        wrong = self._input("RPA", {"Nmatt": 8})
        with self.assertRaisesRegex(InputError, "Nmatt"):
            sol_rpa.run(input_dict=wrong)
        with self.assertRaisesRegex(InputError, "mode=UHFk.*'RPA' only"):
            sol_rpa.run(input_dict=self._input("UHFk"))
        self.assertFalse(os.path.exists(output))

        params = self._input("RPA")
        params["mode"]["param"]["nmat"] = params["mode"]["param"].pop("Nmat")
        params["FILE"] = params.pop("file")
        del params["log"]["print_level"]
        given = copy.deepcopy(params)
        with mock.patch.object(RPA, "solve", autospec=True, side_effect=_Stop) as solve, \
                self.assertRaises(_Stop):
            sol_rpa.run(input_dict=params)
        self.assertEqual(solve.call_args.args[0].nmat, 16)
        self.assertEqual(params, given)
        self.assertTrue(os.path.isdir(output))

    @solver_checks_only()
    def test_unused_chiq_name_is_not_looked_at(self):
        for value in (False, "chiq"):
            params = self._input("RPA", output={"chiq": value})
            params["mode"]["calc_scheme"] = "general"
            del params["file"]["input"]["interaction"]["CoulombIntra"]
            with self.subTest(value=value):
                self.assertTrue(self._reaches_solve("RPA", params))

    def test_path_objects(self):
        for mode, cls in SOLVERS.items():
            affix = getattr(cls, "_output_affix_keys", ())
            for key in cls._output_name_keys:
                params = self._input(mode, output={key: pathlib.Path("out")})
                with self.subTest(mode=mode, key=key):
                    # hwave passes its string to the solver
                    self.assertTrue(self._reaches_solve(mode, params))
                with self.subTest(mode=mode, key=key, check="solver"), solver_checks_only():
                    if key in affix:
                        # joined to a generated prefix or suffix when written
                        with self.assertRaisesRegex(ValueError, key + " = "):
                            self._reaches_solve(mode, params)
                    else:
                        self.assertTrue(self._reaches_solve(mode, params))

    def test_status_file_collides_with_a_path_object(self):
        for mode in ("UHFr", "UHFk", "FLEX"):
            with self.subTest(mode=mode), self.assertRaisesRegex(ValueError, "scf_status"):
                self._reaches_solve(mode, self._input(mode, output={
                    "energy": pathlib.Path("same.dat"), "scf_status": "same.dat"}))

    def test_string_names_accepted(self):
        for mode, cls in SOLVERS.items():
            with self.subTest(mode=mode):
                self.assertTrue(self._reaches_solve(mode, self._input(
                    mode, output={k: k + "_out" for k in cls._output_name_keys})))

    # --- the check of hwave, before a solver exists ------------------------

    def test_refused_before_the_output_directory_is_made(self):
        """Also a name that the run would not use."""
        cases = [(mode, {key: value}, None, key) for mode in ("UHFr", "UHFk")
                 for key, value in (("Ncond", -1), ("Ncond", float("nan")), ("2Sz", 1.5),
                                    ("2Sz", "0"), ("2Sz", True))]
        cases += [(mode, None, {key: value}, key) for mode, cls in SOLVERS.items()
                  for key in cls._output_name_keys for value in (3, True, ["a"])]
        for mode, param, output, key in cases:
            with self.subTest(mode=mode, param=param, output=output):
                with self.assertRaises(InputError) as cm:
                    qlms.run(input_dict=self._input(mode, param, output))
                self.assertEqual([f.key for f in cm.exception.findings], [key])
                self.assertFalse(os.path.exists(os.path.join(self.dir, "output")))
        for run in (qlms.run, sol_rpa.run):
            with self.subTest(run=run.__module__), self.assertRaises(InputError) as cm:
                run(input_dict=self._input("RPA", output={"chi0q": 2, "chiq": 1}))
            self.assertEqual({f.key for f in cm.exception.findings}, {"chi0q", "chiq"})


if __name__ == "__main__":
    unittest.main()
