"""``[mode.param] matsubara_frequency`` when it is not given: RPA keeps the
zero frequency of chi0q and chiq only, FLEX always stores the full grid."""
import copy
import os
import shutil
import tempfile
import unittest

import numpy as np

from hwave import qlms
from hwave.sc import calc_eliashberg
from tests.bit_identity import same_values
from tests.test_config_key_placement import _tiny_flex_input

NMAT = 16
_UNSET = "matsubara_frequency is not set"
_IGNORED = "matsubara_frequency is restricted"


class TestDefaultFrequency(unittest.TestCase):

    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.dir)

    def _run(self, name, mode, edit=None, **param):
        """One run with ``param`` added to [mode.param], after ``edit(input)``: ``(output
        directory, chi0q archive, chiq archive, log messages by level)``."""
        inp = copy.deepcopy(_tiny_flex_input(self.dir))
        inp["mode"]["mode"] = mode
        if mode == "RPA":
            for key in ("IterationMax", "Mix", "EPS"):
                del inp["mode"]["param"][key]
        if edit is not None:
            edit(inp)
        inp["mode"]["param"].update(param)
        out = os.path.join(self.dir, name)
        inp["file"]["output"] = {"path_to_output": out, "chi0q": "chi0q", "chiq": "chiq"}
        with self.assertLogs(level="INFO") as logs:
            qlms.run(input_dict=inp)
        archives = []
        for fname in ("chi0q.npz", "chiq.npz"):
            with np.load(os.path.join(out, fname)) as z:
                archives.append({k: z[k] for k in z.files})
        return (out, *archives, [(r.levelname, r.getMessage()) for r in logs.records])

    @staticmethod
    def _count(logs, text, level):
        return sum(lv == level and text in msg for lv, msg in logs)

    def _load(self, out):
        """The eigenvalue ``hwave_sc`` finds from the chi0q in ``out``."""
        inp = copy.deepcopy(_tiny_flex_input(self.dir))
        inp["mode"] = {"mode": "RPA", "param": {
            "T": 4.0, "CellShape": [2, 2, 1], "SubShape": [1, 1, 1], "Nmat": NMAT,
            "filling": 0.5}}
        inp["file"]["output"] = {"path_to_output": out, "chi0q": "chi0q"}
        inp["eliashberg"] = {"chi0q_mode": "load",
                             "pairing_type": "singlet", "init_gap": "cos",
                             "solver_mode": "eigenvalue", "num_eigenvalues": 1}
        return calc_eliashberg(inp)

    def test_rpa_keeps_the_zero_frequency(self):
        _, chi0q, chiq, logs = self._run("default", "RPA")
        _, chi0q_all, chiq_all, logs_all = self._run("all", "RPA", matsubara_frequency="all")
        for z, z_all in ((chi0q, chi0q_all), (chiq, chiq_all)):
            np.testing.assert_array_equal(z["freq_index"], [NMAT // 2])
            np.testing.assert_array_equal(z_all["freq_index"], np.arange(NMAT))
        self.assertEqual(chi0q["chi0q"].shape[0], 1)
        self.assertEqual(chi0q_all["chi0q"].shape[0], NMAT)
        self.assertEqual(chiq["chiq"].shape[0], 1)
        self.assertEqual(chiq_all["chiq"].shape[0], NMAT)
        self.assertEqual(int(chi0q["nmat"]), NMAT)
        self.assertTrue(same_values(chi0q["chi0q"], chi0q_all["chi0q"][[NMAT // 2]]))
        self.assertTrue(same_values(chiq["chiq"], chiq_all["chiq"][[NMAT // 2]]))
        self.assertEqual(self._count(logs, _UNSET, "INFO"), 1)
        self.assertEqual(
            self._count(logs, "filter range in matsubara frequency: 1 in 16", "INFO"), 1)
        self.assertEqual(self._count(logs_all, _UNSET, "INFO"), 0)

    def test_every_archive_layout(self):
        """The static slice of each layout, including the transverse chiq."""
        with open(os.path.join(self.dir, "extern.dat"), "w") as f:
            f.write("extern\n1\n1\n 1\n0 0 0 1 1 1.0 0.0\n")

        def general(inp):
            inp["mode"]["calc_scheme"] = "general"

        def spin_diag(inp):
            general(inp)
            inp["file"]["input"]["interaction"]["Extern"] = "extern.dat"
            inp["mode"]["param"]["coeff_extern"] = 0.3

        def ladder(inp):
            general(inp)
            inp["mode"]["calc_type"] = "ring+ladder"

        def spin_diag_ladder(inp):
            spin_diag(inp)
            ladder(inp)

        for edit, blocks in ((general, 1), (spin_diag, 2), (ladder, 1), (spin_diag_ladder, 2)):
            with self.subTest(case=edit.__name__):
                name = edit.__name__
                one = self._run(name, "RPA", edit)[1:3]
                full = self._run(name + "_all", "RPA", edit, matsubara_frequency="all")[1:3]
                keys = ["chi0q"], ["chiq"] + ["chiq_pm"] * ("ladder" in name)
                for z, z_all, members in zip(one, full, keys):
                    np.testing.assert_array_equal(z["freq_index"], [NMAT // 2])
                    for key in members:
                        axis = int(key == "chi0q" and blocks == 2)
                        self.assertEqual(z[key].shape[axis], 1)
                        self.assertEqual(z_all[key].shape[axis], NMAT)
                        want = np.take(z_all[key], [NMAT // 2], axis=axis)
                        np.testing.assert_allclose(z[key], want, rtol=1e-12, atol=1e-14)

    def test_rpa_message_is_not_shown_for_a_given_value(self):
        for key in ("matsubara_frequency", "Matsubara_Frequency"):
            with self.subTest(key=key):
                _, chi0q, _, logs = self._run(key, "RPA", **{key: [7, 9]})
                np.testing.assert_array_equal(chi0q["freq_index"], [7, 8, 9])
                self.assertEqual(self._count(logs, _UNSET, "INFO"), 0)

    def test_hwave_sc_loads_the_default_file(self):
        """``chi0q_mode = "load"`` gives the eigenvalue of the file with
        every frequency."""
        got = []
        for name, param in (("default", {}), ("all", {"matsubara_frequency": "all"})):
            out = self._run(name, "RPA", **param)[0]
            got.append(self._load(out))
        np.testing.assert_allclose(got[0], got[1], rtol=1e-10)

    def test_flex_stores_every_frequency(self):
        _, chi0q, chiq, logs = self._run("default", "FLEX")
        for z in (chi0q, chiq):
            np.testing.assert_array_equal(z["freq_index"], np.arange(NMAT))
        self.assertEqual(self._count(logs, _IGNORED, "WARNING"), 0)
        self.assertEqual(self._count(logs, _UNSET, "INFO"), 0)
        _, chi0q, _, logs = self._run("center", "FLEX", matsubara_frequency="center")
        np.testing.assert_array_equal(chi0q["freq_index"], np.arange(NMAT))
        self.assertEqual(self._count(logs, _IGNORED, "WARNING"), 1)

    def test_none_stores_no_frequency(self):
        """The run finishes, and the readers see an archive without frequencies."""
        def ladder(inp):
            inp["mode"]["calc_scheme"] = "general"
            inp["mode"]["calc_type"] = "ring+ladder"

        for name, edit in (("none", None), ("none_ladder", ladder)):
            with self.subTest(case=name):
                out, chi0q, chiq, _ = self._run(name, "RPA", edit, matsubara_frequency="none")
                for z, key in ((chi0q, "chi0q"), (chiq, "chiq")):
                    self.assertEqual(z[key].shape[0], 0)
                    self.assertEqual(z["freq_index"].shape, (0,))
                    self.assertTrue(np.issubdtype(z["freq_index"].dtype, np.integer))
                    self.assertEqual(int(z["nmat"]), NMAT)
                with self.assertRaisesRegex(ValueError, "records no frequencies"):
                    self._load(out)

    def test_index_outside_the_grid_is_refused(self):
        for value, msg in (
                ([0, NMAT], r"\[0, 16\] is outside the range 0 \.\. 15 \(Nmat = 16\)"),
                ([0, 41], "outside the range"), ([-1, 3], "outside the range"),
                ([NMAT, 0, -4], "outside the range"),
                (NMAT, "outside the range"), (-1, "outside the range"),
                ([NMAT], "outside the range"),
                ([9, 7], "selects no frequency"), ([0, 4, 0], "step must not be zero"),
                ([0.0, 3.0], "must be integers"), (["0", "3"], "must be integers"),
                ([False, True], "must be integers")):
            for mode in ("RPA", "FLEX"):
                with self.subTest(value=value, mode=mode), \
                        self.assertRaisesRegex(ValueError, msg):
                    self._run("refused", mode, matsubara_frequency=value)
        self.assertFalse(os.path.exists(os.path.join(self.dir, "refused", "chi0q.npz")))

    def test_valid_index_values(self):
        for value, want in ((0, [0]), (NMAT - 1, [15]), ([3], [3]), ([0, NMAT - 1], range(NMAT)),
                            ([1, 14, 5], [1, 6, 11]), ([15, 0, -5], [15, 10, 5])):
            with self.subTest(value=value):
                _, chi0q, chiq, _ = self._run("valid", "RPA", matsubara_frequency=value)
                for z, key in ((chi0q, "chi0q"), (chiq, "chiq")):
                    np.testing.assert_array_equal(z["freq_index"], list(want))
                    self.assertEqual(z[key].shape[0], len(want))


if __name__ == "__main__":
    unittest.main()
