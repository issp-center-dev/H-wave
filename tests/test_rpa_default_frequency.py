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

    def _run(self, name, mode, **param):
        """One run with ``param`` added to [mode.param]: ``(output
        directory, chi0q archive, chiq archive, log messages by level)``."""
        inp = copy.deepcopy(_tiny_flex_input(self.dir))
        inp["mode"]["mode"] = mode
        if mode == "RPA":
            for key in ("IterationMax", "Mix", "EPS"):
                del inp["mode"]["param"][key]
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
            inp = copy.deepcopy(_tiny_flex_input(self.dir))
            inp["mode"] = {"mode": "RPA", "param": {
                "T": 4.0, "CellShape": [2, 2, 1], "SubShape": [1, 1, 1], "Nmat": NMAT,
                "filling": 0.5}}
            inp["file"]["output"] = {"path_to_output": out, "chi0q": "chi0q"}
            inp["eliashberg"] = {"chi0q_mode": "load",
                                 "pairing_type": "singlet", "init_gap": "cos",
                                 "solver_mode": "eigenvalue", "num_eigenvalues": 1}
            got.append(calc_eliashberg(inp))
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


if __name__ == "__main__":
    unittest.main()
