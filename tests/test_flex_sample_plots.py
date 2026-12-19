"""Compare the FLEX sample figures and printed peaks to the raw channel files."""
import contextlib
import io
import os
from pathlib import Path
import runpy
import tempfile
import unittest
from unittest import mock

import numpy as np

from tests.results_extras import need
from tests.results_fixtures import _copy_inputs, _run, fixture


SAMPLE = Path(__file__).resolve().parents[1] / "docs/en/source/flex/sample"


def _static(toml, key, norb):
    """Sum ordered density pairs in one spin block, including a != b."""
    with np.load(toml.parent / "output" / (key + ".npz")) as data:
        chi = data[key]
    zero = chi[len(chi) // 2]
    return sum((zero[:, a, b] if chi.ndim == 4 else zero[:, a, a, b, b]).real
               for a in range(norb) for b in range(norb))


class TestFlexSamplePlots(unittest.TestCase):
    def _check(self, script, toml, norb, iron=False):
        from matplotlib import pyplot as plt

        maps = []

        def capture(path, **kwargs):
            if Path(path).name in ("chi_s.png", "chi_spin_charge.png"):
                for ax in plt.gcf().axes[:2 if iron else 1]:
                    maps.append(np.asarray(ax.collections[0].get_array()).ravel().copy())

        out = io.StringIO()
        cwd = os.getcwd()
        try:
            os.chdir(toml.parent)
            with mock.patch.object(plt, "savefig", capture), contextlib.redirect_stdout(out):
                runpy.run_path(str(script), run_name="__main__")
        finally:
            os.chdir(cwd)
        keys = ("chiq_s", "chiq_c") if iron else ("chiq_s",)
        self.assertEqual(len(maps), len(keys))
        for actual, key in zip(maps, keys):
            np.testing.assert_allclose(actual, _static(toml, key, norb), rtol=0, atol=1e-12)
        self.assertIn("{:.4f}".format(max(maps[0])), out.getvalue())

    def test_hubbard(self):
        need(self, "plot")
        with tempfile.TemporaryDirectory() as tmp:
            for norb in (1, 2):
                name = "{}orb".format(norb)
                with self.subTest(name=name):
                    dest = Path(tmp) / name
                    _copy_inputs(SAMPLE / name, dest)
                    _run(dest / "input.toml")
                    self._check(SAMPLE / "plot_results.py", dest / "input.toml", norb)

    def test_iron_both_layouts(self):
        need(self, "plot")
        for scheme in ("reduced", "general"):
            with self.subTest(scheme=scheme):
                self._check(SAMPLE / "iron_2orb" / "plot_results.py",
                            fixture("flex_2orb_" + scheme), 2, iron=True)
