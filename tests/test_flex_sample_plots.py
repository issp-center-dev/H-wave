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

from hwave.results import UnsupportedLayoutError
from tests.results_extras import need
from tests.results_fixtures import (
    _copy_inputs, _load_toml, _run, _write_toml, copy_fixture, fixture)
from tests.test_flex_pair_space import _write_two_site


SAMPLE = Path(__file__).resolve().parents[1] / "docs/en/source/flex/sample"


def _static(toml, key, norb):
    """Sum ordered density pairs in one spin block, including a != b."""
    with np.load(toml.parent / "output" / (key + ".npz")) as data:
        chi = data[key]
        if "pair_index" in data:
            density = [i for i, (a, b) in enumerate(data["pair_index"]) if a == b]
            return sum(chi[len(chi) // 2, :, i, j].real for i in density for j in density)
    zero = chi[len(chi) // 2]
    return sum((zero[:, a, b] if chi.ndim == 4 else zero[:, a, a, b, b]).real
               for a in range(norb) for b in range(norb))


class TestFlexSamplePlots(unittest.TestCase):
    def _check(self, script, toml, norb, iron=False):
        from matplotlib import pyplot as plt

        maps = []
        curves = []

        def capture(path, **kwargs):
            if Path(path).name in ("chi_s.png", "chi_spin_charge.png"):
                for ax in plt.gcf().axes[:2 if iron else 1]:
                    maps.append(np.asarray(ax.collections[0].get_array()).ravel().copy())
            if Path(path).name == "sigma_matsubara_orbital.png":
                for ax in plt.gcf().axes:
                    curves.extend(line.get_data() for line in ax.lines)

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

        if iron:
            # These two-orbital fixtures use T = 1, unlike the iron example.
            param = _load_toml(toml)["mode"]["param"]
            nx, ny, _ = param["CellShape"]
            points = (0, (nx // 2) * ny, (nx // 2) * ny + ny // 2)
            iw0 = param["Nmat"] // 2
            omega = (2 * np.arange(min(20, iw0)) + 1) * np.pi * param["T"]
            with np.load(toml.parent / "output/sigma.npz") as data:
                sigma = data["sigma"]
            self.assertEqual(len(curves), 2 * len(points))
            for i, (x, y) in enumerate(curves):
                orbital, point = divmod(i, len(points))
                np.testing.assert_allclose(x, omega)
                np.testing.assert_allclose(
                    y, sigma[0, iw0:iw0 + 20, points[point], orbital, orbital].imag)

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

    def test_compact_general(self):
        need(self, "plot")
        with tempfile.TemporaryDirectory() as tmp:
            config = _load_toml(SAMPLE / "2orb/input.toml")
            config["mode"]["calc_scheme"] = "general"
            config["mode"]["param"].update(orbital_site=[0, 0, 1, 1], CellShape=[4, 2, 1],
                                           Nmat=32, IterationMax=4)
            config["file"]["input"]["interaction"].update(_write_two_site(tmp))
            toml = Path(tmp) / "input.toml"
            _write_toml(toml, config)
            _run(toml)
            with np.load(toml.parent / "output/chiq_s.npz") as data:
                self.assertEqual(data["pair_index"].shape, (8, 2))
            self._check(SAMPLE / "plot_results.py", toml, 4)

    def test_iron_both_layouts(self):
        need(self, "plot")
        for scheme in ("reduced", "general"):
            with self.subTest(scheme=scheme):
                folder = "iron_2orb" if scheme == "reduced" else "iron_2orb_general"
                self._check(SAMPLE / folder / "plot_results.py",
                            fixture("flex_2orb_" + scheme), 2, iron=True)

    def test_iron_refuses_temperature_changed_after_run(self):
        need(self, "plot")
        toml = copy_fixture("flex_2orb_general")
        config = _load_toml(toml)
        config["mode"]["param"]["T"] *= 2
        _write_toml(toml, config)
        with self.assertRaisesRegex(UnsupportedLayoutError, "beta"):
            self._check(SAMPLE / "iron_2orb_general" / "plot_results.py",
                        toml, 2, iron=True)
