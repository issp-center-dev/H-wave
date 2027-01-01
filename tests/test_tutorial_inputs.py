"""The published tutorial inputs can be run as they are.

The files named by every input TOML of the tutorials exist, the interaction
files of the RPA tutorial are those of its ``stan.in``, and the RPA tutorial
runs from a copy of its directory (on a smaller mesh than the published one).
"""
from pathlib import Path
import re
import shutil
import tempfile
import unittest

import numpy as np
import tomli

from tests.results_fixtures import _run, _run_sc, _write_toml, fixture


ROOT = Path(__file__).resolve().parents[1]
TUTORIAL = ROOT / "docs/tutorial"
RPA = TUTORIAL / "Hubbard/RPA"
MANUAL = [ROOT / "docs" / lang / "source" for lang in ("en", "ja")]


def _tomls():
    """Every published input file (``output`` directories are left out)."""
    # the rpa and uhfk sample directories of the manual are links into
    # docs/tutorial, which rglob need not follow: docs/tutorial covers them
    found = [path for top in [TUTORIAL, ROOT / "sample"] + MANUAL
             for path in top.rglob("*.toml") if "output" not in path.parts]
    return sorted(set(found))


def _load(path):
    with open(path, "rb") as fh:
        return tomli.load(fh)


def _input_files(toml):
    """Files that [file.input] and [file.input.interaction] of ``toml`` name."""
    table = _load(toml)["file"]["input"]
    top = table.get("path_to_input", "")
    inter = table.get("interaction", {})
    # UHFr reads the interaction files from the top-level directory; the
    # k-space reader from the one of the nested table, "" by default
    uhfr = _load(toml)["mode"]["mode"] == "UHFr"
    pairs = [(top, table), (top if uhfr else inter.get("path_to_input", ""), inter)]
    return [toml.parent / folder / name for folder, entries in pairs
            for key, name in entries.items()
            if isinstance(name, str) and not key.lower().startswith("path_to_")]


def _stan(path):
    """The ``key = value`` lines of a StdFace input."""
    return dict(re.findall(r'^\s*(\S+)\s*=\s*"?([^"\n]+?)"?\s*$', path.read_text(), re.M))


def _rows(path):
    """{(Rx, Ry, Rz, a, b): value} of a Wannier90-format file."""
    lines = path.read_text().splitlines()
    nrpts = int(lines[2])
    rows = [line.split() for line in lines[3 + (nrpts + 14) // 15:] if line.strip()]
    return {tuple(int(v) for v in row[:5]): complex(float(row[5]), float(row[6]))
            for row in rows}


def _toml_blocks(page):
    """The ``code-block:: toml`` texts of a manual page, without the indent."""
    blocks, lines = [], page.read_text(encoding="utf-8").splitlines()
    for i, line in enumerate(lines):
        if not line.strip().startswith(".. code-block:: toml"):
            continue
        margin, body = len(line) - len(line.lstrip()), []
        for text in lines[i + 1:]:
            if text.strip() and len(text) - len(text.lstrip()) <= margin:
                break
            body.append(text.strip())
        blocks.append("\n".join(body))
    return blocks


class TestPublishedInputs(unittest.TestCase):
    def test_named_files_exist(self):
        tomls = _tomls()
        flex = ["{}/input.toml".format(name)
                for name in ("1orb", "2orb", "iron_2orb", "iron_2orb_general")]
        pairing = ["input.toml", "input_triplet.toml"]
        expected = [TUTORIAL / "Hubbard" / name for name in
                    ["UHFr/input.toml", "UHFk/input.toml", "RPA/input.toml"]
                    + ["FLEX/" + name for name in flex] + ["SC/" + name for name in pairing]]
        expected += [ROOT / "sample/RPA/input.toml"]
        expected += [source / "flex/sample" / name for source in MANUAL for name in flex]
        expected += [source / "rpa/sample_sc" / name for source in MANUAL for name in pairing]
        self.assertEqual(set(expected) - set(tomls), set())
        for toml in tomls:
            for path in _input_files(toml):
                with self.subTest(toml=str(toml.relative_to(ROOT)), file=path.name):
                    self.assertTrue(path.is_file(), "{} is missing".format(path))

    def test_readme_samples_have_an_input(self):
        links = re.findall(r"\]\((docs/tutorial/Hubbard/[^)]+)\)",
                           (ROOT / "README.md").read_text(encoding="utf-8"))
        self.assertIn("docs/tutorial/Hubbard/RPA", links)
        for link in links:
            with self.subTest(link=link):
                self.assertTrue((ROOT / link / "input.toml").is_file())

    def test_loaded_susceptibility_is_written_by_the_rpa_step(self):
        """hwave_sc input*.toml reads what ``hwave input.toml`` writes."""
        # "load" is also the default of hwave_sc
        loads = [toml for toml in _tomls() if "eliashberg" in _load(toml)
                 and _load(toml)["eliashberg"].get("chi0q_mode", "load") == "load"]
        self.assertTrue(loads)
        for toml in loads:
            first = _load(toml.parent / "input.toml")
            output = _load(toml)["file"]["output"]
            with self.subTest(toml=str(toml.relative_to(ROOT))):
                self.assertEqual(first["mode"]["mode"], "RPA")
                for key in ("path_to_output", "chi0q", "chiq"):
                    self.assertEqual(output[key], first["file"]["output"][key])

    def test_dynamic_sweep_example_writes_the_green_function(self):
        """The dynamic pairing step of a sweep reads the FLEX Green function."""
        for source in MANUAL:
            examples = [tomli.loads(text)
                        for text in _toml_blocks(source / "rpa/tutorial/sc-index.rst")
                        if "[continuation]" in text and "[mode.param]" in text]
            dynamic = [config for config in examples
                       if config["eliashberg"].get("frequency") == "dynamic"]
            self.assertTrue(dynamic, source)
            for config in dynamic:
                self.assertTrue(config["file"]["output"].get("green"))

    def test_uhfr_tutorial_lists_every_site_and_spin(self):
        path = TUTORIAL / "Hubbard/UHFr/greenone.def"
        rows = [tuple(int(v) for v in line.split())
                for line in path.read_text().splitlines()[5:] if line.strip()]
        self.assertEqual(sorted(rows), [(i, s, i, s) for i in range(8) for s in (0, 1)])

    def test_published_uhfk_output_is_that_of_the_input(self):
        """Same files, lines and array names as a run, and the same values
        (the eigenvectors of degenerate levels are not unique).

        With the published EPS = 8 the run stops 2e-5 above the converged
        energy, and how far above depends on the platform."""
        published = TUTORIAL / "Hubbard/UHFk/output"
        run = fixture("uhfk_cdw").parent / "output"
        self.assertEqual(sorted(p.name for p in published.iterdir()),
                         sorted(p.name for p in run.iterdir()))

        def table(path):
            return [tuple(part.strip() for part in line.split("=", 1))
                    for line in path.read_text().splitlines()]
        old, new = (table(folder / "energy.dat") for folder in (published, run))
        self.assertEqual([key for key, _ in old], [key for key, _ in new])
        np.testing.assert_allclose([float(v) for _, v in old],
                                   [float(v) for _, v in new], rtol=0, atol=1e-4)
        self.assertEqual(dict(table(published / "scf_status.dat"))["converged"], "true")
        for name in ("green.npz", "eigen.npz"):
            with np.load(published / name) as old, np.load(run / name) as new:
                self.assertEqual(sorted(old.files), sorted(new.files))
                for key in set(new.files) - {"eigenvector"}:
                    with self.subTest(file=name, key=key):
                        if new[key].dtype.kind in "fc":
                            np.testing.assert_allclose(old[key], new[key], rtol=0, atol=1e-5)
                        else:
                            np.testing.assert_array_equal(old[key], new[key])


class TestRPATutorial(unittest.TestCase):
    def test_default_uses_the_condition_of_the_published_figures(self):
        param = _load(RPA / "input.toml")["mode"]["param"]
        self.assertEqual(param["mu"], 0.0)
        self.assertNotIn("filling", param)
        self.assertNotIn("Ncond", param)

    def test_interactions_are_those_of_stan_in(self):
        stan = _stan(RPA / "stan.in")
        self.assertEqual((stan["model"], stan["lattice"]), ("Hubbard", "square"))
        files = _load(RPA / "input.toml")["file"]["input"]["interaction"]
        self.assertEqual({key for key in files if key != "path_to_input"},
                         {"Geometry", "Transfer", "CoulombIntra", "CoulombInter"})
        self.assertEqual(_rows(RPA / files["CoulombIntra"]),
                         {(0, 0, 0, 1, 1): float(stan["U"])})
        neighbours = [(1, 0), (-1, 0), (0, 1), (0, -1)]
        # StdFace writes -t, and -t0' along the diagonal (1, 1) only
        self.assertFalse({"t'", "t1'"} & set(stan))
        hopping = {(x, y, 0, 1, 1): -float(stan["t"]) for x, y in neighbours}
        hopping.update({(s, s, 0, 1, 1): -float(stan["t0'"]) for s in (1, -1)})
        self.assertEqual(_rows(RPA / files["Transfer"]), hopping)
        self.assertEqual(_rows(RPA / files["CoulombInter"]),
                         {(x, y, 0, 1, 1): float(stan["V"]) for x, y in neighbours})

    def test_runs_from_a_copy_on_a_small_mesh(self):
        """Not the published size: 8 x 8 and Nmat = 64, for the test run."""
        side, nmat = 8, 64
        stan = _stan(RPA / "stan.in")
        U, V = float(stan["U"]), float(stan["V"])
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp) / "RPA"
            shutil.copytree(RPA, work, ignore=shutil.ignore_patterns("output"))
            toml = work / "input.toml"
            text = toml.read_text(encoding="utf-8")
            for old, new in (("CellShape = [32,32,1]",
                              "CellShape = [{0},{0},1]".format(side)),
                             ("Nmat = 1024", "Nmat = {}".format(nmat))):
                self.assertEqual(text.count(old), 1, old)
                text = text.replace(old, new)
            toml.write_text(text, encoding="utf-8")
            _run(toml)
            with np.load(work / "output/chi0q.npz") as data:
                chi0q = data["chi0q"]
            with np.load(work / "output/chiq.npz") as data:
                chiq = data["chiq"]
        # [frequency, q, orbital, orbital] and [frequency, q, spin, spin]
        self.assertEqual(chi0q.shape, (nmat, side ** 2, 1, 1))
        self.assertEqual(chiq.shape, (nmat, side ** 2, 2, 2))
        self.assertTrue(np.isfinite(chi0q).all() and np.isfinite(chiq).all())
        # both interactions enter: at every frequency and q the solution is
        # the RPA formula with U and the lattice sum of V
        k = 2 * np.pi * np.arange(side) / side
        Vq = 2 * V * (np.cos(k)[:, None] + np.cos(k)[None, :]).ravel()
        chi0 = chi0q[:, :, 0, 0]
        spin = chiq[:, :, 0, 0] - chiq[:, :, 0, 1]
        charge = chiq[:, :, 0, 0] + chiq[:, :, 0, 1]
        # the published condition is on the normal side of the RPA instability
        self.assertLess(U * chi0.real.max(), 1)
        np.testing.assert_allclose(spin, chi0 / (1 - U * chi0), rtol=1e-10, atol=1e-12)
        np.testing.assert_allclose(charge, chi0 / (1 + (U + 2 * Vq) * chi0),
                                   rtol=1e-10, atol=1e-12)


class TestSCTutorial(unittest.TestCase):
    """The leading eigenvalues are independent of the choice of unit cell."""

    source = TUTORIAL / "Hubbard/SC"

    @staticmethod
    def _move_second_site(work):
        # Represent site 2 by its image two cells along x. A row (a, b, R)
        # now uses R + s_a - s_b, so its physical displacement is unchanged.
        geom = work / "geom.dat"
        lines = geom.read_text().splitlines()
        pos = lines[5].split()
        pos[0] = str(float(pos[0]) + 2)
        lines[5] = " ".join(pos)
        geom.write_text("\n".join(lines) + "\n")
        for name in ("transfer.dat", "coulombinter.dat"):
            path = work / name
            lines = path.read_text().splitlines()
            rows = []
            for line in lines[4:]:
                x, y, z, a, b, re, im = line.split()
                x = int(x) + 2 * (int(a) - int(b))
                rows.append((x, int(y), int(z), a, b, re, im))
            count = len({row[:3] for row in rows})
            header = lines[:2] + [str(count), " ".join(["1"] * count)]
            body = [" ".join(map(str, row)) for row in sorted(rows)]
            path.write_text("\n".join(header + body) + "\n")

    def _leaders(self, work, bond, out):
        values = []
        for name in ("input.toml", "input_triplet.toml"):
            cfg = _load(self.source / name)
            cfg["file"]["output"]["path_to_output"] = out
            cfg["mode"]["param"].update(T=0.12, CellShape=[8, 8, 1], Nmat=128)
            pairing = cfg["eliashberg"]
            pairing.update(solver_mode="eigenvalue", num_eigenvalues=2)
            if bond:
                del pairing["chi0q_mode"]
                pairing.update(bond_channels=True, bond_coeff_tail=1.0)
            else:
                pairing["chi0q_mode"] = "calc"
                cfg["mode"]["param"]["coeff_tail"] = 1.0
            toml = work / name
            _write_toml(toml, cfg)
            _run_sc(toml)
            output = work / out / pairing["output_eigenvalue"]
            lines = output.read_text().splitlines()
            self.assertIn("# eigen_converged = true", lines)
            self.assertNotIn("# rpa_past_pole = true", lines)
            leader, = [line for line in lines if line.startswith("# leading_eigenvalue = ")]
            self.assertLess(abs(float(leader.split()[4])), 1e-7)
            values.append(float(leader.split()[3]))
        return values

    def test_cell_choice_preserves_the_leaders(self):
        with tempfile.TemporaryDirectory() as tmp:
            for bond in (False, True):
                with self.subTest(bond=bond):
                    work = Path(tmp) / str(bond)
                    work.mkdir()
                    for src in self.source.glob("*.dat"):
                        shutil.copyfile(src, work / src.name)
                    singlet, triplet = self._leaders(work, bond, "original")
                    self._move_second_site(work)
                    other = self._leaders(work, bond, "translated")
                    np.testing.assert_allclose(other, [singlet, triplet], atol=1e-7, rtol=0)
                    self.assertTrue(0 < singlet < 1 and 0 < triplet < 1)
                    if bond:
                        self.assertGreater(singlet, triplet)
                    else:
                        self.assertGreater(triplet, singlet)


if __name__ == "__main__":
    unittest.main()
