"""Two outputs of one run that resolve to the same file are refused before the
calculation starts: the later one used to replace the earlier one, with exit
status 0. The names are compared as the files that are opened (the ``.npz``
that numpy appends, generated names, another spelling of the same path)."""

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

import hwave.qlms as qlms
import hwave.sc as sc
import hwave.tsweep as tsweep
from hwave.input_spec import InputError
from hwave.solver.eliashberg import dynamic
from hwave.solver.flex import FLEX
from hwave.solver.rpa import RPA
from hwave.solver.uhfk import UHFk
from hwave.solver.uhfr import UHFr
from tests.solver_checks import solver_checks_only
from tests.test_qlms_run_result import _tiny_hubbard_flex_input
from tests.test_sc_spin_orbital import _quiet
from tests.test_uhf_scf_status import _input as _uhf_input

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_SAMPLES = os.path.join(_ROOT, "docs", "tutorial", "Hubbard")
_SAME = "resolve to the same file"
_SOLVER = {"UHFr": UHFr, "UHFk": UHFk, "RPA": RPA, "FLEX": FLEX}


class _Base(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.out = self.tmp / "out"

    def _contents(self):
        return {p.name: (p.read_bytes(), p.stat().st_mtime_ns)
                for p in self.out.iterdir()}


class TestHwave(_Base):
    """``hwave``: UHFr, UHFk, RPA and FLEX."""

    def _input(self, mode, output, **param):
        if mode in ("UHFr", "UHFk"):
            config = _uhf_input(mode, str(self.out))
            config["file"]["output"] = {"path_to_output": str(self.out)}
        else:
            config = _tiny_hubbard_flex_input(self.tmp)
            config["mode"]["mode"] = mode
            config["file"]["output"] = {"path_to_output": str(self.out)}
        config["file"]["output"].update(output)
        config["mode"]["param"].update(param)
        return config

    def _refused(self, config, *labels, late=False):
        """By ``hwave``, and by the solver itself. Names that are all given in
        the input are refused before the output directory is made; with
        ``late`` one is a name that only the solver knows."""
        solver = _SOLVER[config["mode"]["mode"]]
        if self.out.exists():
            self.out.rmdir()    # empty, left by the case before
        with _quiet(), self.assertRaisesRegex(ValueError, "same file") as early:
            qlms.run(input_dict=config)
        self.assertEqual(isinstance(early.exception, InputError), not late)
        self.assertEqual(self.out.exists(), late)
        with mock.patch.object(solver, "solve") as solve, solver_checks_only(), \
                mock.patch.object(solver, "save_results") as save, _quiet(), \
                self.assertRaisesRegex(ValueError, _SAME) as cm:
            qlms.run(input_dict=config)
        solve.assert_not_called()
        save.assert_not_called()
        for label in labels:
            self.assertIn(label, str(early.exception))
            self.assertIn(label, str(cm.exception))
        self.assertEqual(os.listdir(self.out), [])

    def _accepted(self, config):
        solver = _SOLVER[config["mode"]["mode"]]
        with mock.patch.object(solver, "solve", side_effect=InterruptedError) as solve, \
                _quiet(), self.assertRaises(InterruptedError):
            qlms.run(input_dict=config)
        solve.assert_called_once()

    def test_uhfk(self):
        for output, labels in (
                ({"eigen": "same", "green": "same"}, ("eigen", "green")),
                ({"eigen": "same", "green": "same.npz"}, ("eigen", "green")),
                ({"eigen": "same", "green": "./same"}, ("eigen", "green")),
                ({"eigen": "same", "green": "sub/../same"}, ("eigen", "green")),
                ({"eigen": str(self.out / "same"), "green": "same"}, ("eigen", "green")),
                ({"eigen": "Same", "green": "same"}, ("eigen", "green")),
                ({"eigen": "green"}, ("eigen", "green")),        # the default name
                ({"rpa": "same", "eigen": "same"}, ("rpa", "eigen")),
                ({"energy": "same.npz", "eigen": "same"}, ("energy", "eigen")),
                ({"energy": "e.dat", "onebodyg": "e.dat"}, ("energy", "onebodyg")),
                ({"energy": "h_Transfer.dat", "export_hamiltonian": "h_"},
                 ("energy", "export_hamiltonian"))):
            with self.subTest(output=output):
                self._refused(self._input("UHFk", output), *labels,
                              late="export_hamiltonian" in output)
        self._accepted(self._input("UHFk", {
            "energy": "same", "eigen": "same", "green": "green", "rpa": "rpa",
            "export_hamiltonian": "h_"}))
        self._accepted(self._input("UHFk", {"eigen": "green", "green": ""}))

    def test_uhfr(self):
        for output, labels in (
                ({"energy": "same.dat", "green": "same.dat"}, ("energy", "green")),
                ({"green": "./a", "initial": "a"}, ("green", "initial"))):
            with self.subTest(output=output):
                self._refused(self._input("UHFr", output), *labels)
        self._accepted(self._input("UHFr", {
            "energy": "energy.dat", "green": "green.dat", "eigen": "eigen"}))

    def test_print_check(self):
        for mode in ("UHFr", "UHFk"):
            with self.subTest(mode=mode):
                config = self._input(mode, {"energy": "same.dat"})
                config["log"]["print_check"] = "same.dat"
                self._refused(config, "energy", "print_check")

    def test_rpa(self):
        for output in ({"chi0q": "same", "chiq": "same"},
                       {"chi0q": "same.npz", "chiq": "./same"}):
            with self.subTest(output=output):
                self._refused(self._input("RPA", output), "chi0q", "chiq")
        self._accepted(self._input("RPA", {"chi0q": "chi0q", "chiq": "chiq"}))
        # without an interaction there is no chiq to write
        config = self._input("RPA", {"chi0q": "same", "chiq": "same"})
        del config["file"]["input"]["interaction"]["CoulombIntra"]
        self._accepted(config)

    def test_flex(self):
        for scheme, param in (("reduced", {}), ("general", {}),
                              ("general", {"flex_hartree_fock": True})):
            for output in ({"sigma": "same", "green": "same.npz"},
                           {"chi0q": "same", "chiq": "./same"},
                           {"sigma": "chiq_s"},                  # the default name
                           {"energy": "same.npz", "green": "same"}):
                with self.subTest(scheme=scheme, param=param, output=output):
                    config = self._input("FLEX", output, **param)
                    config["mode"]["calc_scheme"] = scheme
                    self._refused(config, *output, late="chiq_s" in output.values())
            config = self._input("FLEX", {k: k for k in (
                "energy", "sigma", "green", "chi0q", "chiq")}, **param)
            config["mode"]["calc_scheme"] = scheme
            self._accepted(config)

    def test_flex_output_that_is_not_written(self):
        # no iteration: the spin and charge archives are not written
        self._accepted(self._input("FLEX", {"sigma": "chiq_s"}, IterationMax=0))

    def test_flex_sidecar_files(self):
        # the sidecar files exist only with the sidecar layout
        name = "longitudinal_bond_chi_s_w.npy"
        param = {"flex_hartree_fock": True, "longitudinal_bond_channels": True,
                  "longitudinal_bond_output_full": True}
        for layout in ("sidecar", "npz"):
            with self.subTest(layout=layout):
                config = self._input("FLEX", {"energy": name}, **param,
                                     longitudinal_bond_output_layout=layout)
                config["mode"]["calc_scheme"] = "general"
                if layout == "sidecar":
                    self._refused(config, late=True)
                else:
                    self._accepted(config)

    def test_rpa_save_results_called_directly(self):
        config = self._input("RPA", {"chi0q": "chi0q", "chiq": "chiq"})
        with mock.patch.object(_SOLVER["RPA"], "save_results", autospec=True) as save, _quiet():
            qlms.run(input_dict=config)
        solver, output, green = save.call_args.args
        with self.assertRaisesRegex(ValueError, _SAME):
            solver.save_results(dict(output, chiq="chi0q"), green)
        self.assertEqual(os.listdir(self.out), [])

    def test_uhfk_save_results_called_directly(self):
        config = self._input("UHFk", {"eigen": "eigen", "green": "green"})
        with mock.patch.object(_SOLVER["UHFk"], "save_results", autospec=True) as save, _quiet():
            qlms.run(input_dict=config)
        solver, output, green = save.call_args.args
        np.savez(self.out / "same.npz", eigenvalue=np.arange(3))
        before = self._contents()
        with self.assertRaisesRegex(ValueError, _SAME):
            solver.save_results(dict(output, eigen="same.npz", green="same"), green)
        self.assertEqual(self._contents(), before)

    def test_command_leaves_existing_files(self):
        """The UHFk tutorial with one name for ``eigen`` and ``green``."""
        sample = os.path.join(_SAMPLES, "UHFk")
        with open(os.path.join(sample, "input.toml")) as fh:
            text = fh.read()
        for old, new in (('path_to_input = "./"', 'path_to_input = "%s"' % sample),
                         ('path_to_output = "output"', 'path_to_output = "%s"' % self.out),
                         ('eigen = "eigen"', 'eigen = "same"'),
                         ('green = "green"', 'green = "same"')):
            self.assertIn(old, text)
            text = text.replace(old, new)
        (self.tmp / "input.toml").write_text(text)
        self.out.mkdir()
        np.savez(self.out / "same.npz", eigenvalue=np.arange(3))
        before = self._contents()
        run = subprocess.run(
            [sys.executable, "-c", "from hwave.qlms import main; main()",
             str(self.tmp / "input.toml")], cwd=self.tmp, capture_output=True, text=True,
            env=dict(os.environ, PYTHONPATH=os.path.join(_ROOT, "src")), timeout=600)
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("is the same file as", run.stderr)
        self.assertEqual(self._contents(), before)


class TestHwaveSc(_Base):
    """``hwave_sc``; the input files do not exist, reading one is another error."""

    def _input(self, frequency="static", so=False, **eli):
        files = {"path_to_input": "missing", "Geometry": "missing.dat",
                 "Transfer": "missing.dat"}
        return {"mode": {"mode": "FLEX", "enable_spin_orbital": so,
                         "param": {"T": 1.0, "CellShape": [2, 2, 1], "SubShape": [1, 1, 1],
                                   "Nmat": 16, "filling": 0.5}},
                "file": {"input": {"path_to_input": "missing", "interaction": files},
                         "output": {"path_to_output": str(self.out)}},
                "eliashberg": dict({
                    "frequency": frequency,
                    "chi0q_mode": "calc" if frequency == "static" else "flex"}, **eli)}

    def _refused(self, call, config):
        with _quiet(), self.assertRaisesRegex(ValueError, _SAME):
            call(config)
        self.assertFalse(self.out.exists())

    def test_entries(self):
        same = ({"output_gap": "same.dat", "output_eigenvalue": "same.dat"},
                {"output_gap": "./same.dat", "Output_Eigenvalue": "sub/../same.dat"},
                {"output_gap": str(self.out / "same.dat"), "output_eigenvalue": "same.dat"},
                {"output_gap": "Same.dat", "output_eigenvalue": "same.dat"},
                {"output_gap": "eigenvalue.dat"},                # the default name
                {"output_eigenvalue": "gap.dat"})
        archive = ({"output_gap": "gap_dynamic.npz"},
                   {"output_eigenvalue": "./gap_dynamic.npz"})
        for so in (False, True):
            for call, frequency in ((sc.calc_eliashberg, "static"),
                                    (sc.calc_eliashberg, "dynamic"),
                                    (dynamic.solve_dynamic, "dynamic")):
                for names in same + (archive if frequency == "dynamic" else ()):
                    with self.subTest(so=so, entry=call.__name__, frequency=frequency,
                                      names=names):
                        self._refused(call, self._input(frequency, so, **names))
        # the archive of the static spin-orbital solver is named after output_gap
        self._refused(sc.calc_eliashberg, self._input(
            so=True, output_gap="gap.dat", output_eigenvalue="gap.npz"))

    def test_bond_entries(self):
        for frequency in ("static", "dynamic"):
            with self.subTest(frequency=frequency):
                self._refused(sc.calc_eliashberg, self._input(
                    frequency, bond_channels=True,
                    output_gap="same.dat", output_eigenvalue="./same.dat"))

    def test_other_names_are_accepted(self):
        for frequency, names in (("static", {}), ("dynamic", {}),
                                 ("static", {"output_gap": "gap_dynamic.npz"}),
                                 ("static", {"output_gap": "a", "output_eigenvalue": "b"})):
            with self.subTest(frequency=frequency, names=names), _quiet(), \
                    self.assertRaises((OSError, ValueError, SystemExit)) as cm:
                sc.calc_eliashberg(self._input(frequency, **names))
            self.assertNotIn(_SAME, str(cm.exception))

    def test_command_leaves_existing_files(self):
        sample = os.path.join(_SAMPLES, "SC")
        (self.tmp / "input.toml").write_text("""[mode]
mode = "RPA"
[mode.param]
T = 0.5
CellShape = [6, 5, 1]
SubShape = [1, 1, 1]
Nmat = 64
filling = 0.5
[file.input]
path_to_input = "{0}"
[file.input.interaction]
path_to_input = "{0}"
Geometry = "geom.dat"
Transfer = "transfer.dat"
CoulombIntra = "coulombintra.dat"
[file.output]
path_to_output = "{1}"
[eliashberg]
chi0q_mode = "calc"
num_eigenvalues = 2
output_gap = "same.dat"
output_eigenvalue = "same.dat"
""".format(sample, self.out))
        self.out.mkdir()
        (self.out / "same.dat").write_text("an earlier result\n")
        before = self._contents()
        run = subprocess.run(
            [sys.executable, "-c", "from hwave.sc import main; main()",
             str(self.tmp / "input.toml")], cwd=self.tmp, capture_output=True, text=True,
            env=dict(os.environ, PYTHONPATH=os.path.join(_ROOT, "src")), timeout=600)
        self.assertNotEqual(run.returncode, 0)
        self.assertIn(_SAME, run.stderr)
        self.assertEqual(self._contents(), before)


class TestSweep(_Base):
    """``hwave_tsweep`` refuses the names before the first temperature."""

    def _input(self, output=(), **eli):
        config = _tiny_hubbard_flex_input(self.tmp)
        config["mode"]["calc_scheme"] = "general"
        config["file"]["output"].update({"green": "green", "chi0q": "chi0q"})
        config["file"]["output"].update(output)
        config["continuation"] = {"temperatures": [4.0, 3.0], "output_dir": "sweep"}
        config["eliashberg"] = dict({"chi0q_mode": "flex", "pairing_type": "singlet"}, **eli)
        return config

    def _refused(self, config, message):
        with mock.patch.object(qlms, "run") as run, _quiet(), \
                self.assertRaisesRegex(ValueError, message):
            tsweep.run(config, base_dir=str(self.tmp))
        run.assert_not_called()
        self.assertFalse((self.tmp / "sweep").exists())

    def test_same_name_twice(self):
        for eli in ({"output_gap": "same.dat", "output_eigenvalue": "./same.dat"},
                    {"output_eigenvalue": "gap.dat"},
                    {"frequency": "dynamic", "output_gap": "gap_dynamic.npz"}):
            with self.subTest(eli=eli):
                self._refused(self._input(**eli), _SAME)

    def test_file_of_the_flex_step(self):
        for eli, output, message in (
                ({"output_gap": "green.npz"}, {}, "would overwrite the green archive"),
                ({"output_eigenvalue": "chiq_s.npz"}, {}, "would overwrite the chiq_s archive"),
                ({"output_gap": "e.dat"}, {"energy": "e.dat"}, "would overwrite the energy file"),
                ({"output_gap": "scf_status.dat"}, {}, "would overwrite the scf_status file"),
                ({"frequency": "dynamic"}, {"green": "gap_dynamic"},
                 r"\[file.output\] green = .* would overwrite this archive")):
            with self.subTest(eli=eli, output=output):
                self._refused(self._input(output, **eli), message)

    def test_flex_only_sweep(self):
        config = self._input({"energy": "chi0q.npz"})
        config["continuation"]["run_eliashberg"] = False
        self._refused(config, "is the same file as")

    def test_files_of_the_whole_sweep(self):
        config = self._input()
        config["continuation"]["summary_file"] = "tsweep_manifest.json"
        self._refused(config, _SAME)
        # one file for all temperatures
        self._refused(self._input(output_gap=str(self.tmp / "gap.dat")), _SAME)
        self._refused(self._input({"energy": str(self.tmp / "e.dat")}), _SAME)
        config = self._input(output_gap="../../lambda_vs_T.dat")
        config["continuation"]["temperatures"] = [4.0]
        self._refused(config, _SAME)

    def test_sigma_without_warm_start(self):
        # the self-energy is written only when it is named or chained
        config = self._input({"sigma": ""}, output_gap="sigma.npz")
        self._refused(config, "would overwrite the sigma archive")
        config = self._input(output_gap="sigma.npz")
        config["file"]["output"].pop("sigma", None)
        config["continuation"]["warm_start"] = False
        with _quiet():
            tsweep.run(config, base_dir=str(self.tmp), dry_run=True)

    def test_names_are_compared_in_the_directory_of_the_rung(self):
        elsewhere = str(self.tmp / "output" / "gap.dat")
        config = self._input(output_eigenvalue=elsewhere)
        config["continuation"]["temperatures"] = [4.0]
        previous = os.getcwd()
        os.chdir(self.tmp)
        try:
            with _quiet():
                tsweep.run(config, base_dir=str(self.tmp), dry_run=True)
        finally:
            os.chdir(previous)

    def _bond_input(self, output=(), pairing="none", layout="npz"):
        config = self._input(output)
        config["mode"]["param"].update(
            flex_hartree_fock=True, longitudinal_bond_channels=True,
            longitudinal_bond_output_full=True,
            longitudinal_bond_output_layout=layout,
            longitudinal_bond_pairing=pairing)
        config["continuation"].update(run_eliashberg=False, seed_gap=False)
        config["eliashberg"].pop("pairing_type", None)
        return config

    def test_bond_files_cannot_replace_shared_files_or_other_temperatures(self):
        cases = [("longitudinal_bond", "none", "npz")]
        cases += [(kind + "_bond_" + channel, channel, "npz")
                  for channel in ("singlet", "triplet")
                  for kind in ("eliashberg", "eigenvalue", "gap")]
        for key, pairing, layout in cases:
            for shared in (False, True):
                with self.subTest(key=key, shared=shared):
                    name = str(self.tmp / "sweep" / "shared.npz")
                    config = self._bond_input({key: name}, pairing, layout)
                    if shared:
                        config["continuation"].update(
                            temperatures=[4.0], summary_file="shared.npz")
                    self._refused(config, _SAME)

    def test_bond_sidecars_and_default_pairing_files(self):
        config = self._bond_input(layout="sidecar")
        config["continuation"].update(
            temperatures=[4.0],
            summary_file="000_T4/output/longitudinal_bond_chi_s_w.npy")
        self._refused(config, _SAME)
        config = self._bond_input(pairing="both")
        config["continuation"].update(
            temperatures=[4.0],
            summary_file="000_T4/output/eigenvalue_bond_triplet.dat")
        self._refused(config, _SAME)
        # A text pairing file can overwrite the manifest itself.
        config = self._bond_input(
            {"gap_bond_singlet": "../../tsweep_manifest.json"}, "singlet")
        self._refused(config, _SAME)

    def test_bond_collision_preserves_an_existing_sweep(self):
        sweep = self.tmp / "sweep"
        sweep.mkdir()
        shared = sweep / "shared.npz"
        shared.write_bytes(b"previous bond output")
        before = (shared.read_bytes(), shared.stat().st_mtime_ns)
        config = self._bond_input({"longitudinal_bond": str(shared)})
        config["continuation"]["summary_file"] = "shared.npz"
        for dry_run in (False, True):
            with self.subTest(dry_run=dry_run), _quiet(), \
                    mock.patch.object(qlms, "run") as run, \
                    self.assertRaisesRegex(ValueError, _SAME):
                tsweep.run(config, base_dir=str(self.tmp), dry_run=dry_run)
            run.assert_not_called()
            self.assertEqual((shared.read_bytes(), shared.stat().st_mtime_ns), before)
            self.assertEqual(list(sweep.iterdir()), [shared])

    def test_distinct_and_inactive_bond_outputs_are_accepted(self):
        for layout in ("npz", "sidecar"):
            config = self._bond_input(pairing="both", layout=layout)
            with self.subTest(layout=layout), _quiet():
                tsweep.run(config, base_dir=str(self.tmp), dry_run=True)
        # The archive and its sidecars do not exist when output_full is false.
        config = self._bond_input({"longitudinal_bond": "../../shared.npz"})
        config["mode"]["param"]["longitudinal_bond_output_full"] = False
        config["continuation"]["summary_file"] = "shared.npz"
        with _quiet():
            tsweep.run(config, base_dir=str(self.tmp), dry_run=True)

    def test_other_names_are_accepted(self):
        for eli, output in (({}, {}), ({"frequency": "dynamic"}, {}),
                            ({}, {"green": "gap_dynamic"}),
                            ({"output_gap": "scf_status.dat"}, {"scf_status": ""})):
            with self.subTest(eli=eli, output=output), _quiet():
                tsweep.run(self._input(output, **eli), base_dir=str(self.tmp), dry_run=True)


if __name__ == "__main__":
    unittest.main()
