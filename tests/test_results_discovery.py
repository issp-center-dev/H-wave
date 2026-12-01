"""Tests of ``hwave.results.discovery``: runs opened without their input
file (:func:`hwave.results.open_output`)."""
import dataclasses
import shutil
import tempfile
import unittest
from pathlib import Path
from types import MappingProxyType
from unittest import mock

import tomli

import hwave.results as results
from hwave.results import (
    AmbiguousRunError, MissingConfigError, MissingOutputError,
    UnsupportedLayoutError, open_output, open_run, read_energy, read_scf_status)
from hwave.results.run import _CONFIG_HINT, OUTPUT_KEYS_ALL, as_run, require_mode
from tests.results_fixtures import assert_deep_frozen, fixture

#: a valid converged UHFk status file (format version 1)
STATUS_ROWS = (
    ("format_version", "1"),
    ("solver", "UHFk"),
    ("converged", "true"),
    ("residual", "8.537948717029953e-16"),
    ("eps", "1e-12"),
    ("iterations", "1"),
    ("iteration_max", "1000"),
    ("residual_definition", "two_frobenius_over_size:uhfk_all_r"),
    ("note", ""),
)

#: a zero-step UHFk status file
ZERO_STEP = dict(converged="false", residual="nan", iterations="0",
                 note="no SCF step performed")


def status_text(**changes):
    return "".join("{} = {}\n".format(key, changes.get(key, value))
                   for key, value in STATUS_ROWS)


#: the readers that need the input file
OTHER_READERS = (
    "read_uhfr_eigen", "read_uhfr_green", "read_uhfr_order_parameters", "read_bands",
    "read_uhfk_green", "read_uhfk_order_parameters", "read_onebodyg", "read_chi0q",
    "read_chiq", "read_spin_charge", "read_flex_green", "read_flex_sigma",
    "read_bond_archive_summary", "read_pairing_eigenvalues", "read_pairing_gap")


class _Case(unittest.TestCase):

    def tmpdir(self):
        path = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, path, ignore_errors=True)
        return path

    def copy(self, src, dest_dir, name=None):
        dest = Path(dest_dir) / (name or Path(src).name)
        shutil.copyfile(src, dest)
        return dest

    def placeholder_run(self):
        """A config-free run over a synthetic status file."""
        tmp = self.tmpdir()
        path = tmp / "scf_status.dat"
        path.write_text(status_text())
        return open_output(path)


class TestConfigFree(_Case):
    """UHFk files (uhfk_u8, uhfk_u8_zero_steps)."""

    @classmethod
    def setUpClass(cls):
        cls.toml = fixture("uhfk_u8").resolve()
        cls.out = cls.toml.parent / "output"
        cls.zero = fixture("uhfk_u8_zero_steps").resolve().parent / "output"

    def test_open_output_energy(self):
        run = open_output(self.out / "energy.dat")
        self.assertEqual(run.config_source, "none")
        self.assertEqual(run.base_dir_source, "output_file")
        self.assertIsNone(run.mode)
        self.assertIsNone(run.input_path)
        self.assertIsNone(run.spin_orbital)
        self.assertIsNone(run.run_record)
        self.assertEqual(dict(run.config), {})
        self.assertEqual(run.root, self.out)
        self.assertEqual(run.output_dir, self.out)
        self.assertEqual(run.outputs["energy"], self.out / "energy.dat")
        self.assertEqual(run.outputs["scf_status"], self.out / "scf_status.dat")
        self.assertEqual(run.meta["kinds"], {"energy": "energy"})
        self.assertEqual(run.meta["producers"], {"energy": ("UHFk",)})
        self.assertEqual(run.meta["probed_dirs"], (self.out,))
        self.assertIn("grouped by directory and content only", run.meta["note"])
        self.assertNotIn("steps_unchecked", run.meta)
        e = read_energy(run)
        ref = read_energy(self.toml)
        self.assertEqual(e.total, ref.total)
        self.assertEqual(e.values, ref.values)
        self.assertEqual(e.solver, "UHFk")
        self.assertEqual(e.meta["missing_keys"], ref.meta["missing_keys"])
        self.assertTrue(e.meta["config_free"])
        self.assertNotIn("steps_unchecked", e.meta)

    def test_open_output_energy_alone(self):
        tmp = self.tmpdir()
        run = open_output(self.copy(self.out / "energy.dat", tmp))
        self.assertTrue(run.meta["steps_unchecked"])
        self.assertNotIn("scf_status", run.outputs)
        e = read_energy(run)
        self.assertTrue(e.meta["steps_unchecked"])
        self.assertEqual(e.total, read_energy(self.toml).total)

    def test_open_output_energy_next_to_zero_step_status(self):
        tmp = self.tmpdir()
        energy = self.copy(self.out / "energy.dat", tmp)
        status = self.copy(self.zero / "scf_status.dat", tmp)
        run = open_output(energy)
        with self.assertRaises(MissingOutputError) as cm:
            read_energy(run)
        self.assertIn(str(status), cm.exception.hint)

    def test_open_output_many_siblings(self):
        tmp = self.tmpdir()
        energy = self.copy(self.out / "energy.dat", tmp)
        self.copy(self.zero / "scf_status.dat", tmp)      # sorts first
        for i in range(1001):
            (tmp / "x{:04d}.txt".format(i)).write_text("a\n")
        run = open_output(energy)
        self.assertNotIn("scf_status", run.outputs)
        self.assertNotIn("scf_status", run.candidates)
        self.assertEqual(run.meta["sibling_probe"], "incomplete")
        self.assertTrue(run.meta["steps_unchecked"])
        problem = ("too many files next to {} to find its status file; the zero-step "
                   "rule was not applied".format(energy.resolve()))
        self.assertIn(problem, run.meta["problems"])
        e = read_energy(run)
        self.assertTrue(e.meta["steps_unchecked"])
        self.assertEqual(run.meta["unattached_status"],
                         ((tmp / "scf_status.dat").resolve(),))
        with self.assertRaises(MissingConfigError) as cm:
            read_scf_status(run)
        self.assertIn("incomplete", str(cm.exception))
        self.assertNotIn("no status file was found", str(cm.exception))

    def test_open_output_two_status_siblings(self):
        tmp = self.tmpdir()
        energy = self.copy(self.out / "energy.dat", tmp)
        a = self.copy(self.out / "scf_status.dat", tmp)
        b = self.copy(self.out / "scf_status.dat", tmp, "old_status.txt")
        run = open_output(energy)
        self.assertNotIn("scf_status", run.outputs)
        self.assertEqual(set(run.candidates["scf_status"]), {a.resolve(), b.resolve()})
        with self.assertRaises(AmbiguousRunError) as cm:
            read_energy(run)
        self.assertIn(str(a.resolve()), str(cm.exception))
        self.assertIn(str(b.resolve()), str(cm.exception))

    def test_open_output_status(self):
        st = read_scf_status(open_output(self.out / "scf_status.dat"))
        ref = read_scf_status(self.toml)
        for name in ("status", "iterations", "residual", "eps"):
            self.assertEqual(getattr(st, name), getattr(ref, name), name)
        self.assertTrue(st.meta["config_unchecked"])

    def test_status_needs_file(self):
        tmp = self.tmpdir()
        run = open_output(self.copy(self.out / "check.dat", tmp))
        self.assertIn("print_check", run.outputs)
        with self.assertRaises(MissingConfigError) as cm:
            read_scf_status(run)
        self.assertIn("input file", str(cm.exception))
        self.assertIn("no status file was found", str(cm.exception))

    def test_output_key_contradicts_content(self):
        with self.assertRaises(UnsupportedLayoutError) as cm:
            open_output(self.out / "eigen.dat.npz", output_key="green")
        self.assertIn("uhfk_eigen", str(cm.exception))
        self.assertIn("green", str(cm.exception))

    def test_open_output_on_toml(self):
        with self.assertRaises(UnsupportedLayoutError) as cm:
            open_output(self.toml)
        self.assertIn("open_run", cm.exception.hint)
        self.assertIn("input file", str(cm.exception))

    def test_existing_runs_unchanged(self):
        run = open_run(self.toml)
        self.assertEqual(run.config_source, "toml")
        self.assertEqual(dict(run.candidates), {})
        with self.assertRaises(MissingConfigError) as cm:
            open_run(self.toml.parent)
        self.assertIn("discover_run", cm.exception.hint)

    def test_frozen(self):
        run = open_output(self.out / "energy.dat")
        assert_deep_frozen(run)
        assert_deep_frozen(read_energy(run))
        assert_deep_frozen(read_scf_status(open_output(self.out / "scf_status.dat")))
        with self.assertRaises(TypeError):
            run.meta["x"] = 1
        with self.assertRaises(TypeError):
            run.candidates["x"] = 1


class TestConfigFreeFlex(_Case):
    """FLEX files (flex_bond, flex_1orb_zero_steps)."""

    @classmethod
    def setUpClass(cls):
        cls.toml = fixture("flex_bond").resolve()
        cls.out = cls.toml.parent / "output"
        cls.zero = fixture("flex_1orb_zero_steps").resolve().parent / "output"

    def test_open_output_flex_energy(self):
        tmp = self.tmpdir()
        e = read_energy(open_output(self.copy(self.out / "energy.dat", tmp)))
        self.assertEqual(e.solver, "FLEX")
        self.assertEqual(e.meta["missing_keys"], ())
        self.assertTrue(e.meta["spin_orbital_unknown"])
        self.assertEqual(e.ncond, read_energy(self.toml).ncond)

    def test_open_output_status(self):
        st = read_scf_status(open_output(self.out / "scf_status.dat"))
        ref = read_scf_status(self.toml)
        for name in ("status", "iterations", "residual", "eps"):
            self.assertEqual(getattr(st, name), getattr(ref, name), name)
        self.assertTrue(st.meta["config_unchecked"])

    def test_flex_zero_step_needs_input(self):
        tmp = self.tmpdir()
        energy = self.copy(self.zero / "energy.dat", tmp)
        status = self.copy(self.zero / "scf_status.dat", tmp)
        with self.assertRaises(MissingOutputError) as cm:
            read_energy(open_output(energy))
        self.assertIn(str(status), cm.exception.hint)
        self.assertIn("input TOML file", cm.exception.hint)

    def test_producer_conflict(self):
        tmp = self.tmpdir()
        energy = self.copy(self.out / "energy.dat", tmp)
        (tmp / "scf_status.dat").write_text(status_text())
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_energy(open_output(energy))
        self.assertIn("files from different runs", str(cm.exception))

    def test_producer_conflict_before_zero_step_rule(self):
        tmp = self.tmpdir()
        energy = self.copy(self.out / "energy.dat", tmp)
        (tmp / "scf_status.dat").write_text(status_text(**ZERO_STEP))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_energy(open_output(energy))
        self.assertIn("files from different runs", str(cm.exception))


class TestConfigFreeUHFr(_Case):
    """UHFr files (uhfr_tutorial)."""

    @classmethod
    def setUpClass(cls):
        cls.toml = fixture("uhfr_tutorial").resolve()
        cls.out = cls.toml.parent / "output"

    def test_open_output_status(self):
        st = read_scf_status(open_output(self.out / "scf_status.dat"))
        ref = read_scf_status(self.toml)
        for name in ("status", "iterations", "residual", "eps"):
            self.assertEqual(getattr(st, name), getattr(ref, name), name)
        self.assertTrue(st.meta["config_unchecked"])

    def test_open_output_energy(self):
        e = read_energy(open_output(self.out / "energy.dat"))
        self.assertEqual(e.solver, "UHFr")
        self.assertEqual(e.total, read_energy(self.toml).total)

    def test_neutral_kind_needs_key(self):
        green = self.out / "green.dat"
        with self.assertRaises(UnsupportedLayoutError) as cm:
            open_output(green)
        self.assertIn("index_value_text", str(cm.exception))
        self.assertIn("output_key=", cm.exception.hint)
        run = open_output(green, output_key="green")
        self.assertEqual(run.outputs["green"], green)
        self.assertTrue(run.meta["key_from_argument"])
        with self.assertRaises(UnsupportedLayoutError):
            open_output(green, output_key="fij")


class TestConfigFreeRefusals(_Case):
    """Synthetic files only."""

    def test_status_config_free_still_checks_format(self):
        cases = (
            ("solver", status_text(solver="RPA")),
            ("residual_definition",
             status_text(residual_definition="relative_frobenius:flex_sigma")),
            ("converged", status_text(converged="true", residual="nan", iterations="0",
                                      note="no SCF step performed")),
        )
        for key, text in cases:
            with self.subTest(key=key):
                run = self.placeholder_run()
                # the content at read time decides
                run.outputs["scf_status"].write_text(text)
                with self.assertRaises(UnsupportedLayoutError) as cm:
                    read_scf_status(run)
                self.assertIn(repr(key), str(cm.exception))

    def test_every_other_reader_refuses(self):
        readers = sorted(name for name in results.__all__ if name.startswith("read_"))
        expected = sorted(set(readers) - {"read_energy", "read_scf_status",
                                          "read_run_record", "read_provenance"})
        self.assertEqual(sorted(OTHER_READERS), expected)
        run = self.placeholder_run()
        for name in OTHER_READERS:
            with self.subTest(reader=name):
                with self.assertRaises(MissingConfigError) as cm:
                    getattr(results, name)(run)
                self.assertEqual(cm.exception.hint, _CONFIG_HINT)
                self.assertIn(str(run.root), str(cm.exception))

    def test_param_and_eliashberg_refuse(self):
        run = self.placeholder_run()
        for call in (lambda: run.param("T"), lambda: run.eliashberg("frequency")):
            with self.assertRaises(MissingConfigError) as cm:
                call()
            self.assertEqual(cm.exception.hint, _CONFIG_HINT)
            self.assertIn("comes from the input file", str(cm.exception))

    def test_require_mode_none(self):
        run = self.placeholder_run()
        with self.assertRaises(MissingConfigError) as cm:
            require_mode(run, ("UHFk",))
        self.assertEqual(cm.exception.hint, _CONFIG_HINT)

    def test_message_names_root(self):
        run = self.placeholder_run()
        for call in (lambda: as_run(run), lambda: run.param("T"),
                     lambda: require_mode(run, ("UHFk",)),
                     lambda: results.read_chiq(run)):
            with self.assertRaises(MissingConfigError) as cm:
                call()
            self.assertIn(str(run.root), str(cm.exception))
            self.assertNotIn("Run(", str(cm.exception))
        self.assertIs(as_run(run, config_free=True), run)

    def test_output_key_not_accepted(self):
        run_path = self.placeholder_run().outputs["scf_status"]
        for key in ("path_to_output", "export_hamiltonian", "nonsense"):
            with self.subTest(key=key):
                with self.assertRaises(ValueError) as cm:
                    open_output(run_path, output_key=key)
                self.assertIn("energy", str(cm.exception))
        self.assertNotIn("path_to_output", OUTPUT_KEYS_ALL)
        self.assertNotIn("export_hamiltonian", OUTPUT_KEYS_ALL)
        for key in ("print_check", "eigen:sz-free", "eigen:spin-up", "eigen:spin-down",
                    "eliashberg:eigenvalue", "eliashberg:gap", "eliashberg:gap_npz",
                    "eliashberg:gap_dynamic", "onebodyg", "longitudinal_bond"):
            self.assertIn(key, OUTPUT_KEYS_ALL)

    def test_open_output_missing_and_directory(self):
        tmp = self.tmpdir()
        with self.assertRaises(MissingOutputError):
            open_output(tmp / "nothing.dat")
        with self.assertRaises(MissingConfigError) as cm:
            open_output(tmp)
        self.assertIn("is a directory", str(cm.exception))
        self.assertIn("discover_run", cm.exception.hint)

    def test_open_output_large_text_not_parsed_as_toml(self):
        tmp = self.tmpdir()
        path = tmp / "big.toml"
        line = "# " + "x" * 98 + "\n"
        path.write_text('[mode]\nmode = "UHFk"\n' + line * (2 * 1024 * 1024 // len(line)))
        self.assertGreater(path.stat().st_size, 1024 * 1024)

        def refused(*args, **kwargs):
            raise AssertionError("a large file was parsed as TOML")

        with mock.patch.object(tomli, "load", refused), \
                mock.patch.object(tomli, "loads", refused):
            with self.assertRaises(UnsupportedLayoutError) as cm:
                open_output(path)
        self.assertIn("text_unknown", str(cm.exception))

    def test_small_toml_other_case_not_an_input(self):
        tmp = self.tmpdir()
        path = tmp / "x.toml"
        path.write_text('[Mode]\nmode = "UHFk"\n')
        with self.assertRaises(UnsupportedLayoutError) as cm:
            open_output(path)
        self.assertIn("text_unknown", str(cm.exception))

    def test_run_path_ambiguous(self):
        run = self.placeholder_run()
        a, b = run.root / "a.dat", run.root / "b.dat"
        amb = dataclasses.replace(run, candidates=MappingProxyType({"energy": (a, b)}))
        with self.assertRaises(AmbiguousRunError) as cm:
            amb.path("energy")
        self.assertIn(str(a), str(cm.exception))
        self.assertIn(str(b), str(cm.exception))
        self.assertIn("pass the input TOML file", cm.exception.hint)
        self.assertIn("open_output", cm.exception.hint)
        amb = dataclasses.replace(run, candidates=MappingProxyType({"green": (a, b)}))
        with self.assertRaises(AmbiguousRunError) as cm:
            amb.path("green")
        self.assertNotIn("open_output", cm.exception.hint)

    def test_status_opened_directly_has_no_energy(self):
        run = self.placeholder_run()
        self.assertEqual(set(run.outputs), {"scf_status"})
        self.assertNotIn("steps_unchecked", run.meta)
        with self.assertRaises(MissingOutputError) as cm:
            read_energy(run)
        self.assertIn(str(run.root), str(cm.exception))

    def test_zero_step_status_alone_reads(self):
        tmp = self.tmpdir()
        path = tmp / "s.txt"
        path.write_text(status_text(**ZERO_STEP))
        st = read_scf_status(open_output(path))
        self.assertEqual(st.iterations, 0)
        self.assertEqual(st.status, "not_converged")


if __name__ == "__main__":
    unittest.main()
