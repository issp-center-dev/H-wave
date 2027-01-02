"""Tests of ``hwave.results.discovery``: runs opened without their input
file (:func:`hwave.results.open_output`), and the runs of a directory
(:func:`hwave.results.discover_run`, :func:`hwave.results.find_runs`)."""
import dataclasses
import os
import shutil
import tempfile
import unittest
from pathlib import Path
from types import MappingProxyType
from unittest import mock

import numpy as np
import tomli

import hwave.results as results
from hwave.results import (
    AmbiguousRunError, MissingConfigError, MissingOutputError,
    UnsupportedLayoutError, discover_run, find_runs, open_output, open_run,
    read_energy, read_scf_status)
from hwave.results.run import _CONFIG_HINT, OUTPUT_KEYS_ALL, as_run, require_mode
from tests.results_fixtures import assert_deep_frozen, copy_fixture, fixture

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
        # the same meta shape as discover_run: {str(path): kind}, a flat tuple
        self.assertEqual(run.meta["kinds"], {str(self.out / "energy.dat"): "energy",
                                             str(self.out / "scf_status.dat"):
                                             "scf_status"})
        self.assertEqual(run.meta["producers"], ("UHFk",))
        self.assertNotIn("producer_conflict", run.meta)
        self.assertEqual(run.meta["searched_dirs"], (self.out,))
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
        self.assertEqual(run.meta["sibling_search"], "incomplete")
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
        # the message does not decide what the hint says cannot be decided
        self.assertNotIn("writes no output other than", cm.exception.message)
        self.assertIn("cannot be read without the input file", cm.exception.message)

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

    def test_small_toml_without_mode_not_an_input(self):
        tmp = self.tmpdir()
        path = tmp / "x.toml"
        path.write_text('[model]\nmode = "UHFk"\n')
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


# ================================================================ discovery

#: a FLEX energy file (no Energy_* key)
FLEX_ENERGY = "NCond = 1.0\nSz = 0.0\nChemicalPotential = 0.25\n"

#: the TOML failures of a candidate: content -> text of the message
BROKEN_TOML = ((b"[mode\n", "not valid TOML"),
               (b"[mode]\nmode = '\xff'\n", "not valid TOML"))


def _real(path):
    return Path(path).resolve()


class _TreeCase(_Case):

    def real_tmpdir(self):
        return self.tmpdir().resolve()

    def skip_if_root(self):
        if hasattr(os, "geteuid") and os.geteuid() == 0:
            self.skipTest("permission bits do not apply to root")

    def lock(self, path, restore):
        """Remove every permission of ``path`` until the test ends."""
        self.skip_if_root()
        os.chmod(path, 0)
        self.addCleanup(os.chmod, path, restore)

    def copy_run(self, name):
        toml = copy_fixture(name)
        self.addCleanup(shutil.rmtree, toml.parent.parent, ignore_errors=True)
        return toml.resolve()


class TestDiscovery(_TreeCase):
    """discover_run on uhfk_u8 and uhfk_u8_zero_steps trees."""

    @classmethod
    def setUpClass(cls):
        cls.toml = fixture("uhfk_u8").resolve()
        cls.zero = fixture("uhfk_u8_zero_steps").resolve()

    def test_single_input_opens_it(self):
        ref = open_run(self.toml)
        for arg in (self.toml.parent, str(self.toml.parent)):
            run = discover_run(arg)
            self.assertEqual(run.config_source, "toml")
            self.assertEqual(run.input_path, ref.input_path)
            self.assertEqual(dict(run.outputs), dict(ref.outputs))
            self.assertEqual(run.root, ref.root)
            self.assertEqual(run.mode, "UHFk")

    def test_directory_symlink_resolved(self):
        link = self.real_tmpdir() / "link"
        os.symlink(self.toml.parent, link)
        run = discover_run(link)
        self.assertEqual(run.input_path, self.toml)

    def test_input_file_outside_refused(self):
        toml = self.copy_run("uhfk_u8")
        d = toml.parent
        other = self.copy(toml, d.parent, "x.toml")
        os.symlink(other, d / "outside.toml")
        for arg in ("../x.toml", str(other), "sub/../../x.toml", "."):
            with self.assertRaises(ValueError) as cm:
                discover_run(d, input_file=arg)
            self.assertIn("input_file must name a file in {}".format(d), str(cm.exception))
            self.assertIn("open other inputs with open_run", str(cm.exception))
        # a symlink in the directory is read through its link, wherever it
        # points, as discover_run does without input_file
        run = discover_run(d, input_file="outside.toml")
        self.assertEqual(run.mode, "UHFk")
        for arg in ("input.toml", str(toml), Path("input.toml")):
            self.assertEqual(discover_run(d, input_file=arg).input_path, toml)

    def test_input_file_through_symlinked_directory(self):
        toml = self.copy_run("uhfk_u8")
        d = toml.parent
        link = self.real_tmpdir() / "linked"
        os.symlink(d, link)
        # an absolute path spelled through the link, and through the target
        for arg in (str(link / "input.toml"), str(d / "input.toml"), "input.toml"):
            self.assertEqual(discover_run(link, input_file=arg).mode, "UHFk", arg)
        self.assertEqual(discover_run(d, input_file=str(link / "input.toml")).mode,
                         "UHFk")
        # a file truly outside is still refused, by either spelling
        other = self.copy(toml, d.parent, "x.toml")
        for arg in (str(other), str(link / ".." / "x.toml"), "../x.toml"):
            with self.assertRaises(ValueError, msg=arg):
                discover_run(link, input_file=arg)

    def test_input_file_skips_other_tomls(self):
        toml = self.copy_run("uhfk_u8")
        (toml.parent / "broken.toml").write_bytes(b"[mode\n")
        self.copy(toml, toml.parent, "second.toml")
        run = discover_run(toml.parent, input_file="input.toml")
        self.assertEqual(run.input_path, toml)

    def test_non_hwave_toml_ignored(self):
        toml = self.copy_run("uhfk_u8")
        (toml.parent / "pyproject.toml").write_text("[tool.x]\na = 1\n")
        run = discover_run(toml.parent)
        self.assertEqual(run.input_path, toml)

    def test_mode_table(self):
        """``[mode]`` in any case makes a TOML file an input."""
        d = self.real_tmpdir()
        path = d / "a.toml"
        path.write_text("[model]\nmode = \"UHFk\"\n")
        with self.assertRaises(MissingConfigError) as cm:
            discover_run(d)
        text = str(cm.exception)
        self.assertIn("no H-wave input and no recognised output in {}".format(d), text)
        self.assertIn(str(path), text)
        self.assertIn("not an input: no [mode] table", text)
        path.write_text("[Mode]\nmode = \"UHFk\"\n")
        self.assertEqual(discover_run(d).input_path, path)

    def test_unreadable_toml_refused(self):
        toml = self.copy_run("uhfk_u8")
        broken = toml.parent / "broken.toml"
        for content, text in BROKEN_TOML:
            broken.write_bytes(content)
            with self.assertRaises(UnsupportedLayoutError) as cm:
                discover_run(toml.parent)
            self.assertIn(str(broken), str(cm.exception))
            self.assertIn(text, str(cm.exception))
            self.assertEqual(cm.exception.path, broken)
            self.assertEqual(cm.exception.hint,
                             "fix it, or pass input_file= to choose the input")
            self.assertEqual(discover_run(toml.parent, input_file="input.toml").input_path,
                             toml)
            with self.assertLogs("hwave.results", "WARNING") as logs:
                self.assertEqual(find_runs(toml.parent), (toml,))
            self.assertEqual(len(logs.records), 1)
            self.assertIn(str(broken), logs.output[0])

    def test_unreadable_toml_permission(self):
        toml = self.copy_run("uhfk_u8")
        locked = self.copy(toml, toml.parent, "locked.toml")
        self.lock(locked, 0o600)
        with self.assertRaises(UnsupportedLayoutError) as cm:
            discover_run(toml.parent)
        self.assertIn(str(locked), str(cm.exception))
        self.assertIn("cannot be read (PermissionError: ", str(cm.exception))
        self.assertEqual(discover_run(toml.parent, input_file="input.toml").input_path, toml)
        with self.assertLogs("hwave.results", "WARNING") as logs:
            self.assertEqual(find_runs(toml.parent), (toml,))
        self.assertIn(str(locked), logs.output[0])

    def test_read_toml_candidate_failures(self):
        from hwave.results.discovery import _read_toml_candidate
        d = self.real_tmpdir()
        raw, why = _read_toml_candidate(d / "gone.toml")
        self.assertIsNone(raw)
        self.assertTrue(why.startswith("cannot be read (FileNotFoundError: "), why)
        (d / "dir.toml").mkdir()
        raw, why = _read_toml_candidate(d / "dir.toml")
        self.assertIsNone(raw)
        self.assertTrue(why.startswith("cannot be read ("), why)
        with mock.patch("hwave.results.discovery.open", create=True,
                        side_effect=OSError(5, "Input/output error")):
            raw, why = _read_toml_candidate(self.toml)
        self.assertEqual(why, "cannot be read (OSError: [Errno 5] Input/output error)")
        raw, why = _read_toml_candidate(self.toml)
        self.assertIsNone(why)
        self.assertIn("mode", raw)

    def test_vanished_toml_refused(self):
        toml = self.copy_run("uhfk_u8")
        gone = self.copy(toml, toml.parent, "gone.toml")
        from hwave.results import discovery
        real = discovery._read_toml_candidate

        def vanish(path):
            if path.name == "gone.toml":
                os.unlink(path)
            return real(path)
        with mock.patch.object(discovery, "_read_toml_candidate", side_effect=vanish):
            with self.assertRaises(UnsupportedLayoutError) as cm:
                discover_run(toml.parent)
        self.assertIn(str(gone), str(cm.exception))
        self.assertIn("cannot be read (FileNotFoundError: ", str(cm.exception))

    def test_without_toml_maps_by_content(self):
        toml = self.copy_run("uhfk_u8")
        ref = open_run(toml)
        keys = set(ref.outputs)
        self.assertEqual(keys, {"eigen", "green", "energy", "scf_status", "print_check"})
        toml.unlink()
        d = toml.parent
        inputs = tuple(sorted((p for p in d.iterdir() if p.is_file()), key=str))
        run = discover_run(d)
        self.assertEqual(set(run.outputs), keys)
        for key in keys:
            self.assertEqual(run.outputs[key], ref.outputs[key], key)
            self.assertEqual(run.candidates[key], (ref.outputs[key],), key)
        self.assertEqual(run.config_source, "none")
        self.assertEqual(run.base_dir_source, "discovery")
        self.assertIsNone(run.mode)
        self.assertIsNone(run.input_path)
        self.assertEqual(run.root, d)
        self.assertEqual(run.output_dir, d / "output")
        self.assertEqual(run.meta["searched_dirs"], (d, d / "output"))
        self.assertEqual(run.meta["unmapped"], inputs)
        self.assertEqual(run.meta["ignored_toml"], {})
        self.assertEqual(run.meta["kinds"][str(d / "output" / "energy.dat")], "energy")
        self.assertEqual(set(run.meta["kinds"]),
                         {str(p) for p in inputs + tuple(run.outputs.values())})
        self.assertIn("UHFk", run.meta["producers"])
        self.assertNotIn("producer_conflict", run.meta)
        self.assertNotIn("steps_unchecked", run.meta)
        self.assertIn("grouped by directory and content only", run.meta["note"])
        e = read_energy(run)
        self.assertEqual(e.total, read_energy(self.toml).total)
        self.assertTrue(e.meta["config_free"])
        self.assertNotIn("steps_unchecked", e.meta)
        st = read_scf_status(run)
        self.assertEqual(st.status, read_scf_status(self.toml).status)

    def test_without_toml_two_candidates(self):
        toml = self.copy_run("uhfk_u8")
        toml.unlink()
        out = toml.parent / "output"
        old = self.copy(out / "energy.dat", out, "energy_old.dat")
        run = discover_run(toml.parent)
        self.assertNotIn("energy", run.outputs)
        self.assertEqual(run.candidates["energy"], (out / "energy.dat", old))
        self.assertIn("scf_status", run.outputs)
        with self.assertRaises(AmbiguousRunError):
            read_energy(run)

    def test_without_toml_outputs_in_root_and_output_dir(self):
        toml = self.copy_run("uhfk_u8")
        toml.unlink()
        d = toml.parent
        os.replace(d / "output" / "energy.dat", d / "energy.dat")
        run = discover_run(d)
        self.assertEqual(run.meta["searched_dirs"], (d, d / "output"))
        self.assertEqual(run.outputs["energy"], d / "energy.dat")
        self.assertEqual(run.outputs["scf_status"], d / "output" / "scf_status.dat")
        self.assertEqual(run.output_dir, d / "output")
        # a tie keeps the directory itself
        t = self.real_tmpdir()
        (t / "output").mkdir()
        (t / "scf_status.dat").write_text(status_text())
        (t / "output" / "energy.dat").write_text("Energy_Total = 1.0\nNCond = 1.0\nSz = 0.0\n")
        run = discover_run(t)
        self.assertEqual(run.output_dir, t)
        self.assertEqual(set(run.outputs), {"energy", "scf_status"})
        # no output directory: only the directory itself is searched
        u = self.real_tmpdir()
        (u / "scf_status.dat").write_text(status_text())
        self.assertEqual(discover_run(u).meta["searched_dirs"], (u,))

    def test_no_status_file_steps_unchecked(self):
        t = self.real_tmpdir()
        self.copy(self.toml.parent / "output" / "energy.dat", t)
        run = discover_run(t)
        self.assertTrue(run.meta["steps_unchecked"])
        self.assertTrue(read_energy(run).meta["steps_unchecked"])

    def test_producer_conflict_recorded(self):
        t = self.real_tmpdir()
        (t / "output").mkdir()
        (t / "scf_status.dat").write_text(status_text())
        (t / "output" / "energy.dat").write_text(FLEX_ENERGY)
        run = discover_run(t)
        self.assertEqual(run.meta["producer_conflict"], ("UHFk", "FLEX"))
        self.assertEqual(run.meta["producers"], ("UHFk", "FLEX"))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_energy(run)
        self.assertIn("files from different runs", str(cm.exception))

    def test_base_dir_without_toml_refused(self):
        t = self.real_tmpdir()
        (t / "scf_status.dat").write_text(status_text())
        with self.assertRaises(MissingConfigError) as cm:
            discover_run(t, base_dir=t)
        self.assertIn("base_dir= locates the paths of an input file; this directory "
                      "has none", str(cm.exception))
        self.assertEqual(discover_run(self.toml.parent, base_dir=self.toml.parent).root,
                         self.toml.parent)

    def test_config_free_zero_step_rule(self):
        toml = self.copy_run("uhfk_u8_zero_steps")
        out = toml.parent / "output"
        self.copy(self.toml.parent / "output" / "energy.dat", out)
        toml.unlink()
        run = discover_run(toml.parent)
        self.assertIn("energy", run.outputs)
        with self.assertRaises(MissingOutputError) as cm:
            read_energy(run)
        self.assertIn(str(out / "scf_status.dat"), cm.exception.hint)

    def test_discover_run_on_file(self):
        with self.assertRaises(MissingConfigError) as cm:
            discover_run(self.toml)
        self.assertIn(str(self.toml), str(cm.exception))
        self.assertIn("open_run", cm.exception.hint)
        with self.assertRaises(MissingConfigError) as cm:
            discover_run(self.toml.parent / "output" / "energy.dat")
        self.assertIn("open_output", cm.exception.hint)
        self.assertNotIn("open_run", cm.exception.hint)
        with self.assertRaises(MissingConfigError):
            discover_run(self.toml.parent / "nothing")

    def test_large_toml(self):
        from hwave.results.discovery import _TOML_LIMIT
        toml = self.copy_run("uhfk_u8")
        big = toml.parent / "big.toml"
        big.write_text("[mode]\nmode = \"UHFk\"\n# " + "x" * _TOML_LIMIT + "\n")
        with self.assertRaises(UnsupportedLayoutError) as cm:
            discover_run(toml.parent)
        self.assertIn("{}: larger than 1 MiB (".format(big), str(cm.exception))
        self.assertEqual(cm.exception.hint,
                         "fix it, or pass input_file= to choose the input")
        self.assertEqual(discover_run(toml.parent, input_file="input.toml").input_path,
                         toml)
        with self.assertLogs("hwave.results", "WARNING") as logs:
            self.assertEqual(find_runs(toml.parent), (toml,))
        self.assertEqual(len(logs.records), 1)
        self.assertIn(str(big), logs.output[0])
        self.assertIn("larger than 1 MiB", logs.output[0])

    def test_output_link_to_directory_itself(self):
        t = self.real_tmpdir()
        (t / "scf_status.dat").write_text(status_text())
        os.symlink(".", t / "output")
        run = discover_run(t)
        self.assertEqual(run.meta["searched_dirs"], (t,))
        self.assertEqual(run.outputs["scf_status"], t / "scf_status.dat")

    def test_broken_symlink_directory(self):
        t = self.real_tmpdir()
        os.symlink(t / "gone", t / "link")
        for call in (discover_run, find_runs):
            with self.assertRaises(MissingConfigError) as cm:
                call(t / "link")
            self.assertIn("is a broken symlink", str(cm.exception))
            self.assertNotIn("open_output", cm.exception.hint)

    def test_unlistable_directory(self):
        t = self.real_tmpdir()
        (t / "scf_status.dat").write_text(status_text())
        (t / "output").mkdir()
        self.lock(t / "output", 0o700)
        with self.assertRaises(MissingConfigError) as cm:
            discover_run(t)
        self.assertIn("cannot list {} (PermissionError: ".format(t / "output"),
                      str(cm.exception))
        with self.assertRaises(MissingConfigError) as cm:
            discover_run(t / "output")
        self.assertIn("PermissionError", str(cm.exception))

    def test_output_dir_symlink_searched(self):
        toml = self.copy_run("uhfk_u8")
        toml.unlink()
        d = toml.parent
        scratch = self.real_tmpdir() / "scratch"
        shutil.move(str(d / "output"), str(scratch))
        os.symlink(scratch, d / "output")
        other = self.real_tmpdir()
        self.copy(scratch / "energy.dat", other)
        os.symlink(other, d / "more")           # not searched
        run = discover_run(d)
        self.assertEqual(run.meta["searched_dirs"], (d, d / "output"))
        self.assertEqual(run.outputs["energy"], d / "output" / "energy.dat")
        self.assertEqual(run.candidates["energy"], (d / "output" / "energy.dat",))
        self.assertEqual(run.output_dir, d / "output")
        self.assertEqual(read_energy(run).total, read_energy(self.toml).total)

    def test_frozen(self):
        toml = self.copy_run("uhfk_u8")
        toml.unlink()
        run = discover_run(toml.parent)
        assert_deep_frozen(run)
        for name in ("kinds", "ignored_toml"):
            with self.assertRaises(TypeError):
                run.meta[name]["x"] = 1
        with self.assertRaises(TypeError):
            run.meta["x"] = 1
        with self.assertRaises(TypeError):
            run.outputs["x"] = 1
        with self.assertRaises(TypeError):
            run.candidates["x"] = 1
        with self.assertRaises(dataclasses.FrozenInstanceError):
            run.root = None


class TestDiscoveryTwoInputs(_TreeCase):
    """discover_run on the sc_static tree (two inputs)."""

    @classmethod
    def setUpClass(cls):
        cls.toml = fixture("sc_static").resolve()

    def test_two_inputs_ambiguous(self):
        d = self.toml.parent
        first, second = d / "input.toml", d / "input_triplet.toml"
        with self.assertRaises(AmbiguousRunError) as cm:
            discover_run(d)
        text = str(cm.exception)
        self.assertIn(str(first), text)
        self.assertIn(str(second), text)
        self.assertLess(text.index(str(first)), text.index(str(second)))
        self.assertEqual(cm.exception.hint, "pass input_file=<one of them>")
        run = discover_run(d, input_file="input_triplet.toml")
        self.assertEqual(run.input_path, second)
        self.assertEqual(run.input_path, open_run(second).input_path)

    def test_gap_text_not_mapped(self):
        t = self.real_tmpdir()
        gap = self.copy(self.toml.parent / "output" / "gap.dat", t)
        (t / "scf_status.dat").write_text(status_text())
        run = discover_run(t)
        self.assertIn(gap, run.meta["unmapped"])
        self.assertEqual(run.meta["kinds"][str(gap)], "gap_text")
        self.assertNotIn("eliashberg:gap", run.candidates)
        with self.assertRaises(UnsupportedLayoutError):
            open_output(gap)
        run = open_output(gap, output_key="eliashberg:gap")
        self.assertEqual(run.outputs["eliashberg:gap"], gap)


class TestFindRuns(_TreeCase):
    """find_runs on trees of uhfk_u8 and rpa_1orb_reduced copies."""

    @classmethod
    def setUpClass(cls):
        cls.uhfk = fixture("uhfk_u8").resolve()
        cls.rpa = fixture("rpa_1orb_reduced").resolve()

    def tree(self):
        t = self.real_tmpdir()
        shutil.copytree(self.uhfk.parent, t / "a" / "uhfk")
        shutil.copytree(self.rpa.parent, t / "b" / "rpa")
        (t / "pyproject.toml").write_text("[tool.x]\na = 1\n")
        return t, (t / "a" / "uhfk" / "input.toml", t / "b" / "rpa" / "input.toml")

    def test_find_runs(self):
        t, expected = self.tree()
        self.assertEqual(find_runs(t), expected)
        self.assertEqual(find_runs(str(t)), expected)
        self.assertEqual(find_runs(t, recursive=False), ())
        self.assertEqual(find_runs(t / "a" / "uhfk", recursive=False), expected[:1])
        with self.assertRaises(MissingConfigError):
            find_runs(expected[0])
        with self.assertRaises(MissingConfigError):
            find_runs(t / "nothing")
        link = self.real_tmpdir() / "link"
        os.symlink(t, link)
        self.assertEqual(find_runs(link), expected)

    def test_find_runs_symlink_loop(self):
        t, expected = self.tree()
        os.symlink(t, t / "loop")
        os.symlink(t / "a", t / "b" / "rpa" / "back")
        external = self.real_tmpdir()
        shutil.copytree(self.uhfk.parent, external / "run")
        os.symlink(external, t / "ext")              # never entered
        self.assertEqual(find_runs(t), expected)

    def test_find_runs_unreadable_subdir(self):
        t, expected = self.tree()
        locked = t / "c"
        shutil.copytree(self.uhfk.parent, locked)
        self.lock(locked, 0o700)
        with self.assertLogs("hwave.results", "WARNING") as logs:
            self.assertEqual(find_runs(t), expected)
        self.assertEqual(len(logs.records), 1)
        self.assertIn(str(locked), logs.output[0])
        with self.assertRaises(MissingConfigError) as cm:
            find_runs(locked)
        self.assertIn("PermissionError", str(cm.exception))

    def test_symlinked_toml(self):
        t, expected = self.tree()
        os.symlink(expected[0], t / "b" / "link.toml")
        os.symlink(expected[0], t / "a" / "0.toml")       # sorts before the file
        self.assertEqual(find_runs(t), expected)
        self.assertEqual(find_runs(t / "b", recursive=False), (t / "b" / "link.toml",))
        self.assertEqual(find_runs(t / "a"), (t / "a" / "uhfk" / "input.toml",))
        # two links to a file outside: the first in order
        os.symlink(expected[1], t / "a" / "z.toml")
        os.symlink(expected[1], t / "a" / "y.toml")
        self.assertEqual(find_runs(t / "a", recursive=False),
                         (t / "a" / "0.toml", t / "a" / "y.toml"))



class TestUHFrBlocksNotFromNames(_TreeCase):
    """The UHFr eigen and fij files: the block prefix of the file name never
    gives the output key (uhfr_tutorial)."""

    def setUp(self):
        self.toml = self.copy_run("uhfr_tutorial")
        self.out = self.toml.parent / "output"

    def test_open_output_eigen_needs_key(self):
        path = self.out / "spin-up_eigen.npz"
        with self.assertRaises(UnsupportedLayoutError) as cm:
            open_output(path)
        self.assertIn("uhfr_eigen", str(cm.exception))
        for key in ("eigen:spin-down", "eigen:spin-up", "eigen:sz-free"):
            self.assertIn(key, cm.exception.hint)
        # the explicit key is taken, whatever the file name says
        run = open_output(path, output_key="eigen:spin-down")
        self.assertEqual(run.outputs["eigen:spin-down"], path)
        self.assertTrue(run.meta["key_from_argument"])
        with self.assertRaises(UnsupportedLayoutError):
            open_output(path, output_key="eigen")
        with self.assertRaises(UnsupportedLayoutError):
            open_output(path, output_key="green")

    def test_open_output_fij_needs_key(self):
        path = self.out / "Sz0_fij.dat"
        path.write_text(" 0 0 0.5 0.0\n 0 1 0.5 0.0\n")
        with self.assertRaises(UnsupportedLayoutError) as cm:
            open_output(path)
        self.assertIn("output_key= (fij)", cm.exception.hint)
        self.assertEqual(open_output(path, output_key="fij").outputs["fij"], path)

    def test_discover_run_leaves_blocks_unmapped(self):
        self.toml.unlink()
        run = discover_run(self.toml.parent)
        for name in ("spin-up_eigen.npz", "spin-down_eigen.npz"):
            self.assertIn(self.out / name, run.meta["unmapped"])
            self.assertEqual(run.meta["kinds"][str(self.out / name)], "uhfr_eigen")
        self.assertFalse([k for k in run.candidates if k.startswith("eigen")])
        self.assertEqual(sorted(run.outputs), ["energy", "scf_status"])

    def test_configured_blocks_stay_authoritative(self):
        run = open_run(self.toml)
        self.assertEqual(run.outputs["eigen:spin-up"], self.out / "spin-up_eigen.npz")
        # a file under another name is still the configured block
        os.replace(self.out / "spin-up_eigen.npz", self.out / "sz-free_eigen.npz")
        os.symlink(self.out / "sz-free_eigen.npz", self.out / "spin-up_eigen.npz")
        self.assertEqual(open_run(self.toml).outputs["eigen:spin-up"],
                         self.out / "spin-up_eigen.npz")


class TestOpenOutputPaths(_TreeCase):

    def setUp(self):
        self.toml = self.copy_run("uhfk_u8")
        self.out = self.toml.parent / "output"

    def test_symlinked_output_keeps_its_name(self):
        elsewhere = self.real_tmpdir()
        target = elsewhere / "energy.dat"
        os.replace(self.out / "energy.dat", target)
        os.symlink(target, self.out / "energy.dat")
        run = open_output(self.out / "energy.dat")
        self.assertEqual(run.outputs["energy"], self.out / "energy.dat")
        self.assertEqual(run.outputs["scf_status"], self.out / "scf_status.dat")
        self.assertEqual(run.output_dir, self.out)
        self.assertIn(str(self.out / "energy.dat"), run.meta["kinds"])
        # as discover_run names it
        self.toml.unlink()
        self.assertEqual(discover_run(self.toml.parent).outputs["energy"],
                         self.out / "energy.dat")

    def test_symlinked_status_sibling_keeps_its_name(self):
        elsewhere = self.real_tmpdir()
        os.replace(self.out / "scf_status.dat", elsewhere / "status.dat")
        os.symlink(elsewhere / "status.dat", self.out / "scf_status.dat")
        run = open_output(self.out / "energy.dat")
        self.assertEqual(run.outputs["scf_status"], self.out / "scf_status.dat")

    def test_unlistable_directory(self):
        energy = self.out / "energy.dat"
        with mock.patch("hwave.results.discovery.os.scandir",
                        side_effect=PermissionError(13, "Permission denied")):
            run = open_output(energy)
        self.assertEqual(run.meta["sibling_search"], "unlisted")
        self.assertTrue(run.meta["steps_unchecked"])
        self.assertNotIn("scf_status", run.candidates)
        self.assertEqual(len(run.meta["problems"]), 1)
        self.assertIn("cannot list", run.meta["problems"][0])
        self.assertIn("PermissionError", run.meta["problems"][0])
        self.assertTrue(read_energy(run).meta["steps_unchecked"])
        with self.assertRaises(MissingConfigError) as cm:
            read_scf_status(run)
        self.assertIn("cannot be listed", str(cm.exception))
        self.assertIn("open_output", cm.exception.hint)

    def test_unlistable_directory_permissions(self):
        self.lock(self.out, 0o700)
        os.chmod(self.out, 0o100)                       # traversable, not listable
        run = open_output(self.out / "energy.dat")
        self.assertEqual(run.meta["sibling_search"], "unlisted")

    def test_ambiguous_content_with_key(self):
        path = self.out / "mixed.npz"
        np.savez(path, chiq=np.zeros(2), chi0q=np.zeros(2))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            open_output(path, output_key="chiq")
        self.assertIn("ambiguous: chi0q, chiq", str(cm.exception))

    def test_energy_solver_from_status(self):
        t = self.real_tmpdir()
        energy = t / "energy.dat"
        energy.write_text("Energy_band = 1.0\nNCond = 2.0\nSz = 0.0\n")
        (t / "scf_status.dat").write_text(status_text())
        e = read_energy(open_output(energy))
        self.assertEqual(e.solver, "UHFk")
        self.assertTrue(e.meta["solver_from_status"])
        # FLEX writes no Energy_* key
        (t / "scf_status.dat").write_text(status_text(
            solver="FLEX", residual_definition="relative_frobenius:flex_sigma"))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_energy(open_output(energy))
        self.assertIn("files from different runs", str(cm.exception))
        # without a status file nothing settles it
        (t / "scf_status.dat").unlink()
        e = read_energy(open_output(energy))
        self.assertIsNone(e.solver)
        self.assertTrue(e.meta["missing_keys_unchecked"])

    def test_energy_reader_hint(self):
        t = self.real_tmpdir()
        status = t / "scf_status.dat"
        status.write_text(status_text())
        run = open_output(status)
        run = dataclasses.replace(run, outputs=MappingProxyType(
            {**run.outputs, "energy": status}))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_energy(run)
        self.assertIn("is not an energy file", str(cm.exception))
        self.assertIsNotNone(cm.exception.hint)

    def test_two_status_files_hint(self):
        self.copy(self.out / "scf_status.dat", self.out, "old_status.txt")
        run = open_output(self.out / "energy.dat")
        with self.assertRaises(AmbiguousRunError) as cm:
            read_energy(run)
        self.assertIn("status files", str(cm.exception))
        self.assertIn("input TOML file", cm.exception.hint)
        self.assertNotIn("open one file with open_output", cm.exception.hint)


class TestInputRecognition(_TreeCase):

    def test_mode_table_after_the_head(self):
        t = self.real_tmpdir()
        path = t / "run.toml"
        filler = "".join("# {:06d} {}\n".format(i, "x" * 60) for i in range(1200))
        text = filler + '[mode]\nmode = "UHFk"\n'
        self.assertGreater(text.index("[mode]"), 65536)
        path.write_text(text)
        with self.assertRaises(UnsupportedLayoutError) as cm:
            open_output(path)
        self.assertIn("is an H-wave input file", str(cm.exception))
        self.assertEqual(find_runs(t), (path,))

    def test_mode_table_with_comment(self):
        t = self.real_tmpdir()
        for text in ('[mode] # the solver\nmode = "UHFk"\n', '[ mode ]\nmode = "UHFk"\n'):
            path = t / "a.toml"
            path.write_text(text)
            with self.assertRaises(UnsupportedLayoutError) as cm:
                open_output(path)
            self.assertEqual(cm.exception.hint, "use open_run")

    def test_input_file_symlink_loop(self):
        toml = self.copy_run("uhfk_u8")
        d = toml.parent
        os.symlink(d / "loop.toml", d / "loop.toml")
        with self.assertRaises(MissingConfigError):
            discover_run(d, input_file="loop.toml")

    def test_input_file_subdirectory(self):
        toml = self.copy_run("uhfk_u8")
        with self.assertRaises(MissingConfigError):
            discover_run(toml.parent, input_file="output")

if __name__ == "__main__":
    unittest.main()
