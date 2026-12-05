"""Tests of the export registry of ``hwave.results`` (``_export_registry``):
the dataclasses, the array and dimension names, the units, the
applicability rules and the extractors."""
import dataclasses
import shutil
import subprocess
import sys
import unittest
from unittest import mock
from pathlib import Path

import numpy as np

from hwave.results import (
    discover_run, open_run, read_energy, read_scf_status)
from hwave.results import _export_registry as reg
from hwave.results.run import _LOG_KEYS, _OUTPUT_KEYS, SUPPORTED_MODES
from tests.results_fixtures import copy_fixture, fixture

SRC = Path(__file__).resolve().parent.parent / "src"

EXPECTED_ENTRIES = (
    "energy", "scf_status", "uhfr_eigen", "uhfr_green", "uhfr_order", "bands",
    "uhfk_green", "uhfk_order", "chi0q", "chiq", "spin_charge", "flex_green",
    "flex_sigma", "bond_archive", "pairing_eigenvalues", "pairing_gap",
    "gap_symmetry")

UHFR_BLOCK_KEYS = ("eigen:sz-free", "eigen:spin-up", "eigen:spin-down")
ELIASHBERG_OUTPUT_KEYS = ("eliashberg:eigenvalue", "eliashberg:gap",
                          "eliashberg:gap_npz", "eliashberg:gap_dynamic")

OPTIONS = reg.ExportOptions(legacy=False, with_vectors=False)


def _static_names():
    """``{array name: (entry, spec)}`` of every static array of the
    registry (no dynamic component)."""
    names = {}
    for entry in reg.REGISTRY:
        for spec in entry.arrays:
            name = reg.array_name(entry.name, spec.field)
            if name in names:
                raise AssertionError("array name {} twice".format(name))
            names[name] = (entry, spec)
    return names


class TestDataclasses(unittest.TestCase):

    def test_dataclasses_import_on_all_pythons(self):
        uv = shutil.which("uv")
        code = (
            "import sys\n"
            "sys.path.insert(0, {src!r})\n"
            "import numpy, requests, tomli\n"
            "print('READY', flush=True)\n"
            "import hwave.results._export_registry as reg\n"
            "spec = reg.ArraySpec(field='x', dims=('a',), units='index')\n"
            "print(sys.version_info[:2], spec.role)\n").format(src=str(SRC))
        procs = {}
        if uv is not None:
            for version in ("3.10", "3.11", "3.12"):
                procs[version] = subprocess.Popen(
                    [uv, "run", "--offline", "--no-project", "--python", version,
                     "--with", "numpy", "--with", "requests", "--with", "tomli",
                     "python", "-I", "-c", code],
                    stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        for version, proc in procs.items():
            out, err = proc.communicate(timeout=120)
            with self.subTest(python=version):
                if "READY" not in out:
                    self.skipTest("uv cannot provide Python {} with numpy, requests "
                                  "and tomli offline: {}".format(version, err[-300:]))
                self.assertEqual(proc.returncode, 0, err)
                self.assertIn("({}, {}) data".format(*version.split(".")), out)
        # in-process: keywords only
        spec = reg.ArraySpec(field="x", dims=("a",), units="index")
        self.assertEqual((spec.role, spec.description, spec.optional), ("data", "", False))
        with self.assertRaises(TypeError):
            reg.ArraySpec("x", ("a",), "index")
        entry = reg.EntrySpec(name="e", reader="read_energy", modes=None, keys=("energy",),
                              config_free_ok=False, arrays=(spec,),
                              extract=lambda run, options: None)
        self.assertEqual(dict(entry.field_units), {})
        self.assertIsNone(entry.applies)
        with self.assertRaises(TypeError):
            reg.EntrySpec("e", "read_energy", None, ("energy",), False, (spec,), {},
                          lambda run, options: None)
        extracted = reg.Extracted(arrays=(), fields={"a": 1}, sources=(), notes=(),
                                  legacy_notes=(), provenance=None, meta={},
                                  reader_args={}, output_keys=())
        self.assertEqual(dict(extracted.fields), {"a": 1})
        options = reg.ExportOptions(legacy=True, with_vectors=False)
        self.assertEqual((dict(options.order_options), options.point_group,
                          options.lattice_tol), ({}, None, None))
        with self.assertRaises(TypeError):
            reg.ExportOptions(True, False)
        for obj in (spec, entry, extracted, options):
            with self.assertRaises(dataclasses.FrozenInstanceError):
                setattr(obj, "notes", ())

    def test_mappings_copied(self):
        order = {"lattice_shape": (8, 1, 1)}
        options = reg.ExportOptions(legacy=False, with_vectors=False,
                                    order_options=order)
        order["site_positions"] = None
        self.assertEqual(dict(options.order_options), {"lattice_shape": (8, 1, 1)})


class TestNames(unittest.TestCase):

    def test_static_names_grammar_and_unique(self):
        names = _static_names()
        self.assertTrue(names)
        for name, (entry, spec) in names.items():
            with self.subTest(name=name):
                parts = name.split("__")
                self.assertEqual(parts[0], entry.name)
                for part in parts:
                    self.assertRegex(part, "^" + reg.NAME_PART + "$")
                self.assertNotIn(parts[-1], reg.RESERVED_LAST)
                for part in parts:
                    self.assertFalse(part.startswith("dim_"), part)
                for d in spec.dims:
                    self.assertRegex(d, "^" + reg.NAME_PART + "$")
                    self.assertFalse(d.startswith("dim_"), d)
                self.assertIn(spec.role, ("data", "coordinate"))
        for entry in reg.REGISTRY:
            self.assertRegex(entry.name, "^" + reg.NAME_PART + "$")

    def test_array_name_refuses_bad_parts(self):
        self.assertEqual(reg.array_name("bands", "energies"), "bands__energies")
        self.assertEqual(reg.array_name("uhfr_eigen", "energies", "spin_up"),
                         "uhfr_eigen__energies__spin_up")
        self.assertEqual(reg.dim_name("bands", "k"), "bands__dim_k")
        for args in (("Bands", "x"), ("bands", "a__"), ("bands", "real"),
                     ("bands", "dim_k"), ("bands", "x", "imag"), ("bands", "x", "a-b"),
                     ("bands", "")):
            with self.subTest(args=args), self.assertRaises(ValueError):
                reg.array_name(*args)
        for args in (("bands", "dim_k"), ("bands", "K"), ("bands", "")):
            with self.subTest(args=args), self.assertRaises(ValueError):
                reg.dim_name(*args)

    def test_dims_disjoint_from_variables(self):
        variables = set()
        for name in _static_names():
            variables |= {name, name + "__real", name + "__imag"}
        dims = {reg.dim_name(entry.name, d)
                for entry in reg.REGISTRY for spec in entry.arrays for d in spec.dims}
        self.assertTrue(dims)
        self.assertEqual(variables & dims, set())
        # no dimension is shared across entries (E4)
        for entry in reg.REGISTRY:
            for spec in entry.arrays:
                for d in spec.dims:
                    self.assertTrue(reg.dim_name(entry.name, d).startswith(
                        entry.name + "__dim_"))

    def test_units_vocabulary(self):
        self.assertEqual(set(reg.UNITS), {
            "energy", "inverse_energy", "inverse_energy_per_cell", "hbar", "electrons",
            "dimensionless", "arbitrary", "index", "reciprocal_fractional",
            "inverse_length", "lattice_fractional", "lattice_vectors"})
        for entry in reg.REGISTRY:
            for spec in entry.arrays:
                with self.subTest(array=reg.array_name(entry.name, spec.field)):
                    self.assertIn(spec.units, reg.UNITS)
            for f, unit in entry.field_units.items():
                with self.subTest(entry=entry.name, field=f):
                    self.assertIn(unit, reg.UNITS)

    def test_sanitize_component(self):
        for text, expected in (("sz-free", "sz_free"), ("W-PSI", "w_psi"),
                               ("__a--b__", "a_b"), ("é", "x"), ("spin-up", "spin_up"),
                               ("", "x")):
            with self.subTest(text=text):
                self.assertEqual(reg.sanitize_component(text), expected)

    def test_dynamic_component_collision(self):
        names = reg._Names()
        first = names.claim("uhfr_eigen", "energies", "sz-free")
        second = names.claim("uhfr_eigen", "energies", "sz_free")
        self.assertEqual(first, ("uhfr_eigen__energies__sz_free", "sz_free", "sz-free"))
        self.assertEqual(second, ("uhfr_eigen__energies__sz_free_2", "sz_free_2", None))
        # another field keeps its own namespace of components
        self.assertEqual(names.claim("uhfr_eigen", "eigenvectors", "sz_free"),
                         ("uhfr_eigen__eigenvectors__sz_free", "sz_free", None))
        # a static name is claimed once
        self.assertEqual(names.claim("bands", "energies"),
                         ("bands__energies", None, None))
        with self.assertRaises(RuntimeError):
            names.claim("bands", "energies")

    def test_reserved_component(self):
        names = reg._Names()
        for text in ("real", "imag", "missing", "dim_x"):
            with self.subTest(text=text):
                name, component, original = names.claim("uhfr_eigen", "energies", text)
                self.assertEqual(component, text + "_2")
                self.assertEqual(name, "uhfr_eigen__energies__" + text + "_2")
                self.assertIsNone(original)
        name, component, original = names.claim("uhfr_eigen", "energies", "REAL")
        self.assertEqual((component, original), ("real_3", "REAL"))


class TestRegistry(unittest.TestCase):

    def test_registry_order_and_names(self):
        self.assertEqual(reg.EXPORT_ENTRIES, EXPECTED_ENTRIES)
        self.assertEqual(tuple(e.name for e in reg.REGISTRY), EXPECTED_ENTRIES)
        self.assertEqual(reg._ORDER_OPTIONS_BY_ENTRY, {
            "uhfr_order": ("site_positions", "lattice_shape"),
            "uhfk_order": ("site_of_orbital", "site_positions")})
        by_name = {e.name: e for e in reg.REGISTRY}
        self.assertEqual({n for n, e in by_name.items() if e.config_free_ok},
                         {"energy", "scf_status"})
        for name in ("pairing_eigenvalues", "pairing_gap", "gap_symmetry"):
            self.assertIsNone(by_name[name].modes)
        self.assertEqual(by_name["scf_status"].keys,
                         ("scf_status", "print_check", "energy", "green", "sigma",
                          "chi0q"))
        self.assertEqual(by_name["spin_charge"].keys, ("chiq", "chiq_s", "chiq_c"))

    def test_output_key_coverage(self):
        for mode in SUPPORTED_MODES:
            keys = [k for k in _OUTPUT_KEYS[mode] if k != "path_to_output"]
            keys += list(_LOG_KEYS[mode]) + list(ELIASHBERG_OUTPUT_KEYS)
            if mode == "UHFr":
                # UHFr outputs hold one key per eigenvector block, never "eigen"
                # (run.py; checked on a run below)
                keys = [k for k in keys if k != "eigen"] + list(UHFR_BLOCK_KEYS)
            for key in keys:
                with self.subTest(mode=mode, key=key):
                    read = [e.name for e in reg.REGISTRY if key in e.keys
                            and (e.modes is None or mode in e.modes)]
                    self.assertTrue(read or (mode, key) in reg._NOT_EXPORTED,
                                    "{} {} is neither read nor listed".format(mode, key))
        self.assertNotIn("eigen", open_run(fixture("uhfr_tutorial")).outputs)
        # the table lists only keys no entry reads, except FLEX chiq, which
        # the chiq entry reads in spin-orbital runs only
        for (mode, key) in reg._NOT_EXPORTED:
            read = [e.name for e in reg.REGISTRY if key in e.keys
                    and (e.modes is None or mode in e.modes)]
            if (mode, key) == ("FLEX", "chiq"):
                self.assertEqual(read, ["chiq", "spin_charge"])
            else:
                self.assertEqual(read, [], (mode, key))
        self.assertEqual(set(reg._NOT_EXPORTED), {
            ("UHFr", "initial"), ("UHFr", "fij"), ("UHFk", "initial"), ("UHFk", "rpa"),
            ("UHFk", "onebodyg"), ("UHFk", "export_hamiltonian"), ("FLEX", "chiq")})


class TestApplicability(unittest.TestCase):

    @staticmethod
    def names(entries):
        return [e.name for e in entries]

    def test_applicability_uhfk(self):
        run = open_run(fixture("uhfk_u8"))
        to_call, records = reg.plan_entries(run, OPTIONS, None)
        self.assertEqual(self.names(to_call),
                         ["energy", "scf_status", "bands", "uhfk_green", "uhfk_order"])
        self.assertEqual(records, [])
        by_name = {e.name: e for e in to_call}
        self.assertEqual(reg.entry_output_keys(by_name["scf_status"], run),
                         ("scf_status", "print_check", "energy", "green"))

    def test_applicability_uhfr(self):
        run = open_run(fixture("uhfr_tutorial"))
        to_call, records = reg.plan_entries(run, OPTIONS, None)
        self.assertEqual(self.names(to_call),
                         ["energy", "scf_status", "uhfr_eigen", "uhfr_green",
                          "uhfr_order"])
        self.assertEqual(records, [])
        eigen = to_call[2]
        self.assertEqual(reg.entry_output_keys(eigen, run),
                         ("eigen:spin-up", "eigen:spin-down"))

    def test_applicability_config_free(self):
        toml = copy_fixture("uhfk_u8")
        toml.unlink()
        run = discover_run(toml.parent)
        self.assertTrue(run.config_free)
        to_call, records = reg.plan_entries(run, OPTIONS, None)
        self.assertEqual(self.names(to_call), ["energy", "scf_status"])
        needs = {r["name"] for r in records
                 if r == {"kind": "entry", "name": r["name"],
                          "reason": "needs the input file"}}
        self.assertTrue({"bands", "uhfk_green", "uhfk_order"} <= needs, records)
        self.assertEqual(len(needs), len(records))
        self.assertEqual(reg.entry_output_keys(to_call[1], run),
                         ("scf_status", "print_check", "energy", "green"))

    def test_applicability_flex_chiq(self):
        run = open_run(fixture("flex_1orb_dynamic"))
        self.assertFalse(run.spin_orbital)
        to_call, records = reg.plan_entries(run, OPTIONS, None)
        names = self.names(to_call)
        self.assertNotIn("chiq", names)
        self.assertNotIn("gap_symmetry", names)
        self.assertIn("spin_charge", names)
        self.assertEqual(names, ["energy", "scf_status", "chi0q", "spin_charge",
                                 "flex_green", "flex_sigma", "pairing_eigenvalues",
                                 "pairing_gap"])
        self.assertEqual(records, [{
            "kind": "output_key", "name": "chiq",
            "reason": reg._NOT_EXPORTED[("FLEX", "chiq")]}])
        self.assertIn("spin and charge channels", records[0]["reason"])
        spin_charge = to_call[names.index("spin_charge")]
        keys = reg.entry_output_keys(spin_charge, run)
        self.assertIn("chiq_s", keys)
        self.assertIn("chiq_c", keys)
        # with a point group the decomposition applies too
        to_call, _ = reg.plan_entries(
            run, reg.ExportOptions(legacy=False, with_vectors=False, point_group="C4v"),
            None)
        self.assertEqual(self.names(to_call)[-1], "gap_symmetry")

    def test_include_not_included(self):
        run = open_run(fixture("uhfk_u8"))
        to_call, records = reg.plan_entries(run, OPTIONS, ("bands", "energy"))
        self.assertEqual(self.names(to_call), ["energy", "bands"])
        self.assertEqual(records, [
            {"kind": "entry", "name": name, "reason": "not included"}
            for name in ("scf_status", "uhfk_green", "uhfk_order")])

    def test_not_exported_output_keys(self):
        toml = copy_fixture("uhfk_u8")
        text = toml.read_text()
        self.assertIn("[file.output]", text)
        toml.write_text(text.replace(
            "[file.output]", '[file.output]\nexport_hamiltonian = "ham"\n'
            'rpa = "rpa.npz"\nonebodyg = "onebodyg.dat"', 1))
        run = open_run(toml)
        _, records = reg.plan_entries(run, OPTIONS, None)
        self.assertEqual(
            records,
            [{"kind": "output_key", "name": key,
              "reason": reg._NOT_EXPORTED[("UHFk", key)]}
             for key in ("onebodyg", "rpa", "export_hamiltonian")])
        # a key neither read nor listed is an internal error
        table = {k: v for k, v in reg._NOT_EXPORTED.items() if k != ("UHFk", "rpa")}
        with mock.patch.object(reg, "_NOT_EXPORTED", table), \
                self.assertRaisesRegex(RuntimeError, "'rpa'"):
            reg.plan_entries(run, OPTIONS, None)


class TestExtract(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.uhfk = open_run(fixture("uhfk_u8"))
        cls.by_name = {e.name: e for e in reg.REGISTRY}

    def test_energy_and_status_extract(self):
        energy = read_energy(self.uhfk)
        out = self.by_name["energy"].extract(self.uhfk, OPTIONS)
        self.assertIsInstance(out, reg.Extracted)
        expected = {f.name: getattr(energy, f.name) for f in dataclasses.fields(energy)
                    if f.name not in ("source", "meta")}
        self.assertEqual(dict(out.fields), expected)
        self.assertEqual(list(out.fields["values"]), list(energy.values))
        self.assertEqual(out.sources, (energy.source,))
        self.assertEqual(dict(out.meta), dict(energy.meta))
        self.assertEqual(out.arrays, ())
        self.assertEqual(out.output_keys, ("energy",))
        self.assertEqual(dict(out.reader_args), {})

        status = read_scf_status(self.uhfk)
        out = self.by_name["scf_status"].extract(self.uhfk, OPTIONS)
        expected = {f.name: getattr(status, f.name) for f in dataclasses.fields(status)
                    if f.name not in ("source", "meta")}
        fields = dict(out.fields)
        self.assertEqual(set(fields), set(expected))
        for key, value in expected.items():
            if isinstance(value, float) and np.isnan(value):
                self.assertTrue(np.isnan(fields[key]))
            else:
                self.assertEqual(fields[key], value, key)
        self.assertEqual(out.sources, (status.source,))
        self.assertEqual(out.output_keys, ("scf_status", "print_check", "energy", "green"))
        self.assertEqual(dict(self.by_name["scf_status"].field_units),
                         {"residual": "dimensionless", "eps": "dimensionless"})

    def test_status_without_source(self):
        status = read_scf_status(self.uhfk)
        none = dataclasses.replace(status, source=None, source_kind="none")
        with mock.patch.object(reg, "read_scf_status", return_value=none):
            out = self.by_name["scf_status"].extract(self.uhfk, OPTIONS)
        self.assertEqual(out.sources, ())


if __name__ == "__main__":
    unittest.main()
