"""Tests of the export registry of ``hwave.results`` (``_export_registry``):
the dataclasses, the array and dimension names, the units, the
applicability rules and the extractors."""
import dataclasses
import shutil
import subprocess
import sys
import unittest
from fractions import Fraction
from pathlib import Path
from unittest import mock

import numpy as np

from hwave.results import (
    AmbiguousRunError, MissingConfigError, UnsupportedLayoutError, discover_run,
    open_run, read_energy, read_scf_status, uhf)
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
        # a numbered suffix keeps the original too, so the mapping is unambiguous
        self.assertEqual(second, ("uhfr_eigen__energies__sz_free_2", "sz_free_2",
                                  "sz_free"))
        third = names.claim("uhfr_eigen", "energies", "sz_free_2")
        self.assertEqual(third, ("uhfr_eigen__energies__sz_free_2_2", "sz_free_2_2",
                                 "sz_free_2"))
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
                self.assertEqual(original, text)
        # an unchanged component records no original
        self.assertEqual(names.claim("uhfr_eigen", "energies", "spin_up"),
                         ("uhfr_eigen__energies__spin_up", "spin_up", None))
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


def _by_name(out):
    """``{array name: (array, spec, component, component_original)}``."""
    return {name: (array, spec, comp, orig)
            for name, array, spec, comp, orig in out.arrays}


def _read_uhfr_green_text(path, nsite):
    """The UHFr green text file read without the reader: ``{(i, s, j, t):
    value}`` and the full matrix at ``site + nsite * spin``."""
    values, matrix = {}, np.zeros((2 * nsite, 2 * nsite), dtype=complex)
    for line in Path(path).read_text().splitlines():
        if not line.split():
            continue
        i, s, j, t, re_part, im_part = line.split()
        i, s, j, t = int(i), int(s), int(j), int(t)
        values[(i, s, j, t)] = complex(float(re_part), float(im_part))
        matrix[i + nsite * s, j + nsite * t] = values[(i, s, j, t)]
    return values, matrix


class TestUHFkExtract(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.target = open_run(fixture("uhfk_u8"))
        cls.so = open_run(fixture("uhfk_so_xy"))
        cls.legacy = open_run(fixture("uhfk_cdw_legacy"))
        cls.by_name = {e.name: e for e in reg.REGISTRY}

    def extract(self, entry, run, **options):
        options.setdefault("legacy", False)
        options.setdefault("with_vectors", False)
        return self.by_name[entry].extract(run, reg.ExportOptions(**options))

    def test_bands(self):
        out = self.extract("bands", self.target)
        bands = uhf.read_bands(self.target)
        arrays = _by_name(out)
        with np.load(self.target.outputs["eigen"]) as raw:
            raw_energies = raw["eigenvalue"]
            raw_vectors = raw["eigenvector"]
            raw_k = raw["wavevector_index"]
            raw_unit = raw["wavevector_unit"]
        energies, spec, comp, orig = arrays["bands__energies"]
        self.assertTrue(np.array_equal(energies, bands.energies))
        self.assertTrue(np.array_equal(energies, raw_energies))
        self.assertEqual((spec.dims, spec.units, comp, orig),
                         (("k", "band"), "energy", None, None))
        self.assertTrue(np.array_equal(arrays["bands__k_index"][0], raw_k))
        self.assertEqual(arrays["bands__k_index"][1].role, "coordinate")
        np.testing.assert_allclose(arrays["bands__k_cart"][0], raw_k @ raw_unit,
                                   rtol=0, atol=1e-12)
        self.assertTrue(np.array_equal(arrays["bands__sort_index"][0],
                                       np.argsort(raw_energies, axis=1, kind="stable")))
        self.assertEqual(arrays["bands__k_unit"][1].units, "inverse_length")
        self.assertNotIn("bands__eigenvectors", arrays)
        self.assertEqual(set(arrays), {"bands__k_index", "bands__k_unit", "bands__k_cart",
                                       "bands__energies", "bands__sort_index"})
        # the energy file read for mu is a source
        self.assertEqual(out.sources, (bands.source, bands.meta["energy_source"]))
        self.assertEqual(out.sources[1], self.target.outputs["energy"])
        self.assertEqual(dict(out.reader_args), {"with_vectors": False, "legacy": False})
        self.assertEqual(out.output_keys, ("eigen",))
        fields = dict(out.fields)
        self.assertEqual(fields["index_convention"], "spin axis, then orbital")
        self.assertIs(fields["spin_orbital"], False)
        for key in ("single_reservoir", "mu", "mu_groups", "homo", "lumo", "gap"):
            self.assertEqual(fields[key], getattr(bands, key), key)
        self.assertEqual(out.legacy_notes, ())
        self.assertIsNone(out.provenance)

        out = self.extract("bands", self.target, with_vectors=True)
        vectors, spec, _, _ = _by_name(out)["bands__eigenvectors"]
        nk, nd = raw_energies.shape
        self.assertEqual(vectors.shape, (nk, nd, nd))
        self.assertEqual(vectors.dtype, np.complex128)
        self.assertTrue(np.array_equal(vectors, raw_vectors))
        self.assertEqual((spec.dims, spec.units), (("k", "basis_state", "band"),
                                                   "dimensionless"))
        self.assertEqual(dict(out.reader_args), {"with_vectors": True, "legacy": False})

    def test_bands_and_green_spin_orbital(self):
        interleaved = "interleaved 2*orb+spin (spin-orbital mode; spin axis of length 1)"
        bands = self.extract("bands", self.so)
        self.assertEqual(bands.fields["index_convention"], interleaved)
        self.assertIs(bands.fields["spin_orbital"], True)
        out = self.extract("uhfk_green", self.so)
        self.assertEqual(out.fields["index_convention"], interleaved)
        green, spec, _, _ = _by_name(out)["uhfk_green__green"]
        self.assertEqual((green.shape[1], green.shape[3]), (1, 1))
        self.assertEqual(spec.dims, ("r", "spin_i", "orb_i", "spin_j", "orb_j"))
        with np.load(self.so.outputs["green"]) as raw:
            self.assertTrue(np.array_equal(green, raw["green"]))

    def test_uhfk_green(self):
        out = self.extract("uhfk_green", self.target)
        reader = uhf.read_uhfk_green(self.target)
        arrays = _by_name(out)
        self.assertIsNotNone(reader.sublattice)
        with np.load(self.target.outputs["green"]) as raw:
            self.assertTrue(np.array_equal(arrays["uhfk_green__green"][0], raw["green"]))
            self.assertTrue(np.array_equal(arrays["uhfk_green__sublattice__green"][0],
                                           raw["green_sublattice"]))
        self.assertTrue(np.array_equal(arrays["uhfk_green__r_index"][0], reader.r_index))
        self.assertTrue(np.array_equal(arrays["uhfk_green__sublattice__r_index"][0],
                                       reader.sublattice.r_index))
        self.assertEqual(arrays["uhfk_green__sublattice__green"][1].dims,
                         ("r_sub", "spin_i", "sorb_i", "spin_j", "sorb_j"))
        self.assertEqual(out.sources, (reader.source,))
        self.assertEqual(out.fields["cell_shape"], (4, 4, 1))
        self.assertEqual(out.fields["sublattice_cell_shape"], (2, 2, 1))
        self.assertEqual(out.fields["member"], "green")
        self.assertEqual(out.notes, ())
        self.assertEqual(dict(out.reader_args), {"legacy": False})
        self.assertEqual(out.output_keys, ("green",))
        # without a sublattice member: no sublattice arrays
        no_sub = dataclasses.replace(reader, sublattice=None)
        with mock.patch.object(reg, "read_uhfk_green", return_value=no_sub):
            out = self.extract("uhfk_green", self.target)
        self.assertEqual(set(_by_name(out)), {"uhfk_green__green", "uhfk_green__r_index"})
        self.assertIsNone(out.fields["sublattice_cell_shape"])

    def test_uhfk_green_legacy(self):
        with self.assertRaises(UnsupportedLayoutError) as cm:
            self.extract("uhfk_green", self.legacy)
        self.assertIn("momentum_convention", str(cm.exception))
        with self.assertRaises(UnsupportedLayoutError):
            self.extract("bands", self.legacy)
        with self.assertRaises(UnsupportedLayoutError):
            self.extract("uhfk_order", self.legacy)
        out = self.extract("uhfk_green", self.legacy, legacy=True)
        arrays = _by_name(out)
        self.assertNotIn("uhfk_green__green", arrays)
        self.assertIn("uhfk_green__sublattice__green", arrays)
        reader = uhf.read_uhfk_green(self.legacy, legacy=True)
        self.assertTrue(any("green_unavailable" in note
                            and reader.meta["green_unavailable"] in note
                            for note in out.notes), out.notes)
        self.assertEqual([dict(n) for n in out.legacy_notes],
                         [dict(n) for n in reader.meta["legacy_notes"]])
        self.assertTrue(out.legacy_notes)
        self.assertEqual(dict(out.reader_args), {"legacy": True})
        bands = self.extract("bands", self.legacy, legacy=True)
        self.assertTrue(bands.legacy_notes)
        order = self.extract("uhfk_order", self.legacy, legacy=True)
        self.assertTrue(order.legacy_notes)

    def test_uhfk_order(self):
        out = self.extract("uhfk_order", self.target)
        op = uhf.read_uhfk_order_parameters(self.target)
        arrays = _by_name(out)
        self.assertEqual(arrays["uhfk_order__spin"][1].units, "hbar")
        self.assertEqual(arrays["uhfk_order__spin"][1].dims, ("site", "spin_xyz"))
        q, spec, _, _ = arrays["uhfk_order__q_frac"]
        self.assertEqual((q.dtype, spec.role), (np.float64, "coordinate"))
        self.assertTrue(np.all((q > -0.5) & (q <= 0.5)))
        self.assertIn(0.5, q)
        exact = out.fields["q_frac_exact"]
        self.assertIn("1/2", [c for row in exact for c in row])
        self.assertEqual(len(exact), len(q))
        for row, values in zip(exact, q):
            self.assertEqual([float(Fraction(c)) for c in row], list(values))
        self.assertAlmostEqual(out.fields["staggered_norm"], op.staggered_norm,
                               delta=1e-12)
        self.assertEqual(out.fields["spin_ordering_vector"],
                         tuple("{}/{}".format(c.numerator, c.denominator)
                               for c in op.spin_ordering_vector))
        self.assertEqual(out.fields["units_text"], dict(op.units))
        self.assertEqual(out.sources, (op.source,))
        self.assertEqual(out.sources, (self.target.outputs["green"],))
        # objects go to the metadata, arrays there as lists
        self.assertEqual(out.meta["site_of_orbital_arg"], [0])
        self.assertEqual(out.meta["green_member"], "green_sublattice")
        self.assertEqual(dict(out.reader_args),
                         {"site_of_orbital": None, "site_positions": None,
                          "legacy": False})
        for field in ("spin_fourier", "charge_fourier", "staggered"):
            self.assertEqual(arrays["uhfk_order__" + field][0].dtype, np.complex128)
        # an independent read: the density of green_sublattice at r = 0
        with np.load(self.target.outputs["green"]) as raw:
            g0 = raw["green_sublattice"][0]
        j = np.arange(g0.shape[1])
        charge = (g0[0, j, 0, j] + g0[1, j, 1, j]).real
        sz = (g0[0, j, 0, j] - g0[1, j, 1, j]).real / 2
        np.testing.assert_allclose(arrays["uhfk_order__charge"][0], charge,
                                   rtol=0, atol=1e-12)
        np.testing.assert_allclose(arrays["uhfk_order__spin"][0][:, 2], sz,
                                   rtol=0, atol=1e-12)
        # the order options the entry takes are passed through
        positions = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]]
        out = self.extract("uhfk_order", self.target,
                           order_options={"site_positions": [[0.0, 0.0, 0.0]]})
        np.testing.assert_allclose(_by_name(out)["uhfk_order__site_positions"][0],
                                   positions)
        with self.assertRaises(ValueError):
            self.extract("uhfk_order", self.target,
                         order_options={"site_positions": [[0.0, 0.0]]})

    def test_unsupported_layout_refused(self):
        toml = copy_fixture("uhfk_u8")
        run = open_run(toml)
        path = run.outputs["green"]
        with np.load(path) as raw:
            members = {k: raw[k] for k in raw.files}
        members["green"] = members["green"][:, :, :, :1]
        np.savez(path, **members)
        for entry in ("uhfk_green", "uhfk_order"):
            with self.subTest(entry=entry), self.assertRaises(UnsupportedLayoutError):
                self.extract(entry, run)

    def test_config_free_refused(self):
        toml = copy_fixture("uhfk_u8")
        toml.unlink()
        out = toml.parent / "output"
        shutil.copy(out / "energy.dat", out / "energy_old.dat")
        run = discover_run(toml.parent)
        self.assertEqual(len(run.candidates["energy"]), 2)
        # two candidates for a key: the reader refuses, the extractor does not pick
        with self.assertRaises(AmbiguousRunError):
            self.by_name["energy"].extract(run, OPTIONS)
        for entry in ("bands", "uhfk_green", "uhfk_order"):
            with self.subTest(entry=entry), self.assertRaises(MissingConfigError):
                self.extract(entry, run)


class TestUHFrExtract(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.target = open_run(fixture("uhfr_tutorial"))
        cls.by_name = {e.name: e for e in reg.REGISTRY}

    def extract(self, entry, **options):
        options.setdefault("legacy", False)
        options.setdefault("with_vectors", False)
        return self.by_name[entry].extract(self.target, reg.ExportOptions(**options))

    def test_uhfr(self):
        out = self.extract("uhfr_eigen")
        arrays = _by_name(out)
        self.assertEqual(set(arrays), {"uhfr_eigen__energies__spin_up",
                                       "uhfr_eigen__energies__spin_down"})
        self.assertEqual(out.fields["blocks"], ("spin-up", "spin-down"))
        self.assertEqual((out.fields["nsite"], out.fields["two_sz"]), (8, 0))
        eigen = uhf.read_uhfr_eigen(self.target)
        self.assertEqual(out.sources, eigen.sources)
        for block in ("spin-up", "spin-down"):
            component = block.replace("-", "_")
            values, spec, comp, orig = arrays["uhfr_eigen__energies__" + component]
            with np.load(self.target.outputs["eigen:" + block]) as raw:
                self.assertTrue(np.array_equal(values, raw["eigenvalue"]))
            self.assertEqual((spec.dims, spec.units, comp, orig),
                             (("state_" + component,), "energy", component, block))
        self.assertEqual(dict(out.reader_args), {"with_vectors": False})
        self.assertEqual(out.output_keys, ("eigen:spin-up", "eigen:spin-down"))
        out = self.extract("uhfr_eigen", with_vectors=True)
        vectors, spec, _, _ = _by_name(out)["uhfr_eigen__eigenvectors__spin_down"]
        with np.load(self.target.outputs["eigen:spin-down"]) as raw:
            self.assertTrue(np.array_equal(vectors, raw["eigenvector"]))
        self.assertEqual(spec.dims, ("basis_spin_down", "state_spin_down"))

        out = self.extract("uhfr_green")
        arrays = _by_name(out)
        values, matrix = _read_uhfr_green_text(self.target.outputs["green"], 8)
        green, spec, _, _ = arrays["uhfr_green__green"]
        np.testing.assert_array_equal(green, matrix)
        mask, spec, _, _ = arrays["uhfr_green__mask"]
        self.assertEqual(mask.dtype, np.bool_)
        self.assertEqual(spec.units, "dimensionless")
        self.assertEqual(int(mask.sum()), len(values))
        self.assertEqual([tuple(p) for p in arrays["uhfr_green__pairs"][0].tolist()],
                         list(values))
        self.assertEqual(out.fields["onebodyg"], "greenone.def")
        self.assertEqual(out.fields["index"], "site + Nsite * spin")
        self.assertEqual(out.sources, (self.target.outputs["green"],))

        out = self.extract("uhfr_order")
        arrays = _by_name(out)
        for field in ("q_frac", "spin_fourier", "spin_amplitude", "charge_fourier",
                      "charge_amplitude", "staggered", "site_positions"):
            self.assertNotIn("uhfr_order__" + field, arrays)
        self.assertTrue(any("no site_positions" in note for note in out.notes),
                        out.notes)
        charge = np.array([(values[(i, 0, i, 0)] + values[(i, 1, i, 1)]).real
                           for i in range(8)])
        np.testing.assert_allclose(arrays["uhfr_order__charge"][0], charge,
                                   rtol=0, atol=1e-12)
        self.assertIsNone(out.fields["q_frac_exact"])
        self.assertEqual(dict(out.reader_args),
                         {"site_positions": None, "lattice_shape": None})

        positions = [[float(i), 0.0, 0.0] for i in range(8)]
        out = self.extract("uhfr_order", order_options={
            "site_positions": positions, "lattice_shape": (8, 1, 1)})
        arrays = _by_name(out)
        for field in ("q_frac", "spin_fourier", "spin_amplitude", "charge_fourier",
                      "charge_amplitude", "staggered", "site_positions"):
            self.assertIn("uhfr_order__" + field, arrays)
        self.assertEqual(len(arrays["uhfr_order__q_frac"][0]), 8)
        self.assertEqual(out.notes, ())
        self.assertEqual(out.fields["lattice_shape"], (8, 1, 1))

    def test_uhfr_bad_green_refused(self):
        toml = copy_fixture("uhfr_tutorial")
        run = open_run(toml)
        path = run.outputs["green"]
        path.write_text(path.read_text() + "0 0 0 0 1.0\n")
        for entry in ("uhfr_green", "uhfr_order"):
            with self.subTest(entry=entry), self.assertRaises(UnsupportedLayoutError):
                self.by_name[entry].extract(run, OPTIONS)


class TestCheckArrays(unittest.TestCase):

    @staticmethod
    def row(field, array, dims):
        spec = reg.ArraySpec(field=field, dims=tuple(dims), units="dimensionless")
        return ("e__" + field, array, spec, None, None)

    def test_check_arrays(self):
        bad = {
            "object": np.array([1, "a"], dtype=object),
            "str": np.array(["abc", "de"], dtype="<U3"),
            "structured": np.zeros(2, dtype=[("a", "f8"), ("b", "i4")]),
            "datetime": np.array(["2026-01-01", "2026-01-02"], dtype="datetime64[D]"),
            "timedelta": np.array([1, 2], dtype="timedelta64[s]"),
            "float16": np.zeros(2, dtype=np.float16),
            "bytes": np.array([b"ab", b"c"]),
        }
        for kind, array in bad.items():
            with self.subTest(kind=kind), self.assertRaisesRegex(TypeError, "e__x"):
                reg._check_arrays("e", (self.row("x", array, ["n"]),))
        with self.assertRaises(TypeError):
            reg._check_arrays("e", (self.row("x", [1.0, 2.0], ["n"]),))
        big = np.arange(6, dtype=">f8").reshape(2, 3)
        (row,) = reg._check_arrays("e", (self.row("x", big, ["a", "b"]),))
        self.assertEqual(row[1].dtype, np.dtype("=f8"))
        self.assertTrue(row[1].dtype.isnative)
        self.assertTrue(np.array_equal(row[1], big))
        ok = [np.zeros(2, dtype=t) for t in (bool, np.int8, np.int16, np.int32, np.int64,
                                             np.uint8, np.uint64, np.float32,
                                             np.float64, np.complex64, np.complex128)]
        out = reg._check_arrays("e", tuple(self.row("f{}".format(i), a, ["n"])
                                           for i, a in enumerate(ok)))
        for (_, a, _, _, _), b in zip(out, ok):
            self.assertIs(a, b)
        # a dimension with two lengths, or dims that do not fit the array
        with self.assertRaisesRegex(RuntimeError, "e__dim_n"):
            reg._check_arrays("e", (self.row("x", np.zeros(2), ["n"]),
                                    self.row("y", np.zeros(3), ["n"])))
        with self.assertRaises(RuntimeError):
            reg._check_arrays("e", (self.row("x", np.zeros((2, 2)), ["n"]),))
        with self.assertRaises(RuntimeError):
            reg._check_arrays("e", (self.row("x", np.zeros(()), []),))


if __name__ == "__main__":
    unittest.main()
