"""Tests of the NetCDF file of :func:`hwave.results.export` (``fmt="netcdf"``,
written with h5netcdf by ``_netcdf.NetcdfWriter``, read back with xarray):
values and dimensions against ``arrays.npz``, complex pairs, bool and
integer arrays, coordinates (per variable and file-level), the file
without arrays, the namespace check, attributes, the preflight of the
extra and the cleanup after a write error."""
import errno
import importlib.metadata
import os
import shutil
import tempfile
import unittest
import warnings
from pathlib import Path
from unittest import mock

import numpy as np

import hwave.results as hr
from hwave.results import _export
from hwave.results import _netcdf
from tests.results_extras import need
from tests.results_fixtures import copy_fixture

from tests.test_results_export import _load_meta

GLOBAL_KEYS = ["format", "format_version", "content", "metadata_file",
               "complex_rule", "bool_rule"]


class _NetcdfCase(unittest.TestCase):

    def setUp(self):
        tmp = tempfile.mkdtemp(prefix="hwave-export-nc-test-")
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        self.tmp = Path(tmp)

    def export(self, target, name="out", **kwargs):
        dest = self.tmp / name
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            hr.export(target, dest, fmt="netcdf", **kwargs)
        return dest, _load_meta(dest)

    def open(self, dest):
        import xarray as xr
        ds = xr.open_dataset(dest / "arrays.nc", engine="h5netcdf")
        self.addCleanup(ds.close)
        return ds

    def h5(self, dest):
        import h5netcdf
        f = h5netcdf.File(dest / "arrays.nc", "r")
        self.addCleanup(f.close)
        return f

    def assert_nothing_left(self, dest):
        self.assertFalse(os.path.lexists(dest))
        left = [p.name for p in Path(dest).parent.iterdir()
                if p.name.startswith(_export.STAGE_PREFIX)]
        self.assertEqual(left, [])


class TestNetcdfRoundtrip(_NetcdfCase):

    def check_roundtrip(self, fixture, name="out", **kwargs):
        dest, meta = self.export(copy_fixture(fixture), name=name, **kwargs)
        ds = self.open(dest)
        self.assertEqual(sorted(os.listdir(dest)),
                         ["arrays.nc", "arrays.npz", "input", "metadata.json"])
        self.assertEqual(meta["options"]["fmt"], "netcdf")
        for key in GLOBAL_KEYS:
            self.assertIn(key, ds.attrs)
        self.assertEqual(ds.attrs["format"], "hwave-results-export")
        self.assertEqual(ds.attrs["metadata_file"], "metadata.json")
        self.assertNotIn("coordinates", ds.attrs)
        n_vars = 0
        dims = set()
        with np.load(dest / "arrays.npz", allow_pickle=False) as npz:
            self.assertEqual(list(npz.files), list(meta["arrays"]))
            self.assertTrue(meta["arrays"])
            for name, info in meta["arrays"].items():
                with self.subTest(name=name):
                    array = npz[name]
                    dims.update(info["dims"])
                    if np.iscomplexobj(array):
                        pair = info["netcdf"]
                        self.assertEqual(pair, {"real": name + "__real",
                                                "imag": name + "__imag"})
                        re_, im_ = ds[pair["real"]], ds[pair["imag"]]
                        for part, var in (("real", re_), ("imag", im_)):
                            self.assertEqual(var.dtype, array.real.dtype)
                            self.assertEqual(var.attrs["complex_name"], name)
                            self.assertEqual(var.attrs["part"], part)
                            self.assertEqual(list(var.dims), info["dims"])
                            self.assertEqual(var.attrs["units"], info["units"])
                        got = re_.values + 1j * im_.values
                        np.testing.assert_array_equal(got, array)
                        n_vars += 2
                        variables = [re_, im_]
                    else:
                        self.assertEqual(info["netcdf"], {"name": name})
                        var = ds[name]
                        self.assertEqual(var.dtype, array.dtype)
                        self.assertEqual(list(var.dims), info["dims"])
                        self.assertEqual(var.attrs["units"], info["units"])
                        np.testing.assert_array_equal(var.values, array)
                        n_vars += 1
                        variables = [var]
                    for var in variables:
                        self.assertEqual(var.attrs["entry"], info["entry"])
                        self.assertEqual(var.attrs["field"], info["field"])
                    if info["role"] == "coordinate":
                        for var in variables:
                            self.assertIn(var.name, ds.coords)
                            self.assertEqual(var.attrs["hwave_role"], "coordinate")
                        self.assertIn(info["netcdf_coordinate"], ("variable", "file"))
                    else:
                        for var in variables:
                            self.assertIn(var.name, ds.data_vars)
                            self.assertNotIn("hwave_role", var.attrs)
                        self.assertIsNone(info["netcdf_coordinate"])
        self.assertEqual(meta["files"]["arrays.nc"],
                         {"variables": n_vars, "dimensions": len(dims),
                          "writer": "h5netcdf"})
        self.assertEqual(meta["files"]["arrays.npz"], {"members": len(meta["arrays"])})
        self.assertEqual(len(ds.variables), n_vars)
        self.assertEqual(set(ds.sizes), dims)
        # a data variable lists only coordinates whose dimensions are all its
        # own (CF auxiliary coordinates); nothing attaches through one shared
        # dimension
        f = self.h5(dest)
        for vname, var in f.variables.items():
            for cname in var.attrs.get("coordinates", "").split():
                with self.subTest(variable=vname, coordinate=cname):
                    self.assertLessEqual(set(f.variables[cname].dimensions),
                                         set(var.dimensions))
        for vname in ds.data_vars:
            for cname in ds[vname].coords:
                self.assertLessEqual(set(ds[cname].dims), set(ds[vname].dims))
        import h5netcdf, h5py
        self.assertEqual(meta["environment"]["h5netcdf"], h5netcdf.__version__)
        self.assertEqual(meta["environment"]["h5py"], h5py.__version__)
        return dest, meta, ds

    def test_netcdf_roundtrip(self):
        need(self, "export")
        dest, meta, ds = self.check_roundtrip("uhfk_u8")
        self.assertIn("bands__energies", ds.data_vars)
        # r_index [r, basis] is not a coordinate of green [r, spin_i, ...]
        # (no basis dimension there): it is a file-level coordinate
        self.assertEqual(meta["arrays"]["uhfk_green__r_index"]["netcdf_coordinate"],
                         "file")
        self.assertNotIn("uhfk_green__r_index",
                         self.h5(dest).variables["uhfk_green__green__real"]
                         .attrs.get("coordinates", "").split())
        self.assertIn("uhfk_green__r_index", ds.coords)
        dest, meta, ds = self.check_roundtrip("rpa_1orb_reduced", name="rpa")
        values = self.h5(dest).variables["chi0q__values__real"].attrs["coordinates"]
        self.assertEqual(sorted(values.split()),
                         ["chi0q__freq_index", "chi0q__freq_matsubara",
                          "chi0q__freq_values"])
        # q_unit [basis, xyz] shares the basis dimension with q_index and
        # q_fractional [q, basis] but has neither as a coordinate
        self.assertNotIn("coordinates", self.h5(dest).variables["chi0q__q_unit"].attrs)
        self.assertNotIn("chi0q__q_index", ds["chi0q__q_unit"].coords)
        self.assertNotIn("dims_note", ds["chi0q__q_unit"].attrs)
        self.assertEqual(meta["arrays"]["chi0q__q_index"]["netcdf_coordinate"], "file")
        complex_arrays = [n for n, i in meta["arrays"].items() if i["dtype"][1] == "c"]
        self.assertTrue(complex_arrays)
        # the susceptibility's dims_note is an attribute of its data variable
        note = meta["entries"]["chi0q"]["fields"]["dims_note"]
        self.assertIsInstance(note, str)
        self.assertEqual(ds["chi0q__values__real"].attrs["dims_note"], note)
        self.assertNotIn("dims_note", ds["chi0q__q_index"].attrs)

    def test_netcdf_names(self):
        need(self, "export")
        dest, meta = self.export(copy_fixture("uhfk_u8"))
        f = self.h5(dest)
        variables = set(f.variables)
        dimensions = set(f.dimensions)
        self.assertEqual(variables & dimensions, set())
        expected = set()
        for name, info in meta["arrays"].items():
            if info["dtype"][1] == "c":
                expected.update((name + "__real", name + "__imag"))
                for part in ("real", "imag"):
                    var = f.variables[info["netcdf"][part]]
                    self.assertEqual(var.attrs["complex_name"], name)
            else:
                expected.add(name)
        self.assertEqual(variables, expected)
        self.assertEqual(dimensions,
                         {d for info in meta["arrays"].values() for d in info["dims"]})
        attrs = [dict(f.attrs)] + [dict(v.attrs) for v in f.variables.values()]
        for mapping in attrs:
            for key, value in mapping.items():
                self.assertIsNotNone(value, key)

    def test_netcdf_bool_and_int(self):
        need(self, "export")
        dest, meta = self.export(copy_fixture("uhfr_tutorial"))
        ds = self.open(dest)
        self.assertEqual(ds["uhfr_green__mask"].dtype, np.dtype(bool))
        self.assertEqual(ds["uhfr_green__pairs"].dtype, np.dtype(np.int64))
        with np.load(dest / "arrays.npz") as npz:
            np.testing.assert_array_equal(ds["uhfr_green__mask"].values,
                                          npz["uhfr_green__mask"])
        f = self.h5(dest)
        mask = f.variables["uhfr_green__mask"]
        self.assertEqual(mask.dtype, np.dtype(np.int8))
        self.assertEqual(mask.attrs["dtype"], "bool")
        self.assertEqual(f.variables["uhfr_green__pairs"].dtype, np.dtype(np.int64))

    def test_netcdf_coordinate_only(self):
        need(self, "export")
        dest, meta = self.export(copy_fixture("uhfk_cdw_legacy"), legacy=True,
                                 include=["uhfk_green"])
        self.assertNotIn("uhfk_green__green", meta["arrays"])
        info = meta["arrays"]["uhfk_green__r_index"]
        self.assertEqual(info["netcdf_coordinate"], "file")
        f = self.h5(dest)
        # the sublattice green [r_sub, spin_i, ...] has no basis dimension
        # either, so sublattice__r_index is file-level too
        self.assertEqual(f.attrs["coordinates"].split(),
                         ["uhfk_green__r_index", "uhfk_green__sublattice__r_index"])
        self.assertEqual(f.variables["uhfk_green__r_index"].attrs["hwave_role"],
                         "coordinate")
        for var in f.variables.values():
            self.assertNotIn("uhfk_green__r_index", var.attrs.get("coordinates", ""))
        ds = self.open(dest)
        self.assertIn("uhfk_green__r_index", ds.coords)
        self.assertNotIn("uhfk_green__r_index", ds.data_vars)
        self.assertNotIn("coordinates", ds.attrs)
        # with the green function present, r_index [r, basis] is still not
        # one of its coordinates (green has no basis dimension)
        dest, meta = self.export(copy_fixture("uhfk_cdw"), name="plain",
                                 include=["uhfk_green"])
        self.assertEqual(meta["arrays"]["uhfk_green__r_index"]["netcdf_coordinate"],
                         "file")
        self.assertIn("uhfk_green__r_index", self.h5(dest).attrs["coordinates"].split())

    def test_netcdf_no_arrays(self):
        need(self, "export")
        toml = copy_fixture("uhfk_u8")
        dest, meta = self.export(toml.parent / "output")
        self.assertEqual(meta["arrays"], {})
        self.assertEqual(meta["files"]["arrays.nc"],
                         {"variables": 0, "dimensions": 0, "writer": "h5netcdf"})
        self.assertEqual(meta["files"]["arrays.npz"], {"members": 0})
        with np.load(dest / "arrays.npz") as npz:
            self.assertEqual(list(npz.files), [])
        ds = self.open(dest)
        self.assertEqual(len(ds.variables), 0)
        self.assertEqual(list(ds.attrs), GLOBAL_KEYS)
        self.assertEqual(ds.attrs["content"], "run")
        self.assertEqual(int(ds.attrs["format_version"]), 1)

    def test_netcdf_failure_cleans(self):
        need(self, "export")
        import h5netcdf
        toml = copy_fixture("uhfk_u8")
        for strict in (False, True):
            with self.subTest(strict=strict):
                dest = self.tmp / "out{}".format(int(strict))
                with mock.patch.object(h5netcdf.File, "create_variable",
                                       side_effect=OSError(errno.ENOSPC, "full")):
                    with self.assertRaises(OSError) as cm:
                        hr.export(toml, dest, fmt="netcdf", strict=strict)
                self.assertEqual(cm.exception.errno, errno.ENOSPC)
                self.assert_nothing_left(dest)

    def test_netcdf_missing_extra(self):
        real = importlib.metadata.version

        def version(name):
            if name == "h5netcdf":
                raise importlib.metadata.PackageNotFoundError(name)
            return real(name)

        def fail(*args, **kwargs):
            raise AssertionError("the run was opened")

        toml = copy_fixture("uhfk_u8")
        dest = self.tmp / "out"
        with mock.patch.object(importlib.metadata, "version", version), \
                mock.patch.object(hr.Run, "__init__", fail), \
                mock.patch.object(_export, "open_run", fail), \
                mock.patch.object(_export, "inventory", fail):
            with self.assertRaises(ImportError) as cm:
                hr.export(toml, dest, fmt="netcdf")
        self.assertIn("h5netcdf is missing", str(cm.exception))
        self.assertIn('pip install -U "h5netcdf>=1.8.0,<2"', str(cm.exception))
        self.assertIn("hwave[export]", str(cm.exception))
        self.assert_nothing_left(dest)


class _Spec:
    """A minimal array spec for the writer's own tests."""

    def __init__(self, field, dims, role="data", units="dimensionless"):
        self.field, self.dims, self.role, self.units = field, tuple(dims), role, units
        self.description = ""


class TestNetcdfWriter(_NetcdfCase):

    def writer(self, attrs=None):
        attrs = {"format": "x", "format_version": 1} if attrs is None else attrs
        w = _netcdf.NetcdfWriter(self.tmp / "a.nc", attrs)
        self.addCleanup(w.close)
        return w

    def test_none_attribute_rejected(self):
        need(self, "export")
        with self.assertRaises(TypeError):
            _netcdf.NetcdfWriter(self.tmp / "a.nc", {"format": None})
        for bad in (True, 1.5, b"x", [1]):
            with self.subTest(bad=bad), self.assertRaises(TypeError):
                _netcdf.NetcdfWriter(self.tmp / "b.nc", {"format": bad})
        w = self.writer()
        spec = _Spec("a", ["n"])
        bad_spec = _Spec("b", ["n"], units=None)
        with self.assertRaises(TypeError):
            w.write_entry("e", [("e__b", np.zeros(2), bad_spec, None, None)])
        # the attributes are checked before the entry's dimensions are created
        self.assertNotIn("e__dim_n", w._file.dimensions)
        # optional attributes given as None are omitted
        records = w.write_entry("f", [("f__a", np.zeros(2), spec, "c", None)],
                                dims_notes=None)
        self.assertEqual(records, {"f__a": {"netcdf": {"name": "f__a"},
                                            "netcdf_coordinate": None}})

    def test_attribute_failure_closes_file(self):
        # a global attribute that cannot be written closes the file it
        # opened before the error propagates
        closed = []

        class Attrs(dict):
            def __setitem__(self, key, value):
                raise OSError(errno.ENOSPC, "full")

        class File:
            def __init__(self, path, mode):
                self.attrs = Attrs()

            def close(self):
                closed.append(True)

        fake = mock.Mock(File=File)
        with mock.patch.object(_netcdf._optional, "require", return_value=fake):
            with self.assertRaises(OSError) as cm:
                _netcdf.NetcdfWriter(self.tmp / "a.nc", {"format": "x"})
        self.assertEqual(cm.exception.errno, errno.ENOSPC)
        self.assertEqual(closed, [True])

    def test_attribute_failure_survives_close_failure(self):
        # when closing fails too, the attribute error is the one raised
        class Attrs(dict):
            def __setitem__(self, key, value):
                raise OSError(errno.ENOSPC, "full")

        class File:
            def __init__(self, path, mode):
                self.attrs = Attrs()

            def close(self):
                raise OSError(errno.EIO, "close failed")

        fake = mock.Mock(File=File)
        with mock.patch.object(_netcdf._optional, "require", return_value=fake):
            with self.assertRaises(OSError) as cm:
                _netcdf.NetcdfWriter(self.tmp / "a.nc", {"format": "x"})
        self.assertEqual(cm.exception.errno, errno.ENOSPC)

    def test_close_abort_writes_nothing(self):
        # close(abort=True) closes without writing the file-level
        # coordinates, so a failing write cannot hide the original error
        closed = []

        class Attrs(dict):
            def __setitem__(self, key, value):
                if key == "coordinates":
                    raise OSError(errno.EIO, "io")
                super().__setitem__(key, value)

        class File:
            def __init__(self, path, mode):
                self.attrs = Attrs()

            def close(self):
                closed.append(True)

        fake = mock.Mock(File=File)
        with mock.patch.object(_netcdf._optional, "require", return_value=fake):
            w = _netcdf.NetcdfWriter(self.tmp / "a.nc", {"format": "x"})
            w._file_coordinates.append("e__c")
            w.close(abort=True)
            self.assertEqual(closed, [True])
            self.assertNotIn("coordinates", w._file.attrs)
            w2 = _netcdf.NetcdfWriter(self.tmp / "b.nc", {"format": "x"})
            w2._file_coordinates.append("e__c")
            with self.assertRaises(OSError):
                w2.close()
            self.assertEqual(closed, [True, True])

    def test_export_aborts_writer_on_error(self):
        need(self, "export")
        calls = []
        real = _netcdf.NetcdfWriter.close

        def close(self, *, abort=False):
            calls.append(abort)
            return real(self, abort=abort)

        import h5netcdf
        dest = self.tmp / "out"
        with mock.patch.object(_netcdf.NetcdfWriter, "close", close), \
                mock.patch.object(h5netcdf.File, "create_variable",
                                  side_effect=OSError(errno.ENOSPC, "full")):
            with self.assertRaises(OSError):
                hr.export(copy_fixture("uhfk_u8"), dest, fmt="netcdf")
        self.assertEqual(calls, [True])
        self.assert_nothing_left(dest)

    def test_zero_length_dimension(self):
        need(self, "export")
        import xarray as xr
        w = self.writer()
        w.write_entry("e", [("e__a", np.zeros((0, 2)), _Spec("a", ["n", "m"]), None, None)])
        w.close()
        with xr.open_dataset(self.tmp / "a.nc", engine="h5netcdf") as ds:
            self.assertEqual(ds["e__a"].shape, (0, 2))
            self.assertEqual(ds.sizes["e__dim_n"], 0)

    def test_namespace_collision(self):
        need(self, "export")
        w = self.writer()
        spec = _Spec("a", ["n"])
        w.write_entry("e", [("e__a", np.zeros(2), spec, None, None)])
        # a variable already written
        with self.assertRaises(RuntimeError):
            w.write_entry("e", [("e__a", np.zeros(2), spec, None, None)])
        # a dimension already written (another entry's dims are never shared)
        with self.assertRaises(RuntimeError):
            w.write_entry("g", [("e__dim_n", np.zeros(2), _Spec("x", ["m"]), None, None)])
        # a name a complex pair would take is reserved (the pair is then unique)
        z = np.zeros(2, complex)
        with self.assertRaisesRegex(ValueError, "reserved part 'real'"):
            w.write_entry("h", [("h__a", z, spec, None, None),
                                ("h__a__real", np.zeros(2), spec, None, None)])
        # one name twice within an entry
        with self.assertRaises(RuntimeError):
            w.write_entry("i", [("i__a", z, spec, None, None),
                                ("i__a", z, spec, None, None)])
        # one dimension with two lengths
        with self.assertRaises(RuntimeError):
            w.write_entry("k", [("k__a", np.zeros(2), spec, None, None),
                                ("k__b", np.zeros(3), _Spec("b", ["n"]), None, None)])
        # a name outside the grammar is refused before anything is written
        with self.assertRaises(ValueError):
            w.write_entry("m", [("m__A", np.zeros(2), spec, None, None)])
        with self.assertRaises(ValueError):
            w.write_entry("p", [("p__x__imag", np.zeros(2), spec, None, None)])
        w.close()
        import h5netcdf
        with h5netcdf.File(self.tmp / "a.nc", "r") as f:
            self.assertEqual(set(f.variables), {"e__a"})
            self.assertEqual(set(f.dimensions), {"e__dim_n"})


class TestNetcdfShared(_NetcdfCase):
    """Masks, arrays without a unit and the array store's cleanup, the parts
    of the writer the export of a scan table uses."""

    def test_netcdf_mask_only_for_masks(self):
        need(self, "export")
        from hwave.results import _export_registry as reg
        self.assertEqual(reg.ROLE_MASK, "mask")
        self.assertEqual(reg.missing_name("s__a"), "s__a__missing")
        for bad in ("s__a__missing", "s__real", "s", "s__A", None):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                reg.missing_name(bad)
        # the registry never makes a static or dynamic name ending with missing
        with self.assertRaises(ValueError):
            reg.array_name("s", "a__missing")
        with self.assertRaises(ValueError):
            reg.array_name("s", "a", "missing")
        _netcdf._check_name("s__a__missing", mask=True)
        for name, mask in (("s__a__missing", False), ("s__a", True),
                           ("s__missing", True), ("s__real__missing", True),
                           ("s__a__imag__missing", True)):
            with self.subTest(name=name, mask=mask), self.assertRaises(ValueError):
                _netcdf._check_name(name, mask=mask)

        data = _Spec("a", ["row"])
        mask = _Spec("a__missing", ["row"], role="mask")
        values = np.array([1, 0, 3])
        missing = np.array([False, True, False])
        w = _netcdf.NetcdfWriter(self.tmp / "m.nc", {"format": "x"})
        self.addCleanup(w.close)
        # a mask role only for a name ending with missing, a missing name
        # only for a mask
        with self.assertRaisesRegex(ValueError, "reserved part 'missing'"):
            w.write_entry("s", [("s__a", values, data, None, None),
                                ("s__a__missing", missing, data, None, None)])
        with self.assertRaises(ValueError):
            w.write_entry("s", [("s__a", values, data, None, None),
                                ("s__b", missing, mask, None, None)])
        # a mask is bool and masks an array of its own entry
        with self.assertRaises(RuntimeError):
            w.write_entry("s", [("s__a", values, data, None, None),
                                ("s__a__missing", missing.astype(int), mask, None, None)])
        with self.assertRaises(RuntimeError):
            w.write_entry("s", [("s__a__missing", missing, mask, None, None)])
        self.assertEqual(w.variables, 0)
        self.assertEqual(w.dimensions, 0)
        records = w.write_entry("s", [("s__a", values, data, None, None),
                                      ("s__a__missing", missing, mask, None, None)])
        self.assertEqual(records["s__a__missing"],
                         {"netcdf": {"name": "s__a__missing"}, "netcdf_coordinate": None})
        w.close()
        f = self.h5file(self.tmp / "m.nc")
        var = f.variables["s__a__missing"]
        self.assertEqual(var.dtype, np.int8)
        self.assertEqual(dict(var.attrs), {
            "units": "dimensionless", "entry": "s", "field": "a__missing",
            "description": "", "mask_of": "s__a", "dtype": "bool"})
        np.testing.assert_array_equal(var[...], missing.astype(np.int8))
        self.assertNotIn("mask_of", f.variables["s__a"].attrs)
        import xarray as xr
        with xr.open_dataset(self.tmp / "m.nc", engine="h5netcdf") as ds:
            self.assertEqual(ds["s__a__missing"].dtype, np.bool_)
            np.testing.assert_array_equal(ds["s__a__missing"].values, missing)

    def test_netcdf_units_none_omitted(self):
        need(self, "export")
        w = _netcdf.NetcdfWriter(self.tmp / "u.nc", {"format": "x"}, units_required=False)
        self.addCleanup(w.close)
        w.write_entry("s", [("s__a", np.zeros(2), _Spec("a", ["row"], units=None),
                             None, None),
                            ("s__b", np.zeros(2), _Spec("b", ["row"]), None, None)])
        w.close()
        f = self.h5file(self.tmp / "u.nc")
        self.assertNotIn("units", f.variables["s__a"].attrs)
        self.assertEqual(list(f.variables["s__a"].attrs),
                         ["entry", "field", "description"])
        self.assertEqual(f.variables["s__b"].attrs["units"], "dimensionless")
        # a run export keeps requiring a unit on every array
        w2 = _netcdf.NetcdfWriter(self.tmp / "v.nc", {"format": "x"})
        self.addCleanup(w2.close)
        with self.assertRaises(TypeError):
            w2.write_entry("s", [("s__a", np.zeros(2), _Spec("a", ["row"], units=None),
                                  None, None)])

    def test_store_netcdf_global_attr_failure(self):
        need(self, "export")
        import h5netcdf
        import h5py
        dest = self.tmp / "out"

        def open_files():
            return len(h5py.h5f.get_obj_ids(types=h5py.h5f.OBJ_FILE))

        before = open_files()
        with mock.patch.object(h5netcdf.attrs.Attributes, "__setitem__",
                               side_effect=OSError(errno.ENOSPC, "full")):
            with self.assertRaises(OSError) as cm:
                hr.export(copy_fixture("uhfk_u8"), dest, fmt="netcdf")
        self.assertEqual(cm.exception.errno, errno.ENOSPC)
        self.assert_nothing_left(dest)
        self.assertEqual(open_files(), before)

    def test_store_close_idempotent_netcdf(self):
        need(self, "export")
        stage = self.tmp / "stage"
        stage.mkdir()
        from hwave.results import _export_registry as reg
        spec = reg.ArraySpec(field="a", dims=("n",), units="dimensionless")
        store = _export._ArrayStore(stage, "netcdf", "scan")
        store.write("s", [("s__a", np.arange(3.0), spec, None, None)])
        self.assertEqual(store.records["s__a"]["netcdf"], {"name": "s__a"})
        files = store.close()
        self.assertEqual(files, {"arrays.npz": {"members": 1},
                                 "arrays.nc": {"variables": 1, "dimensions": 1,
                                               "writer": "h5netcdf"}})
        self.assertIs(store.close(), files)
        store.abort()
        f = self.h5(stage)
        self.assertEqual(f.attrs["content"], "scan")

    def h5file(self, path):
        import h5netcdf
        f = h5netcdf.File(path, "r")
        self.addCleanup(f.close)
        return f


if __name__ == "__main__":
    unittest.main()
