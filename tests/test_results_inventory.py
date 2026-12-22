"""Tests of :func:`hwave.results.inventory` (``hwave.results._inventory``): the outputs of a run listed from
their headers, 0-d markers and text heads, without loading an array, and
the versioned ``hwave-results-inventory`` dictionary."""
import builtins
import contextlib
import dataclasses
import io
import json
import mmap
import os
import shutil
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest import mock

import numpy as np

import hwave.results as results
from hwave.results import (
    Inventory, InventoryEntry, MemberInfo, ScfStatus, inventory, open_run)
from hwave.results import _io
from hwave.results import to_jsonable
from hwave.solver.npy_header import read_npy_header
from tests.results_fixtures import assert_deep_frozen, copy_fixture, fixture

#: the bound of every 0-d read and of a text head (+1 byte to see the end)
LIMIT = 65536 + 1

TOP_KEYS = ["schema", "schema_version", "reader_version", "path_base", "run",
            "entries", "unclaimed", "status", "status_error", "meta"]
RUN_KEYS = ["input_path", "mode", "spin_orbital", "config_source", "base_dir_source",
            "root", "output_dir", "outputs", "candidates",
            "run_record_path", "ignored_keys", "producer_conflict"]
ENTRY_KEYS = ["key", "path", "outside_base", "target", "exists", "size", "mtime_ns",
              "kind", "members", "scalars", "sidecars", "problems"]
KIND_KEYS = ["kind", "key", "producers", "format", "evidence", "meta"]
STATUS_KEYS = [f.name for f in dataclasses.fields(ScfStatus)] + ["outside_base"]
META_KEYS = ["reader_version", "payload_loaded", "status_note", "searched_dirs",
             "unlisted_dirs"]


# ------------------------------------------------------------ instrumentation


class _Counting:
    """A file object that records the largest number of bytes (or
    characters) returned by one opening of a file."""

    def __init__(self, fh, key, log):
        self._fh, self._key, self._log, self._n = fh, key, log, 0

    def _count(self, n):
        self._n += n
        self._log[self._key] = max(self._log.get(self._key, 0), self._n)

    def read(self, *args):
        data = self._fh.read(*args)
        self._count(len(data))
        return data

    def read1(self, *args):
        data = self._fh.read1(*args)
        self._count(len(data))
        return data

    def readinto(self, buf):
        n = self._fh.readinto(buf)
        self._count(n or 0)
        return n

    def readline(self, *args):
        data = self._fh.readline(*args)
        self._count(len(data))
        return data

    def __iter__(self):
        return iter(self.readline, self._fh.read(0))

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self._fh.close()

    def __getattr__(self, name):
        return getattr(self._fh, name)


def _data_offsets(paths):
    """``{(file, member): offset of the data}`` of every ``.npy`` member of
    the archives and of every ``.npy`` file in ``paths`` (member None), and
    the set of the 0-d members."""
    offsets, scalars = {}, set()
    for path in paths:
        if path.suffix == ".npz":
            with zipfile.ZipFile(path) as zf:
                for entry in zf.namelist():
                    with zf.open(entry) as fh:
                        header = read_npy_header(fh)
                        offsets[(str(path), entry)] = fh.tell()
                    if tuple(header.shape) == ():
                        scalars.add((str(path), entry))
        elif path.suffix == ".npy":
            with open(path, "rb") as fh:
                read_npy_header(fh)
                offsets[(str(path), None)] = fh.tell()
    return offsets, scalars


@contextlib.contextmanager
def read_log():
    """Record the bytes read through the real read paths: every member
    stream of ``zipfile.ZipFile.open``, every file opened with ``open``
    / ``io.open`` (``.npz`` files, read through the zip layer, excluded)
    and every ``os.read`` on a descriptor from ``os.open``. ``numpy.load``,
    ``NpzFile.__getitem__``, ``numpy.fromfile``, ``numpy.memmap`` and
    ``mmap.mmap`` (reads that bypass the counters) fail, and
    ``numpy.lib.format.read_array`` is accepted only on a stream whose
    header has shape ``()``."""
    log = {}
    zopen = zipfile.ZipFile.open
    fopen = io.open
    os_open, os_read = os.open, os.read
    descriptors, counts = {}, {}
    read_array = np.lib.format.read_array

    def raw_open(path, flags, *args, **kwargs):
        fd = os_open(path, flags, *args, **kwargs)
        descriptors[fd] = os.fspath(path)
        counts[fd] = 0
        return fd

    def raw_read(fd, n):
        data = os_read(fd, n)
        if fd in descriptors and not descriptors[fd].endswith(".npz"):
            counts[fd] += len(data)
            key = (descriptors[fd], None)
            log[key] = max(log.get(key, 0), counts[fd])
        return data

    def zip_member(self, name, mode="r", *args, **kwargs):
        fh = zopen(self, name, mode, *args, **kwargs)
        if mode != "r":
            return fh
        entry = name.filename if isinstance(name, zipfile.ZipInfo) else name
        return _Counting(fh, (str(self.filename), entry), log)

    def plain(file, mode="r", *args, **kwargs):
        fh = fopen(file, mode, *args, **kwargs)
        if isinstance(file, int) or "r" not in mode or "+" in mode \
                or str(file).endswith(".npz"):
            return fh
        return _Counting(fh, (os.fspath(file), None), log)

    def guarded(fp, *args, **kwargs):
        if isinstance(fp, io.BytesIO):
            copy = io.BytesIO(fp.getvalue())
            copy.seek(fp.tell())
            if read_npy_header(copy).shape != ():
                raise AssertionError("read_array of an array that is not 0-d")
        return read_array(fp, *args, **kwargs)

    def refused(*args, **kwargs):
        raise AssertionError("an array payload was loaded")

    with mock.patch.object(zipfile.ZipFile, "open", zip_member), \
            mock.patch.object(builtins, "open", plain), \
            mock.patch.object(io, "open", plain), \
            mock.patch.object(os, "open", raw_open), \
            mock.patch.object(os, "read", raw_read), \
            mock.patch.object(np.lib.format, "read_array", guarded), \
            mock.patch.object(np, "load", refused), \
            mock.patch.object(np, "fromfile", refused), \
            mock.patch.object(np, "memmap", refused), \
            mock.patch.object(mmap, "mmap", refused), \
            mock.patch.object(np.lib.npyio.NpzFile, "__getitem__", refused):
        yield log


class _Case(unittest.TestCase):

    def tmpdir(self):
        path = Path(tempfile.mkdtemp()).resolve()
        self.addCleanup(shutil.rmtree, path, ignore_errors=True)
        return path

    def by_key(self, inv):
        return {e.key: e for e in inv.entries}

    def by_name(self, entries):
        return {e.path.name: e for e in entries}

    def assertPayloadFree(self, target):
        """inventory(target) reads data bytes only of the bounded 0-d
        members: every other ``.npy`` member and file is read up to its
        header at most; at least one 0-d member is read."""
        root = Path(target).resolve()
        root = root if root.is_dir() else root.parent
        files = sorted(p for p in root.rglob("*") if p.is_file())
        offsets, scalar_members = _data_offsets(files)
        self.assertTrue(scalar_members, "the fixture has no 0-d member")
        with read_log() as log:
            inv = inventory(target)
        self.assertIs(inv.meta["payload_loaded"], False)
        read_scalars = 0
        for (path, member), nbytes in log.items():
            if (path, member) in offsets:
                if (path, member) in scalar_members:
                    self.assertLessEqual(nbytes, LIMIT, (path, member))
                    read_scalars += nbytes > offsets[(path, member)]
                else:
                    self.assertLessEqual(nbytes, offsets[(path, member)],
                                         "data read from {} {}".format(path, member))
            elif member is not None:
                self.fail("a member of an archive outside the tree was read: "
                          "{} {}".format(path, member))
            elif not path.endswith(".toml"):
                self.assertLessEqual(nbytes, LIMIT, path)
        npz_reads = [k for k in log if k[1] is not None]
        self.assertTrue(npz_reads, "the instrumentation saw no archive read")
        self.assertGreater(read_scalars, 0)
        return inv


# ------------------------------------------------------------------- UHFk


class TestInventoryUHFk(_Case):
    """uhfk_u8."""

    @classmethod
    def setUpClass(cls):
        cls.toml = fixture("uhfk_u8").resolve()
        cls.out = cls.toml.parent / "output"

    def copy(self):
        toml = copy_fixture("uhfk_u8").resolve()
        return toml, toml.parent / "output"

    def test_uhfk_inventory(self):
        inv = inventory(self.toml)
        run = open_run(self.toml)
        self.assertEqual([e.key for e in inv.entries], sorted(run.outputs))
        expected = {"energy": "energy", "eigen": "uhfk_eigen", "green": "uhfk_green",
                    "scf_status": "scf_status", "print_check": "print_check"}
        for entry in inv.entries:
            self.assertEqual(entry.path, run.outputs[entry.key])
            self.assertEqual(entry.kind.kind, expected[entry.key])
            self.assertTrue(entry.exists)
            self.assertEqual(entry.size, os.stat(entry.path).st_size)
            self.assertEqual(entry.mtime_ns, os.stat(entry.path).st_mtime_ns)
            self.assertIsNone(entry.target)
            self.assertEqual(entry.problems, (), entry.key)
        green = self.by_key(inv)["green"]
        shape, dtype = _io.member_headers(green.path)["green"]
        self.assertEqual(green.members["green"],
                         MemberInfo(shape=shape, dtype=dtype.str, structured=False))
        self.assertEqual(green.scalars["momentum_convention"], "e_plus_ikR")
        self.assertNotIn("green", green.scalars)
        self.assertEqual(self.by_key(inv)["energy"].members, {})
        self.assertEqual(inv.status.status, "converged")
        self.assertIsNone(inv.status_error)
        self.assertEqual(inv.unclaimed, ())
        self.assertEqual(inv.meta["searched_dirs"], (run.output_dir,))
        self.assertIs(inv.meta["payload_loaded"], False)
        self.assertEqual(inv.meta["reader_version"], results.READER_VERSION)
        self.assertIsNone(inv.meta["status_note"])
        self.assertEqual(inv.run.input_path, run.input_path)

    def test_config_free_inventory(self):
        toml, out = self.copy()
        toml.unlink()
        inv = inventory(toml.parent)
        self.assertTrue(inv.run.config_free)
        unclaimed = {e.path for e in inv.unclaimed}
        self.assertTrue(set(inv.run.meta["unmapped"]) <= unclaimed)
        self.assertIn(toml.parent / "coulombintra.dat", unclaimed)
        listed = {e.path for e in inv.entries} | unclaimed
        for where in inv.run.meta["searched_dirs"]:
            for path in where.iterdir():
                if path.is_file():
                    self.assertIn(path, listed)
        self.assertEqual(set(inv.meta["searched_dirs"]), {toml.parent, out})
        self.assertEqual({e.key for e in inv.entries}, set(inv.run.candidates))
        self.assertEqual(inv.status.status, "converged")
        self.assertTrue(inv.status.meta["config_unchecked"])
        for entry in inv.unclaimed:
            self.assertIsNone(entry.key)

    def test_configured_not_written(self):
        toml, out = self.copy()
        (out / "energy.dat").unlink()
        inv = inventory(toml)
        energy = self.by_key(inv)["energy"]
        self.assertIs(energy.exists, False)
        self.assertIsNone(energy.size)
        self.assertIsNone(energy.mtime_ns)
        self.assertIsNone(energy.kind)
        self.assertEqual(energy.problems, ("configured, not written",))
        self.assertEqual(inv.status.status, "converged")

    def test_kind_mismatch_problem(self):
        toml, out = self.copy()
        shutil.copyfile(out / "eigen.dat.npz", out / "green.dat.npz")
        green = self.by_key(inventory(toml))["green"]
        self.assertEqual(green.kind.kind, "uhfk_eigen")
        self.assertIn("the content is uhfk_eigen, not the green output", green.problems)

    def test_unclaimed_files(self):
        toml, out = self.copy()
        (out / "notes.txt").write_text("a note\n")
        shutil.copyfile(fixture("rpa_1orb_reduced").parent / "output" / "chiq.npz",
                        out / "chiq.npz")
        inv = inventory(toml)
        unclaimed = self.by_name(inv.unclaimed)
        self.assertEqual(sorted(unclaimed), ["chiq.npz", "notes.txt"])
        self.assertEqual(unclaimed["notes.txt"].kind.kind, "text_unknown")
        self.assertEqual(unclaimed["chiq.npz"].kind.kind, "chiq")
        self.assertIn("chiq", unclaimed["chiq.npz"].members)
        self.assertEqual([e.path for e in inv.unclaimed],
                         sorted((e.path for e in inv.unclaimed), key=str))

    def test_status_error_kept(self):
        toml, out = self.copy()
        status = out / "scf_status.dat"
        status.write_text(status.read_text().replace("converged = true",
                                                     "converged = maybe"))
        inv = inventory(toml)
        self.assertIsNone(inv.status)
        self.assertTrue(inv.status_error.startswith("UnsupportedLayoutError: "),
                        inv.status_error)

    def test_status_not_read_with_omitted_scalars(self):
        toml, out = self.copy()
        path = out / "green.dat.npz"
        with np.load(path) as data:
            members = {name: data[name] for name in data.files}
        members["extra"] = np.zeros((), dtype=[("a", "<f8")])
        with open(path, "wb") as fh:
            np.savez(fh, **members)
        inv = inventory(toml)
        self.assertIsNone(inv.status)
        self.assertTrue(inv.status_error.startswith("not read: green.dat.npz"),
                        inv.status_error)
        self.assertIn("info: 0-d member 'extra' not read (dtype [('a', '<f8')] not "
                      "read)", self.by_key(inv)["green"].problems)

    def test_open_output_symlink_listed_once(self):
        toml, out = self.copy()
        elsewhere = self.tmpdir()
        os.replace(out / "energy.dat", elsewhere / "energy.dat")
        os.symlink(elsewhere / "energy.dat", out / "energy.dat")
        inv = inventory(results.open_output(out / "energy.dat"))
        energy = self.by_key(inv)["energy"]
        self.assertEqual(energy.path, out / "energy.dat")
        self.assertEqual(energy.target, elsewhere / "energy.dat")
        self.assertNotIn(out / "energy.dat", [e.path for e in inv.unclaimed])
        self.assertNotIn(elsewhere / "energy.dat", [e.path for e in inv.unclaimed])
        record = {e["key"]: e for e in inv.to_dict()["entries"]}["energy"]
        self.assertEqual(record["path"], "energy.dat")
        self.assertIs(record["outside_base"], True)
        # the same entry as through discover_run
        toml.unlink()
        via_dir = self.by_key(inventory(toml.parent))["energy"]
        self.assertEqual((via_dir.path, via_dir.target), (energy.path, energy.target))

    def test_status_reader_oserror_kept(self):
        module = sys.modules["hwave.results._inventory"]
        with mock.patch.object(module, "read_scf_status",
                               side_effect=PermissionError(13, "denied")):
            inv = inventory(self.toml)
        self.assertIsNone(inv.status)
        self.assertTrue(inv.status_error.startswith("PermissionError"), inv.status_error)

    def test_unlisted_dir_text_follows_path_rule(self):
        module = sys.modules["hwave.results._inventory"]
        out = self.out

        def unlistable(where):
            raise results.MissingConfigError("cannot list {} (PermissionError: x)"
                                             .format(where), path=where)

        with mock.patch.object(module, "_regular_files", unlistable):
            inv = inventory(self.toml)
        self.assertIn(str(out), inv.meta["unlisted_dirs"])
        d = inv.to_dict()
        self.assertEqual(d["meta"]["unlisted_dirs"],
                         {"output": "cannot list output (PermissionError: x)"})

    def test_toml_that_is_not_an_input(self):
        tmp = self.tmpdir()
        path = tmp / "input.toml"
        path.write_text('[Mode]\nmode = "UHFk"\n')
        inv = inventory(path)
        self.assertIsNone(inv.run)
        (entry,) = inv.unclaimed
        self.assertEqual([p for p in entry.problems if p.startswith("info: listed as")],
                         ["info: listed as a file, not opened as an H-wave input: not an "
                          "input: the solver matches [mode] with its exact case"])
        path.write_text("[mode\n")
        (entry,) = inventory(path).unclaimed
        self.assertTrue([p for p in entry.problems if "not valid TOML" in p])

    def test_run_targets(self):
        inv = inventory(results.open_output(self.out / "energy.dat"))
        self.assertTrue(inv.run.config_free)
        self.assertEqual(inv.status.status, "converged")
        tmp = self.tmpdir()
        shutil.copyfile(self.out / "energy.dat", tmp / "energy.dat")
        inv = inventory(results.open_output(tmp / "energy.dat"))
        self.assertIsNone(inv.status)
        self.assertIsNone(inv.status_error)
        self.assertEqual(inv.meta["status_note"],
                         "no status output was found among the files of the run")
        with self.assertRaises(results.MissingConfigError):
            inventory(open_run(self.toml), base_dir=self.toml.parent)
        with self.assertRaises(ValueError):
            inventory(self.out / "energy.dat", base_dir=self.toml.parent)

    def test_package_names(self):
        from hwave.results import inventory as function, to_jsonable as convert
        self.assertTrue(callable(function))
        self.assertIs(function, results.inventory)
        self.assertTrue(callable(convert))
        self.assertEqual(convert(float("nan")), "nan")
        self.assertEqual(results.INVENTORY_SCHEMA, "hwave-results-inventory")
        self.assertEqual(results.INVENTORY_SCHEMA_VERSION, 1)
        for name in ("inventory", "to_jsonable", "Inventory", "InventoryEntry",
                     "MemberInfo", "INVENTORY_SCHEMA", "INVENTORY_SCHEMA_VERSION"):
            self.assertIn(name, results.__all__)
        self.assertIsInstance(function(self.out / "energy.dat"), Inventory)

    def test_symlink_inside_base(self):
        toml, out = self.copy()
        inside = toml.parent / "energy_copy.dat"
        shutil.copyfile(out / "energy.dat", inside)
        (out / "energy.dat").unlink()
        os.symlink(inside, out / "energy.dat")
        inv = inventory(toml)
        energy = self.by_key(inv)["energy"]
        self.assertEqual(energy.target, inside)
        self.assertEqual(energy.problems, ())
        record = {e["key"]: e for e in inv.to_dict()["entries"]}["energy"]
        self.assertEqual(record["target"], "energy_copy.dat")
        self.assertIs(record["outside_base"], False)

    def test_directory_and_file_targets(self):
        self.assertEqual(inventory(self.toml.parent).to_dict(),
                         inventory(self.toml).to_dict())
        inv = inventory(self.out / "energy.dat")
        self.assertIsNone(inv.run)
        self.assertIsNone(inv.status)
        self.assertEqual(len(inv.entries), 1)
        self.assertEqual(inv.unclaimed, ())
        self.assertEqual(inv.entries[0].key, "energy")
        self.assertEqual(inv.entries[0].kind.kind, "energy")
        self.assertEqual(inv.to_dict()["path_base"], self.out.resolve().as_posix())
        self.assertEqual(inv.to_dict()["entries"][0]["path"], "energy.dat")
        with self.assertRaises(ValueError):
            inventory(self.out / "energy.dat", input_file="input.toml")
        with self.assertRaises(ValueError):
            inventory(open_run(self.toml), input_file="input.toml")
        with self.assertRaises(results.MissingOutputError):
            inventory(self.out / "absent.dat")

    def test_inventory_of_unreadable_file(self):
        tmp = self.tmpdir()
        truncated = tmp / "truncated.npz"
        raw = (self.out / "green.dat.npz").read_bytes()
        truncated.write_bytes(raw[: len(raw) // 2])
        uhfr_green = fixture("uhfr_tutorial").parent / "output" / "green.dat"
        for path, kind in ((truncated, "npz_unreadable"), (uhfr_green, "index_value_text")):
            inv = inventory(path)
            self.assertIsNone(inv.run)
            self.assertEqual(inv.entries, ())
            self.assertEqual(len(inv.unclaimed), 1)
            self.assertEqual(inv.unclaimed[0].kind.kind, kind)
            json.dumps(inv.to_dict(), sort_keys=True, allow_nan=False)
        problems = inventory(truncated).unclaimed[0].problems
        self.assertTrue(any(p.startswith("npz_unreadable: ") for p in problems), problems)
        self.assertTrue(any(str(tmp) in p for p in problems), problems)
        d = inventory(truncated).to_dict()
        record = d["unclaimed"][0]
        texts = record["problems"] + [record["kind"]["meta"]["error"]]
        for text in texts:
            self.assertNotIn(d["path_base"], text)
            self.assertNotIn(str(tmp), text)
        self.assertTrue(any("truncated.npz" in t for t in texts), texts)

    def test_symlink_target_recorded(self):
        toml, out = self.copy()
        outside = self.tmpdir() / "energy_copy.dat"
        shutil.copyfile(out / "energy.dat", outside)
        (out / "energy.dat").unlink()
        os.symlink(outside, out / "energy.dat")
        inv = inventory(toml)
        energy = self.by_key(inv)["energy"]
        self.assertEqual(energy.path, out / "energy.dat")
        self.assertEqual(energy.target, outside.resolve())
        self.assertEqual(energy.kind.kind, "energy")
        self.assertIn("info: symlink to a file outside the run directory",
                      energy.problems)
        record = {e["key"]: e for e in inv.to_dict()["entries"]}["energy"]
        self.assertEqual(record["path"], "output/energy.dat")
        self.assertEqual(record["target"], outside.resolve().as_posix())
        self.assertTrue(os.path.isabs(record["target"]))
        self.assertIs(record["outside_base"], True)

    def test_inventory_payload_free_uhfk(self):
        inv = self.assertPayloadFree(self.toml)
        self.assertEqual(inv.status.status, "converged")

    def test_to_dict_deterministic_json(self):
        first = json.dumps(inventory(self.toml).to_dict(), sort_keys=True,
                           allow_nan=False)
        second = json.dumps(inventory(self.toml).to_dict(), sort_keys=True,
                            allow_nan=False)
        self.assertEqual(first, second)

    def assertPathFields(self, d):
        """Every path-bearing field is a string (or null / a list or object
        of strings), never an object with a ``path`` member."""
        self.assertIsInstance(d["path_base"], str)
        run = d["run"]
        for name in ("input_path", "root", "output_dir"):
            self.assertIsInstance(run[name], str, name)
        self.assertIsInstance(run["run_record_path"], (str, type(None)))
        for value in run["outputs"].values():
            self.assertIsInstance(value, str)
        for value in run["candidates"].values():
            self.assertEqual(value, sorted(value))
            for item in value:
                self.assertIsInstance(item, str)
        for item in d["meta"]["searched_dirs"]:
            self.assertIsInstance(item, str)
        for entry in d["entries"] + d["unclaimed"]:
            self.assertEqual(list(entry), ENTRY_KEYS)
            self.assertIsInstance(entry["path"], str)
            self.assertIsInstance(entry["target"], (str, type(None)))
            self.assertIsInstance(entry["outside_base"], bool)
            for item in entry["sidecars"]:
                self.assertIsInstance(item, str)
            if entry["kind"] is not None:
                self.assertEqual(list(entry["kind"]), KIND_KEYS)
        if d["status"] is not None:
            self.assertEqual(list(d["status"]), STATUS_KEYS)
            self.assertIsInstance(d["status"]["source"], (str, type(None)))
            self.assertIsInstance(d["status"]["outside_base"], bool)

    def all_keys(self, value):
        if isinstance(value, dict):
            for key, item in value.items():
                yield key
                yield from self.all_keys(item)
        elif isinstance(value, list):
            for item in value:
                yield from self.all_keys(item)

    def all_strings(self, value):
        if isinstance(value, dict):
            for item in value.values():
                yield from self.all_strings(item)
        elif isinstance(value, list):
            for item in value:
                yield from self.all_strings(item)
        elif isinstance(value, str):
            yield value

    def test_to_dict_schema(self):
        d = inventory(self.toml).to_dict()
        self.assertEqual(list(d), TOP_KEYS)
        self.assertEqual(d["schema"], "hwave-results-inventory")
        self.assertEqual(d["schema_version"], 1)
        self.assertEqual(d["reader_version"], results.READER_VERSION)
        self.assertEqual(list(d["run"]), RUN_KEYS)
        self.assertEqual(list(d["meta"]), META_KEYS)
        self.assertEqual(d["meta"]["unlisted_dirs"], {})
        self.assertEqual(d["meta"]["searched_dirs"], ["output"])
        self.assertIs(d["meta"]["payload_loaded"], False)
        self.assertPathFields(d)
        keys = list(self.all_keys(d))
        self.assertNotIn("config", keys)
        self.assertFalse([k for k in keys if k.startswith("_")])
        self.assertEqual(d["path_base"], open_run(self.toml).root.as_posix())
        self.assertEqual(d["run"]["root"], ".")
        self.assertEqual(d["run"]["input_path"], "input.toml")
        self.assertEqual(d["run"]["output_dir"], "output")
        self.assertEqual(d["run"]["outputs"]["energy"], "output/energy.dat")
        # no absolute path but path_base: every path is inside it
        absolute = [s for s in self.all_strings(d) if s.startswith("/")]
        self.assertEqual(absolute, [d["path_base"]])
        self.assertFalse([e for e in d["entries"] + d["unclaimed"] if e["outside_base"]])
        self.assertIs(d["status"]["outside_base"], False)
        self.assertEqual(d["status"]["source"], "output/scf_status.dat")
        self.assertEqual([e["key"] for e in d["entries"]],
                         sorted(e["key"] for e in d["entries"]))
        green = {e["key"]: e for e in d["entries"]}["green"]
        self.assertEqual(list(green["members"]), sorted(green["members"]))
        self.assertEqual(list(green["scalars"]), sorted(green["scalars"]))
        self.assertEqual(list(green["members"]["green"]), ["shape", "dtype", "structured"])
        self.assertNotIn("path", green["kind"])

        # an output that is a symlink to a copy outside the tree
        toml, out = self.copy()
        outside = self.tmpdir() / "energy.dat"
        shutil.copyfile(out / "energy.dat", outside)
        (out / "energy.dat").unlink()
        os.symlink(outside, out / "energy.dat")
        d = inventory(toml).to_dict()
        energy = {e["key"]: e for e in d["entries"]}["energy"]
        self.assertEqual(energy["path"], "output/energy.dat")
        self.assertEqual(energy["target"], outside.resolve().as_posix())
        self.assertIs(energy["outside_base"], True)
        self.assertPathFields(d)

        # every output outside the base: the status source too
        toml, out = self.copy()
        elsewhere = self.tmpdir() / "elsewhere"
        shutil.move(str(out), str(elsewhere))
        text = toml.read_text()
        self.assertIn('path_to_output = "output"', text)
        toml.write_text(text.replace('path_to_output = "output"',
                                     'path_to_output = "{}"'.format(elsewhere)))
        d = inventory(toml).to_dict()
        self.assertEqual(d["status"]["source"], (elsewhere / "scf_status.dat").as_posix())
        self.assertIs(d["status"]["outside_base"], True)
        self.assertTrue(all(e["outside_base"] for e in d["entries"]))
        self.assertEqual(d["run"]["output_dir"], elsewhere.as_posix())
        self.assertPathFields(d)

    def test_stat_failure(self):
        toml, out = self.copy()
        victim = str(out / "energy.dat")
        real = os.stat

        def failing(path, *args, **kwargs):
            if os.fspath(path) == victim:
                raise PermissionError(13, "Permission denied", victim)
            return real(path, *args, **kwargs)

        with mock.patch.object(os, "stat", failing):
            inv = inventory(toml)
        energy = self.by_key(inv)["energy"]
        self.assertIs(energy.exists, True)
        self.assertIsNone(energy.size)
        self.assertIsNone(energy.mtime_ns)
        self.assertEqual(energy.kind.kind, "unreadable")
        self.assertTrue(energy.kind.meta["error"].startswith("PermissionError"))
        self.assertEqual(energy.problems,
                         ("cannot stat: PermissionError: [Errno 13] Permission denied: "
                          "{!r}".format(victim),))
        record = {e["key"]: e for e in inv.to_dict()["entries"]}["energy"]
        self.assertEqual(record["problems"],
                         ["cannot stat: PermissionError: [Errno 13] Permission denied: "
                          "'output/energy.dat'"])
        self.assertEqual(record["kind"]["meta"]["error"],
                         "PermissionError: [Errno 13] Permission denied: "
                         "'output/energy.dat'")

    def test_changed_while_read(self):
        toml, out = self.copy()
        real = _io.member_headers

        def touching(path):
            result = real(path)
            if Path(path).name == "green.dat.npz":
                with open(path, "ab") as fh:
                    fh.write(b"\0")
            return result

        with mock.patch.object(_io, "member_headers", touching):
            inv = inventory(toml)
        self.assertIn("changed while being read", self.by_key(inv)["green"].problems)
        self.assertNotIn("changed while being read", self.by_key(inv)["eigen"].problems)

    def test_frozen(self):
        inv = inventory(self.toml)
        assert_deep_frozen(inv)
        for obj, name in ((inv, "entries"), (inv.entries[0], "key"),
                          (next(iter(self.by_key(inv)["green"].members.values())),
                           "shape")):
            with self.assertRaises(dataclasses.FrozenInstanceError):
                setattr(obj, name, None)
        for mapping in (inv.meta, inv.entries[0].members, inv.entries[0].scalars):
            with self.assertRaises(TypeError):
                mapping["x"] = 1
        for cls in (Inventory, InventoryEntry, MemberInfo):
            self.assertTrue(cls.__dataclass_params__.frozen)
        self.assertFalse([f.name for f in dataclasses.fields(InventoryEntry)
                          if f.default is not dataclasses.MISSING
                          or f.default_factory is not dataclasses.MISSING])


# ------------------------------------------------------------- other modes


class TestInventoryRPA(_Case):

    def test_rpa_inventory(self):
        inv = inventory(fixture("rpa_1orb_reduced"))
        self.assertIsNone(inv.status)
        self.assertIsNone(inv.status_error)
        self.assertIn("RPA is not self-consistent", inv.meta["status_note"])
        self.assertEqual([e.key for e in inv.entries], ["chi0q", "chiq"])
        for entry in inv.entries:
            self.assertEqual(entry.problems, ())

    def test_rpa_note_before_omitted_scalars(self):
        toml = copy_fixture("rpa_1orb_reduced").resolve()
        path = toml.parent / "output" / "chiq.npz"
        with np.load(path) as data:
            members = {name: data[name] for name in data.files}
        members["extra"] = np.zeros((), dtype=[("a", "<f8")])
        with open(path, "wb") as fh:
            np.savez(fh, **members)
        inv = inventory(toml)
        self.assertIsNone(inv.status_error)
        self.assertIn("RPA is not self-consistent", inv.meta["status_note"])
        self.assertTrue([p for p in self.by_key(inv)["chiq"].problems
                         if "'extra' not read" in p])


class TestInventorySC(_Case):

    @classmethod
    def setUpClass(cls):
        cls.toml = fixture("sc_static").resolve()

    def test_sc_inventory(self):
        inv = inventory(self.toml)
        keys = [e.key for e in inv.entries]
        self.assertIn("eliashberg:eigenvalue", keys)
        self.assertIn("eliashberg:gap", keys)
        for entry in inv.entries:
            self.assertFalse([p for p in entry.problems if "written by" in p],
                             entry.key)
            self.assertEqual(entry.problems, (), entry.key)
        self.assertEqual(sorted(e.path.name for e in inv.unclaimed),
                         ["eigenvalue_triplet.dat", "gap_triplet.dat"])

    def test_producer_problem(self):
        toml = copy_fixture("sc_static").resolve()
        out = toml.parent / "output"
        shutil.copyfile(fixture("uhfk_u8").parent / "output" / "energy.dat",
                        out / "eigenvalue.dat")
        entry = self.by_key(inventory(toml))["eliashberg:eigenvalue"]
        self.assertIn("the content is energy, not the eliashberg:eigenvalue output",
                      entry.problems)
        self.assertIn("the content is written by UHFk, not by hwave_sc", entry.problems)

    def test_inventory_payload_free_sc_static(self):
        self.assertPayloadFree(self.toml)


class TestInventoryFlexBond(_Case):
    """flex_bond_sidecar."""

    @classmethod
    def setUpClass(cls):
        cls.toml = fixture("flex_bond_sidecar").resolve()
        cls.out = cls.toml.parent / "output"

    def test_flex_bond_sidecars(self):
        inv = inventory(self.toml)
        bond = self.by_key(inv)["longitudinal_bond"]
        self.assertEqual(bond.sidecars,
                         (self.out / "longitudinal_bond_chi_c_w.npy",
                          self.out / "longitudinal_bond_chi_s_w.npy"))
        self.assertEqual(bond.problems, ())
        self.assertEqual(inv.unclaimed, ())
        self.assertEqual(inv.status.status, "converged")
        d = inv.to_dict()
        record = {e["key"]: e for e in d["entries"]}["longitudinal_bond"]
        self.assertEqual(record["sidecars"], ["output/longitudinal_bond_chi_c_w.npy",
                                              "output/longitudinal_bond_chi_s_w.npy"])

        toml = copy_fixture("flex_bond_sidecar").resolve()
        out = toml.parent / "output"
        (out / "longitudinal_bond_chi_s_w.npy").unlink()
        bond = self.by_key(inventory(toml))["longitudinal_bond"]
        self.assertEqual(len(bond.sidecars), 2)
        self.assertEqual([p for p in bond.problems if "sidecar" in p],
                         ["missing sidecar chi_s_w_file: longitudinal_bond_chi_s_w.npy"])

    def test_sidecar_not_a_file(self):
        toml = copy_fixture("flex_bond_sidecar").resolve()
        out = toml.parent / "output"
        (out / "longitudinal_bond_chi_s_w.npy").unlink()
        (out / "longitudinal_bond_chi_s_w.npy").mkdir()
        bond = self.by_key(inventory(toml))["longitudinal_bond"]
        self.assertEqual([p for p in bond.problems if "sidecar" in p],
                         ["sidecar chi_s_w_file is not a regular file: "
                          "longitudinal_bond_chi_s_w.npy"])

    def test_flex_status_from_status_file(self):
        inv = inventory(self.toml)
        self.assertEqual(inv.status.source_kind, "scf_status")
        self.assertIs(inv.status.meta["archives_unchecked"], True)
        self.assertIn("not cross-checked", inv.meta["status_note"])

    def test_inventory_payload_free_flex_bond(self):
        inv = self.assertPayloadFree(self.toml)
        self.assertEqual(inv.status.status, "converged")

    def test_instrumentation_catches_payload_reads(self):
        """The payload-free proof fails when the inventory reads a sidecar
        in full through ``os.read``, ``numpy.fromfile``, ``numpy.memmap``
        or ``open``, or an archive member in full through the zip layer."""
        module = sys.modules["hwave.results._inventory"]
        real = module._entry
        sidecar = self.out / "longitudinal_bond_chi_s_w.npy"

        def os_read(path):
            fd = os.open(path, os.O_RDONLY)
            try:
                while os.read(fd, 1 << 16):
                    pass
            finally:
                os.close(fd)

        def plain_read(path):
            with open(path, "rb") as fh:
                fh.read()

        def zip_read(path):
            with zipfile.ZipFile(self.out / "chi0q.npz") as zf:
                for name in zf.namelist():
                    zf.read(name)

        readers = {"os.read": os_read, "open": plain_read, "zip": zip_read,
                   "fromfile": lambda path: np.fromfile(path, dtype=np.uint8),
                   "memmap": lambda path: np.memmap(path, dtype=np.uint8, mode="r")}
        expected = {"os.read": "data read from .*chi_s_w.npy",
                    "open": "data read from .*chi_s_w.npy",
                    "zip": "data read from .*chi0q.npz",
                    "fromfile": "payload was loaded", "memmap": "payload was loaded"}
        for name, reader in readers.items():
            def reading(path, key, **kwargs):
                entry = real(path, key, **kwargs)
                if Path(path).name == "longitudinal_bond.npz":
                    reader(sidecar)
                return entry

            with self.subTest(name), mock.patch.object(module, "_entry", reading):
                with self.assertRaises(AssertionError) as caught:
                    self.assertPayloadFree(self.toml)
                self.assertRegex(str(caught.exception), expected[name])


class TestInventoryUHFr(_Case):

    def test_neutral_kind_no_false_problem(self):
        inv = inventory(fixture("uhfr_tutorial"))
        green = self.by_key(inv)["green"]
        self.assertEqual(green.kind.kind, "index_value_text")
        self.assertEqual(green.problems, ())
        for entry in inv.entries:
            self.assertEqual(entry.problems, (), entry.key)

    def test_configured_eigen_blocks(self):
        # the configured keys decide; the content has no key of its own
        inv = inventory(fixture("uhfr_tutorial"))
        for key in ("eigen:spin-up", "eigen:spin-down"):
            entry = self.by_key(inv)[key]
            self.assertEqual(entry.kind.kind, "uhfr_eigen")
            self.assertIsNone(entry.kind.key)
            self.assertEqual(entry.problems, (), key)
        # a block file of another content is still flagged
        toml = copy_fixture("uhfr_tutorial").resolve()
        out = toml.parent / "output"
        shutil.copyfile(out / "energy.dat", out / "spin-up_eigen.npz")
        entry = self.by_key(inventory(toml))["eigen:spin-up"]
        self.assertIn("the content is energy, not the eigen:spin-up output",
                      entry.problems)

    def test_config_free_eigen_blocks_unclaimed(self):
        toml = copy_fixture("uhfr_tutorial").resolve()
        toml.unlink()
        inv = inventory(toml.parent)
        names = {e.path.name: e for e in inv.unclaimed}
        for name in ("spin-up_eigen.npz", "spin-down_eigen.npz"):
            self.assertEqual(names[name].kind.kind, "uhfr_eigen")
            self.assertIsNone(names[name].key)
        self.assertFalse([e for e in inv.entries if e.key.startswith("eigen")])


# ------------------------------------------------------------------ JSON


class TestJson(_Case):

    def test_to_jsonable(self):
        nan, inf = float("nan"), float("inf")
        self.assertIsNone(to_jsonable(None))
        for value in (True, False, 0, -3, "text", 1.5):
            self.assertEqual(to_jsonable(value), value)
            self.assertIs(type(to_jsonable(value)), type(value))
        self.assertEqual(to_jsonable(nan), "nan")
        self.assertEqual(to_jsonable(inf), "inf")
        self.assertEqual(to_jsonable(-inf), "-inf")
        self.assertEqual(to_jsonable(complex(1, nan)), {"real": 1.0, "imag": "nan"})
        self.assertEqual(to_jsonable(np.float32(inf)), "inf")
        self.assertEqual(to_jsonable(np.int64(7)), 7)
        self.assertIs(type(to_jsonable(np.int64(7))), int)
        self.assertIs(to_jsonable(np.bool_(True)), True)
        self.assertEqual(to_jsonable(np.complex128(2 - 1j)), {"real": 2.0, "imag": -1.0})
        self.assertEqual(to_jsonable(np.str_("e_plus_ikR")), "e_plus_ikR")
        self.assertEqual(to_jsonable(b"\x00"), {"bytes_hex": "00"})
        self.assertEqual(to_jsonable(np.bytes_(b"\x01\xff")), {"bytes_hex": "01ff"})
        self.assertEqual(to_jsonable(Path("/a/b")), "/a/b")
        self.assertEqual(to_jsonable((1, [2, (nan,)])), [1, [2, ["nan"]]])
        self.assertEqual(to_jsonable({1: {"x": inf}}), {"1": {"x": "inf"}})
        member = MemberInfo(shape=(2, 3), dtype="<c16", structured=False)
        self.assertEqual(to_jsonable(member),
                         {"shape": [2, 3], "dtype": "<c16", "structured": False})
        obj = object()
        self.assertEqual(to_jsonable(obj), {"unsupported": "object", "repr": repr(obj)})
        self.assertEqual(len(to_jsonable(np.zeros(1000))["repr"]), 200)
        with self.assertRaises(ValueError) as cm:
            to_jsonable({1: 0, "1": 0})
        self.assertIn("'1'", str(cm.exception))
        json.dumps(to_jsonable({"a": [nan, complex(inf, -inf), b"x"]}), allow_nan=False)

    def test_structured_member_info(self):
        path = self.tmpdir() / "structured.npz"
        rec = np.zeros(3, dtype=[("a", "<f8"), ("b", "<i4")])
        np.savez(path, rec=rec, plain=np.zeros((2, 2), dtype=np.complex128),
                 marker=np.str_("x"))
        inv = inventory(path)
        entry = inv.unclaimed[0]
        self.assertEqual(entry.members["rec"],
                         MemberInfo(shape=(3,), structured=True,
                                    dtype=repr(np.lib.format.dtype_to_descr(rec.dtype))))
        self.assertEqual(entry.members["plain"],
                         MemberInfo(shape=(2, 2), dtype="<c16", structured=False))
        self.assertEqual(entry.scalars, {"marker": "x"})
        member = inv.to_dict()["unclaimed"][0]["members"]["rec"]
        self.assertEqual(member["dtype"], "[('a', '<f8'), ('b', '<i4')]")

    def test_omitted_scalar_listed(self):
        path = self.tmpdir() / "omitted.npz"
        np.savez(path, data=np.zeros((2, 2)),
                 rec=np.zeros((), dtype=[("a", "<f8")]))
        entry = inventory(path).unclaimed[0]
        self.assertNotIn("rec", entry.scalars)
        self.assertIn("rec", entry.members)
        self.assertEqual([p for p in entry.problems if p.startswith("info: 0-d")],
                         ["info: 0-d member 'rec' not read (dtype [('a', '<f8')] "
                          "not read)"])


if __name__ == "__main__":
    unittest.main()
