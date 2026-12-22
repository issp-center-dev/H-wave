"""Tests of the export of ``hwave.results`` (``_export``): the input
records and their copies, the path map, the source snapshot, and
:func:`hwave.results.export` itself (validation, metadata, npz, the staged
write and the error policy)."""
import builtins
import dataclasses
import errno
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import textwrap
import unittest
import warnings
import weakref
from contextlib import contextmanager
from pathlib import Path, PurePosixPath
from unittest import mock

import numpy as np

import hwave.results as hr
from hwave.results import (
    AmbiguousRunError, UnsupportedLayoutError, find_runs, inventory, open_output,
    open_run)
from hwave.results import _export
from hwave.results import _export_registry as reg
from hwave.results import _io
from tests.results_fixtures import REPO, copy_fixture, fixture

RECORD_FIELDS = {"role", "key", "value", "source", "resolved", "symlink", "exists",
                 "size", "sha256", "copied_as", "status", "note"}
NULL_FIELDS = ("source", "resolved", "symlink", "exists", "size", "sha256",
               "copied_as")


def _sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _edit_toml(toml, old, new):
    text = toml.read_text()
    if old not in text:
        raise AssertionError("{!r} not in {}".format(old, toml))
    toml.write_text(text.replace(old, new, 1))


class _StageCase(unittest.TestCase):

    def setUp(self):
        tmp = tempfile.mkdtemp(prefix="hwave-export-test-")
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        self.tmp = Path(tmp)
        self.stage = self.tmp / "stage"
        self.stage.mkdir()

    def records(self, run, *, copy=True, paths=None, snapshot=None):
        return _export._input_records(run, self.stage, copy=copy, paths=paths,
                                      snapshot=snapshot)

    def by_role(self, records):
        return {r["role"]: r for r in records}

    def assert_file_record(self, record, run, path, *, copied=True):
        """A record of an existing regular file read from ``path``."""
        self.assertEqual(set(record), RECORD_FIELDS)
        self.assertEqual(record["status"], "copied" if copied else "hashed")
        self.assertTrue(record["exists"])
        self.assertEqual(record["sha256"], _sha256(path))
        self.assertEqual(record["size"], Path(path).stat().st_size)
        self.assertIsNone(record["note"])
        if copied:
            copy = self.stage / record["copied_as"]
            self.assertTrue(record["copied_as"].startswith("input/"))
            self.assertEqual(copy.read_bytes(), Path(path).read_bytes())
        else:
            self.assertIsNone(record["copied_as"])


class TestSafeName(unittest.TestCase):

    def name(self, role, base, taken=None, **kwargs):
        return _export._safe_name(role, base, set() if taken is None else taken,
                                  **kwargs)

    def test_safe_name(self):
        self.assertEqual(self.name("geometry", "geom.dat"), "geometry__geom.dat")
        self.assertEqual(self.name("r", "../x.dat"), "r__x.dat")
        self.assertEqual(self.name("r", "..\\x.dat"), "r__x.dat")
        self.assertEqual(self.name("r", ".hidden"), "r__hidden")
        self.assertEqual(self.name("r", "a b.dat"), "r__a_b.dat")
        self.assertEqual(self.name("r", "x. "), "r__x")
        self.assertEqual(self.name("r", "x.. . "), "r__x")
        self.assertEqual(self.name("r", "ü.dat"), "r___.dat")
        self.assertEqual(self.name("r", ""), "r__file")
        self.assertEqual(self.name("r", "..."), "r__file")
        self.assertEqual(self.name("a b/c", "x"), "a_b_c__x")
        self.assertEqual(self.name("toml", "input.toml", suffix=".copy"),
                         "toml__input.toml.copy")

    def test_long_base_keeps_suffix(self):
        base = "b" * 296 + ".dat"
        name = self.name("r", base)
        self.assertEqual(name, "r__" + "b" * 96 + ".dat")
        self.assertEqual(len(name) - len("r__"), 100)
        # a last suffix longer than 16 characters is not kept apart
        long_suffix = "c" * 120 + "." + "d" * 16
        self.assertEqual(self.name("r", long_suffix), "r__" + long_suffix[:100])
        kept = "c" * 120 + "." + "d" * 15
        self.assertEqual(self.name("r", kept), "r__" + "c" * 84 + "." + "d" * 15)

    def test_long_role_and_final_length(self):
        role, base = "R" * 50, "b" * 296 + ".dat"
        taken = set()
        names = [self.name(role, base, taken, suffix=".copy") for _ in range(12)]
        self.assertEqual(len(set(n.casefold() for n in names)), 12)
        self.assertEqual(names[0], "R" * 40 + "__" + "b" * 96 + ".dat.copy")
        self.assertEqual(names[1], "R" * 40 + "__" + "b" * 96 + "__2.dat.copy")
        self.assertTrue(names[11].endswith("__12.dat.copy"))
        self.assertTrue(all(len(n) <= 160 for n in names))
        self.assertEqual(taken, set(names))

    def test_final_length_cap(self):
        taken = set()
        base = "b" * 96 + ".dat"
        with mock.patch.object(_export, "_NAME_MAX", 150):
            first = self.name("R" * 40, base, taken, suffix=".copy")
            second = self.name("R" * 40, base, taken, suffix=".copy")
        self.assertEqual(len(first), 40 + 2 + 100 + 5)
        self.assertEqual(len(second), 150)
        self.assertTrue(second.endswith("__2.dat.copy"))

    def test_collision_ignores_case(self):
        taken = {"x__geom.dat"}
        self.assertEqual(self.name("x", "Geom.dat", taken), "x__Geom__2.dat")
        self.assertEqual(self.name("x", "GEOM.dat", taken), "x__GEOM__3.dat")
        self.assertEqual(self.name("x", "noext", {"X__NOEXT"}), "x__noext__2")
        self.assertIn("x__Geom__2.dat", taken)


class TestInputRecords(_StageCase):

    def test_records_uhfk(self):
        run = open_run(copy_fixture("uhfk_u8"))
        paths = _export._PathMap(run.root)
        records = self.records(run, paths=paths)
        self.assertEqual([r["role"] for r in records],
                         ["toml", "coulombintra", "geometry", "initial", "transfer"])
        for record in records:
            self.assertEqual(set(record), RECORD_FIELDS)
        roles = self.by_role(records)
        files = {"toml": run.input_path, "coulombintra": run.root / "coulombintra.dat",
                 "geometry": run.root / "geom.dat", "transfer": run.root / "transfer.dat"}
        for role, path in files.items():
            with self.subTest(role=role):
                self.assert_file_record(roles[role], run, path)
                self.assertFalse(roles[role]["symlink"])
                self.assertIsNone(roles[role]["resolved"])
                self.assertEqual(roles[role]["source"], path.name)
        self.assertEqual(roles["toml"]["copied_as"], "input/toml__input.toml.copy")
        self.assertIsNone(roles["toml"]["key"])
        self.assertEqual(roles["geometry"]["key"], "Geometry")
        self.assertEqual(roles["geometry"]["value"], "geom.dat")
        self.assertEqual(roles["geometry"]["copied_as"], "input/geometry__geom.dat")
        self.assertEqual(sorted(os.listdir(self.stage / "input")), sorted(
            Path(r["copied_as"]).name for r in records if r["copied_as"]))
        # the start file is recorded, not copied
        self.assertEqual(roles["initial"]["status"], "not_copied")
        self.assertEqual(roles["initial"]["value"], "./output_ref/green.dat.npz")
        # every source is a key of the path map, relative inside the root
        self.assertEqual(sorted(paths.files(self.tmp / "dest")), sorted(
            ["coulombintra.dat", "geom.dat", "input.toml", "transfer.dat"]))
        relative = paths.files(self.tmp / "dest")["geom.dat"]
        self.assertFalse(relative["outside_root"])
        # relative to the real directory of dest (``..`` is followed physically)
        self.assertEqual(
            os.path.realpath(os.path.join(self.tmp / "dest", relative["export_relative"])),
            os.path.realpath(run.root / "geom.dat"))

    def test_same_file_two_roles(self):
        toml = copy_fixture("uhfk_u8")
        _edit_toml(toml, 'CoulombIntra = "coulombintra.dat"',
                   'CoulombIntra = "coulombintra.dat"\n  Hund = "./coulombintra.dat"')
        records = self.by_role(self.records(open_run(toml)))
        self.assertEqual(records["coulombintra"]["copied_as"],
                         "input/coulombintra__coulombintra.dat")
        self.assertEqual(records["hund"]["copied_as"], records["coulombintra"]["copied_as"])
        self.assertEqual(records["hund"]["status"], "copied")
        self.assertEqual(records["hund"]["sha256"], records["coulombintra"]["sha256"])
        self.assertNotIn("hund__coulombintra.dat", os.listdir(self.stage / "input"))

    def test_role_collision_numbered(self):
        toml = copy_fixture("uhfk_u8")
        for sub in ("sub1", "sub2"):
            (toml.parent / sub).mkdir()
            shutil.copy(toml.parent / "geom.dat", toml.parent / sub / "geom.dat")
        (toml.parent / "sub2" / "geom.dat").write_text("other\n")
        stem = "A" * 41
        _edit_toml(toml, 'Geometry = "geom.dat"',
                   'Geometry = "geom.dat"\n  {0}y = "sub2/geom.dat"\n'
                   '  {0}x = "sub1/geom.dat"'.format(stem))
        records = [r for r in self.records(open_run(toml)) if r["role"].startswith("a")]
        self.assertEqual([r["role"] for r in records], [stem.lower() + "x",
                                                         stem.lower() + "y"])
        self.assertEqual([r["copied_as"] for r in records], [
            "input/" + "a" * 40 + "__geom.dat", "input/" + "a" * 40 + "__geom__2.dat"])
        self.assertEqual((self.stage / records[1]["copied_as"]).read_text(), "other\n")

    def test_symlinked_input(self):
        toml = copy_fixture("uhfk_u8")
        outside = self.tmp / "elsewhere"
        outside.mkdir()
        target = outside / "geometry.txt"
        shutil.copy(toml.parent / "geom.dat", target)
        (toml.parent / "geom.dat").unlink()
        os.symlink(target, toml.parent / "geom.dat")
        run = open_run(toml)
        paths = _export._PathMap(run.root)
        snapshot = _export._Snapshot(paths)
        record = self.by_role(self.records(run, paths=paths, snapshot=snapshot))["geometry"]
        self.assertEqual(record["status"], "copied")
        self.assertTrue(record["symlink"])
        self.assertTrue(record["exists"])
        self.assertEqual(record["source"], "geom.dat")
        self.assertEqual(record["copied_as"], "input/geometry__geom.dat")
        self.assertEqual((self.stage / record["copied_as"]).read_bytes(),
                         target.read_bytes())
        self.assertEqual(record["sha256"], _sha256(target))
        resolved = record["resolved"]
        self.assertTrue(PurePosixPath(resolved).is_absolute())
        self.assertEqual(resolved, Path(os.path.realpath(target)).as_posix())
        files = paths.files(self.tmp / "dest")
        self.assertTrue(files[resolved]["outside_root"])
        self.assertFalse(files["geom.dat"]["outside_root"])
        # the lexical path and the target are both in the snapshot
        self.assertIn(os.path.realpath(target), snapshot.paths)
        self.assertIn(os.path.normpath(run.root / "geom.dat"), snapshot.paths)

    def test_missing_and_dangling(self):
        toml = copy_fixture("uhfk_u8")
        (toml.parent / "transfer.dat").unlink()
        (toml.parent / "geom.dat").unlink()
        os.symlink(toml.parent / "no-such-file.dat", toml.parent / "geom.dat")
        run = open_run(toml)
        paths = _export._PathMap(run.root)
        snapshot = _export._Snapshot(paths)
        records = self.by_role(self.records(run, paths=paths, snapshot=snapshot))
        missing, dangling = records["transfer"], records["geometry"]
        for record in (missing, dangling):
            self.assertEqual(record["status"], "missing")
            self.assertFalse(record["exists"])
            for name in ("size", "sha256", "copied_as"):
                self.assertIsNone(record[name])
        self.assertFalse(missing["symlink"])
        self.assertIsNone(missing["resolved"])
        self.assertTrue(dangling["symlink"])
        self.assertEqual(dangling["resolved"], "no-such-file.dat")
        self.assertEqual(sorted(os.listdir(self.stage / "input")), [
            "coulombintra__coulombintra.dat", "toml__input.toml.copy"])
        changes = {c["path"]: (c["change"], c["detail"]) for c in snapshot.changes()}
        first = ("missing", "missing when first met")
        self.assertEqual(changes, {"transfer.dat": first, "geom.dat": first,
                                   "no-such-file.dat": first})

    def test_toml_copy_not_a_run(self):
        run = open_run(copy_fixture("uhfk_u8"))
        self.records(run)
        copy = self.stage / "input" / "toml__input.toml.copy"
        self.assertEqual(copy.read_bytes(), run.input_path.read_bytes())
        self.assertEqual(find_runs(self.stage), ())
        with self.assertRaisesRegex(UnsupportedLayoutError,
                                    "is an H-wave input file, not an output"):
            open_output(copy)

    def test_start_files_case_and_nulls(self):
        toml = copy_fixture("rpa_1orb_from_init")
        _edit_toml(toml, "chi0q_init =", "Chi0q_Init =")
        records = self.records(open_run(toml))
        start = [r for r in records if r["status"] == "not_copied"]
        self.assertEqual(len(start), 1)
        self.assertEqual(start[0], {
            "role": "chi0q_init", "key": "Chi0q_Init", "value": "chi0q_source.npz",
            "status": "not_copied",
            "note": "a [file.input] file; not resolved or copied",
            **{name: None for name in NULL_FIELDS}})
        self.assertNotIn("chi0q_source.npz", " ".join(os.listdir(self.stage / "input")))

    def test_start_files_uhfr_any_case(self):
        records = self.records(open_run(copy_fixture("uhfr_u8")))
        start = {r["role"]: r for r in records if r["status"] == "not_copied"}
        self.assertEqual(sorted(start), ["initial", "onebodyg"])
        self.assertEqual(start["onebodyg"]["key"], "OneBodyG")
        self.assertEqual(start["initial"]["key"], "Initial")
        self.assertEqual(start["initial"]["value"], "output_ref/green_init.dat")
        # UHFr joins the interaction files to [file.input] path_to_input
        self.assertEqual(self.by_role(records)["trans"]["source"], "trans.def")

    def test_uhfr_path_to_input(self):
        """UHFr joins the interaction files to [file.input] path_to_input."""
        toml = copy_fixture("uhfr_u8")
        (toml.parent / "defs").mkdir()
        for name in ("trans.def", "coulombintra.def"):
            os.replace(toml.parent / name, toml.parent / "defs" / name)
        _edit_toml(toml, 'path_to_input = ""', 'path_to_input = "./defs/"')
        run = open_run(toml)
        records = self.by_role(self.records(run))
        self.assertEqual(records["trans"]["source"], "defs/trans.def")
        self.assert_file_record(records["trans"], run, run.root / "defs" / "trans.def")
        self.assertEqual(records["coulombintra"]["status"], "copied")

    def test_start_files_uhfk_exact_case(self):
        toml = copy_fixture("uhfk_u8")
        _edit_toml(toml, "initial =", "Initial =")
        records = self.records(open_run(toml))
        self.assertEqual([r for r in records if r["status"] == "not_copied"], [])

    def test_start_file_two_spellings_invalid(self):
        toml = copy_fixture("rpa_1orb_from_init")
        _edit_toml(toml, 'chi0q_init = "chi0q_source.npz"',
                   'chi0q_init = "chi0q_source.npz"\n  CHI0Q_INIT = "x.npz"')
        records = [r for r in self.records(open_run(toml)) if r["role"] == "chi0q_init"]
        self.assertEqual(len(records), 1)
        self.assertEqual(records[0]["status"], "invalid")
        self.assertIn("more than once", records[0]["note"])
        for name in NULL_FIELDS:
            self.assertIsNone(records[0][name])

    def test_copy_inputs_false(self):
        run = open_run(copy_fixture("uhfk_u8"))
        records = self.records(run, copy=False)
        self.assertFalse((self.stage / "input").exists())
        self.assertEqual(os.listdir(self.stage), [])
        roles = self.by_role(records)
        for role, path in (("toml", run.input_path), ("geometry", run.root / "geom.dat"),
                           ("transfer", run.root / "transfer.dat"),
                           ("coulombintra", run.root / "coulombintra.dat")):
            with self.subTest(role=role):
                self.assert_file_record(roles[role], run, path, copied=False)
        self.assertEqual(roles["initial"]["status"], "not_copied")

    def test_hwave_sc_only_input(self):
        toml = copy_fixture("sc_1orb_dwave")
        _edit_toml(toml, 'mode = "RPA"', 'mode = "SC"')
        _edit_toml(toml, 'CoulombIntra = "coulombintra.dat"',
                   'CoulombIntra = "coulombintra.dat"\n  Hund = 3')
        run = open_run(toml)
        self.assertEqual(run.mode, "SC")
        calls = []
        real = _io.input_file_path

        def spy(run_, key, **kwargs):
            calls.append((key, kwargs.get("reader")))
            return real(run_, key, **kwargs)

        with mock.patch.object(_export._io, "input_file_path", spy):
            records = self.by_role(self.records(run))
        self.assertTrue(calls)
        self.assertEqual({reader for _, reader in calls}, {"hwave_sc"})
        for role, name in (("geometry", "geom.dat"), ("transfer", "transfer.dat"),
                           ("coulombintra", "coulombintra.dat")):
            with self.subTest(role=role):
                self.assert_file_record(records[role], run, run.root / name)
        invalid = records["hund"]
        self.assertEqual(invalid["status"], "invalid")
        self.assertEqual(invalid["key"], "Hund")
        self.assertEqual(invalid["value"], 3)
        self.assertIn("must be a string", invalid["note"])
        for name in NULL_FIELDS:
            self.assertIsNone(invalid[name])

    def _sc_run(self, *, chi0q_mode=None, start=()):
        toml = copy_fixture("sc_1orb_dwave")
        _edit_toml(toml, 'mode = "RPA"', 'mode = "SC"')
        lines = "".join('\n  {} = "{}"'.format(k, v) for k, v in start)
        _edit_toml(toml, '[file.input]\n  path_to_input = "./"',
                   '[file.input]\n  path_to_input = "./"' + lines)
        if chi0q_mode is not None:
            _edit_toml(toml, 'chi0q_mode = "load"', 'chi0q_mode = "{}"'.format(chi0q_mode))
        return open_run(toml)

    def test_sc_start_files(self):
        start = (("Trans_Mod", "tm.dat"), ("green_init", "g.npz"),
                 ("CHI0Q_INIT", "chi0q.npz"), ("initial", "x.npz"))
        for chi0q_mode, expected in (("load", ["green_init", "trans_mod"]),
                                     ("calc", ["chi0q_init", "green_init", "trans_mod"])):
            with self.subTest(chi0q_mode=chi0q_mode):
                self.stage = Path(tempfile.mkdtemp(dir=self.tmp))
                run = self._sc_run(chi0q_mode=chi0q_mode, start=start)
                records = [r for r in self.records(run) if r["status"] == "not_copied"]
                self.assertEqual([r["role"] for r in records], expected)
                keys = {r["role"]: r["key"] for r in records}
                self.assertEqual(keys["trans_mod"], "Trans_Mod")
                if "chi0q_init" in keys:
                    self.assertEqual(keys["chi0q_init"], "CHI0Q_INIT")
                for record in records:
                    self.assertEqual(record["note"],
                                     "a [file.input] file; not resolved or copied")
                    for name in NULL_FIELDS:
                        self.assertIsNone(record[name])

    def test_sc_start_file_two_spellings(self):
        run = self._sc_run(start=(("trans_mod", "a.dat"), ("TRANS_MOD", "b.dat")))
        records = [r for r in self.records(run) if r["role"] == "trans_mod"]
        self.assertEqual(len(records), 1)
        self.assertEqual(records[0]["status"], "invalid")
        self.assertIn("more than once", records[0]["note"])

    def test_directory_value_invalid(self):
        toml = copy_fixture("uhfk_u8")
        (toml.parent / "adir").mkdir()
        _edit_toml(toml, 'CoulombIntra = "coulombintra.dat"',
                   'CoulombIntra = "coulombintra.dat"\n  Hund = "adir"')
        record = self.by_role(self.records(open_run(toml)))["hund"]
        self.assertEqual(record["status"], "invalid")
        self.assertEqual(record["note"], _export.NOT_A_FILE_NOTE)
        self.assertTrue(record["exists"])
        self.assertEqual(record["source"], "adir")
        for name in ("size", "sha256", "copied_as"):
            self.assertIsNone(record[name])

    def test_symlinked_toml_recorded_by_target(self):
        toml = copy_fixture("uhfk_u8")
        os.symlink(toml, toml.parent / "link.toml")
        run = open_run(toml.parent / "link.toml")
        record = self.records(run)[0]
        self.assertEqual(record["role"], "toml")
        self.assertEqual(record["source"], "input.toml")
        self.assertFalse(record["symlink"])
        self.assertEqual(record["copied_as"], "input/toml__input.toml.copy")

    def test_config_free_run(self):
        from hwave.results import discover_run
        toml = copy_fixture("uhfk_u8")
        toml.unlink()
        self.assertEqual(self.records(discover_run(toml.parent)), [])

    def test_copy_error_propagates(self):
        run = open_run(copy_fixture("uhfk_u8"))
        real_open = builtins.open
        stage = str(self.stage)

        def failing(file, *args, **kwargs):
            if str(file).startswith(stage):
                raise OSError(errno.ENOSPC, "No space left on device", str(file))
            return real_open(file, *args, **kwargs)

        with mock.patch.object(_export, "open", failing, create=True):
            with self.assertRaises(OSError) as caught:
                self.records(run)
        self.assertEqual(caught.exception.errno, errno.ENOSPC)

    def test_source_read_once(self):
        """The source is opened once; digest and copy come from that read."""
        run = open_run(copy_fixture("uhfk_u8"))
        real_open = builtins.open
        opened = []

        def counting(file, *args, **kwargs):
            opened.append((str(file), args[0] if args else kwargs.get("mode", "r")))
            return real_open(file, *args, **kwargs)

        with mock.patch.object(_export, "_BLOCK", 7), \
                mock.patch.object(_export, "open", counting, create=True):
            records = self.records(run)
        reads = [name for name, mode in opened if "r" in mode]
        self.assertEqual(sorted(reads), sorted(set(reads)))
        self.assertEqual(len(reads), 4)
        geometry = self.by_role(records)["geometry"]
        self.assertEqual(geometry["sha256"], _sha256(run.root / "geom.dat"))


    def test_start_file_uhfr_two_spellings(self):
        # UHFr reads the last spelling (a case-insensitive dict, qlms.py); the
        # earlier one is invalid and names the one read
        toml = copy_fixture("uhfr_u8")
        _edit_toml(toml, "Initial =", 'initial = "other.dat"\n  Initial =')
        records = [r for r in self.records(open_run(toml)) if r["role"] == "initial"]
        self.assertEqual([(r["key"], r["status"]) for r in records],
                         [("Initial", "not_copied"), ("initial", "invalid")])
        self.assertIn("the solver reads 'Initial' only", records[1]["note"])

    def test_unreadable_input_propagates(self):
        # only "does not exist" is missing: a permission error is not
        if hasattr(os, "geteuid") and os.geteuid() == 0:
            self.skipTest("root reads a directory of mode 000")
        toml = copy_fixture("uhfk_u8")
        locked = toml.parent / "locked"
        locked.mkdir()
        shutil.move(toml.parent / "geom.dat", locked / "geom.dat")
        _edit_toml(toml, 'Geometry = "geom.dat"', 'Geometry = "locked/geom.dat"')
        run = open_run(toml)
        os.chmod(locked, 0)
        self.addCleanup(os.chmod, locked, 0o755)
        with self.assertRaises(PermissionError):
            self.records(run)

    def test_no_inode_number_not_shared(self):
        # a file system without inode numbers (st_ino 0) does not make two
        # files one: they are told apart by their real paths
        run = open_run(copy_fixture("uhfk_u8"))
        real_stat = os.stat

        def stat(path, *args, **kwargs):
            st = real_stat(path, *args, **kwargs)
            return mock.Mock(st_mode=st.st_mode, st_dev=st.st_dev, st_ino=0,
                             st_size=st.st_size, st_mtime_ns=st.st_mtime_ns)

        with mock.patch.object(_export.os, "stat", stat):
            records = self.by_role(self.records(run))
        copies = [records[r]["copied_as"] for r in
                  ("toml", "coulombintra", "geometry", "transfer")]
        self.assertEqual(len(set(copies)), 4, copies)
        self.assertEqual(records["geometry"]["sha256"],
                         _sha256(run.root / "geom.dat"))

    def test_input_dir_only_with_a_copy(self):
        # input/ is created with the first copy: none when nothing exists
        run = open_run(copy_fixture("uhfk_u8"))
        for name in ("input.toml", "coulombintra.dat", "geom.dat", "transfer.dat"):
            (run.root / name).unlink()
        records = self.records(run)
        self.assertTrue(all(r["copied_as"] is None for r in records))
        self.assertFalse((self.stage / "input").exists())

    def test_safe_name_suffix_bound(self):
        with self.assertRaises(ValueError):
            _export._safe_name("toml", "input.toml", set(), suffix="." + "x" * 16)


class TestSnapshot(_StageCase):

    def test_stat(self):
        path = self.tmp / "f"
        path.write_text("x")
        st = os.stat(path)
        self.assertEqual(_export._stat(path), ("present", st.st_dev, st.st_ino,
                                               st.st_size, st.st_mtime_ns))
        self.assertEqual(_export._stat(self.tmp / "none"), ("missing",))
        self.assertEqual(_export._stat(path / "below"), ("missing",))  # ENOTDIR
        with mock.patch.object(_export.os, "stat",
                               side_effect=PermissionError(errno.EACCES, "denied")):
            self.assertEqual(_export._stat(path), ("unstatable", "EACCES"))
        # a path the system refuses as a value (an embedded NUL)
        self.assertEqual(_export._stat(str(path) + "\0x"), ("unstatable", "ValueError"))

    def test_changes(self):
        paths = _export._PathMap(self.tmp)
        snapshot = _export._Snapshot(paths)
        names = {}
        for name in ("same", "modified", "replaced", "deleted", "unstatable"):
            names[name] = self.tmp / name
            names[name].write_text("abc")
            snapshot.add(names[name])
        snapshot.add(self.tmp / "missing")
        (self.tmp / "missing").write_text("late")          # missing at first sight
        with open(names["modified"], "a") as f:
            f.write("more")
        (self.tmp / "new").write_text("abc")
        os.replace(self.tmp / "new", names["replaced"])    # another inode
        names["deleted"].unlink()
        snapshot.add(names["modified"])                    # first baseline kept
        real_stat = os.stat

        def stat(path, *args, **kwargs):
            if str(path) == str(names["unstatable"]):
                raise PermissionError(errno.EACCES, "denied")
            return real_stat(path, *args, **kwargs)

        with mock.patch.object(_export.os, "stat", stat):
            changes = snapshot.changes()
        self.assertEqual(changes, [
            {"path": "deleted", "change": "deleted", "detail": None},
            {"path": "missing", "change": "missing",
             "detail": "missing when first met"},
            {"path": "modified", "change": "modified", "detail": None},
            {"path": "replaced", "change": "replaced", "detail": None},
            {"path": "unstatable", "change": "unstatable", "detail": "EACCES"},
        ])
        self.assertEqual(sorted(paths.files(self.tmp / "dest")), [
            "deleted", "missing", "modified", "replaced", "same", "unstatable"])


class TestPathMap(unittest.TestCase):

    def test_keys_and_relative(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(os.path.realpath(tmp)) / "run"
            paths = _export._PathMap(root)
            self.assertEqual(paths.key(root / "sub" / ".." / "a.dat"), "a.dat")
            outside = Path(os.path.realpath(tmp)) / "other" / "b.dat"
            self.assertEqual(paths.key(outside), outside.as_posix())
            self.assertIsNone(paths.key(None))
            files = paths.files(Path(os.path.realpath(tmp)) / "out")
            self.assertEqual(list(files), sorted(files))
            self.assertEqual(files["a.dat"], {"export_relative": "../run/a.dat",
                                              "outside_root": False})
            self.assertEqual(files[outside.as_posix()],
                             {"export_relative": "../other/b.dat", "outside_root": True})


# ============================================================= export()

#: the top-level keys of metadata.json, in order
SCHEMA_KEYS = ["format", "format_version", "content", "reader_version",
               "inventory_schema_version", "hwave_version", "created", "deterministic",
               "options", "source", "paths", "files", "conventions", "entries",
               "arrays", "skipped", "not_exported", "inputs", "changed_during_export",
               "truncation_notes", "inventory", "environment"]

ARRAY_KEYS = ["entry", "field", "component", "component_original", "dims", "shape",
              "dtype", "units", "role", "description", "sha256", "netcdf",
              "netcdf_coordinate"]


def _no_constant(name):
    raise AssertionError("metadata.json holds the constant {}".format(name))


def _load_meta(dest):
    text = (Path(dest) / "metadata.json").read_text(encoding="utf-8")
    return json.loads(text, parse_constant=_no_constant)


def _resolve_pointer(doc, pointer):
    for part in pointer.split("/")[1:]:
        part = part.replace("~1", "/").replace("~0", "~")
        doc = doc[int(part)] if isinstance(doc, list) else doc[part]
    return doc


def _walk_json(value, pointer=""):
    """Every ``(pointer, value)`` of a JSON document."""
    yield pointer, value
    if isinstance(value, dict):
        for key, item in value.items():
            yield from _walk_json(item, _export._pointer(pointer, key))
    elif isinstance(value, list):
        for i, item in enumerate(value):
            yield from _walk_json(item, _export._pointer(pointer, i))


def _meta_values(value, spec):
    """The values at the key path ``spec`` of ``_export.PATH_META_FIELDS``
    in a written ``meta`` block (``{}``: the keys of a mapping)."""
    if value is None:
        return
    if not spec:
        yield value
        return
    head, rest = spec[0], spec[1:]
    if head == "*":
        for item in value:
            yield from _meta_values(item, rest)
    elif head == "{}":
        for key in value:
            yield from _meta_values(key, rest)
    elif isinstance(value, dict) and head in value:
        yield from _meta_values(value[head], rest)


@contextmanager
def _wrapped(**wrappers):
    """Replace the extractor of each named entry by ``wrapper(original, run,
    options)`` for the export calls inside the block."""
    original_plan = reg.plan_entries

    def plan(run, options, include):
        entries, records = original_plan(run, options, include)
        out = []
        for entry in entries:
            if entry.name in wrappers:
                wrap, inner = wrappers[entry.name], entry.extract
                entry = dataclasses.replace(
                    entry, extract=lambda r, o, wrap=wrap, inner=inner: wrap(inner, r, o))
            out.append(entry)
        return out, records

    with mock.patch.object(reg, "plan_entries", plan):
        yield


def _with_fields(**extra):
    """A wrapper that adds ``extra`` to the fields of an entry."""
    def wrap(inner, run, options):
        extracted = inner(run, options)
        return dataclasses.replace(extracted, fields=dict(extracted.fields, **extra))
    return wrap


def _with_meta(**extra):
    """A wrapper that adds ``extra`` to the meta of an entry."""
    def wrap(inner, run, options):
        extracted = inner(run, options)
        return dataclasses.replace(extracted, meta=dict(extracted.meta, **extra))
    return wrap


def _refusing(exc):
    """A wrapper whose reader call refuses with ``exc``."""
    def wrap(inner, run, options):
        def reader(run_):
            raise exc
        return reg._read(reader, run)
    return wrap


def _raising(exc):
    def wrap(inner, run, options):
        raise exc
    return wrap


class _ExportCase(unittest.TestCase):

    def setUp(self):
        tmp = tempfile.mkdtemp(prefix="hwave-export-test-")
        self.addCleanup(shutil.rmtree, tmp, ignore_errors=True)
        self.tmp = Path(tmp)

    def export(self, target, dest=None, **kwargs):
        """Export with warnings recorded: ``(dest, metadata, warnings)``."""
        dest = self.tmp / "out" if dest is None else dest
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            out = hr.export(target, dest, **kwargs)
        self.assertEqual(out, Path(dest).absolute())
        user = [w for w in caught if issubclass(w.category, UserWarning)]
        return out, _load_meta(out), user

    def assert_nothing_left(self, dest):
        self.assertFalse(os.path.lexists(dest))
        left = [p.name for p in Path(dest).parent.iterdir()
                if p.name.startswith(_export.STAGE_PREFIX)]
        self.assertEqual(left, [])

    @contextmanager
    def no_open(self):
        """Fail if the run is opened."""
        def fail(*args, **kwargs):
            raise AssertionError("the run was opened")
        with mock.patch.object(_export, "open_run", fail), \
                mock.patch.object(_export, "discover_run", fail), \
                mock.patch.object(_export, "inventory", fail):
            yield


class TestExportMetadata(_ExportCase):

    @classmethod
    def setUpClass(cls):
        cls.toml = copy_fixture("uhfk_u8")

    def test_uhfk_roundtrip(self):
        dest, meta, warned = self.export(self.toml)
        self.assertEqual(warned, [])
        self.assertEqual(list(meta), SCHEMA_KEYS)
        self.assertEqual(meta["format"], "hwave-results-export")
        self.assertEqual(meta["format_version"], 1)
        self.assertEqual(meta["content"], "run")
        self.assertEqual(meta["reader_version"], hr.READER_VERSION)
        self.assertEqual(meta["inventory_schema_version"], hr.INVENTORY_SCHEMA_VERSION)
        self.assertEqual(meta["truncation_notes"], [])
        self.assertEqual(meta["skipped"], [])
        self.assertEqual(list(meta["entries"]),
                         ["energy", "scf_status", "bands", "uhfk_green", "uhfk_order"])
        self.assertEqual(sorted(os.listdir(dest)),
                         ["arrays.npz", "input", "metadata.json"])
        with np.load(dest / "arrays.npz", allow_pickle=False) as npz:
            self.assertEqual(list(npz.files), list(meta["arrays"]))
            for name, info in meta["arrays"].items():
                array = npz[name]
                self.assertEqual(list(info), ARRAY_KEYS)
                self.assertEqual(info["shape"], list(array.shape))
                self.assertEqual(info["dtype"], array.dtype.str)
                self.assertEqual(info["sha256"], hashlib.sha256(
                    np.ascontiguousarray(array).tobytes()).hexdigest())
                self.assertIn(info["units"], meta["conventions"]["units"])
                self.assertEqual(len(info["dims"]), array.ndim)
                self.assertTrue(all(d.startswith(info["entry"] + "__dim_")
                                    for d in info["dims"]))
                self.assertIsNone(info["netcdf"])
                self.assertIn(name, meta["entries"][info["entry"]]["arrays"])
        self.assertEqual(meta["files"], {"arrays.npz": {"members": len(meta["arrays"])}})
        bands = meta["entries"]["bands"]
        self.assertEqual(bands["reader"], "read_bands")
        self.assertEqual(bands["reader_args"],
                         {"base_dir": None, "legacy": False, "with_vectors": False})
        self.assertEqual(bands["sources"], ["output/eigen.dat.npz", "output/energy.dat"])
        self.assertEqual(bands["output_keys"], ["eigen"])
        energies = np.load(dest / "arrays.npz")["bands__energies"]
        np.testing.assert_array_equal(energies, hr.read_bands(self.toml).energies)
        self.assertEqual(meta["source"], {
            "input_path": "input.toml", "mode": "UHFk", "spin_orbital": False,
            "config_source": "toml", "base_dir_source": "toml_directory"})
        self.assertEqual(list(meta["options"]), list(_export._OPTION_KEYS))
        self.assertIsNone(meta["options"]["lattice_tol_effective"])
        self.assertIsNotNone(meta["created"])
        self.assertEqual(set(meta["environment"]), {"python", "numpy"})

    def test_energy_pairs_in_file_order(self):
        _, meta, _ = self.export(self.toml)
        lines = (self.toml.parent / "output" / "energy.dat").read_text().splitlines()
        keys = [line.split("=")[0].strip() for line in lines if "=" in line]
        pairs = meta["entries"]["energy"]["fields"]["values"]
        self.assertEqual([key for key, _ in pairs], keys)
        self.assertNotEqual(keys, sorted(keys))       # not alphabetical
        energy = hr.read_energy(self.toml)
        self.assertEqual(pairs, [[k, v] for k, v in energy.values.items()])

    def test_inventory_embedded_unchanged(self):
        _, meta, _ = self.export(self.toml)
        expected = json.loads(json.dumps(inventory(open_run(self.toml)).to_dict()))
        self.assertEqual(meta["inventory"], expected)

    def test_json_rules(self):
        toml = copy_fixture("uhfk_u8_zero_steps")
        _, meta, _ = self.export(toml, include=["scf_status"])
        self.assertEqual(meta["entries"]["scf_status"]["fields"]["residual"],
                         {"nonfinite": "nan"})
        pairs = frozenset({(1, "b"), (0, "a"), (0, "Z")})
        with _wrapped(energy=_with_fields(minus=float("-inf"), plus=float("inf"),
                                          pairs=pairs, cplx=complex(1.0, float("nan")))):
            _, meta, _ = self.export(self.toml, self.tmp / "out2")
        fields = meta["entries"]["energy"]["fields"]
        self.assertEqual(fields["minus"], {"nonfinite": "-inf"})
        self.assertEqual(fields["plus"], {"nonfinite": "inf"})
        self.assertEqual(fields["cplx"], {"real": 1.0, "imag": {"nonfinite": "nan"}})
        converted = [list(p) for p in pairs]
        self.assertEqual(fields["pairs"], sorted(converted, key=_export._canonical))
        self.assertEqual(fields["pairs"], [[0, "Z"], [0, "a"], [1, "b"]])
        units = meta["conventions"]["units"]
        self.assertEqual(units, reg.UNITS)
        for name, entry in meta["entries"].items():
            self.assertTrue(set(entry["units"].values()) <= set(units), name)
            self.assertTrue(set(entry["units"]) <= set(entry["fields"]), name)
        for pointer, value in _walk_json(meta):
            if not isinstance(value, dict):
                continue
            self.assertNotIn("unsupported", value, pointer)
            reader_data = pointer.startswith("/entries/") and (
                "/fields" in pointer or "/meta" in pointer)
            if reader_data and set(value) != {"real", "imag"}:
                self.assertEqual(list(value), sorted(value), pointer)

    def test_json_rule_unit(self):
        json_ = _export._Json(_export._PathMap(self.tmp))
        self.assertEqual(json_.convert(np.float64("nan"), ""), {"nonfinite": "nan"})
        self.assertEqual(json_.convert(np.int64(3), ""), 3)
        self.assertEqual(json_.convert(b"\x01\xff", ""), {"bytes_hex": "01ff"})
        self.assertEqual(json_.convert(_export.Fraction(-1, 3), ""), "-1/3")
        self.assertEqual(json_.convert(self.tmp / "a" / "b.dat", ""), "a/b.dat")
        self.assertEqual(json_.convert(np.arange(4).reshape(2, 2), ""), [[0, 1], [2, 3]])
        self.assertEqual(json_.convert(np.zeros(5000), ""),
                         {"omitted_array": {"shape": [5000], "dtype": "<f8"}})
        self.assertEqual(json_.convert(np.array(["a"]), ""),
                         {"omitted_array": {"shape": [1], "dtype": "<U1"}})
        self.assertEqual(json_.convert({"b": 1, "a": {2: 3}}, ""), {"a": {"2": 3}, "b": 1})
        with self.assertRaises(ValueError):
            json_.convert({1: "x", "1": "y"}, "")
        with self.assertRaises(TypeError):
            json_.convert(object(), "")
        self.assertEqual(json_.notes, [])

    def test_dataclass_fields_sorted(self):
        # a dataclass is written as a mapping: sorted by key
        @dataclasses.dataclass
        class Record:
            zeta: int
            alpha: int

        json_ = _export._Json(_export._PathMap(self.tmp))
        converted = json_.convert(Record(zeta=1, alpha=2), "")
        self.assertEqual(list(converted), ["alpha", "zeta"])

    def test_fit_keeps_blocks_that_would_grow(self):
        # a block no larger than its replacement is kept: replacing it would
        # make the file larger, not smaller
        json_ = _export._Json(_export._PathMap(self.tmp))
        meta = {"entries": {"a": {"meta": {}, "fields": {}},
                            "b": {"meta": {"x": "y" * 400}, "fields": {}}},
                "truncation_notes": json_.notes}
        with mock.patch.object(_export, "_MAX_TOTAL", 1), \
                self.assertRaisesRegex(ValueError, "include="):
            _export._fit(meta, json_)
        self.assertEqual(meta["entries"]["a"], {"meta": {}, "fields": {}})
        self.assertEqual(meta["entries"]["b"]["meta"]["truncated"]["kind"], "size")
        self.assertEqual([n["json_path"] for n in json_.notes], ["/entries/b/meta"])

    def test_fit_keeps_near_stub_block(self):
        # a block a little larger than the replacement in compact JSON still
        # grows the written (indented) file once the note is added: kept
        json_ = _export._Json(_export._PathMap(self.tmp))
        near = {"x": "a" * 35}
        meta = {"entries": {"a": {"meta": dict(near), "fields": {}},
                            "b": {"meta": {"x": "y" * 400}, "fields": {}}},
                "truncation_notes": json_.notes}
        stub = {"truncated": {"kind": "size",
                              "bytes": len(_export._canonical(near).encode())}}
        self.assertGreater(len(_export._canonical(near)), len(_export._canonical(stub)))
        with mock.patch.object(_export, "_MAX_TOTAL", 1), \
                self.assertRaisesRegex(ValueError, "include="):
            _export._fit(meta, json_)
        self.assertEqual(meta["entries"]["a"]["meta"], near)
        self.assertEqual([n["json_path"] for n in json_.notes], ["/entries/b/meta"])
        self.assertIs(meta["truncation_notes"], json_.notes)


class TestJsonLimits(_ExportCase):

    @classmethod
    def setUpClass(cls):
        cls.toml = copy_fixture("uhfk_u8")

    def assert_notes_resolve(self, meta):
        for note in meta["truncation_notes"]:
            self.assertEqual(set(note), {"json_path", "kind", "entry"})
            value = _resolve_pointer(meta, note["json_path"])
            if note["kind"] == "string":
                self.assertRegex(value, r"…\[truncated \d+ bytes\]$")
            else:
                self.assertEqual(value["truncated"]["kind"], note["kind"])

    def test_string_byte_limit(self):
        json_ = _export._Json(_export._PathMap(self.tmp))
        with mock.patch.object(_export, "_MAX_STRING_BYTES", 10):
            cases = {"abcdefghijkl": "abcdefghij…[truncated 2 bytes]",
                     "ééééééé": "ééééé…[truncated 4 bytes]",
                     "日本語日本語": "日本語…[truncated 9 bytes]",
                     "abcdefghij": "abcdefghij",
                     "日本語x": "日本語x"}
            for text, expected in cases.items():
                with self.subTest(text=text):
                    out = json_.convert(text, "/x", entry="e")
                    self.assertEqual(out, expected)
                    out.encode("utf-8").decode("utf-8")
            # "日本語x" is exactly 10 bytes: untouched
        self.assertEqual(len(json_.notes), 3)
        self.assertEqual(json_.notes[0], {"json_path": "/x", "kind": "string",
                                          "entry": "e"})

    def test_json_limits(self):
        toml = copy_fixture("uhfk_u8")
        _edit_toml(toml, "[file.input.interaction]",
                   "[file.input.interaction]\nHund = 3")
        deep = [[[[[[[[["x"]]]]]]]]]
        limits = {"_MAX_STRING_BYTES": 70, "_MAX_LIST": 20, "_MAX_KEYS": 20,
                  "_MAX_DEPTH": 5}
        with mock.patch.multiple(_export, **limits), \
                _wrapped(energy=_with_fields(long="é" * 100, many=list(range(30)),
                                             wide={str(i): i for i in range(30)},
                                             deep=deep),
                         scf_status=_refusing(ValueError("y" * 200))):
            dest, meta, warned = self.export(toml, include=["energy", "scf_status"])
        fields = meta["entries"]["energy"]["fields"]
        self.assertTrue(fields["long"].startswith("é" * 35 + "…[truncated 130 bytes]"))
        self.assertEqual(fields["many"], {"truncated": {"kind": "list", "length": 30}})
        self.assertEqual(fields["wide"], {"truncated": {"kind": "mapping", "keys": 30}})
        self.assertEqual(_resolve_pointer(meta, "/entries/energy/fields/deep/0/0/0/0"),
                         {"truncated": {"kind": "depth", "depth": 5}})
        notes = meta["truncation_notes"]
        self.assert_notes_resolve(meta)
        expected = [
            {"json_path": "/entries/energy/fields/deep/0/0/0/0", "kind": "depth",
             "entry": "energy"},
            {"json_path": "/entries/energy/fields/long", "kind": "string",
             "entry": "energy"},
            {"json_path": "/entries/energy/fields/many", "kind": "list",
             "entry": "energy"},
            {"json_path": "/entries/energy/fields/wide", "kind": "mapping",
             "entry": "energy"},
            {"json_path": "/skipped/0/message", "kind": "string", "entry": None}]
        for record in expected:
            self.assertIn(record, notes)
        hund = [i for i, r in enumerate(meta["inputs"]) if r["role"] == "hund"]
        self.assertEqual(meta["inputs"][hund[0]]["status"], "invalid")
        self.assertIn({"json_path": "/inputs/{}/note".format(hund[0]), "kind": "string",
                       "entry": None}, notes)
        # no entry is skipped by a limit
        self.assertEqual(list(meta["entries"]), ["energy"])
        self.assertEqual([s["entry"] for s in meta["skipped"]], ["scf_status"])
        self.assertEqual(len(warned), 1)

    def test_set_element_pointers(self):
        json_ = _export._Json(_export._PathMap(self.tmp))
        value = {"s": frozenset({"b" * 20, "a" * 20, "short",
                                 frozenset({"z" * 20, "y" * 20, 1})}),
                 "t": {"c" * 20, "d"}}
        with mock.patch.object(_export, "_MAX_STRING_BYTES", 10):
            out = json_.convert(value, "/x", entry="e")
        doc = {"x": out}
        self.assertEqual(len(json_.notes), 5)
        for note in json_.notes:
            self.assertNotIn("/-", note["json_path"])
            self.assertRegex(_resolve_pointer(doc, note["json_path"]),
                             r"…\[truncated \d+ bytes\]$")
        self.assertEqual(len({n["json_path"] for n in json_.notes}), 5)
        self.assertEqual(out["s"], sorted(out["s"], key=_export._canonical))

    def test_fit_drops_note_at_replaced_block(self):
        json_ = _export._Json(_export._PathMap(self.tmp))
        with mock.patch.object(_export, "_MAX_KEYS", 3):
            block = json_.convert({str(i): i for i in range(5)}, "/entries/e/meta",
                                  entry="e")
        self.assertEqual(json_.notes, [{"json_path": "/entries/e/meta",
                                        "kind": "mapping", "entry": "e"}])
        meta = {"entries": {"e": {"meta": block, "fields": {"x": "y" * 400}}},
                "truncation_notes": json_.notes}
        size = len(_export._dumps(meta).encode("utf-8"))
        with mock.patch.object(_export, "_MAX_TOTAL", size - 1):
            text = _export._fit(meta, json_)
        doc = json.loads(text)
        notes = doc["truncation_notes"]
        paths = [n["json_path"] for n in notes]
        self.assertEqual(len(paths), len(set(paths)))
        self.assertIn({"json_path": "/entries/e/meta", "kind": "size", "entry": "e"},
                      notes)
        self.assertNotIn({"json_path": "/entries/e/meta", "kind": "mapping",
                          "entry": "e"}, notes)
        self.assert_notes_resolve(doc)

    def test_options_limit(self):
        json_ = _export._Json(_export._PathMap(self.tmp))
        values = dict.fromkeys(_export._OPTION_KEYS)
        values["base_dir"] = "/" + "d" * 40
        with mock.patch.object(_export, "_MAX_STRING_BYTES", 10):
            out = _export._options_json(json_, values)
        self.assertEqual(list(out), list(_export._OPTION_KEYS))
        self.assertEqual(json_.notes, [{"json_path": "/options/base_dir",
                                        "kind": "string", "entry": None}])

    def test_total_size(self):
        dest, base, _ = self.export(self.toml, self.tmp / "base", deterministic=True)
        size = (dest / "metadata.json").stat().st_size
        largest = max(base["entries"], key=lambda name: len(
            _export._canonical(base["entries"][name]["meta"]).encode()))
        with mock.patch.object(_export, "_MAX_TOTAL", size - 1):
            dest, meta, _ = self.export(self.toml, self.tmp / "small", deterministic=True)
        self.assertLessEqual((dest / "metadata.json").stat().st_size, size - 1)
        notes = meta["truncation_notes"]
        self.assertEqual(notes[0], {"json_path": "/entries/{}/meta".format(largest),
                                    "kind": "size", "entry": largest})
        self.assertEqual(meta["entries"][largest]["meta"]["truncated"]["kind"], "size")
        self.assert_notes_resolve(meta)
        # a truncation inside a replaced block is no longer listed
        with mock.patch.object(_export, "_MAX_TOTAL", size - 1), \
                mock.patch.object(_export, "_MAX_STRING_BYTES", 30), \
                _wrapped(**{largest: _with_meta(long="x" * 100)}):
            dest, meta, _ = self.export(self.toml, self.tmp / "dropped",
                                        deterministic=True)
        self.assert_notes_resolve(meta)
        self.assertFalse(any(n["json_path"].startswith("/entries/{}/meta/".format(
            largest)) for n in meta["truncation_notes"]))
        out = self.tmp / "tiny"
        with mock.patch.object(_export, "_MAX_TOTAL", 1000):
            with self.assertRaises(ValueError):
                hr.export(self.toml, out)
        self.assert_nothing_left(out)


class TestPaths(_ExportCase):

    def test_deterministic_bytes(self):
        toml = copy_fixture("uhfk_u8")
        (self.tmp / "a").mkdir()
        (self.tmp / "b").mkdir()
        a, meta, _ = self.export(toml, self.tmp / "a" / "out", deterministic=True)
        b, _, _ = self.export(toml, self.tmp / "b" / "out", deterministic=True)
        for name in ("metadata.json", "arrays.npz"):
            self.assertEqual((a / name).read_bytes(), (b / name).read_bytes(), name)
        self.assertIsNone(meta["created"])
        self.assertIsNone(meta["environment"])
        self.assertTrue(meta["deterministic"])

    def test_paths_map(self):
        toml = copy_fixture("uhfk_u8")
        outside = self.tmp / "elsewhere"
        outside.mkdir()
        shutil.move(str(toml.parent / "geom.dat"), str(outside / "geom.dat"))
        os.symlink(outside / "geom.dat", toml.parent / "geom.dat")
        dest, meta, _ = self.export(toml)
        files = meta["paths"]["files"]
        root = Path(meta["paths"]["source_root_absolute"])
        self.assertEqual(root.as_posix(), meta["inventory"]["path_base"])
        self.assertEqual((dest / meta["paths"]["source_root"]).resolve(), root.resolve())
        typed = [meta["source"]["input_path"]]
        for entry in meta["entries"].values():
            typed += entry["sources"]
        for record in meta["inputs"]:
            typed += [record["source"], record["resolved"]]
        typed += [c["path"] for c in meta["changed_during_export"]]
        typed = [t for t in typed if t is not None]
        self.assertIn("output/green.dat.npz", typed)
        for key in typed:
            self.assertIn(key, files)
        for key, info in files.items():
            source = Path(key) if PurePosixPath(key).is_absolute() else root / key
            self.assertEqual(info["outside_root"], PurePosixPath(key).is_absolute(), key)
            self.assertEqual(Path(dest / info["export_relative"]).resolve(),
                             source.resolve(), key)
        geom = [r for r in meta["inputs"] if r["role"] == "geometry"][0]
        self.assertTrue(geom["symlink"])
        target = Path(os.path.realpath(outside / "geom.dat")).as_posix()
        self.assertEqual(geom["resolved"], target)
        self.assertEqual(files[target]["outside_root"], True)

    def test_path_roles(self):
        toml = copy_fixture("uhfk_u8")
        outside = self.tmp / "elsewhere"
        outside.mkdir()
        shutil.move(str(toml.parent / "transfer.dat"), str(outside / "transfer.dat"))
        os.symlink(outside / "transfer.dat", toml.parent / "transfer.dat")
        stages = []
        real_stage = _export._stage

        def stage(dest):
            stages.append(real_stage(dest))
            return stages[-1]

        dest = self.tmp / "out"
        with mock.patch.object(_export, "_stage", stage):
            dest, meta, _ = self.export(toml, dest, base_dir=toml.parent.resolve())
        self.assertEqual(len(stages), 1)
        dest_text, stage_text = str(dest), str(stages[0])
        files = meta["paths"]["files"]
        root = meta["paths"]["source_root_absolute"]

        # the role of every typed path field of the schema (patterns: * one
        # key or index, ** any depth)
        roles = {
            "/files/*": "generated_key",
            "/inputs/*/copied_as": "generated",
            "/paths/files/*/export_relative": "generated",
            "/paths/source_root": "generated",
            "/paths/files/*": "source_key",
            "/inputs/*/source": "source",
            "/inputs/*/resolved": "source",
            "/inputs/*/value": "raw",
            "/source/input_path": "source",
            "/options/base_dir": "source",
            "/entries/*/reader_args/base_dir": "source",
            "/entries/*/sources/*": "source",
            "/entries/*/provenance/source": "source",
            "/changed_during_export/*/path": "source",
            "/paths/source_root_absolute": "absolute",
            "/inventory/**": "absolute",
        }

        def match(pattern, pointer):
            p, q = pattern.split("/")[1:], pointer.split("/")[1:]
            if p and p[-1] == "**":
                return q[:len(p) - 1] == p[:-1] or all(
                    a in ("*", b) for a, b in zip(p[:-1], q))
            return len(p) == len(q) and all(a in ("*", b) for a, b in zip(p, q))

        def role_of(pointer):
            found = [r for pat, r in roles.items() if match(pat, pointer)]
            return found[0] if found else None

        def check_generated(value, pointer):
            self.assertFalse(PurePosixPath(value).is_absolute(), pointer)
            self.assertNotIn(dest_text, value, pointer)
            self.assertNotIn(stage_text, value, pointer)
            self.assertNotIn(os.path.realpath(stage_text), value, pointer)

        def check_source(value, pointer):
            self.assertIn(value, files, pointer)
            self.assertEqual(PurePosixPath(value).is_absolute(),
                             files[value]["outside_root"], pointer)

        generated = {"arrays.npz", "metadata.json"} | {
            r["copied_as"] for r in meta["inputs"] if r["copied_as"]}
        reader_text = ("/fields", "/meta", "/notes", "/legacy_notes")
        seen = set()
        for key in meta["files"]:
            check_generated(key, "/files/" + key)
        for key in files:
            check_source(key, "/paths/files/" + key)
        for pointer, value in _walk_json(meta):
            if pointer.startswith(("/inventory", "/conventions")):
                continue
            found = [pat for pat in roles if match(pat, pointer)]
            seen.update(found)
            role = roles[found[0]] if found else None
            if not isinstance(value, str):
                continue
            self.assertNotIn(stage_text, value, pointer)
            # a string naming a source or generated file is in a field with a
            # role (reader data inside an entry excepted)
            if (value in files or value in generated) and not (
                    pointer.startswith("/entries/")
                    and any(part in pointer for part in reader_text)):
                self.assertIsNotNone(role, pointer)
            if role == "generated":
                check_generated(value, pointer)
            elif role == "source":
                check_source(value, pointer)
        expected = set(roles) - {"/inventory/**", "/entries/*/provenance/source",
                                 "/changed_during_export/*/path"}
        self.assertEqual(expected - seen, set())
        self.assertNotIn(dest_text, json.dumps(meta["paths"]["source_root"]))
        self.assertEqual(meta["options"]["base_dir"], ".")
        self.assertEqual(meta["entries"]["bands"]["reader_args"]["base_dir"], ".")
        # the allowed absolute strings
        self.assertEqual(meta["inventory"]["path_base"], root)
        self.assertTrue(PurePosixPath(root).is_absolute())
        absolute = [k for k in files if PurePosixPath(k).is_absolute()]
        self.assertEqual(absolute, [Path(os.path.realpath(
            outside / "transfer.dat")).as_posix()])


class TestErrorPolicy(_ExportCase):

    @classmethod
    def setUpClass(cls):
        cls.toml = copy_fixture("uhfk_u8")

    def refusing_copy(self):
        toml = copy_fixture("uhfk_u8")
        out = toml.parent / "output"
        shutil.copyfile(out / "eigen.dat.npz", out / "green.dat.npz")
        return toml

    def test_reader_refusal_strict_false(self):
        toml = self.refusing_copy()
        dest, meta, warned = self.export(toml)
        skipped = {s["entry"]: s for s in meta["skipped"]}
        self.assertEqual(sorted(skipped), ["uhfk_green", "uhfk_order"])
        for record in skipped.values():
            self.assertEqual(list(record), ["entry", "output_keys", "error", "message"])
            self.assertEqual(record["error"], "UnsupportedLayoutError")
            self.assertEqual(record["output_keys"], ["green"])
            self.assertNotIn(str(toml.parent.resolve()) + "/", record["message"])
        self.assertIn("bands", meta["entries"])
        self.assertEqual(len(warned), 1)
        self.assertIn("uhfk_green", str(warned[0].message))
        self.assertIn("uhfk_order", str(warned[0].message))

    def test_reader_refusal_strict_true(self):
        toml = self.refusing_copy()
        raised = []

        def spy(inner, run, options):
            try:
                return inner(run, options)
            except reg._ReaderRefusal as exc:
                raised.append(exc.original)
                raise

        dest = self.tmp / "out"
        with _wrapped(uhfk_green=spy), self.assertRaises(UnsupportedLayoutError) as cm:
            hr.export(toml, dest, strict=True)
        self.assertIs(cm.exception, raised[0])
        self.assert_nothing_left(dest)

    def test_reader_os_error(self):
        # an OSError raised inside the reader call is a refusal: skipped
        # without strict, the reader's own exception with strict
        error = PermissionError(errno.EACCES, "denied")
        with _wrapped(bands=_refusing(error)):
            _, meta, warned = self.export(self.toml)
        self.assertEqual([(s["entry"], s["error"]) for s in meta["skipped"]],
                         [("bands", "PermissionError")])
        self.assertNotIn("bands", meta["entries"])
        self.assertIn("energy", meta["entries"])
        self.assertEqual(len(warned), 1)
        self.assertIn("bands", str(warned[0].message))
        dest = self.tmp / "strict"
        with _wrapped(bands=_refusing(error)), \
                self.assertRaises(PermissionError) as cm:
            hr.export(self.toml, dest, strict=True)
        self.assertIs(cm.exception, error)
        self.assert_nothing_left(dest)

    def test_ambiguous_candidates(self):
        directory = self.tmp / "loose"
        (directory / "output").mkdir(parents=True)
        shutil.copyfile(self.toml.parent / "output" / "energy.dat",
                        directory / "energy.dat")
        other = copy_fixture("uhfr_tutorial")
        shutil.copyfile(other.parent / "output" / "energy.dat",
                        directory / "output" / "energy.dat")
        _, meta, warned = self.export(directory)
        skipped = {s["entry"]: s["error"] for s in meta["skipped"]}
        self.assertEqual(skipped.get("energy"), "AmbiguousRunError")
        self.assertIn("energy", str(warned[0].message))
        dest = self.tmp / "strict"
        with self.assertRaises(AmbiguousRunError):
            hr.export(directory, dest, strict=True)
        self.assert_nothing_left(dest)

    def test_write_error_propagates(self):
        for strict in (False, True):
            with self.subTest(strict=strict):
                dest = self.tmp / "out{}".format(int(strict))
                with mock.patch.object(_export._NpzWriter, "write",
                                       side_effect=OSError(errno.ENOSPC, "full")):
                    with self.assertRaises(OSError) as cm:
                        hr.export(self.toml, dest, strict=strict)
                self.assertEqual(cm.exception.errno, errno.ENOSPC)
                self.assert_nothing_left(dest)

    def test_metadata_error_propagates(self):
        for strict in (False, True):
            with self.subTest(strict=strict):
                dest = self.tmp / "out{}".format(int(strict))
                with _wrapped(energy=_with_fields(bad=object())):
                    with self.assertRaises(TypeError):
                        hr.export(self.toml, dest, strict=strict)
                self.assert_nothing_left(dest)

    def test_copy_error_propagates(self):
        for strict in (False, True):
            with self.subTest(strict=strict):
                dest = self.tmp / "out{}".format(int(strict))
                with mock.patch.object(_export, "_hash_copy",
                                       side_effect=OSError(errno.EIO, "io")):
                    with self.assertRaises(OSError):
                        hr.export(self.toml, dest, strict=strict)
                self.assert_nothing_left(dest)

    def test_internal_value_error_propagates(self):
        # a ValueError outside the reader call is a bug, never a refusal
        for strict in (False, True):
            with self.subTest(strict=strict):
                dest = self.tmp / "out{}".format(int(strict))
                with mock.patch.object(reg._Names, "claim",
                                       side_effect=ValueError("internal naming bug")):
                    with warnings.catch_warnings():
                        warnings.simplefilter("error")
                        with self.assertRaisesRegex(ValueError, "internal naming bug"):
                            hr.export(self.toml, dest, strict=strict)
                self.assert_nothing_left(dest)

    def test_refusal_marked_only_in_export(self):
        # outside an export the extractors raise the reader's own error
        toml = self.refusing_copy()
        run = open_run(toml)
        options = reg.ExportOptions(legacy=False, with_vectors=False)
        with self.assertRaises(UnsupportedLayoutError):
            reg._BY_NAME["uhfk_green"].extract(run, options)
        with reg._refusals_marked(), self.assertRaises(reg._ReaderRefusal) as cm:
            reg._BY_NAME["uhfk_green"].extract(run, options)
        self.assertIsInstance(cm.exception.original, UnsupportedLayoutError)

    def test_interrupt_cleans_staging(self):
        dest = self.tmp / "out"
        with _wrapped(bands=_raising(KeyboardInterrupt())):
            with self.assertRaises(KeyboardInterrupt):
                hr.export(self.toml, dest)
        self.assert_nothing_left(dest)

    def test_other_reader_error_propagates(self):
        dest = self.tmp / "out"
        with _wrapped(bands=_raising(RuntimeError("bug"))):
            with self.assertRaises(RuntimeError):
                hr.export(self.toml, dest)
        self.assert_nothing_left(dest)


class TestDestination(_ExportCase):

    @classmethod
    def setUpClass(cls):
        cls.toml = copy_fixture("uhfk_u8")

    def test_dest_rules(self):
        (self.tmp / "empty").mkdir()
        (self.tmp / "full").mkdir()
        (self.tmp / "full" / "x").write_text("x")
        (self.tmp / "file").write_text("x")
        os.symlink(self.tmp / "empty", self.tmp / "link")
        os.symlink(self.tmp / "nowhere", self.tmp / "dangling")
        with self.no_open():
            for name in ("empty", "full", "file", "link", "dangling"):
                with self.subTest(dest=name):
                    with self.assertRaises(FileExistsError):
                        hr.export(self.toml, self.tmp / name)
            with self.assertRaises(FileNotFoundError):
                hr.export(self.toml, self.tmp / "missing" / "out")
            # a target that does not exist: a directory meant (input_file=)
            # or a dangling symlink, named in the error
            with self.assertRaises(FileNotFoundError) as cm:
                hr.export(self.tmp / "no-run", self.tmp / "out", input_file="input.toml")
            self.assertEqual(cm.exception.filename, str(self.tmp / "no-run"))
            for name in ("dangling.toml", "dangling.dat"):
                os.symlink(self.tmp / "nowhere", self.tmp / name)
                with self.subTest(target=name), \
                        self.assertRaisesRegex(FileNotFoundError, "dangling symlink"):
                    hr.export(self.tmp / name, self.tmp / "out")
        cwd = os.getcwd()
        self.addCleanup(os.chdir, cwd)
        os.chdir(self.tmp)
        out = hr.export(self.toml, "relative")
        self.assertEqual(out.resolve(), (self.tmp / "relative").resolve())
        self.assertTrue(out.is_absolute())
        self.assertTrue((self.tmp / "relative" / "metadata.json").is_file())

    def creating(self, make):
        """A bands wrapper that creates something at ``self.dest`` first."""
        def wrap(inner, run, options):
            make(self.dest)
            return inner(run, options)
        return wrap

    def test_dest_created_during_export(self):
        self.dest = self.tmp / "out"

        def make(dest):
            dest.mkdir()
            (dest / "theirs").write_text("keep")

        with _wrapped(bands=self.creating(make)):
            with self.assertRaises(FileExistsError) as cm:
                hr.export(self.toml, self.dest)
        self.assertIsInstance(cm.exception.__cause__, OSError)
        self.assertEqual(os.listdir(self.dest), ["theirs"])
        self.assertEqual((self.dest / "theirs").read_text(), "keep")
        self.assertEqual([p for p in os.listdir(self.tmp)
                          if p.startswith(_export.STAGE_PREFIX)], [])

    def test_rename_race_file(self):
        self.dest = self.tmp / "out"
        with _wrapped(bands=self.creating(lambda d: d.write_text("mine"))):
            with self.assertRaises(FileExistsError) as cm:
                hr.export(self.toml, self.dest)
        self.assertIsInstance(cm.exception.__cause__, OSError)
        self.assertNotIsInstance(cm.exception.__cause__, FileExistsError)
        self.assertEqual(self.dest.read_text(), "mine")
        self.assertEqual(sorted(os.listdir(self.tmp)), ["out"])

    def test_rename_race_symlink(self):
        self.dest = self.tmp / "out"
        target = self.tmp / "target"
        target.mkdir()
        with _wrapped(bands=self.creating(lambda d: os.symlink(target, d))):
            with self.assertRaises(FileExistsError) as cm:
                hr.export(self.toml, self.dest)
        self.assertIsInstance(cm.exception.__cause__, OSError)
        self.assertTrue(self.dest.is_symlink())
        self.assertEqual(os.listdir(target), [])
        self.assertEqual(sorted(os.listdir(self.tmp)), ["out", "target"])

    def test_rename_race_empty_dir(self):
        # POSIX rename(2) replaces an empty directory: the accepted TOCTOU
        self.dest = self.tmp / "out"
        with _wrapped(bands=self.creating(lambda d: d.mkdir())):
            out = hr.export(self.toml, self.dest)
        self.assertTrue((out / "metadata.json").is_file())
        self.assertEqual(sorted(os.listdir(self.tmp)), ["out"])

    def test_rename_error_normalisation(self):
        cases = [FileExistsError(errno.EEXIST, "x"), IsADirectoryError(errno.EISDIR, "x"),
                 NotADirectoryError(errno.ENOTDIR, "x"), OSError(errno.ENOTEMPTY, "x"),
                 OSError(errno.EEXIST, "x")]
        for i, error in enumerate(cases):
            with self.subTest(error=error):
                dest = self.tmp / "out{}".format(i)
                with mock.patch("os.rename", side_effect=error):
                    with self.assertRaises(FileExistsError) as cm:
                        hr.export(self.toml, dest)
                self.assertIs(cm.exception.__cause__, error)
                self.assert_nothing_left(dest)
        dest = self.tmp / "xdev"
        error = OSError(errno.EXDEV, "cross-device")
        with mock.patch("os.rename", side_effect=error):
            with self.assertRaises(OSError) as cm:
                hr.export(self.toml, dest)
        self.assertIs(cm.exception, error)
        self.assert_nothing_left(dest)

    def test_umask_respected(self):
        old = os.umask(0o022)
        self.addCleanup(os.umask, old)
        with mock.patch("os.umask", side_effect=AssertionError("umask called")):
            out = hr.export(self.toml, self.tmp / "out")
        self.assertEqual(os.stat(out).st_mode & 0o777, 0o755)


class TestArguments(_ExportCase):

    @classmethod
    def setUpClass(cls):
        cls.toml = copy_fixture("uhfk_u8")

    def test_argument_validation(self):
        run = open_run(self.toml)
        plain = self.tmp / "plain.dat"
        plain.write_text("x")
        bad = [
            (ValueError, dict(fmt="hdf5")),
            (TypeError, dict(include="bands")),
            (TypeError, dict(include=b"bands")),
            (TypeError, dict(include=5)),
            (TypeError, dict(include=[1])),
            (ValueError, dict(include=["band"])),
            (ValueError, dict(include=["bands", "bands"])),
            (ValueError, dict(include=["gap_symmetry"])),
            (ValueError, dict(point_group="D4h")),
            (ValueError, dict(lattice_tol=1e-6)),
            (ValueError, dict(point_group="C4v", lattice_tol=-1)),
            (TypeError, dict(order_options=[("site_positions", None)])),
            (ValueError, dict(order_options={"site_position": np.zeros((4, 3))})),
            (ValueError, dict(order_options={"site_positions": np.zeros((4, 2))})),
            (ValueError, dict(order_options={"site_positions":
                                             np.full((4, 3), np.nan)})),
            (TypeError, dict(order_options={"site_positions": [["a", "b", "c"]]})),
            (TypeError, dict(order_options={"site_of_orbital": [0.5]})),
            (TypeError, dict(order_options={"site_of_orbital": [True]})),
            (ValueError, dict(order_options={"site_of_orbital": [-1]})),
            (ValueError, dict(order_options={"site_of_orbital": [[0]]})),
            # past the int64 range: refused before the conversion would wrap
            (ValueError, dict(order_options={"site_of_orbital":
                                             np.array([2**63], dtype=np.uint64)})),
            (TypeError, dict(order_options={"lattice_shape": (True, 1, 1)})),
            (TypeError, dict(order_options={"order_floor": True})),
            (TypeError, dict(order_options={"order_floor": "1e-3"})),
            (ValueError, dict(order_options={"order_floor": -1e-3})),
            (ValueError, dict(order_options={"order_floor": float("nan")})),
            (ValueError, dict(order_options={"lattice_shape": (1, 1)})),
            (ValueError, dict(order_options={"lattice_shape": [1, 1, 1, 1]})),
            # no axis order, or no items
            (TypeError, dict(order_options={"lattice_shape": {1, 2, 3}})),
            (TypeError, dict(order_options={"lattice_shape": {1: 1, 2: 2, 3: 3}})),
            (TypeError, dict(order_options={"lattice_shape": np.array(3)})),

            (ValueError, dict(order_options={"lattice_shape": (0, 1, 1)})),
            (TypeError, dict(legacy="yes")),
            (TypeError, dict(with_vectors=1)),
            (TypeError, dict(copy_inputs=None)),
            (TypeError, dict(deterministic="no")),
            (TypeError, dict(strict=0)),
            (TypeError, dict(base_dir=3)),
            (ValueError, dict(target=run, base_dir=self.toml.parent)),
            (ValueError, dict(target=run, input_file="input.toml")),
            (ValueError, dict(input_file="input.toml")),
            (ValueError, dict(target=plain)),
            (TypeError, dict(target=3)),
            (TypeError, dict(dest=3)),
        ]
        with self.no_open():
            for error, kwargs in bad:
                kwargs = dict(kwargs)
                target = kwargs.pop("target", self.toml)
                dest = kwargs.pop("dest", self.tmp / "out")
                with self.subTest(kwargs=kwargs, target=target):
                    with self.assertRaises(error):
                        hr.export(target, dest, **kwargs)
                    if isinstance(dest, Path):
                        self.assert_nothing_left(dest)

    def test_include_bytes_message(self):
        with self.no_open(), self.assertRaises(TypeError) as cm:
            hr.export(self.toml, self.tmp / "out", include=b"bands")
        self.assertIn("not bytes", str(cm.exception))
        self.assertNotIn("pass include=", str(cm.exception))

    def test_order_options_warning_after_dest(self):
        # the warning about ignored order options comes after dest is
        # complete, as the other warnings: under -W error the export is in place
        dest = self.tmp / "out"
        with warnings.catch_warnings():
            warnings.simplefilter("error", UserWarning)
            with self.assertRaisesRegex(UserWarning, "lattice_shape"):
                hr.export(self.toml, dest, include=["energy"],
                          order_options={"lattice_shape": (4, 4, 1)})
        self.assertTrue((dest / "metadata.json").is_file())

    def test_reader_base_dir_of_a_run(self):
        # a Run opened with base_dir= records the root the readers used; the
        # option itself stays null (it cannot be given with a Run)
        run = open_run(self.toml, base_dir=self.toml.parent)
        self.assertEqual(run.base_dir_source, "argument")
        _, meta, _ = self.export(run, include=["energy"])
        self.assertIsNone(meta["options"]["base_dir"])
        self.assertEqual(meta["entries"]["energy"]["reader_args"], {"base_dir": "."})
        _, meta, _ = self.export(open_run(self.toml), self.tmp / "plain",
                                 include=["energy"])
        self.assertEqual(meta["entries"]["energy"]["reader_args"], {"base_dir": None})

    def test_site_positions_finite_as_float64(self):
        # finiteness is checked on the float64 values that are exported
        if np.finfo(np.longdouble).max <= np.finfo(np.float64).max:
            self.skipTest("long double is float64 on this platform")
        big = np.full((1, 3), np.finfo(np.longdouble).max, dtype=np.longdouble)
        with self.assertRaisesRegex(ValueError, "finite"):
            _export._check_order_options({"site_positions": big})

    def test_site_of_orbital_int64_range(self):
        big = np.array([2**63, 0], dtype=np.uint64)
        self.assertLess(big.astype(np.int64).min(), 0)      # the wrap guarded against
        dest = self.tmp / "out"
        with self.no_open(), self.assertRaises(ValueError) as cm:
            hr.export(self.toml, dest, order_options={"site_of_orbital": big})
        self.assertIn("site_of_orbital", str(cm.exception))
        self.assert_nothing_left(dest)
        top = np.iinfo(np.int64).max
        out = _export._check_order_options(
            {"site_of_orbital": np.array([top], dtype=np.uint64)})
        self.assertEqual(out["site_of_orbital"].dtype, np.int64)
        self.assertEqual(int(out["site_of_orbital"][0]), top)

    def test_valid_options(self):
        _, meta, warned = self.export(
            self.toml, include=("uhfk_order", "energy"),
            order_options={"site_of_orbital": np.array([0]),
                           "site_positions": [[0, 0, 0]]})
        self.assertEqual(warned, [])
        self.assertEqual(list(meta["entries"]), ["energy", "uhfk_order"])
        self.assertEqual(meta["options"]["include"], ["energy", "uhfk_order"])
        self.assertEqual(meta["options"]["order_options"],
                         {"site_of_orbital": [0], "site_positions": [[0.0, 0.0, 0.0]]})
        self.assertEqual(meta["entries"]["uhfk_order"]["reader_args"], {
            "base_dir": None, "legacy": False, "site_of_orbital": [0],
            "site_positions": [[0.0, 0.0, 0.0]], "order_floor": None})
        not_included = {r["name"] for r in meta["not_exported"]
                        if r["reason"] == "not included"}
        self.assertEqual(not_included, {"scf_status", "bands", "uhfk_green"})

    def test_order_floor(self):
        _, meta, warned = self.export(self.toml, include=["uhfk_order"],
                                      order_options={"order_floor": np.float64(0.6)})
        self.assertEqual(warned, [])
        self.assertEqual(meta["options"]["order_options"], {"order_floor": 0.6})
        entry = meta["entries"]["uhfk_order"]
        self.assertEqual(entry["reader_args"]["order_floor"], 0.6)
        self.assertIsNone(entry["fields"]["spin_ordering_vector"])
        self.assertEqual(entry["meta"]["order_floor"], 0.6)
        self.assertEqual(entry["meta"]["order_floor_source"], "given")
        self.assertNotIn("order_floor_residual_file", entry["meta"])
        for bad in (10 ** 400, float("inf"), float("nan"), -1.0):
            with self.subTest(bad=str(bad)[:5]), \
                    self.assertRaisesRegex(ValueError, "order_floor must be finite"):
                self.export(self.toml, order_options={"order_floor": bad})

    def test_order_floor_residual_file(self):
        """The file that gives the default floor is a source of the entry,
        and a change of it during the export is reported."""
        toml = copy_fixture("uhfk_u8")
        out = toml.parent / "output"

        def export(name):
            _, meta, _ = self.export(toml, self.tmp / name, include=["uhfk_order"])
            entry = meta["entries"]["uhfk_order"]
            return entry["sources"][2:], entry["meta"], meta
        for name in ("scf_status.dat", "check.dat"):
            sources, entry_meta, _ = export(name[:3])
            self.assertEqual(sources, ["output/" + name])
            self.assertEqual(entry_meta["order_floor_residual_file"], "output/" + name)
            if name == "scf_status.dat":
                (out / name).unlink()           # then print_check gives it

        shutil.copy(fixture("uhfk_u8").parent / "output" / "scf_status.dat", out)
        real_add = _export._Snapshot.add

        def add(snapshot, path):
            real_add(snapshot, path)
            if os.fspath(path).endswith("scf_status.dat"):
                with open(path, "a") as f:
                    f.write("\n")
        with mock.patch.object(_export._Snapshot, "add", add):
            _, _, meta = export("changed")
        self.assertIn("output/scf_status.dat",
                      [c["path"] for c in meta["changed_during_export"]])
        (out / "scf_status.dat").unlink()
        (out / "check.dat").write_text("garbage\n")
        sources, entry_meta, _ = export("damaged")
        self.assertEqual(sources, [])
        self.assertNotIn("order_floor_residual_file", entry_meta)

    def test_order_options_ignored(self):
        _, meta, warned = self.export(self.toml,
                                      order_options={"lattice_shape": (4, 4, 1)})
        self.assertEqual(meta["options"]["order_options_ignored"], ["lattice_shape"])
        self.assertEqual(meta["options"]["order_options"], {"lattice_shape": [4, 4, 1]})
        self.assertEqual(len(warned), 1)
        self.assertIn("lattice_shape", str(warned[0].message))

    def test_run_target_and_directory(self):
        run = open_run(self.toml)
        _, meta, _ = self.export(run, self.tmp / "a")
        self.assertEqual(meta["source"]["input_path"], "input.toml")
        _, meta, _ = self.export(self.toml.parent, self.tmp / "b")
        self.assertEqual(meta["source"]["config_source"], "toml")
        self.assertIn("bands", meta["entries"])


class TestExportRuns(_ExportCase):

    def test_config_free_export(self):
        toml = copy_fixture("uhfk_u8")
        directory = toml.parent / "output"
        dest, meta, warned = self.export(directory)
        self.assertEqual(list(meta["entries"]), ["energy", "scf_status"])
        self.assertEqual(meta["inputs"], [])
        self.assertFalse((dest / "input").exists())
        self.assertIn({"kind": "input", "name": "input",
                       "reason": "the run was opened without its input file"},
                      meta["not_exported"])
        needs = {r["name"] for r in meta["not_exported"]
                 if r["reason"] == "needs the input file"}
        # the mode is ignored without the input file: every entry of a key
        # present needs it
        self.assertTrue({"bands", "uhfk_green", "uhfk_order"} <= needs, needs)
        self.assertEqual(needs & {"energy", "scf_status"}, set())
        self.assertEqual(meta["source"]["config_source"], "none")
        self.assertIsNone(meta["source"]["input_path"])

    def test_changed_during_export(self):
        toml = copy_fixture("uhfk_u8")
        _edit_toml(toml, "[file.input.interaction]",
                   "[file.input.interaction]\nHund = \"hund_absent.dat\"")
        out = toml.parent / "output"
        unstatable = os.path.realpath(out / "check.dat")
        real_stat = os.stat
        final = []

        extra = toml.parent.resolve() / "extra.dat"
        extra.write_text("x")

        def modify(inner, run, options):
            # a source the reader names that is not an output of the run
            result = inner(run, options)
            with open(out / "energy.dat", "a") as f:
                f.write("\n")
            return dataclasses.replace(result, sources=result.sources + (extra,))

        def replace(inner, run, options):
            shutil.copyfile(out / "green.dat.npz", out / "copy.npz")
            os.replace(out / "copy.npz", out / "green.dat.npz")
            return inner(run, options)

        def delete(inner, run, options):
            result = inner(run, options)
            os.remove(out / "eigen.dat.npz")
            extra.write_text("changed after it was read")
            return result

        def stat(path, *args, **kwargs):
            if final and os.fspath(path) == unstatable:
                raise PermissionError(errno.EACCES, "denied", path)
            return real_stat(path, *args, **kwargs)

        real_changes = _export._Snapshot.changes

        def changes(snapshot):
            final.append(True)
            return real_changes(snapshot)

        with _wrapped(energy=modify, uhfk_green=replace, bands=delete), \
                mock.patch.object(_export._Snapshot, "changes", changes), \
                mock.patch("os.stat", stat):
            # print_check (check.dat) is baselined as an output scf_status reads
            _, meta, warned = self.export(toml, include=["energy", "scf_status",
                                                         "bands", "uhfk_green"])
        changed = {c["path"]: (c["change"], c["detail"])
                   for c in meta["changed_during_export"]}
        self.assertEqual(changed, {
            "output/energy.dat": ("modified", None),
            "extra.dat": ("modified", None),
            "output/green.dat.npz": ("replaced", None),
            "output/eigen.dat.npz": ("deleted", None),
            "output/check.dat": ("unstatable", "EACCES"),
            "hund_absent.dat": ("missing", _export.MISSING_DETAIL)})
        self.assertEqual([c["path"] for c in meta["changed_during_export"]],
                         sorted(changed))
        self.assertEqual(len(warned), 1)
        self.assertIn("output/energy.dat (modified)", str(warned[0].message))

    def test_snapshot_planned_outputs_only(self):
        # only the outputs of the exported entries (and the input file) are
        # baselined: a change to another output of the run is not reported
        toml = copy_fixture("uhfk_u8")
        out = toml.parent / "output"

        def touch(inner, run, options):
            os.remove(out / "green.dat.npz")
            return inner(run, options)

        with _wrapped(energy=touch):
            _, meta, warned = self.export(toml, include=["energy"])
        self.assertEqual(meta["changed_during_export"], [])
        self.assertEqual(warned, [])
        self.assertNotIn("output/green.dat.npz", meta["paths"]["files"])
        self.assertIn("output/energy.dat", meta["paths"]["files"])

    def test_entries_streamed(self):
        toml = copy_fixture("uhfk_u8")
        refs = []
        alive = []

        def track(inner, run, options):
            alive.append([r() is not None for r in refs])
            result = inner(run, options)
            refs[:] = [weakref.ref(row[1]) for row in result.arrays]
            return result

        with _wrapped(bands=track, uhfk_green=track, uhfk_order=track):
            self.export(toml, include=["bands", "uhfk_green", "uhfk_order"])
        self.assertEqual(len(alive), 3)
        self.assertTrue(all(not any(row) for row in alive[1:]), alive)
        self.assertTrue(all(len(row) > 0 for row in alive[1:]), alive)

    def test_flex_and_sc_export(self):
        toml = copy_fixture("flex_1orb_dynamic")
        dest, meta, warned = self.export(
            toml, include=["flex_green", "spin_charge", "pairing_gap"])
        self.assertEqual(warned, [])
        self.assertEqual(list(meta["entries"]),
                         ["spin_charge", "flex_green", "pairing_gap"])
        green = meta["entries"]["flex_green"]
        self.assertEqual(green["provenance"], None)
        self.assertEqual(green["units"], {"beta": "inverse_energy",
                                          "freq_T": "energy"})
        sc = meta["entries"]["spin_charge"]
        self.assertEqual(sc["output_keys"], ["chiq_s", "chiq_c"])
        self.assertEqual(sc["sources"], ["output/chiq_s.npz", "output/chiq_c.npz"])
        gap = meta["entries"]["pairing_gap"]
        self.assertEqual(gap["fields"]["frequency"], "dynamic")
        with np.load(dest / "arrays.npz") as npz:
            np.testing.assert_array_equal(npz["flex_green__green"],
                                          hr.read_flex_green(toml).green)
            self.assertEqual(npz["pairing_gap__gap"].ndim, 6)
        self.assertEqual(meta["arrays"]["flex_green__green"]["units"], "inverse_energy")
        excluded = {r["name"] for r in meta["not_exported"]
                    if r["reason"] == "not included"}
        self.assertIn("flex_sigma", excluded)
        for name in meta["paths"]["files"]:
            self.assertFalse(PurePosixPath(name).is_absolute(), name)

    def test_path_meta_fields(self):
        seen = set()
        for name in ("flex_1orb_dynamic", "flex_so_bond_chi"):
            toml = copy_fixture(name)
            root = str(toml.parent.resolve())
            dest, meta, _ = self.export(toml, self.tmp / name, deterministic=True)
            files = meta["paths"]["files"]
            for entry, specs in _export.PATH_META_FIELDS.items():
                if entry not in meta["entries"]:
                    continue
                block = meta["entries"][entry]["meta"]
                for spec in specs:
                    if spec[0] == "extra_members":
                        values = [item["source"] for item in block.get(spec[0]) or ()]
                    else:
                        values = list(_meta_values(block, spec))
                    for value in values:
                        with self.subTest(fixture=name, entry=entry, spec=spec):
                            self.assertIn(value, files)
                            self.assertFalse(PurePosixPath(value).is_absolute())
                            self.assertEqual(
                                (dest / files[value]["export_relative"]).resolve(),
                                (Path(root) / value).resolve())
                    if values:
                        seen.add((entry, spec))
            # no reader meta of a deterministic export names the run's root
            for pointer, value in _walk_json(meta["entries"]):
                texts = [value] if isinstance(value, str) else (
                    list(value) if isinstance(value, dict) else [])
                for text in texts:
                    if "/meta" in pointer or "/sources" in pointer:
                        self.assertNotIn(root, text, (name, pointer))
        expected = {(entry, spec) for entry, specs in _export.PATH_META_FIELDS.items()
                    for spec in specs}
        self.assertEqual(expected - seen, set())

    def test_spinful_flex_chiq_read_by_scf_status(self):
        # a FLEX run with a spin-resolved Transfer file keeps chiq (run.py
        # drops only chiq_s/chiq_c) and read_scf_status reads every FLEX
        # status output that is a file: the entry lists it, nothing calls
        # it not exported, and it is watched for changes
        toml = copy_fixture("flex_1orb_dynamic")
        run = open_run(toml)
        chiq = run.outputs["chiq"]
        self.assertTrue(chiq.is_file())
        outputs = {k: v for k, v in run.outputs.items() if k not in ("chiq_s", "chiq_c")}
        spinful = dataclasses.replace(
            run, outputs=outputs,
            meta=dict(run.meta, unresolved_outputs=("chiq_s", "chiq_c")))

        def touch(inner, run_, options):
            result = inner(run_, options)
            st = os.stat(chiq)
            os.utime(chiq, ns=(st.st_atime_ns, st.st_mtime_ns + 10**9))
            return result

        with _wrapped(scf_status=touch):
            _, meta, warned = self.export(spinful, include=["scf_status"])
        status = meta["entries"]["scf_status"]
        self.assertIn("chiq", status["output_keys"])
        self.assertIn("output/chiq.npz", status["meta"]["sources"])
        self.assertNotIn("chiq", [r["name"] for r in meta["not_exported"]])
        self.assertIn({"path": "output/chiq.npz", "change": "modified", "detail": None},
                      meta["changed_during_export"])
        self.assertEqual(len(warned), 1)

    def test_zero_step_flex_does_not_read_chiq(self):
        # zero SCF steps without flex_hartree_fock and
        # longitudinal_bond_channels: read_scf_status returns before the
        # archives (from the status file, or from IterationMax without one),
        # so a chiq file left over is not read and stays "not exported"
        for with_status in (True, False):
            with self.subTest(status_file=with_status):
                toml = copy_fixture("flex_1orb_zero_steps")
                run = open_run(toml)
                self.assertTrue(run.outputs["chiq"].is_file())
                if not with_status:
                    run.outputs["scf_status"].unlink()
                raw = hr.read_scf_status(run)
                self.assertNotIn(str(run.outputs["chiq"]), raw.meta["sources"])
                dest = self.tmp / "out{}".format(int(with_status))
                _, meta, _ = self.export(toml, dest, include=["scf_status"])
                status = meta["entries"]["scf_status"]
                self.assertNotIn("chiq", status["output_keys"])
                self.assertNotIn("output/chiq.npz", status["meta"]["sources"])
                self.assertIn({"kind": "output_key", "name": "chiq",
                               "reason": reg._NOT_EXPORTED[("FLEX", "chiq")]},
                              meta["not_exported"])

    def test_refused_iteration_max_does_not_stop_the_export(self):
        # an IterationMax the solver refuses, without a status file: the
        # reader refuses the run, and planning the export must not raise
        for index, value in enumerate(("-1", "0.5", '"0"')):
            with self.subTest(value=value):
                toml = copy_fixture("flex_1orb_zero_steps")
                text, count = re.subn(r"(?m)^(\s*IterationMax\s*=).*$",
                                      lambda m: m.group(1) + " " + value,
                                      toml.read_text())
                self.assertEqual(count, 1)
                toml.write_text(text)
                run = open_run(toml)
                run.outputs["scf_status"].unlink()
                with self.assertRaisesRegex(UnsupportedLayoutError, "integer >= 0"):
                    hr.read_scf_status(run)
                dest = self.tmp / "out{}".format(index)
                _, meta, _ = self.export(toml, dest, include=["scf_status"])
                self.assertNotIn("scf_status", meta["entries"])
                self.assertIn("integer >= 0", json.dumps(meta["skipped"]))
                self.assertNotIn("chiq", [r["name"] for r in meta["not_exported"]])

    def test_scf_status_payload_values_not_paths(self):
        # only the keys of payload_kind, map_iteration and hf_density_error
        # are paths (status.py); their values ("final_state", "last_map")
        # are written as they are and never enter the path map
        toml = copy_fixture("flex_bond")
        _, meta, _ = self.export(toml, include=["scf_status"], deterministic=True)
        status = meta["entries"]["scf_status"]["meta"]
        raw = hr.read_scf_status(toml).meta
        self.assertIn("final_state", raw["payload_kind"].values())
        root = toml.parent.resolve()
        for name in ("payload_kind", "map_iteration", "hf_density_error"):
            with self.subTest(field=name):
                expected = {Path(path).relative_to(root).as_posix(): value
                            for path, value in raw[name].items()}
                self.assertEqual(status[name], json.loads(json.dumps(expected)))
        files = meta["paths"]["files"]
        self.assertTrue(all(not key.endswith(("final_state", "last_map"))
                            for key in files), list(files))
        self.assertTrue(set(status["payload_kind"]) <= set(files))

    def test_hwave_version(self):
        import hwave
        _, meta, _ = self.export(copy_fixture("uhfk_u8"), include=["energy"])
        self.assertEqual(meta["hwave_version"], hwave.__version__)
        with mock.patch.object(hwave, "__version__", "0.0.test"):
            _, meta, _ = self.export(copy_fixture("uhfk_u8"), self.tmp / "out2",
                                     include=["energy"])
        self.assertEqual(meta["hwave_version"], "0.0.test")

    def test_mesh_steps(self):
        # k_unit and q_unit are the mesh steps b_i / N_i: the Cartesian
        # points are index @ unit
        toml = copy_fixture("uhfk_u8")
        dest, meta, _ = self.export(toml, include=["bands"])
        with np.load(dest / "arrays.npz") as npz:
            k_index, k_unit = npz["bands__k_index"], npz["bands__k_unit"]
            np.testing.assert_allclose(k_index @ k_unit, npz["bands__k_cart"],
                                       rtol=0, atol=1e-12)
        self.assertIn("b_i / N_i", meta["arrays"]["bands__k_unit"]["description"])
        toml = copy_fixture("rpa_1orb_general")
        dest, meta, _ = self.export(toml, self.tmp / "rpa", include=["chi0q"])
        run = open_run(toml)
        shape = np.array(run.param("CellShape"))
        with np.load(dest / "arrays.npz") as npz:
            q_index, q_unit = npz["chi0q__q_index"], npz["chi0q__q_unit"]
            q_frac = npz["chi0q__q_fractional"]
        self.assertIn("b_i / N_i", meta["arrays"]["chi0q__q_unit"]["description"])
        # the rows of q_unit are the reciprocal basis divided by the mesh
        # (a square lattice of unit spacing: b_i = 2 pi e_i)
        np.testing.assert_allclose(q_unit * shape[:, None],
                                   2 * np.pi * np.eye(3), rtol=0, atol=1e-12)
        np.testing.assert_allclose(q_index @ q_unit,
                                   (q_frac @ (2 * np.pi * np.eye(3))),
                                   rtol=0, atol=1e-12)

    def test_extra_members_by_path_key(self):
        toml = copy_fixture("rpa_1orb_general")
        _, meta, _ = self.export(toml, include=["spin_charge"])
        extra = meta["entries"]["spin_charge"]["meta"].get("extra_members")
        if extra is not None:
            for item in extra:
                self.assertEqual(list(item), ["members", "source"])
                self.assertIn(item["source"], meta["paths"]["files"])


class TestSharedMachinery(_ExportCase):
    """The helpers export() shares with the export of a scan table: the
    header, the rootless path map, the size fitting of named blocks, the
    NetCDF global attributes and the array store with its cleanup."""

    @classmethod
    def setUpClass(cls):
        cls.toml = copy_fixture("uhfk_u8")

    def test_header_key_order_run(self):
        header = _export._header("run", deterministic=True)
        self.assertEqual(list(header), SCHEMA_KEYS[:SCHEMA_KEYS.index("options")])
        self.assertEqual(header["content"], "run")
        self.assertEqual(header["inventory_schema_version"], hr.INVENTORY_SCHEMA_VERSION)
        self.assertIsNone(header["created"])
        self.assertTrue(header["deterministic"])
        scan = _export._header("scan", deterministic=False)
        self.assertEqual(list(scan), ["format", "format_version", "content",
                                      "reader_version", "hwave_version", "created",
                                      "deterministic"])
        self.assertEqual(scan["content"], "scan")
        self.assertIsInstance(scan["created"], str)
        self.assertFalse(scan["deterministic"])
        with self.assertRaises(ValueError):
            _export._header("other", deterministic=True)
        # the run's full key list is unchanged
        _, meta, _ = self.export(self.toml, deterministic=True)
        self.assertEqual(list(meta), SCHEMA_KEYS)

    def test_pathmap_rootless(self):
        paths = _export._PathMap(None)
        base = Path(os.path.realpath(self.tmp))
        key = paths.key(base / "a" / ".." / "b" / "input.toml")
        self.assertEqual(key, (base / "b" / "input.toml").as_posix())
        cwd = os.getcwd()
        os.chdir(base)
        try:
            self.assertEqual(paths.key("c.dat"), (base / "c.dat").as_posix())
        finally:
            os.chdir(cwd)
        self.assertEqual(paths.key(PurePosixPath(key)), key)
        self.assertIsNone(paths.key(None))
        files = paths.files(base / "out")
        self.assertEqual(list(files), sorted(files))
        self.assertEqual(files[key], {"export_relative": "../b/input.toml",
                                      "outside_root": None})
        self.assertEqual(files[(base / "c.dat").as_posix()],
                         {"export_relative": "../c.dat", "outside_root": None})

    def test_fit_blocks_scan(self):
        json_ = _export._Json(_export._PathMap(None))
        big = {"x": "y" * 400}
        meta = {"scan": {"rows": 1, "meta": dict(big)}, "truncation_notes": json_.notes}
        size = len(_export._dumps(meta).encode("utf-8"))
        with mock.patch.object(_export, "_MAX_TOTAL", size - 1):
            text = _export._fit(meta, json_, [("scan", "meta")],
                                hint="export fewer rows or columns")
        written = json.loads(text)
        self.assertEqual(written["scan"]["meta"], {"truncated": {
            "kind": "size", "bytes": len(_export._canonical(big).encode("utf-8"))}})
        self.assertEqual(written["scan"]["rows"], 1)
        self.assertEqual(written["truncation_notes"],
                         [{"json_path": "/scan/meta", "kind": "size", "entry": None}])
        meta = {"scan": {"rows": 1, "meta": dict(big)}, "truncation_notes": []}
        json_ = _export._Json(_export._PathMap(None))
        meta["truncation_notes"] = json_.notes
        with mock.patch.object(_export, "_MAX_TOTAL", 1), \
                self.assertRaisesRegex(ValueError, "export fewer rows or columns$"):
            _export._fit(meta, json_, [("scan", "meta")],
                         hint="export fewer rows or columns")
        # an absent block is passed over
        json_ = _export._Json(_export._PathMap(None))
        meta = {"scan": {"rows": 1}, "truncation_notes": json_.notes}
        with mock.patch.object(_export, "_MAX_TOTAL", 1), \
                self.assertRaisesRegex(ValueError, "export fewer rows or columns$"):
            _export._fit(meta, json_, [("scan", "meta")],
                         hint="export fewer rows or columns")
        self.assertEqual(json_.notes, [])

    def test_netcdf_attrs_content(self):
        for content in ("run", "scan"):
            attrs = _export._netcdf_attrs(content)
            self.assertEqual(list(attrs), ["format", "format_version", "content",
                                           "metadata_file", "complex_rule",
                                           "bool_rule"])
            self.assertEqual(attrs["content"], content)
            self.assertEqual(attrs["format"], _export.EXPORT_FORMAT)
        with self.assertRaises(ValueError):
            _export._netcdf_attrs("other")

    def test_check_dest(self):
        dest = _export._check_dest(str(self.tmp / "new"))
        self.assertEqual(dest, (self.tmp / "new").absolute())
        self.assertIsInstance(dest, Path)
        with self.assertRaisesRegex(TypeError, "dest must be a path"):
            _export._check_dest(3)
        with self.assertRaises(FileExistsError):
            _export._check_dest(self.tmp)
        with self.assertRaises(FileNotFoundError):
            _export._check_dest(self.tmp / "no" / "out")

    def test_store_npz_ctor_failure(self):
        dest = self.tmp / "out"
        with mock.patch.object(_export._NpzWriter, "__init__",
                               side_effect=OSError(errno.ENOSPC, "full")):
            with self.assertRaises(OSError) as cm:
                hr.export(self.toml, dest)
        self.assertEqual(cm.exception.errno, errno.ENOSPC)
        self.assert_nothing_left(dest)

    def test_store_netcdf_ctor_failure(self):
        dest = self.tmp / "out"
        closes = []
        real = _export._NpzWriter.close

        def close(writer):
            closes.append(writer)
            return real(writer)

        with mock.patch.object(_export._NpzWriter, "close", close), \
                mock.patch.object(_export._netcdf.NetcdfWriter, "__init__",
                                  side_effect=OSError(errno.EIO, "io")), \
                mock.patch.object(_export._optional, "check_extra"):
            with self.assertRaises(OSError) as cm:
                hr.export(self.toml, dest, fmt="netcdf")
        self.assertEqual(cm.exception.errno, errno.EIO)
        self.assertEqual(len(closes), 1)
        self.assert_nothing_left(dest)

    def test_store_close_idempotent(self):
        stage = self.tmp / "stage"
        stage.mkdir()
        spec = reg.ArraySpec(field="a", dims=("n",), units="dimensionless")
        store = _export._ArrayStore(stage, "npz", "run")
        names = store.write("e", [("e__a", np.arange(3.0), spec, None, None)])
        self.assertEqual(names, ["e__a"])
        self.assertEqual(list(store.records["e__a"]), ARRAY_KEYS)
        self.assertEqual(store.records["e__a"]["dims"], ["e__dim_n"])
        closes = []
        real = _export._NpzWriter.close

        def close(writer):
            closes.append(writer)
            return real(writer)

        with mock.patch.object(_export._NpzWriter, "close", close):
            files = store.close()
            self.assertEqual(files, {"arrays.npz": {"members": 1}})
            self.assertIs(store.close(), files)
            store.abort()
        self.assertEqual(len(closes), 1)
        with np.load(stage / "arrays.npz", allow_pickle=False) as npz:
            np.testing.assert_array_equal(npz["e__a"], np.arange(3.0))
        # abort before close closes quietly, even when closing fails
        other = self.tmp / "stage2"
        other.mkdir()
        store = _export._ArrayStore(other, "npz", "run")
        writer = store._npz
        self.addCleanup(writer._zip.close)
        with mock.patch.object(_export._NpzWriter, "close",
                               side_effect=OSError(errno.EIO, "io")):
            store.abort()
        store.abort()

    def test_store_close_after_failure(self):
        # a close that failed raises the same error again, never another one
        for fail in ("npz", "netcdf"):
            with self.subTest(fail=fail):
                stage = self.tmp / ("stage-" + fail)
                stage.mkdir()
                store = _export._ArrayStore(stage, "npz", "run")
                writer = store._npz
                self.addCleanup(writer._zip.close)
                nc = mock.Mock()
                if fail == "npz":
                    patch = mock.patch.object(_export._NpzWriter, "close",
                                              side_effect=OSError(errno.EIO, "io"))
                else:
                    nc.close.side_effect = OSError(errno.ENOSPC, "full")
                    store._nc = nc
                    patch = mock.patch.object(_export._NpzWriter, "close",
                                              _export._NpzWriter.close)
                with patch:
                    with self.assertRaises(OSError) as first:
                        store.close()
                    with self.assertRaises(OSError) as second:
                        store.close()
                    store.abort()
                self.assertIs(second.exception, first.exception)
                if fail == "netcdf":
                    # the first close, then the quiet abort; nothing more
                    self.assertEqual(nc.close.call_args_list,
                                     [mock.call(), mock.call(abort=True)])

    def test_write_staged_cleans(self):
        dest = self.tmp / "out"

        def build(store, stage):
            store.close()
            raise KeyboardInterrupt

        with self.assertRaises(KeyboardInterrupt):
            _export._write_staged(dest, "npz", "run", build)
        self.assert_nothing_left(dest)

        def good(store, stage):
            files = store.close()
            return json.dumps(files)

        out = _export._write_staged(dest, "npz", "run", good)
        self.assertEqual(out, dest)
        self.assertEqual(sorted(os.listdir(dest)), ["arrays.npz", "metadata.json"])
        self.assertEqual(json.loads((dest / "metadata.json").read_text()),
                         {"arrays.npz": {"members": 0}})


class TestPublic(unittest.TestCase):

    def test_public_exports(self):
        for name in ("export", "EXPORT_FORMAT", "EXPORT_FORMAT_VERSION",
                     "EXPORT_CONTENTS", "EXPORT_ENTRIES"):
            self.assertIn(name, hr.__all__)
        self.assertIs(hr.export, _export.export)
        self.assertTrue(callable(hr.export))
        self.assertEqual(hr.EXPORT_FORMAT, "hwave-results-export")
        self.assertEqual(hr.EXPORT_FORMAT_VERSION, 1)
        self.assertEqual(hr.EXPORT_CONTENTS, ("run", "scan"))
        self.assertEqual(hr.EXPORT_ENTRIES, reg.EXPORT_ENTRIES)

    def test_export_npz_without_extras(self):
        toml = copy_fixture("uhfk_u8").resolve()
        dest = Path(tempfile.mkdtemp(prefix="hwave-export-test-"))
        self.addCleanup(shutil.rmtree, dest, ignore_errors=True)
        src = (REPO / "src").resolve()
        code = textwrap.dedent("""
            import importlib.abc, sys
            SRC = {src!r}
            BLOCKED = ("xarray", "pandas", "h5netcdf", "h5py", "matplotlib")
            sys.path.insert(0, SRC)

            class Blocker(importlib.abc.MetaPathFinder):
                def find_spec(self, fullname, path=None, target=None):
                    if fullname.split(".")[0] in BLOCKED:
                        raise ImportError("blocked: " + fullname)
                    return None

            sys.meta_path.insert(0, Blocker())
            import hwave
            import hwave.results
            assert hwave.__file__.startswith(SRC + "/"), hwave.__file__
            out = hwave.results.export({toml!r}, {dest!r}, fmt="npz")
            assert (out / "metadata.json").is_file()
            print(sorted(n for n in sys.modules if n.split(".")[0] in BLOCKED))
            """).format(src=str(src), toml=str(toml), dest=str(dest / "out"))
        proc = subprocess.run([sys.executable, "-I", "-c", code], capture_output=True,
                              text=True, timeout=60)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(proc.stdout.strip().splitlines()[-1], "[]")


if __name__ == "__main__":
    unittest.main()
