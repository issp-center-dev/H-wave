"""Tests of the export of ``hwave.results`` (``_export``): the input
records and their copies, the path map and the source snapshot."""
import builtins
import errno
import hashlib
import os
import shutil
import tempfile
import unittest
from pathlib import Path, PurePosixPath
from unittest import mock

from hwave.results import UnsupportedLayoutError, find_runs, open_output, open_run
from hwave.results import _export
from hwave.results import _io
from tests.results_fixtures import copy_fixture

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
        self.assertEqual(
            os.path.normpath(os.path.join(self.tmp / "dest", relative["export_relative"])),
            os.path.normpath(run.root / "geom.dat"))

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


if __name__ == "__main__":
    unittest.main()
