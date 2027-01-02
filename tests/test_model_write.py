"""Writing input directories with ``hwave.model`` (GitHub issue #359)."""
import dataclasses
import logging
import os
import tempfile
import threading
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import tomli

from hwave.model import (
    ModelError, OutputExistsError, ReadBackError, UnsupportedModeError, both_directions,
    from_tables, lattice, write_input)
from hwave.qlmsio import read_input_k

O = (0, 0, 0)


def snapshot(directory):
    """Every path below ``directory`` with the content of the files."""
    return {str(p.relative_to(directory)): p.read_bytes() if p.is_file() else None
            for p in sorted(Path(directory).rglob("*"))}


class WriteCase(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.tmp = Path(tmp.name)
        self.target = self.tmp / "in"
        self.model = lattice("square", size=(4, 4), n=1.0, T=0.25, U=4.0)

    def refused(self, error, words, *args, **kw):
        """The call fails and leaves the parent directory as it was."""
        before = snapshot(self.tmp)
        with self.assertRaises(error) as cm:
            write_input(*args, **kw)
        self.assertIs(type(cm.exception), error)
        self.assertIn(words, str(cm.exception))
        self.assertEqual(snapshot(self.tmp), before)
        return cm.exception


class TestFiles(WriteCase):
    def test_uhfk(self):
        w = write_input(self.model, self.target, "UHFk", magnetic_cell=(2, 2))
        self.assertEqual([p.name for p in w.files],
                         ["geom.dat", "transfer.dat", "coulombintra.dat", "input.toml"])
        self.assertEqual((w.toml, w.mode, w.site_map), (self.target / "input.toml", "UHFk", None))
        self.assertEqual(snapshot(self.tmp).keys(),
                         {"in"} | {"in/" + p.name for p in w.files})
        self.assertEqual(w.toml.read_text(), """\
[mode]
mode = "UHFk"

[mode.param]
CellShape = [4, 4, 1]
SubShape = [2, 2, 1]
Ncond = 16
T = 0.25
IterationMax = 1000
EPS = 12
Mix = 0.5
RndSeed = 123456789
strict_hermite = true

[file.input]
path_to_input = "."
initial_mode = "random"

[file.input.interaction]
path_to_input = "."
Geometry = "geom.dat"
Transfer = "transfer.dat"
CoulombIntra = "coulombintra.dat"

[file.output]
path_to_output = "output"
energy = "energy.dat"
eigen = "eigen"
green = "green"
""")
        self.assertEqual((self.target / "transfer.dat").read_text(), """\
Transfer written by hwave.model
1
4
1 1 1 1
-1 0 0 1 1 -1.0 0.0
0 -1 0 1 1 -1.0 0.0
0 1 0 1 1 -1.0 0.0
1 0 0 1 1 -1.0 0.0
""")
        self.assertEqual((self.target / "geom.dat").read_text(),
                         "1.0 0.0 0.0\n0.0 1.0 0.0\n0.0 0.0 1.0\n1\n0.0 0.0 0.0\n")

    def test_rpa(self):
        m = lattice("honeycomb", size=(3, 3), n=0.8, T=0.1, U=1.0, V=0.2)
        doc = tomli.loads(write_input(m, self.target, "RPA").toml.read_text())
        self.assertEqual(doc["mode"], {"mode": "RPA", "param": {
            "CellShape": [3, 3, 1], "SubShape": [1, 1, 1], "filling": 0.4,
            "orbital_site": [0, 1], "T": 0.1, "Nmat": 512}})
        self.assertEqual(set(doc["file"]["input"]["interaction"]),
                         {"path_to_input", "Geometry", "Transfer", "CoulombIntra",
                          "CoulombInter"})

    def test_many_lattice_vectors(self):
        """More than 15 lattice vectors take several lines of degeneracies;
        the values keep every digit."""
        rng = np.random.default_rng(0)
        table = both_directions({((x, y, 0), a, b): complex(*rng.normal(size=2))
                                 for x in (1, 2, 3) for y in (-2, 0, 1)
                                 for a in (0, 1) for b in (0, 1)})
        m = from_tables(vectors=rng.normal(size=(3, 3)), positions=rng.random((2, 3)),
                        size=(7, 5), n=1.0, T=0.1, hopping=table,
                        interactions={"Ising": both_directions({((1, 0, 0), 0, 1): 1 / 3})})
        for mode in ("UHFk", "RPA"):
            write_input(m, self.tmp / mode, mode)      # compares without a tolerance
        lines = (self.tmp / "RPA" / "transfer.dat").read_text().splitlines()
        self.assertEqual(lines[2:5], ["18", " ".join("1" * 15), "1 1 1"])

    def test_without_hopping(self):
        m = lattice("square", size=(3, 3), n=1.0, t=0.0, U=1.0)
        write_input(m, self.target, "UHFk")
        self.assertEqual((self.target / "transfer.dat").read_text().splitlines()[1:],
                         ["1", "1", "1"])

    def test_identical_bytes(self):
        hop = both_directions({((1, 0, 0), 0, 1): 0.1 + 0.2j, ((0, 1, 0), 1, 1): 0.3,
                               (O, 0, 0): -0.0})
        inter = {"CoulombInter": both_directions({(O, 0, 1): 0.5}),
                 "CoulombIntra": {(O, 0, 0): 1.0, (O, 1, 1): 2.0}}
        args = dict(vectors=np.eye(3), positions=[(0, 0, 0), (0.5, 0, 0)], size=(3, 3), n=1.0,
                    T=0.1)

        def turned(d):
            return dict(reversed(list(d.items())))

        for mode in ("UHFk", "RPA"):
            write_input(from_tables(hopping=hop, interactions=inter, **args),
                        self.tmp / "a" / mode, mode)
            write_input(from_tables(hopping=turned(hop), interactions=turned(
                {k: turned(v) for k, v in inter.items()}), **args), self.tmp / "b" / mode, mode)
        self.assertEqual(snapshot(self.tmp / "a"), snapshot(self.tmp / "b"))

    def test_surroundings_are_left_alone(self):
        def state():
            names = [None, *logging.Logger.manager.loggerDict]
            return {n: (logging.getLogger(n).level, list(logging.getLogger(n).handlers),
                        logging.getLogger(n).disabled) for n in names}

        write_input(self.model, self.tmp / "first", "UHFk")     # loads the reader
        before, cwd = state(), os.getcwd()
        write_input(self.model, self.target, "UHFk")
        self.assertEqual(state(), before)
        self.assertEqual(os.getcwd(), cwd)

    def test_relative_and_nested_directory(self):
        old = os.getcwd()
        os.chdir(self.tmp)
        try:
            w = write_input(self.model, "x/y", "UHFk")
            self.assertTrue(w.toml.is_file())
        finally:
            os.chdir(old)
        self.assertEqual(w.toml, Path("x/y/input.toml"))


class TestArguments(WriteCase):
    def test_refusals(self):
        m, d = self.model, self.target
        self.refused(ModelError, "must be a hwave.model.Model", {}, d, "UHFk")
        self.refused(ModelError, "unknown mode", m, d, "rpa")
        for mode in ("UHFr", "FLEX", "FLEX+eliashberg"):
            self.refused(UnsupportedModeError, "not available yet", m, d, mode)
        self.refused(UnsupportedModeError, "eliashberg: not available yet", m, d, "RPA",
                     eliashberg={})
        self.refused(ModelError, "does not divide", m, d, "UHFk", magnetic_cell=(3, 2))
        self.refused(ModelError, "magnetic_cell is not usable", m, d, "UHFk", magnetic_cell=2)
        self.refused(UnsupportedModeError, "no magnetic cell", m, d, "RPA",
                     magnetic_cell=(2, 2))
        cold = dataclasses.replace(m, T=0.0, n=0.0)
        e = self.refused(UnsupportedModeError, "T > 0", cold, d, "RPA", magnetic_cell=(2, 2))
        self.assertEqual(len(e.meta["reasons"]), 3)
        self.refused(UnsupportedModeError, "integer number of electrons",
                     dataclasses.replace(m, n=1.01), d, "UHFk")

    def test_overrides(self):
        w = write_input(self.model, self.target, "UHFk", overrides={
            "MODE.param": {"mix": 0.3, "RndSeed": None, "2Sz": np.int64(0)},
            "log": {"print_level": 2}, "mode": {"flag_fock": True},
            "file.input": {"initial_mode": "zero"},
            "file.output": {"energy": 'a "b"\\\n.dat', "eigen": None}})
        doc = tomli.loads(w.toml.read_text())
        self.assertEqual(doc["mode"]["param"], {
            "CellShape": [4, 4, 1], "SubShape": [1, 1, 1], "Ncond": 16, "T": 0.25,
            "IterationMax": 1000, "EPS": 12, "Mix": 0.3, "strict_hermite": True, "2Sz": 0})
        self.assertEqual((doc["log"], doc["mode"]["flag_fock"]), ({"print_level": 2}, True))
        self.assertEqual(doc["file"]["input"]["initial_mode"], "zero")
        self.assertEqual(doc["file"]["output"], {
            "path_to_output": "output", "energy": 'a "b"\\\n.dat', "green": "green"})

    def test_keys_that_follow_from_the_model(self):
        for table, key in (
                [("mode.param", k) for k in ("CellShape", "SubShape", "filling", "Ncond",
                                             "Nelec", "mu", "T", "Nsite", "orbital_site",
                                             "coeff_extern")]
                + [("mode", k) for k in ("mode", "param", "enable_spin_orbital")]):
            for name in (key, key.lower(), key.upper()):
                for value in (1, None):
                    with self.subTest(table=table, key=name, value=value):
                        self.refused(ModelError, "is controlled by", self.model, self.target,
                                     "UHFk", overrides={table: {name: value}})

    def test_other_refused_overrides(self):
        for overrides, words in (
                ([1], "must be a mapping"), ({"mode": 1}, "must be a mapping"),
                ({"file": {}}, "unknown table"), ({"solver": {}}, "unknown table"),
                ({"mode": {}, "Mode": {}}, "repeated table"),
                ({"eliashberg": {}}, "not available yet"),
                ({"file.input.interaction": {}}, "follows from the model"),
                ({"file.input": {"path_to_input": "x"}}, "cannot be set"),
                ({"file.input": {"trans_mod": "x"}}, "does not use the hopping"),
                ({"file.input": {"chi0q_init": "x"}}, "neither the hopping nor n and T"),
                ({"mode.param": {"Mix": 1, "mix": 2}}, "given twice"),
                ({"mode.param": {"Nmat": None}}, "not in the preset"),
                ({"mode.param": {1: 2}}, "not a string"),
                ({"mode.param": {"x": {}}}, "a flat list is needed"),
                ({"mode.param": {"x": [[1]]}}, "nested arrays"),
                ({"mode.param": {"x": float("nan")}}, "not finite"),
                ({"mode.param": {"Bond_Channels": True}}, "not supported here"),
                ({"mode": {"longitudinal_bond_channels": True}}, "not supported here"),
                ({"mode.param": {"Transverse_Bond_Channels": True}}, "not supported here"),
                ({"mode.param": {"transverse_bond_max_shells": 1}}, "not supported here"),
                ({"mode": {"flag_fock": False}}, "ignores a part of the interactions"),
                ({"mode.param": {"Spinful_vertex_exchange": False}},
                 "ignores a part of the interactions"),
                ({"mode.param": {"Trustme_interaction_range": True, "2Sz": 1}},
                 "turns errors of UHFk into warnings")):
            with self.subTest(overrides=overrides):
                self.refused(ModelError, words, self.model, self.target, "UHFk",
                             overrides=overrides)

    def test_electrons_and_2sz(self):
        """``hwave`` itself stops at a 2Sz that does not fit the electrons."""
        from hwave import qlms
        from hwave.input_spec import InputError
        m = lattice("chain", size=(6,), n=5 / 6, T=0.1, U=1.0)
        for i, key in enumerate(("2Sz", "2sz")):
            w = write_input(m, self.tmp / str(i), "UHFk", overrides={"mode.param": {key: 0}})
            doc = tomli.loads(w.toml.read_text())
            self.assertEqual(doc["mode"]["param"]["Ncond"], 5)
            doc["file"]["input"]["path_to_input"] = str(w.toml.parent)
            doc["file"]["input"]["interaction"]["path_to_input"] = str(w.toml.parent)
            doc["file"]["output"]["path_to_output"] = str(w.toml.parent / "output")
            with self.subTest(key=key):
                with self.assertRaises(InputError) as caught:
                    qlms.run(input_dict=doc)
                self.assertEqual([(f.code, f.key) for f in caught.exception.findings],
                                 [("conflict", "2Sz")])

    def test_spelling_of_keys(self):
        """The file holds the names of ``hwave.input_spec``, and no others."""
        w = write_input(self.model, self.target, "RPA", overrides={
            "mode": {"Calc_Scheme": "reduced"},
            "mode.param": {"Spinful_Vertex_Exchange": np.bool_(True)}})
        mode = tomli.loads(w.toml.read_text())["mode"]
        self.assertEqual(mode["calc_scheme"], "reduced")
        self.assertIs(mode["param"]["spinful_vertex_exchange"], True)
        other = self.tmp / "other"
        self.refused(ModelError, "not in the preset", self.model, other, "RPA",
                     overrides={"mode": {"Calc_Type": None}})
        for table, key, words in (("mode.param", "Nmatt", "Did you mean 'Nmat'"),
                                  ("mode", "T", "mode.param"),
                                  ("file.output", "chiqq", "Did you mean 'chiq'")):
            with self.subTest(key=key):
                self.refused(ModelError, words, self.model, other, "RPA",
                             overrides={table: {key: 1}})
                self.assertFalse(other.exists())

    def test_reduced_scheme(self):
        def model(interaction, mixing):
            rows = {((1, 0, 0), a, a): -1.0 for a in (0, 1)}
            if mixing:
                rows[O, 0, 1] = 0.3
            return from_tables(
                vectors=np.eye(3), positions=[(0, 0, 0)] * 2, size=(4,), n=1.0, T=0.5,
                hopping=both_directions(rows),
                interactions={interaction: both_directions({(O, 0, 1): 0.2})})

        reduced = {"mode": {"Calc_Scheme": "reduced"}}
        for i, (name, mixing, green, exact) in enumerate((
                ("CoulombInter", False, False, True), ("CoulombInter", True, False, False),
                ("CoulombInter", False, True, False), ("Hund", True, False, False),
                ("Ising", True, False, False), ("Exchange", False, False, False),
                ("PairHop", False, False, False))):
            overrides = dict(reduced, **({"file.input": {"green_init": "g"}} if green else {}))
            with self.subTest(name=name, mixing=mixing, green=green):
                m = model(name, mixing)
                write_input(m, self.tmp / "general{}".format(i), "RPA")
                if exact:
                    write_input(m, self.tmp / str(i), "RPA", overrides=overrides)
                else:
                    self.refused(ModelError, "ignores the exchange part", m, self.target,
                                 "RPA", overrides=overrides)

    def test_scheme_without_interaction(self):
        m = dataclasses.replace(self.model, interactions={})
        doc = tomli.loads(write_input(m, self.target, "RPA").toml.read_text())
        self.assertEqual(doc["mode"]["calc_scheme"], "general")


class TestTarget(WriteCase):
    def test_existing_directory(self):
        self.target.mkdir()
        write_input(self.model, self.target, "UHFk")            # an empty one is used
        e = self.refused(OutputExistsError, "overwrite=True", self.model, self.target, "UHFk")
        self.assertEqual(e.path, self.target)
        (self.tmp / "file").write_text("x")
        for overwrite in (False, True):
            self.refused(OutputExistsError, "not a directory", self.model, self.tmp / "file",
                         "UHFk", overwrite=overwrite)

    def test_overwrite(self):
        m = lattice("square", size=(4, 4), n=1.0, T=0.25, U=4.0, V=0.5)
        write_input(m, self.target, "UHFk")
        (self.target / "output").mkdir()
        for name in ("notes.txt", "output/energy.dat"):
            (self.target / name).write_text("mine")
        w = write_input(self.model, self.target, "RPA", overwrite=True)
        write_input(self.model, self.tmp / "fresh", "RPA")
        kept = snapshot(self.target)
        self.assertEqual((kept.pop("notes.txt"), kept.pop("output/energy.dat")), (b"mine",) * 2)
        kept.pop("output")
        self.assertEqual(kept, snapshot(self.tmp / "fresh"))     # without coulombinter.dat
        self.assertTrue(any("already holds results" in n for n in w.notes))

    def test_a_directory_in_place_of_a_file(self):
        (self.target / "geom.dat").mkdir(parents=True)
        self.refused(OutputExistsError, "geom.dat is a directory", self.model, self.target,
                     "UHFk", overwrite=True)


    def test_directory_filled_meanwhile(self):
        from hwave.model import _write
        original = _write._read_back

        def read_back(*args):
            original(*args)
            self.target.mkdir()
            (self.target / "geom.dat").write_text("another")

        with mock.patch.object(_write, "_read_back", read_back):
            with self.assertRaises(OutputExistsError):
                write_input(self.model, self.target, "UHFk")
        self.assertEqual(snapshot(self.tmp), {"in": None, "in/geom.dat": b"another"})


class TestReadBack(WriteCase):
    """The files are changed on their way to the disk; the target must stay
    as it was and the error must say what is wrong."""

    def corrupted(self, name, change, words):
        from hwave.model import _write
        original = _write._table_text

        def text(kind, table, norb):
            out = original(kind, table, norb)
            return change(out) if kind == name else out

        with mock.patch.object(_write, "_table_text", text):
            for existing in (False, True):
                with self.subTest(existing=existing):
                    if existing:
                        write_ok(self.target)
                    self.refused(ReadBackError, words, self.model, self.target / "sub" / "x"
                                 if not existing else self.target, "UHFk", overwrite=existing)

    def test_wrong_value(self):
        self.corrupted("Transfer", lambda s: s.replace("-1.0", "-1.0000000000000002", 1),
                       "transfer.dat does not reproduce the model")

    def test_missing_row(self):
        self.corrupted("CoulombIntra", lambda s: s.replace("4.0", "0.0"),
                       "coulombintra.dat does not reproduce the model")

    def test_unreadable(self):
        self.corrupted("Transfer", lambda s: s.replace("-1.0", "abc", 1), "cannot be read back")

    def test_exit_of_the_reader(self):
        """The reader logs the reason and stops the interpreter."""
        def stop(self, *args, **kw):
            log = logging.getLogger("qlms").getChild("read")
            other = threading.Thread(target=log.error, args=("of another thread",))
            other.start()
            other.join()
            log.error("the reason")
            raise SystemExit(1)

        level = logging.getLogger("qlms").handlers[:]
        with mock.patch.object(read_input_k.QLMSkInput, "__init__", stop):
            e = self.refused(ReadBackError, "the reason", self.model, self.target, "UHFk")
        self.assertNotIn("another thread", str(e))
        self.assertIsInstance(e.__cause__, SystemExit)
        self.assertEqual(logging.getLogger("qlms").handlers, level)

    def test_input_file(self):
        from hwave.model import _toml
        with mock.patch.object(_toml, "dumps", lambda tables: "a = 1\n"):
            self.refused(ReadBackError, "intended settings", self.model, self.target, "UHFk")
        with mock.patch.object(_toml, "dumps", lambda tables: "a = \n"):
            self.refused(ReadBackError, "input.toml cannot be read", self.model, self.target,
                         "UHFk")

    def test_interrupt(self):
        from hwave.model import _write
        with mock.patch.object(_write, "_read_back", side_effect=KeyboardInterrupt):
            self.refused(KeyboardInterrupt, "", self.model, self.target, "UHFk")


def write_ok(target):
    """A valid directory of another model, written without the patches."""
    target.mkdir()
    (target / "input.toml").write_text("old")
    (target / "geom.dat").write_text("old")


class TestNotes(WriteCase):
    def notes(self, model, mode="UHFk", **kw):
        return " ".join(write_input(model, self.target, mode, overwrite=True, **kw).notes)

    def test_antiferromagnet(self):
        self.assertIn("needs magnetic_cell", self.notes(self.model))
        self.assertNotIn("needs magnetic_cell", self.notes(self.model, "RPA"))
        doped = dataclasses.replace(self.model, n=0.5)
        self.assertNotIn("needs magnetic_cell", self.notes(doped))
        self.assertIn("2Sz is free", self.notes(self.model, magnetic_cell=(2, 2)))
        self.assertNotIn("2Sz is free", self.notes(
            self.model, magnetic_cell=(2, 2), overrides={"mode.param": {"2sz": 0}}))

    def test_bond_lengths(self):
        """A bond entered in the wrong direction shows by its length."""
        for key, length in ((((1, 0, 0), 1, 0), "0.6 and 0.6"),
                            (((1, 0, 0), 0, 1), "1.4 and 1.4")):
            m = from_tables(vectors=np.eye(3), positions=[(0, 0, 0), (0.4, 0, 0)], size=(3,),
                            n=1.0, hopping=both_directions({key: -1.0}))
            self.assertIn("Transfer: the bonds are between " + length, self.notes(m))


if __name__ == "__main__":
    unittest.main()
