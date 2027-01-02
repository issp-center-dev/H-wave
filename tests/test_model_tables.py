"""Validation of models and tables in ``hwave.model`` (GitHub issue #359)."""
import dataclasses
import os
import pickle
import subprocess
import sys
import unittest

import numpy as np

from hwave.model import (
    Model, ModelError, TableError, UnsupportedModeError, WrapError, both_directions,
    from_tables, lattice, preset, supported_modes)

O = (0, 0, 0)
X = (1, 0, 0)
CUBE = np.eye(3)


def chain(size=6, hopping=None, interactions=None, **kw):
    """Two orbitals at different places of a chain cell."""
    args = dict(vectors=CUBE, positions=[(0, 0, 0), (0.5, 0, 0)], size=(size,), n=1.0,
                hopping=both_directions({(X, 1, 0): -1.0}) if hopping is None else hopping,
                interactions=interactions)
    args.update(kw)
    return from_tables(**args)


class Refusals(unittest.TestCase):
    def refused(self, error, words, func, *args, **kw):
        with self.assertRaises(error) as cm:
            func(*args, **kw)
        for w in [words] if isinstance(words, str) else words:
            self.assertIn(w, str(cm.exception))
        self.assertIs(type(cm.exception), error)
        return cm.exception


class TestBothDirections(Refusals):
    def test_reverse_is_added(self):
        table = {(X, 1, 0): 1 + 2j, (O, 0, 0): 0.5}
        out = both_directions(table)
        self.assertEqual(out, {(X, 1, 0): 1 + 2j, ((-1, 0, 0), 0, 1): 1 - 2j, (O, 0, 0): 0.5})
        self.assertEqual(len(table), 2)
        self.assertEqual(both_directions(out), out)

    def test_conflicts(self):
        self.refused(TableError, "complex conjugates", both_directions,
                     {(X, 0, 0): 1.0, ((-1, 0, 0), 0, 0): 2.0})
        self.refused(TableError, "must be real", both_directions, {(O, 1, 1): 1j})


class TestTables(Refusals):
    def test_missing_direction(self):
        for table in ("hopping", "interactions"):
            rows = {(X, 1, 0): -1.0}
            kw = {table: rows if table == "hopping" else {"CoulombInter": rows}}
            with self.subTest(table=table):
                e = self.refused(TableError, ["no reversed row", "((-1, 0, 0), 0, 1): -1.0"],
                                 chain, **kw)
                self.assertEqual(e.meta["missing"], ((-1, 0, 0), 0, 1))
                rows[e.meta["missing"]] = -1.0
                chain(**kw)

    def test_reversed_value(self):
        self.refused(TableError, "complex conjugates", chain,
                     hopping={(X, 1, 0): 1j, ((-1, 0, 0), 0, 1): 1j})
        chain(hopping={(X, 1, 0): 1j, ((-1, 0, 0), 0, 1): -1j})
        self.refused(TableError, "must be real", chain, hopping={(O, 0, 0): 1 + 1j})

    def test_tolerance(self):
        """Absolute for the hopping, as in UHFk; that of the reader for the
        interactions."""
        def rows(value, diff):
            return {(X, 1, 0): value, ((-1, 0, 0), 0, 1): value + diff}

        chain(hopping=rows(1000.0, 5e-11))
        self.refused(TableError, "complex conjugates", chain, hopping=rows(1000.0, 1e-7))
        self.refused(TableError, "complex conjugates", chain, hopping=rows(1.0, 2e-10))
        chain(hopping={(O, 0, 0): 1000 + 4e-11j})
        self.refused(TableError, "must be real", chain, hopping={(O, 0, 0): 1000 + 1e-7j})
        chain(interactions={"CoulombInter": rows(1000.0, 1e-7)})

    def test_malformed_keys_and_values(self):
        for key, words in (((X, 0), "malformed key"), (((1, 0), 0, 0), "malformed key"),
                           (((0.5, 0, 0), 0, 0), "malformed key"), ("abc", "malformed key"),
                           ((O, 0, 2), "outside 0..1"), ((O, -1, 0), "outside 0..1"),
                           ((O, 0, 0, 0, 1), "spin-orbital hopping is not available yet")):
            with self.subTest(key=key):
                self.refused(TableError, words, chain, hopping={key: 1.0})
        for value in (float("nan"), float("inf"), "1", None, True, 10 ** 400):
            with self.subTest(value=value):
                self.refused(TableError, "the value at", chain, hopping={(O, 0, 0): value})
        self.refused(TableError, "must be a mapping", chain, hopping=[1])

    def test_interaction_types(self):
        for name, words in (("Coulomb", "CoulombIntra and CoulombInter"),
                            ("PairLift", "by hand"), ("InterAll", "UHFr"),
                            ("Extern", "one-body")):
            with self.subTest(name=name):
                self.refused(TableError, ["cannot be used here", words], chain,
                             interactions={name: {}})
        with self.assertRaises(TableError):
            chain(interactions={"Coulombintro": {}})
        self.refused(TableError, "must be a mapping", chain, interactions=[1])
        m = chain(interactions={"coulombintra": {(O, 0, 0): 2}})
        self.assertEqual(m.interactions, {"CoulombIntra": {(O, 0, 0): 2.0}})
        with self.assertRaises(TableError):
            chain(interactions={"hund": {}, "Hund": {}})

    def test_interaction_rows(self):
        self.refused(TableError, "must be real", chain,
                     interactions={"CoulombIntra": {(O, 0, 0): 1j}})
        self.refused(TableError, "use CoulombInter", chain,
                     interactions={"CoulombIntra": {(O, 0, 1): 1.0}})
        for name in ("CoulombInter", "Hund", "Ising", "Exchange", "PairHop"):
            with self.subTest(name=name):
                self.refused(TableError, "use CoulombIntra", chain,
                             interactions={name: {(O, 1, 1): 1.0}})

    def test_zero_rows_are_left_out(self):
        m = chain(hopping={(X, 1, 0): 0.0, (O, 0, 0): 1.0},
                  interactions={"CoulombIntra": {(O, 0, 0): 0.0}})
        self.assertEqual(m.hopping, {(O, 0, 0): 1.0})
        self.assertEqual(m.interactions, {})
        # a zero does not stand for the missing direction of a bond
        self.refused(TableError, "no reversed row", chain,
                     hopping={(X, 1, 0): 1.0, ((-1, 0, 0), 0, 1): 0.0})


class TestWrap(Refusals):
    def test_smallest_sizes(self):
        """A bond over r cells needs 2 r + 1 cells."""
        for reach, name in ((1, "t"), (2, "tp"), (3, "tpp")):
            kw = {"t": 0.0, name: 1.0}
            for size in range(1, 2 * reach + 1):
                with self.subTest(name=name, size=size):
                    e = self.refused(WrapError, "too small", lattice, "chain", size=size,
                                     n=0.0, **kw)
                    self.assertEqual(e.meta["minimum_size"], (2 * reach + 1, 1, 1))
            lattice("chain", size=2 * reach + 1, n=0.0, **kw)

    def test_every_axis_and_table(self):
        for size in ((2, 3), (3, 2), (1, 3), (3,)):
            with self.subTest(size=size):
                self.refused(WrapError, "hopping needs 3 x 3 x 1", lattice, "square",
                             size=size, n=1.0)
        e = self.refused(WrapError, "CoulombInter needs 5 x 5 x 1", lattice, "square",
                         size=(4, 4), n=1.0, U=1.0, Vpp=0.1)
        self.assertEqual(e.meta["minimum_size"], (5, 5, 1))
        self.assertIn("size = (5, 5, 1)", str(e))

    def test_one_sided_reach(self):
        """Bonds within two cells and hopping within the cell."""
        chain(size=3)
        self.refused(WrapError, "too small", chain, size=2)
        chain(size=1, hopping=both_directions({(O, 0, 1): -1.0}))
        # a single cell without any hopping
        lattice("cubic", size=(1, 1, 1), n=1.0, t=0.0, U=1.0)


class TestModel(Refusals):
    def test_numbers_of_sites_and_electrons(self):
        m = lattice("honeycomb", size=(3, 4), n=1.5, orbitals=2)
        self.assertEqual((m.norb, m.sites_per_cell, m.n_sites), (4, 2, 24))
        self.assertEqual((m.n_electrons, m.filling), (36.0, 0.375))
        self.assertEqual(m.site_of, (0, 0, 1, 1))
        self.assertEqual(m.size, (3, 4, 1))

    def test_sites_from_positions(self):
        pos = [(0, 0, 0), (0.5, 0, 0), (1.0, 0, 0), (0.5, 0.0001, 0)]
        m = chain(positions=pos, hopping={})
        self.assertEqual(m.site_of, (0, 1, 0, 1))
        self.assertEqual(m.filling, 0.25)
        m = chain(positions=pos, hopping={}, site_of=(0, 1, 2, 3))
        self.assertEqual(m.sites_per_cell, 4)
        self.refused(ModelError, "ambiguous", chain, hopping={},
                     positions=[(0, 0, 0), (0.0008, 0, 0), (0.0016, 0, 0)])

    def test_arguments(self):
        for kw, words in (
                ({"n": -0.1}, "outside 0..2"), ({"n": 2.1}, "half filling is n = 1"),
                ({"n": "1"}, "n must be a real number"), ({"n": float("nan")}, "finite"),
                ({"T": -1.0}, "T must not be negative"), ({"T": None}, "T must be a real"),
                ({"h": 0.1}, "not available yet"),
                ({"spin_orbital": True}, "not available yet"),
                ({"size": 0}, "size is not usable"), ({"size": 2.5}, "size is not usable"),
                ({"site_of": (0,)}, "one site label"), ({"site_of": (0, -1)}, "site label"),
                ({"positions": [(0, 0)]}, "positions must be"),
                ({"positions": []}, "positions must be"),
                ({"vectors": np.eye(2)}, "vectors must be 3 rows"),
                ({"vectors": [(1, 0, 0), (2, 0, 0), (0, 0, 1)]}, "no volume")):
            with self.subTest(**kw):
                self.refused(ModelError, words, chain, **kw)
        for size in ("88", (), (4, 4, 4, 4)):
            with self.subTest(size=size):
                self.refused(ModelError, "size is not usable", lattice, "square", size=size,
                             n=1.0)

    def test_replace_validates_again(self):
        m = lattice("square", size=(4, 4), n=1.0, U=4.0)
        self.assertEqual(dataclasses.replace(m, T=0.5).T, 0.5)
        self.assertEqual(dataclasses.replace(m), m)
        self.refused(WrapError, "too small", dataclasses.replace, m, size=(2, 2))
        self.refused(TableError, "no reversed row", dataclasses.replace, m,
                     hopping={(X, 0, 0): 1.0})

    def test_a_model_is_a_value(self):
        m = lattice("square", size=(4, 4), n=1.0, U=4.0)
        with self.assertRaises(dataclasses.FrozenInstanceError):
            m.n = 2.0
        with self.assertRaises(TypeError):
            m.hopping[(O, 0, 0)] = 1.0
        with self.assertRaises(AttributeError):
            m.hopping._items = {}
        self.assertEqual(pickle.loads(pickle.dumps(m)), m)
        self.assertEqual(len({m, lattice("square", size=(4, 4, 1), n=1, U=4)}), 1)
        self.assertNotEqual(m, lattice("square", size=(4, 4), n=1.0, U=3.0))
        source = {(O, 0, 0): 1.0}
        m = chain(hopping=source)
        source[(O, 0, 0)] = 2.0
        self.assertEqual(m.hopping[(O, 0, 0)], 1.0)

    def test_numpy_input(self):
        m = from_tables(
            vectors=CUBE, positions=np.zeros((1, 3)), size=np.array([4, 4]),
            n=np.float64(1), site_of=np.array([0]),
            hopping={((np.int64(0),) * 3, np.int64(0), np.int64(0)): np.float32(0.5)})
        self.assertEqual(repr(m.hopping), "{((0, 0, 0), 0, 0): (0.5+0j)}")
        self.assertIs(type(m.n), float)


class TestLatticeArguments(Refusals):
    def lattice(self, **kw):
        return lattice(**{"name": "square", "size": (6, 6), "n": 1.0, **kw})

    def test_refusals(self):
        for kw, words in (
                ({"name": "kagome"}, "the lattices are chain, square"),
                ({"size": 4}, "size = (8, 8)"),
                ({"orbitals": 0}, "positive integer"), ({"orbitals": 1.5}, "positive integer"),
                ({"J": 0.1}, "J acts between two orbitals"),
                ({"Up": 1.0}, "Up acts between"), ({"Jp": 0.0}, "Jp acts between"),
                ({"t": 1j}, "t must be real"), ({"t": "1"}, "t must be a number"),
                ({"t": None}, "t must be a number"), ({"tp": float("inf")}, "tp must be finite"),
                ({"t": np.eye(2)}, "1 x 1 matrix"),
                ({"orbitals": 2, "tpp": np.eye(3)}, "2 x 2 matrix"),
                ({"levels": (1.0, 2.0)}, "levels must give one energy"),
                ({"levels": 1.0}, "levels must give one energy"),
                ({"U": float("nan")}, "U must be finite"), ({"V": 1j}, "V must be a real"),
                ({"h": 0.2}, "not available yet")):
            with self.subTest(**kw):
                self.refused(ModelError, words, self.lattice, **kw)

    def test_default_couplings(self):
        a = self.lattice(orbitals=2, U=4.0, J=0.5)
        self.assertEqual(a, self.lattice(orbitals=2, U=4.0, J=0.5, Up=3.0, Jp=0.5))
        self.assertNotEqual(a, self.lattice(orbitals=2, U=4.0, J=0.5, Up=3.5))

    def test_levels(self):
        m = lattice("honeycomb", size=(3, 3), n=1.0, t=0.0, orbitals=2, levels=(0.1, 0.2))
        self.assertEqual(m.hopping, {(O, 0, 0): 0.1, (O, 1, 1): 0.2,
                                     (O, 2, 2): 0.1, (O, 3, 3): 0.2})


class TestModes(Refusals):
    def test_supported(self):
        m = lattice("square", size=(4, 4), n=1.0, U=4.0, T=0.1)
        modes = supported_modes(m)
        self.assertEqual(list(modes), ["UHFr", "UHFk", "RPA", "FLEX", "RPA+eliashberg",
                                       "FLEX+eliashberg"])
        for mode, reasons in modes.items():
            self.assertEqual(reasons, () if mode in ("UHFk", "RPA")
                             else ("not available yet",))

    def test_reasons(self):
        m = lattice("square", size=(3, 3), n=1.05)
        modes = supported_modes(m)
        self.assertEqual(len(modes["UHFk"]), 1)
        self.assertIn("9.45", modes["UHFk"][0])
        self.assertIn("n = 1.0", modes["UHFk"][0])
        self.assertEqual(modes["RPA"], ("RPA needs a temperature T > 0",))
        modes = supported_modes(dataclasses.replace(m, n=0.0))
        self.assertEqual((len(modes["UHFk"]), len(modes["RPA"])), (0, 2))
        modes = supported_modes(dataclasses.replace(m, n=2.0, T=1.0))
        self.assertIn("completely filled", modes["RPA"][0])

    def test_interactions_that_rpa_ignores(self):
        for name in ("CoulombInter", "Hund", "Ising", "Exchange", "PairHop"):
            for key in ((O, 0, 1), (X, 0, 0), (X, 1, 0)):
                for same_site in (False, True):
                    kw = {"positions": [(0, 0, 0)] * 2} if same_site else {}
                    m = chain(interactions={name: both_directions({key: 0.1})}, T=0.5, **kw)
                    modes = supported_modes(m)
                    ignored = (name in ("Exchange", "PairHop")
                               and not (same_site and key == (O, 0, 1)))
                    with self.subTest(name=name, key=key, same_site=same_site):
                        self.assertEqual(modes["UHFk"], ())
                        self.assertEqual(len(modes["RPA"]), int(ignored))
                        if ignored:
                            self.assertIn("RPA ignores {} between different sites (2 rows"
                                          .format(name), modes["RPA"][0])

    def test_preset(self):
        first = preset("RPA")
        first["mode.param"]["Nmat"] = 1
        self.assertEqual(preset("RPA")["mode.param"], {"Nmat": 512})
        e = self.refused(UnsupportedModeError, "FLEX: not available yet", preset, "FLEX")
        self.assertEqual(e.meta["reasons"], ("FLEX: not available yet",))
        self.refused(ModelError, "unknown mode", preset, "uhfk")


class TestImport(unittest.TestCase):
    def test_import_does_not_load_the_solvers(self):
        """Nor does it configure logging."""
        code = ("import sys, logging, hwave.model;"
                "print([m for m in ('hwave.qlms', 'hwave.solver.uhfk', 'hwave.solver.rpa')"
                " if m in sys.modules], logging.getLogger().handlers)")
        import hwave
        src = os.path.dirname(os.path.dirname(os.path.abspath(hwave.__file__)))
        out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                             check=True, env={**os.environ, "PYTHONPATH": src}).stdout
        self.assertEqual(out.strip(), "[] []")

    def test_names(self):
        import hwave.model
        for name in hwave.model.__all__:
            self.assertTrue(hasattr(hwave.model, name), name)
        self.assertTrue(issubclass(ModelError, ValueError))
        self.assertIs(type(lattice("chain", size=3, n=1.0)), Model)


if __name__ == "__main__":
    unittest.main()
