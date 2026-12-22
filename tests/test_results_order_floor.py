"""The amplitude below which the order readers report no ordering vector:
derived from the accuracy of the run, or given as ``order_floor``."""
import re
import shutil
import unittest
from fractions import Fraction

import numpy as np

import hwave.results as hr
from hwave.results import (
    order_parameters_from_density, read_uhfk_order_parameters,
    read_uhfr_order_parameters)
from hwave.results.order import (
    ORDER_FLOOR, ORDER_FLOOR_MAX, ORDER_FLOOR_SAFETY, order_floor_from_residual)
from tests.results_fixtures import copy_fixture, fixture

HALF, ZERO = Fraction(1, 2), Fraction(0)
Q_AF = (HALF, HALF, ZERO)
#: the sites of the 2 x 2 magnetic cell, and the sign of a staggered field
POSITIONS = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (1, 1, 0)]
SIGNS = np.array([1, -1, -1, 1])
CHAIN = dict(site_positions=[(i % 4, i // 4, 0) for i in range(16)],
             lattice_shape=(4, 4, 1))


def staggered_density(m):
    rho = np.zeros((4, 2, 2))
    rho[:, 0, 0] = 0.5 + m * SIGNS
    rho[:, 1, 1] = 0.5 - m * SIGNS
    return rho


def cell_order(m, **kwargs):
    return order_parameters_from_density(
        staggered_density(m), site_positions=POSITIONS, cell_shape=(2, 2, 1),
        lattice_shape=(4, 4, 1), **kwargs)


def edit_status(toml, **fields):
    path = toml.parent / "output" / "scf_status.dat"
    text = path.read_text()
    for key, value in fields.items():
        text, n = re.subn(r"(?m)^{} = .*$".format(key), "{} = {}".format(key, value),
                          text)
        assert n == 1, key
    path.write_text(text)


def set_uhfk_moment(toml, m):
    """Replace the on-site density of the CDW run by a uniform charge with
    the staggered moment ``m``."""
    path = toml.parent / "output" / "green.npz"
    with np.load(path) as z:
        data = {k: z[k] for k in z.files}
    g = data["green_sublattice"].copy()
    rho = staggered_density(m)
    for j in range(4):
        g[0, :, j, :, j] = rho[j]
    data["green_sublattice"] = g
    np.savez(path, **data)


class TestDensityFloor(unittest.TestCase):

    def test_default(self):
        op = cell_order(5e-11)
        self.assertIsNone(op.spin_ordering_vector)
        self.assertEqual(op.meta["order_floor"], ORDER_FLOOR)
        self.assertEqual(op.meta["order_floor_source"], "default")
        self.assertEqual(cell_order(1e-9).spin_ordering_vector, Q_AF)

    def test_given(self):
        op = cell_order(1e-3, order_floor=2e-3)
        self.assertIsNone(op.spin_ordering_vector)
        self.assertAlmostEqual(op.staggered_norm, 1e-3, delta=1e-15)
        self.assertEqual(op.meta["order_floor"], 2e-3)
        self.assertEqual(op.meta["order_floor_source"], "given")
        # exactly the value given: below the default, and 0
        self.assertEqual(cell_order(5e-11, order_floor=1e-11).spin_ordering_vector, Q_AF)
        self.assertEqual(cell_order(5e-11, order_floor=0).spin_ordering_vector, Q_AF)
        self.assertIsNone(cell_order(0.0, order_floor=0).spin_ordering_vector)

    def test_charge(self):
        rho = np.zeros((4, 2, 2))
        for s in (0, 1):
            rho[:, s, s] = 0.5 + 5e-5 * SIGNS
        kwargs = dict(site_positions=POSITIONS, cell_shape=(2, 2, 1),
                      lattice_shape=(4, 4, 1))
        op = order_parameters_from_density(rho, **kwargs)
        self.assertEqual(op.charge_ordering_vector, Q_AF)
        op = order_parameters_from_density(rho, order_floor=1e-3, **kwargs)
        self.assertIsNone(op.charge_ordering_vector)
        self.assertAlmostEqual(op.charge_order_amplitude, 1e-4, delta=1e-15)

    def test_bad_values(self):
        for bad in (-1e-3, float("nan"), float("inf"), True, "1e-3", 1j, [1e-3],
                    10 ** 400):
            with self.subTest(bad=bad), self.assertRaisesRegex(ValueError, "order_floor"):
                cell_order(0.1, order_floor=bad)


class TestFloorFormula(unittest.TestCase):

    def test_values(self):
        """The documented numbers: B = 1e-7 * 800 / 2 * sqrt(2 * 2 / 16)."""
        def floor(residual):
            return order_floor_from_residual(residual, g_size=800, n_site=16,
                                             orbitals_per_site=2)
        value, source = floor(1e-7)
        self.assertAlmostEqual(value / 4e-4, 1.0, delta=1e-12)      # 20 B
        self.assertEqual(source, "residual")
        self.assertEqual(floor(1e-6), (1e-3, "residual (at the upper limit)"))
        self.assertEqual(floor(1e-15), (1e-10, "residual (at the lower limit)"))
        for unknown in (None, float("nan"), float("inf")):
            self.assertEqual(floor(unknown)[0], 1e-10)


class TestUHFkFloor(unittest.TestCase):

    def test_noise_has_no_ordering_vector(self):
        op = read_uhfk_order_parameters(fixture("uhfk_cdw"))
        self.assertIsNone(op.spin_ordering_vector)
        self.assertEqual(op.charge_ordering_vector, Q_AF)
        # residual * size / 2 * sqrt(2 / Nsite), size = 4 cells x 8^2
        residual = hr.read_scf_status(fixture("uhfk_cdw")).residual
        self.assertAlmostEqual(
            op.meta["order_floor"] / (ORDER_FLOOR_SAFETY * residual * 128 * 0.5 ** 0.5),
            1.0, delta=1e-12)
        self.assertEqual(op.meta["order_floor_source"], "residual")

    def test_noise_amplitudes(self):
        """The two amplitudes measured for this run with different numerical
        libraries, both above and below 1e-10, and one close to the bound of
        the last step."""
        for m in (5.8e-11, 4.7e-10, 5e-7):
            toml = copy_fixture("uhfk_cdw")
            set_uhfk_moment(toml, m)
            with self.subTest(m=m):
                op = read_uhfk_order_parameters(toml)
                self.assertAlmostEqual(op.staggered_norm / m, 1.0, delta=1e-5)
                self.assertIsNone(op.spin_ordering_vector)

    def test_small_physical_moment(self):
        toml = copy_fixture("uhfk_cdw")
        set_uhfk_moment(toml, 1e-4)
        self.assertEqual(read_uhfk_order_parameters(toml).spin_ordering_vector, Q_AF)

    def test_unconverged_large_moment(self):
        """The floor is capped: a large residual hides no large moment."""
        toml = copy_fixture("uhfk_cdw")
        set_uhfk_moment(toml, 0.01)
        edit_status(toml, converged="false", residual="0.5", iterations="1000")
        op = read_uhfk_order_parameters(toml)
        self.assertEqual(op.meta["order_floor"], ORDER_FLOOR_MAX)
        self.assertEqual(op.meta["order_floor_source"], "residual (at the upper limit)")
        self.assertEqual(op.spin_ordering_vector, Q_AF)
        for m, q in ((1.1e-3, Q_AF), (0.9e-3, None)):
            set_uhfk_moment(toml, m)
            self.assertEqual(read_uhfk_order_parameters(toml).spin_ordering_vector, q)

    def test_absolute_lower_limit(self):
        op = read_uhfk_order_parameters(fixture("uhfk_u8"))      # residual 1e-15
        self.assertEqual(op.meta["order_floor"], ORDER_FLOOR)
        self.assertEqual(op.meta["order_floor_source"], "residual (at the lower limit)")
        self.assertEqual(op.spin_ordering_vector, Q_AF)

    def test_no_residual(self):
        toml = copy_fixture("uhfk_cdw")
        (toml.parent / "output" / "scf_status.dat").unlink()
        set_uhfk_moment(toml, 1e-8)
        op = read_uhfk_order_parameters(toml)
        self.assertEqual(op.meta["order_floor"], ORDER_FLOOR)
        self.assertEqual(op.meta["order_floor_source"],
                         "default (the residual of the run is not known)")
        self.assertEqual(op.spin_ordering_vector, Q_AF)

    def test_unreadable_print_check(self):
        """A damaged trace costs the residual, not the order parameters."""
        toml = copy_fixture("uhfk_u8")
        (toml.parent / "output" / "scf_status.dat").unlink()
        (toml.parent / "output" / "check.dat").write_text("garbage\n")
        with self.assertRaises(hr.UnsupportedLayoutError):
            hr.read_scf_status(toml)
        op = read_uhfk_order_parameters(toml)
        self.assertEqual(op.meta["order_floor"], ORDER_FLOOR)
        self.assertEqual(op.spin_ordering_vector, Q_AF)

    def test_several_orbitals_per_site(self):
        """Grouping all orbitals of a cell position on one site raises the
        bound by sqrt(orbitals per site) x sqrt(1 / fewer sites)."""
        n = 2
        toml = copy_fixture("uhfk_2orb_tau")        # not run: has no status file
        run = hr.open_run(toml)
        status = run.output_dir / "scf_status.dat"
        shutil.copy(fixture("uhfk_cdw").parent / "output" / "scf_status.dat", status)
        edit_status(toml, residual="1e-8", eps=repr(10.0 ** -run.param("EPS")),
                    iteration_max=run.param("IterationMax"))
        one = read_uhfk_order_parameters(toml, site_positions=np.zeros((n, 3)))
        grouped = read_uhfk_order_parameters(toml, site_of_orbital=[0] * n,
                                             site_positions=np.zeros((1, 3)))
        self.assertAlmostEqual(
            grouped.meta["order_floor"] / one.meta["order_floor"], n, delta=1e-9)

    def test_given(self):
        toml = fixture("uhfk_cdw")
        op = read_uhfk_order_parameters(toml, order_floor=1.5)
        self.assertIsNone(op.charge_ordering_vector)
        self.assertEqual(op.meta["order_floor_source"], "given")
        self.assertGreater(op.charge_order_amplitude, 0.9)


class TestUHFrFloor(unittest.TestCase):

    def test_residual_and_given(self):
        toml = copy_fixture("uhfr_u8")
        edit_status(toml, residual="1e-9")
        op = read_uhfr_order_parameters(toml, **CHAIN)
        # residual * (4 N^2) / 2 * sqrt(2 / N), N = 16
        self.assertAlmostEqual(
            op.meta["order_floor"] / (ORDER_FLOOR_SAFETY * 1e-9 * 512 * 0.125 ** 0.5),
            1.0, delta=1e-12)
        self.assertEqual(op.spin_ordering_vector, Q_AF)
        self.assertIsNone(op.charge_ordering_vector)
        op = read_uhfr_order_parameters(toml, order_floor=0.6, **CHAIN)
        self.assertIsNone(op.spin_ordering_vector)
        self.assertGreater(op.staggered_norm, 0.4)


class TestScanFloor(unittest.TestCase):

    def test_passed_to_both_readers(self):
        tomls = [fixture("uhfk_cdw"), fixture("uhfk_u8"), fixture("uhfr_u8")]
        names = ["m_ordering_q", "charge_order_q", "m_staggered"]
        table = hr.scan(tomls[:2], observables=names)
        self.assertEqual([r["m_ordering_q"] for r in map(table.row, (0, 1))],
                         [None, (0.5, 0.5, 0.0)])
        table = hr.scan(tomls[:2], observables=names, order_options={"order_floor": 0.6})
        self.assertIsNone(table.row(1)["m_ordering_q"])
        self.assertGreater(table.row(1)["m_staggered"], 0.4)
        self.assertEqual(table.row(0)["charge_order_q"], (0.5, 0.5, 0.0))
        self.assertEqual(dict(table.meta["order_options_ignored"]), {})
        table = hr.scan(tomls[2:], observables=names,
                        order_options=dict(CHAIN, order_floor=0.6))
        self.assertIsNone(table.row(0)["m_ordering_q"])
        self.assertGreater(table.row(0)["m_staggered"], 0.4)

    def test_notes(self):
        """The floor from the residual is reported when it leaves out a
        vector, and when it is at its upper limit; a given one is not."""
        toml = copy_fixture("uhfk_cdw")
        names = ["m_ordering_q", "charge_order_q"]

        def notes(**kwargs):
            table = hr.scan([toml], observables=names, **kwargs)
            return [(p.severity, p.columns, p.message[:18]) for p in table.problems
                    if p.kind == "order_floor"]
        for m in (5e-11, 5e-10, 5e-7):      # noise: less than one step
            set_uhfk_moment(toml, m)
            self.assertEqual(notes(), [])
        set_uhfk_moment(toml, 5e-6)
        self.assertEqual(notes(), [("info", ("m_ordering_q",), "no ordering vector")])
        self.assertEqual(notes(order_options={"order_floor": 1e-3}), [])
        set_uhfk_moment(toml, 0.01)
        self.assertEqual(notes(), [])
        edit_status(toml, converged="false", residual="0.5", iterations="1000")
        self.assertEqual(notes()[0], ("info", ("m_ordering_q",), "the accuracy of th"))


if __name__ == "__main__":
    unittest.main()
