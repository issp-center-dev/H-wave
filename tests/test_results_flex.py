"""Tests of the FLEX readers of ``hwave.results``: the spin and charge
channel files, the bubble, the Green function and the self-energy, and the
FLEX ``energy.dat``."""
import contextlib
import dataclasses
import math
import os
import shutil
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import tomli

import hwave.results as results
from hwave.results import (
    BondArchiveSummary, FlexGreen, FlexSigma, MissingOutputError, SpinCharge,
    UnsupportedLayoutError, chi_peak, density_block, read_bond_archive_summary,
    read_chi0q, read_chiq, read_energy, read_flex_green, read_flex_sigma,
    read_scf_status, read_spin_charge)
from tests.results_fixtures import (
    _write_toml, assert_deep_frozen, copy_fixture, fixture)

#: CoulombIntra U of docs/tutorial/Hubbard/FLEX/2orb (both orbitals)
U_2ORB = 4.0
#: the static maximum of chi_s_total of flex_2orb_reduced (measured on numpy
#: 2.4.6 and 1.26.4)
PEAK_2ORB = 0.6392512596404212
#: energy.dat of flex_1orb_dynamic and of so_flex (measured)
MU_1ORB = -0.23005750797486252
SX_SO = -0.48598566647285435
SY_SO = 0.20827957134550895


#: the convergence record of a run with flex_hartree_fock (flex.py
#: ``FLEX._provenance_block``)
BLOCK_MEMBERS = (
    "scf_converged", "scf_iterations", "map_iteration", "state_iteration",
    "scf_sigma_residual", "scf_green_residual", "scf_component_residual",
    "payload_kind", "hf_density_error", "hf_density_source",
    "density_target_enforced", "flex_guard_policy", "flex_guard_violations")


def rewrite_npz(path, drop=(), **changes):
    path = Path(path)
    with np.load(path, allow_pickle=False) as data:
        members = {k: data[k] for k in data.files if k not in drop}
    members.update(changes)
    np.savez(path, **members)


def load_member(path, name):
    with np.load(path, allow_pickle=False) as data:
        return np.array(data[name])


def edit_toml(toml, edit):
    with open(toml, "rb") as f:
        config = tomli.load(f)
    edit(config)
    _write_toml(toml, config)
    return toml


def output(toml, name):
    return Path(toml).parent / "output" / name


def read_transfer(path):
    """``(n, rows)`` of a Wannier90-like Transfer file: ``rows`` of
    ``(R, a, b, t)`` with 0-based file indices."""
    lines = Path(path).read_text().splitlines()
    n, nr = int(lines[1]), int(lines[2])
    rows = []
    for line in lines[3 + (nr + 14) // 15:]:
        p = line.split()
        if len(p) >= 7:
            rows.append((tuple(int(x) for x in p[:3]), int(p[3]) - 1, int(p[4]) - 1,
                         float(p[5]) + 1j * float(p[6])))
    return n, rows


def h_of_k(n, rows, frac, sign=1):
    """``H(k) = sum_R t(R) exp(sign * i k.R)`` at the fractional points
    ``frac`` (nq, 3), an (nq, n, n) array."""
    H = np.zeros((len(frac), n, n), dtype=complex)
    for R, a, b, t in rows:
        H[:, a, b] += t * np.exp(sign * 2j * np.pi * (frac @ np.array(R)))
    return H


def setUpModule():
    for name in ("flex_2orb_reduced", "flex_2orb_general", "flex_1orb_dynamic",
                 "flex_bond", "so_flex"):
        fixture(name)


#: the payload members of the bond archives (schema 3 and 4), which the
#: summary never loads
PAYLOAD_PREFIXES = ("chi_s_w", "chi_c_w", "S_bond", "C_bond", "Gamma_bond", "chi_w",
                    "chibar_w")


@contextlib.contextmanager
def payloads_not_loaded():
    """Fail when a payload member of an npz or any .npy file is loaded."""
    npz_cls = np.lib.npyio.NpzFile
    get, load = npz_cls.__getitem__, np.load

    def getitem(self, key):
        if key.startswith(PAYLOAD_PREFIXES) and not key.endswith(("_file", "_nbytes")):
            raise AssertionError("payload member {!r} was loaded".format(key))
        return get(self, key)

    def fake_load(file, *args, **kwargs):
        if str(file).endswith(".npy"):
            raise AssertionError("the .npy file {} was loaded".format(file))
        return load(file, *args, **kwargs)

    with mock.patch.object(npz_cls, "__getitem__", getitem), \
            mock.patch("numpy.load", fake_load):
        yield


class TestChannels(unittest.TestCase):

    def test_kuroki_identity(self):
        toml = fixture("flex_2orb_reduced")
        sc = read_spin_charge(toml)
        self.assertIsInstance(sc, SpinCharge)
        self.assertEqual(sc.convention, "flex_channel:kuroki")
        self.assertIsNone(sc.su2_residual)
        x0 = density_block(read_chi0q(toml), 0, 0)
        self.assertEqual(sc.chi_s.shape, x0.shape)
        us = U_2ORB * np.eye(2)
        eye = np.eye(2)
        expected_s = np.linalg.solve(eye - x0 @ us, x0)
        expected_c = np.linalg.solve(eye + x0 @ us, x0)
        self.assertLessEqual(np.max(np.abs(sc.chi_s - expected_s)), 1e-12)
        self.assertLessEqual(np.max(np.abs(sc.chi_c - expected_c)), 1e-12)
        np.testing.assert_allclose(sc.chi_s_total, sc.chi_s.sum(axis=(-2, -1)),
                                   rtol=0, atol=1e-14)
        self.assertEqual([p.name for p in sc.sources], ["chiq_s.npz", "chiq_c.npz"])
        self.assertEqual(sc.meta["producer"], "FLEX")

    def test_myo_equals_kuroki(self):
        red = read_spin_charge(fixture("flex_2orb_reduced"))
        gen = read_spin_charge(fixture("flex_2orb_general"))
        self.assertEqual(gen.convention, "flex_channel:myo")
        self.assertIsNone(gen.su2_residual)
        for name in ("chi_s", "chi_c", "chi_s_total", "chi_c_total"):
            with self.subTest(name=name):
                self.assertLessEqual(
                    np.max(np.abs(getattr(gen, name) - getattr(red, name))), 1e-12)
        np.testing.assert_array_equal(gen.q.index, red.q.index)
        np.testing.assert_array_equal(gen.freq.index, red.freq.index)

    def test_myo_density_slot(self):
        # the [a, a, b, b] slot of the acbd channel file: the off-diagonal
        # pair slots [a, b, a, b] differ from it
        toml = fixture("flex_2orb_general")
        gen = read_spin_charge(toml)
        raw = load_member(output(toml, "chiq_s.npz"), "chiq_s")
        for a in range(2):
            for b in range(2):
                np.testing.assert_array_equal(gen.chi_s[..., a, b], raw[..., a, a, b, b])
        self.assertGreater(np.max(np.abs(raw[..., 0, 1, 0, 1] - raw[..., 0, 0, 1, 1])),
                           1e-3)

    def test_flex_static_peak(self):
        sc = read_spin_charge(fixture("flex_2orb_reduced"))
        peak = chi_peak(sc)
        self.assertEqual(peak.q_fractional, (-0.5, -0.5, 0.0))
        self.assertEqual(peak.q_fractional,
                         tuple(float(x) for x in sc.q.fractional[peak.q_index]))
        self.assertAlmostEqual(peak.value, PEAK_2ORB, delta=1e-8 * PEAK_2ORB)
        self.assertEqual(sc.freq.static_position, 32)

    def test_channel_mismatch_refused(self):
        toml = copy_fixture("flex_2orb_reduced")
        shutil.copy(output(fixture("flex_2orb_general"), "chiq_c.npz"),
                    output(toml, "chiq_c.npz"))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_spin_charge(toml)
        self.assertIn("files from different runs", str(cm.exception))
        self.assertIn("chiq_s.npz", str(cm.exception))
        self.assertIn("chiq_c.npz", str(cm.exception))

    def test_channel_q_mismatch_refused(self):
        # two rows of wavevector_index swapped: still the whole mesh, so
        # only the comparison of the two files refuses it
        toml = copy_fixture("flex_2orb_reduced")
        path = output(toml, "chiq_c.npz")
        index = load_member(path, "wavevector_index")
        index[[1, 2]] = index[[2, 1]]
        rewrite_npz(path, wavevector_index=index)
        with self.assertRaisesRegex(UnsupportedLayoutError, "files from different runs"):
            read_spin_charge(toml)

    def test_channel_block_mismatch_refused(self):
        toml = copy_fixture("flex_bond")
        path = output(toml, "chiq_c.npz")
        with np.load(path) as data:
            block = [k for k in data.files if k in BLOCK_MEMBERS]
        self.assertEqual(sorted(block), sorted(BLOCK_MEMBERS))
        rewrite_npz(path, drop=block)
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_spin_charge(toml)
        self.assertIn("files from different runs", str(cm.exception))
        toml = copy_fixture("flex_bond")
        rewrite_npz(output(toml, "chiq_c.npz"), scf_iterations=np.int64(22))
        with self.assertRaisesRegex(UnsupportedLayoutError, "scf_iterations"):
            read_spin_charge(toml)

    def test_flex_bond_channels(self):
        # a general run with flex_hartree_fock and bond channels: the channel
        # files carry the convergence block
        sc = read_spin_charge(fixture("flex_bond"))
        self.assertEqual(sc.convention, "flex_channel:myo")
        self.assertEqual(sc.chi_s.shape, (16, 16, 2, 2))
        # the static bond-resolved channels FLEX writes into chiq_s (no chiq
        # archive configured) are listed per file, not read
        extra = sc.meta["extra_members"]
        self.assertEqual(set(extra), {str(p) for p in sc.sources})
        s_extra = extra[str(sc.sources[0])]
        self.assertTrue(s_extra)
        self.assertTrue(all(m.startswith("longitudinal_bond_") for m in s_extra))

    def test_not_inflated_refused(self):
        toml = copy_fixture("flex_2orb_reduced")
        path = output(toml, "chiq_s.npz")
        chi = load_member(path, "chiq_s")
        chi[..., 0, 2] = 0.1
        rewrite_npz(path, chiq_s=chi)
        with self.assertRaisesRegex(UnsupportedLayoutError, "spin"):
            read_spin_charge(toml)

    def test_myo_without_layout_refused(self):
        toml = copy_fixture("flex_2orb_general")
        rewrite_npz(output(toml, "chiq_s.npz"), drop=("chi_orbital_layout",))
        for legacy in (False, True):
            with self.subTest(legacy=legacy):
                with self.assertRaises(UnsupportedLayoutError) as cm:
                    read_spin_charge(toml, legacy=legacy)
                self.assertIn("acbd", str(cm.exception))
                self.assertNotIn("legacy=True", cm.exception.hint or "")

    def test_kuroki_without_convention_legacy(self):
        toml = copy_fixture("flex_2orb_reduced")
        for name in ("chiq_s.npz", "chiq_c.npz"):
            rewrite_npz(output(toml, name), drop=("chi_convention",))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_spin_charge(toml)
        self.assertIn("legacy=True", cm.exception.hint)
        sc = read_spin_charge(toml, legacy=True)
        self.assertEqual(sc.convention, "flex_channel:kuroki")
        self.assertIn("chi_convention", [n["marker"] for n in sc.meta["legacy_notes"]])
        ref = read_spin_charge(fixture("flex_2orb_reduced"))
        np.testing.assert_array_equal(sc.chi_s, ref.chi_s)

    def test_read_chiq_non_so_refused(self):
        with self.assertRaises(MissingOutputError) as cm:
            read_chiq(fixture("flex_2orb_reduced"))
        self.assertIn("read_spin_charge", cm.exception.hint)

    def test_spin_resolved_transfer_unsupported(self):
        toml = copy_fixture("flex_2orb_reduced")
        transfer = toml.parent / "transfer.dat"
        lines = transfer.read_text().splitlines(True)
        transfer.write_text("Transfer w90spin/1\n" + "".join(lines[1:]))
        for reader in (read_chiq, read_spin_charge):
            with self.subTest(reader=reader.__name__):
                with self.assertRaises(UnsupportedLayoutError) as cm:
                    reader(toml)
                self.assertIn("not supported", str(cm.exception))
                self.assertIn("w90spin", str(cm.exception))
                self.assertIn("enable_spin_orbital", cm.exception.hint)

    def test_channel_zero_steps_refused(self):
        with self.assertRaises(MissingOutputError) as cm:
            read_spin_charge(fixture("flex_1orb_zero_steps"))
        self.assertIn("IterationMax", cm.exception.hint)


class TestBubble(unittest.TestCase):

    def test_flex_chi0_inflated(self):
        sus = read_chi0q(fixture("flex_2orb_reduced"))
        self.assertEqual(sus.producer, "FLEX")
        self.assertEqual(sus.spin_layout, "spin_block")
        self.assertEqual(sus.scheme, "reduced")
        self.assertEqual((sus.norb, sus.nd), (2, 4))
        np.testing.assert_array_equal(density_block(sus, 0, 1), 0.0)
        np.testing.assert_array_equal(density_block(sus, 1, 0), 0.0)
        np.testing.assert_array_equal(density_block(sus, 1, 1), density_block(sus, 0, 0))

    def test_general_density_slot_is_the_bubble(self):
        # density_block(chi0q, 0, 0)[a, b] (the [a, a, b, b] slot of the acbd
        # file) against -(T/N) sum_k sum_n G_ab(k+q, i w_{n+m}) G_ba(k, i w_n)
        # of the stored Green function, the fermion index circular as in the
        # solver's truncated convolution. The stored G is the final state and
        # the bubble that of the last map, so they agree to the convergence
        # level (measured 1.3e-9 at EPS 6).
        toml = fixture("flex_2orb_general")
        sus = read_chi0q(toml)
        self.assertEqual((sus.scheme, sus.spin_layout), ("general", "spin_free"))
        x0 = density_block(sus, 0, 0)
        fg = read_flex_green(toml)
        g = fg.green[0]
        shape = np.array(fg.q.shape)
        where = {tuple(np.mod(r, shape)): i for i, r in enumerate(fg.q.index)}
        nmat = fg.freq.nmat
        worst = other = 0.0
        for qi in (1, 5, 9, 27):
            q = sus.q.index[qi]
            kq = [where[tuple(np.mod(k + q, shape))] for k in fg.q.index]
            for pos in (sus.freq.static_position, sus.freq.static_position + 1,
                        sus.freq.static_position - 2):
                m = int(sus.freq.matsubara[pos])
                shift = np.roll(np.arange(nmat), -m)
                for a in range(2):
                    for b in range(2):
                        ref = -np.sum(g[shift][:, kq, a, b] * g[:, :, b, a]) / (
                            fg.beta * len(kq))
                        worst = max(worst, abs(x0[pos, qi, a, b] - ref))
                        other = max(other, abs(sus.values[pos, qi, a, b, a, b] - ref))
        self.assertLessEqual(worst, 1e-7)
        self.assertGreater(other, 1e-2)

    def test_so_chiq(self):
        toml = fixture("so_flex")
        sus = read_chiq(toml)
        self.assertEqual((sus.producer, sus.scheme, sus.spin_layout),
                         ("FLEX", "general", "spin_block"))
        self.assertEqual((sus.norb, sus.nd), (1, 2))
        self.assertTrue(sus.spin_orbital)
        self.assertEqual(sus.chi_convention, "spin_orbital")
        self.assertEqual(sus.provenance.stage, "flex_so_onsite")
        sc = read_spin_charge(toml)
        self.assertEqual(sc.convention, "spin_up_row")
        self.assertLessEqual(sc.su2_residual, 1e-12)
        np.testing.assert_array_equal(
            sc.chi_s, density_block(sus, 0, 0) - density_block(sus, 0, 1))
        self.assertEqual(sc.sources, (output(toml, "chiq.npz").resolve(),))
        chi0 = read_chi0q(toml)
        self.assertEqual(chi0.spin_layout, "spin_block")
        self.assertTrue(chi0.spin_orbital)

    def test_dense_block_layout(self):
        sus = read_chiq(fixture("flex_so_bond_dense_chi"))
        self.assertEqual(sus.meta["block_layout"]["value"], "dense")
        self.assertEqual(sus.spin_layout, "spin_block")
        self.assertEqual(sus.provenance.stage, "flex_so_bond")


class TestGreen(unittest.TestCase):

    def test_flex_green(self):
        toml = fixture("flex_2orb_reduced")
        fg = read_flex_green(toml)
        self.assertIsInstance(fg, FlexGreen)
        self.assertEqual(fg.green.shape, (1, 64, 64, 2, 2))
        self.assertEqual(fg.beta, 1.0)
        self.assertEqual(fg.freq.statistics, "fermion")
        self.assertIsNone(fg.freq.static_position)
        self.assertAlmostEqual(fg.freq.values[32], math.pi, delta=1e-14)
        self.assertEqual(fg.q.shape, (8, 8, 1))
        self.assertFalse(fg.spin_orbital)
        self.assertIsNone(fg.index_convention)
        self.assertIsNone(fg.provenance)
        self.assertEqual(fg.source, output(toml, "green.npz").resolve())
        np.testing.assert_array_equal(fg.green, load_member(fg.source, "green"))

        copy = copy_fixture("flex_2orb_reduced")
        edit_toml(copy, lambda c: c["mode"]["param"].update(T=0.5))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_flex_green(copy)
        self.assertIn("beta", str(cm.exception))

    def test_green_without_beta_refused(self):
        toml = copy_fixture("flex_2orb_reduced")
        rewrite_npz(output(toml, "green.npz"), drop=("beta",))
        with self.assertRaisesRegex(UnsupportedLayoutError, "beta"):
            read_flex_green(toml, legacy=True)

    def test_green_shape_refused(self):
        toml = copy_fixture("flex_2orb_reduced")
        g = load_member(output(toml, "green.npz"), "green")
        rewrite_npz(output(toml, "green.npz"), green=np.concatenate([g, g]))
        with self.assertRaisesRegex(UnsupportedLayoutError, "one block"):
            read_flex_green(toml)
        rewrite_npz(output(toml, "green.npz"), green=g[..., :1, :1])
        with self.assertRaisesRegex(UnsupportedLayoutError, "shape"):
            read_flex_green(toml)

    def test_so_flex_green_digest(self):
        toml = fixture("so_flex")
        fg = read_flex_green(toml)
        self.assertTrue(fg.spin_orbital)
        self.assertEqual(fg.index_convention, "spin_block")
        self.assertEqual(fg.green.shape, (1, 16, 4, 2, 2))
        self.assertEqual(fg.beta, 2.0)
        self.assertEqual(fg.provenance.kind, "green")
        self.assertEqual(fg.provenance.stage, "flex_so_onsite")

        copy = copy_fixture("so_flex")
        g = load_member(output(copy, "green.npz"), "green")
        g[0, 3, 1, 0, 1] += 1e-3
        rewrite_npz(output(copy, "green.npz"), green=g)
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_flex_green(copy)
        self.assertEqual(cm.exception.meta["check"], "green")

    def test_so_green_marker_required(self):
        toml = copy_fixture("so_flex")
        rewrite_npz(output(toml, "green.npz"), drop=("index_convention",))
        with self.assertRaisesRegex(UnsupportedLayoutError,
                                    "the spin-orbital file has index_convention = None"):
            read_flex_green(toml, legacy=True)
        rewrite_npz(output(toml, "green.npz"), index_convention="interleaved")
        with self.assertRaisesRegex(UnsupportedLayoutError,
                                    "the spin-orbital file has index_convention = "
                                    "'interleaved'"):
            read_flex_green(toml)

    def test_green_zero_steps_refused(self):
        with self.assertRaises(MissingOutputError):
            read_flex_green(fixture("flex_1orb_zero_steps"))

    def test_mode_refused(self):
        for reader in (read_flex_green, read_flex_sigma):
            with self.subTest(reader=reader.__name__):
                with self.assertRaisesRegex(UnsupportedLayoutError, "'RPA'"):
                    reader(fixture("rpa_1orb_reduced"))


class TestSigma(unittest.TestCase):

    def test_flex_sigma_split(self):
        toml = fixture("flex_bond")
        fs = read_flex_sigma(toml)
        self.assertIsInstance(fs, FlexSigma)
        self.assertEqual(fs.convention, "split")
        # the shapes the writer stores: the static part keeps a frequency
        # axis of length one (flex.py ``_assemble_static_seed``)
        self.assertEqual(fs.sigma.shape, (1, 16, 16, 2, 2))
        self.assertEqual(fs.sigma_static.shape, (1, 1, 16, 2, 2))
        self.assertEqual(fs.sigma_fluct.shape, (1, 16, 16, 2, 2))
        self.assertEqual(fs.cell_shape, (4, 4, 1))
        total = np.broadcast_to(fs.sigma_static, fs.sigma.shape) + fs.sigma_fluct
        self.assertLessEqual(np.max(np.abs(fs.sigma - total)), 1e-14)
        self.assertLessEqual(fs.meta["split_residual"], 1e-14)
        self.assertNotIn("temperature_unchecked", fs.meta)

        red = read_flex_sigma(fixture("flex_2orb_reduced"))
        self.assertEqual(red.convention, "full")
        self.assertIsNone(red.sigma_static)
        self.assertIsNone(red.sigma_fluct)

    def test_results_reads_ir_split(self):
        """The split archive of a Hartree-Fock FLEX run on the IR basis
        (#400): the densified file reads as a uniform split archive (the
        static part as written, the fluctuation part and sigma on the
        uniform grid) and exports; the IR-native file is refused, as every
        IR-native file is, naming write_densified."""
        toml = fixture("flex_hf_ir")
        fs = read_flex_sigma(toml)
        self.assertEqual(fs.convention, "split")
        self.assertEqual(fs.sigma.shape, (1, 32, 16, 2, 2))
        self.assertEqual(fs.sigma_static.shape, (1, 1, 16, 2, 2))
        self.assertEqual(fs.sigma_fluct.shape, (1, 32, 16, 2, 2))
        np.testing.assert_array_equal(fs.freq.index, np.arange(32))
        self.assertEqual(fs.freq.statistics, "fermion")
        self.assertLessEqual(fs.meta["split_residual"], 1e-14)
        path = output(toml, "sigma.npz")
        np.testing.assert_array_equal(fs.sigma_static, load_member(path, "sigma_static"))
        self.assertEqual(read_flex_green(toml).green.shape, (1, 32, 16, 2, 2))
        from hwave.results import _export_registry as reg
        out = {e.name: e for e in reg.REGISTRY}["flex_sigma"].extract(
            results.open_run(toml), reg.ExportOptions(legacy=False, with_vectors=False))
        arrays = {name: (array, spec) for name, array, spec, _, _ in out.arrays}
        static, spec = arrays["flex_sigma__sigma_static"]
        self.assertEqual(spec.dims, ("block", "freq_static", "q", "o1", "o2"))
        np.testing.assert_array_equal(static, fs.sigma_static)
        np.testing.assert_array_equal(arrays["flex_sigma__sigma_fluct"][0], fs.sigma_fluct)
        self.assertEqual(out.fields["convention"], "split")

        native = fixture("flex_hf_ir_native")
        with np.load(output(native, "sigma.npz")) as data:
            self.assertEqual(str(data["sigma_convention"]), "split")
            self.assertIn("ir_freq_n", data.files)
        with self.assertRaisesRegex(UnsupportedLayoutError, "IR-native") as cm:
            read_flex_sigma(native)
        self.assertIn("write_densified", cm.exception.hint)

    def test_sigma_static_without_frequency_axis(self):
        toml = copy_fixture("flex_bond")
        path = output(toml, "sigma.npz")
        static = load_member(path, "sigma_static")
        rewrite_npz(path, sigma_static=static[:, 0])
        fs = read_flex_sigma(toml)
        self.assertEqual(fs.sigma_static.shape, (1, 16, 2, 2))
        self.assertLessEqual(fs.meta["split_residual"], 1e-14)
        rewrite_npz(path, sigma_static=static[..., :1])
        with self.assertRaisesRegex(UnsupportedLayoutError, "sigma_static"):
            read_flex_sigma(toml)

    def test_split_parts_must_sum(self):
        toml = copy_fixture("flex_bond")
        path = output(toml, "sigma.npz")
        fluct = load_member(path, "sigma_fluct")
        fluct[0, 3, 2, 0, 1] += 1e-6
        rewrite_npz(path, sigma_fluct=fluct)
        with self.assertRaisesRegex(UnsupportedLayoutError, "do not sum|differs from sigma"):
            read_flex_sigma(toml)

    def test_sigma_without_cell_shape_legacy(self):
        # FLEX reads such a sigma_init with a warning; the wavevector_index
        # must list the configured mesh
        for with_green in (False, True):
            with self.subTest(with_green=with_green):
                toml = copy_fixture("flex_2orb_reduced")
                if not with_green:
                    output(toml, "green.npz").unlink()
                rewrite_npz(output(toml, "sigma.npz"), drop=("cell_shape",))
                with self.assertRaisesRegex(UnsupportedLayoutError, "cell_shape") as cm:
                    read_flex_sigma(toml)
                self.assertIn("legacy=True", str(cm.exception))
                fs = read_flex_sigma(toml, legacy=True)
                self.assertEqual(fs.cell_shape, (8, 8, 1))
                self.assertEqual(fs.cell_shape, fs.q.shape)
                self.assertIn("cell_shape", [n["marker"] for n in fs.meta["legacy_notes"]])
        # another mesh of the same size is still refused through its index
        toml = copy_fixture("flex_2orb_reduced")
        rewrite_npz(output(toml, "sigma.npz"), drop=("cell_shape",))
        _edit_config = tomli.loads(toml.read_text())
        _edit_config["mode"]["param"]["CellShape"] = [4, 16, 1]
        from tests.results_fixtures import _write_toml
        _write_toml(toml, _edit_config)
        with self.assertRaisesRegex(UnsupportedLayoutError, "wavevector_index"):
            read_flex_sigma(toml, legacy=True)

    def test_sigma_convention_refused(self):
        toml = copy_fixture("flex_bond")
        rewrite_npz(output(toml, "sigma.npz"), sigma_convention="other")
        with self.assertRaisesRegex(UnsupportedLayoutError, "sigma_convention"):
            read_flex_sigma(toml)
        toml = copy_fixture("flex_bond")
        rewrite_npz(output(toml, "sigma.npz"), drop=("sigma_fluct",))
        with self.assertRaisesRegex(UnsupportedLayoutError, "sigma_fluct"):
            read_flex_sigma(toml)

    def test_sigma_green_missing(self):
        toml = copy_fixture("flex_2orb_reduced")
        output(toml, "green.npz").unlink()
        fs = read_flex_sigma(toml)
        self.assertIs(fs.meta["temperature_unchecked"], True)
        self.assertIn("temperature", fs.meta["temperature_note"])
        # not configured at all
        edit_toml(toml, lambda c: c["file"]["output"].pop("green"))
        fs = read_flex_sigma(toml)
        self.assertIs(fs.meta["temperature_unchecked"], True)

    def test_sigma_temperature_through_green(self):
        toml = copy_fixture("flex_2orb_reduced")
        edit_toml(toml, lambda c: c["mode"]["param"].update(T=0.5))
        with self.assertRaisesRegex(UnsupportedLayoutError, "beta"):
            read_flex_sigma(toml)

    def test_so_sigma(self):
        toml = fixture("so_flex")
        fs = read_flex_sigma(toml)
        self.assertTrue(fs.spin_orbital)
        self.assertEqual(fs.convention, "split")
        self.assertEqual(fs.index_convention, "spin_block")
        self.assertEqual(fs.provenance.kind, "sigma")
        self.assertNotIn("temperature_unchecked", fs.meta)
        # without green the state temperature still decides
        copy = copy_fixture("so_flex")
        output(copy, "green.npz").unlink()
        self.assertNotIn("temperature_unchecked", read_flex_sigma(copy).meta)
        edit_toml(copy, lambda c: c["mode"]["param"].update(T=0.25))
        with self.assertRaisesRegex(UnsupportedLayoutError, "beta"):
            read_flex_sigma(copy)

    def test_read_flex_sigma_exposes_dc_record(self):
        for name in ("flex_hf_dc", "so_flex_dc"):
            with self.subTest(fixture=name):
                toml = fixture(name)
                fs = read_flex_sigma(toml)
                self.assertEqual(fs.hf_double_counting, "fll_noninteracting")
                self.assertEqual(fs.spin_orbital, name == "so_flex_dc")
                self.assertEqual(fs.sigma_hf_dc.shape, fs.sigma_static.shape)
                self.assertTrue(np.array_equal(
                    fs.sigma_hf_dc, load_member(output(toml, "sigma.npz"),
                                                "sigma_hf_dc")))
                self.assertGreater(np.max(np.abs(fs.sigma_hf_dc)), 0.1)
                assert_deep_frozen(fs)

    def test_old_split_file_has_no_dc_record(self):
        for name in ("flex_bond", "flex_hf_ir", "so_flex", "flex_2orb_reduced"):
            with self.subTest(fixture=name):
                fs = read_flex_sigma(fixture(name))
                self.assertIsNone(fs.hf_double_counting)
                self.assertIsNone(fs.sigma_hf_dc)

    def test_dc_record_shape_follows_sigma_static(self):
        # a sigma_static stored without a frequency axis
        toml = copy_fixture("flex_hf_dc")
        path = output(toml, "sigma.npz")
        static, dc = load_member(path, "sigma_static"), load_member(path, "sigma_hf_dc")
        rewrite_npz(path, sigma_static=static[:, 0], sigma_hf_dc=dc[:, 0])
        self.assertTrue(np.array_equal(read_flex_sigma(toml).sigma_hf_dc, dc[:, 0]))
        rewrite_npz(path, sigma_hf_dc=dc)
        with self.assertRaisesRegex(UnsupportedLayoutError, "sigma_hf_dc.*shape"):
            read_flex_sigma(toml)

    def test_malformed_dc_record_refused(self):
        shape = load_member(output(fixture("flex_hf_dc"), "sigma.npz"),
                            "sigma_hf_dc").shape
        cases = {
            "unknown scheme": (dict(hf_double_counting=np.str_("other")), (),
                               "hf_double_counting.*unknown scheme"),
            "nan": (dict(sigma_hf_dc=np.full(shape, np.nan)), (),
                    "sigma_hf_dc.*non-finite"),
            "no matrix": ({}, ("sigma_hf_dc",), "sigma_hf_dc.*missing"),
            "no scheme": ({}, ("hf_double_counting",), "hf_double_counting.*missing"),
            "no mu0": ({}, ("hf_dc_mu0",), "hf_dc_mu0.*missing"),
            "no n0": ({}, ("hf_dc_n0",), "hf_dc_n0.*missing"),
            "nan mu0": (dict(hf_dc_mu0=np.float64("nan")), (), "hf_dc_mu0.*non-finite"),
            "length-1 n0": (dict(hf_dc_n0=np.ones(1)), (), "hf_dc_n0.*not a real scalar"),
            "none with mu0": (dict(hf_double_counting=np.str_("none")),
                              ("sigma_hf_dc", "hf_dc_n0"), "together with hf_dc_mu0"),
            "undecodable scheme": (dict(hf_double_counting=np.bytes_(b"fll\xff")), (),
                                   "hf_double_counting.*not ASCII"),
        }
        for label, (changes, drop, regex) in cases.items():
            with self.subTest(case=label):
                toml = copy_fixture("flex_hf_dc")
                path = output(toml, "sigma.npz")
                rewrite_npz(path, drop=drop, **changes)
                with self.assertRaisesRegex(UnsupportedLayoutError, regex) as cm:
                    read_flex_sigma(toml)
                self.assertEqual(str(cm.exception).count(str(path)), 1)

    def test_dc_record_byte_string_scheme(self):
        toml = copy_fixture("flex_hf_dc")
        rewrite_npz(output(toml, "sigma.npz"),
                    hf_double_counting=np.bytes_(b"fll_noninteracting"))
        self.assertEqual(read_flex_sigma(toml).hf_double_counting, "fll_noninteracting")

    def test_dc_record_without_sigma_static_refused(self):
        toml = copy_fixture("flex_hf_dc")
        rewrite_npz(output(toml, "sigma.npz"),
                    drop=("sigma_static", "sigma_fluct", "sigma_convention"))
        with self.assertRaisesRegex(UnsupportedLayoutError,
                                    "without the sigma_static it belongs to"):
            read_flex_sigma(toml)

    def test_so_band_mismatch_public(self):
        toml = copy_fixture("so_flex")
        rewrite_npz(output(toml, "sigma.npz"), fp_band=np.array("0" * 64))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_flex_sigma(toml)
        self.assertIn("files from different runs", str(cm.exception))
        self.assertIn("green.npz", str(cm.exception))
        self.assertIn("sigma.npz", str(cm.exception))

    def test_green_sigma_mismatch_refused(self):
        toml = copy_fixture("flex_2orb_reduced")
        shutil.copy(output(fixture("flex_1orb_dynamic"), "sigma.npz"),
                    output(toml, "sigma.npz"))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_flex_sigma(toml)
        self.assertIn("files from different runs", str(cm.exception))
        self.assertIn("green.npz", str(cm.exception))
        self.assertIn("sigma.npz", str(cm.exception))

    def test_cell_shape_refused(self):
        toml = copy_fixture("flex_2orb_reduced")
        output(toml, "green.npz").unlink()
        rewrite_npz(output(toml, "sigma.npz"), cell_shape=np.array([4, 16, 1]))
        with self.assertRaisesRegex(UnsupportedLayoutError, "cell_shape"):
            read_flex_sigma(toml)


class TestDyson(unittest.TestCase):
    """The stored G and Sigma satisfy the solver's Dyson equation
    G^{-1}(k, i w) = (i w + mu) - H0(k) - Sigma(k, i w) (flex.py
    ``FLEX._calc_dressed_green``), with H0(k) = sum_R t(R) e^{+ikR} built
    here from the Transfer file, k = q.fractional, w = freq.values and mu
    from energy.dat: the readers' axes are the ones of the arrays."""

    def residuals(self, name, so):
        toml = fixture(name)
        fg, fs = read_flex_green(toml), read_flex_sigma(toml)
        mu = read_energy(toml).mu
        n, rows = read_transfer(toml.parent / "transfer.dat")

        def hk(sign):
            H = h_of_k(n, rows, fg.q.fractional, sign)
            if so:      # the file's interleaved 2 orb + spin -> spin block
                perm = np.array([2 * o + s for s in range(2) for o in range(n // 2)])
                H = H[:, perm][:, :, perm]
            return H

        eye = np.eye(fg.green.shape[-1])
        w = fg.freq.values[None, :, None, None, None]
        scale = np.max(np.abs(fg.green))

        def res(H, wsign=1, sigma=True):
            ginv = (1j * wsign * w + mu) * eye - H[None, None] - (fs.sigma if sigma else 0)
            return np.max(np.abs(np.linalg.inv(ginv) - fg.green)) / scale

        return res(hk(1)), res(hk(-1)), res(hk(1), wsign=-1), res(hk(1), sigma=False)

    def test_dyson_bond(self):
        ok, minus_k, minus_w, bare = self.residuals("flex_bond", False)
        self.assertLessEqual(ok, 1e-12)              # measured 1.4e-16
        for alt in (minus_k, minus_w, bare):
            self.assertGreater(alt, 1e-2)

    def test_dyson_so(self):
        ok, _, minus_w, bare = self.residuals("so_flex", True)
        self.assertLessEqual(ok, 1e-12)              # measured 2.0e-16
        self.assertGreater(minus_w, 1e-2)
        self.assertGreater(bare, 1e-2)


class TestEnergy(unittest.TestCase):

    def test_flex_energy(self):
        e = read_energy(fixture("flex_1orb_dynamic"))
        self.assertEqual(e.solver, "FLEX")
        self.assertAlmostEqual(e.ncond, 16.0, delta=1e-8)
        self.assertAlmostEqual(e.sz, 0.0, delta=1e-10)
        self.assertAlmostEqual(e.mu, MU_1ORB, delta=1e-8 * abs(MU_1ORB))
        self.assertIsNone(e.total)
        self.assertIsNone(e.band)
        self.assertIsNone(e.sx)
        self.assertEqual(e.meta["missing_keys"], ())
        so = read_energy(fixture("so_flex"))
        self.assertAlmostEqual(so.sx, SX_SO, delta=1e-8 * abs(SX_SO))
        self.assertAlmostEqual(so.sy, SY_SO, delta=1e-8 * abs(SY_SO))
        self.assertIsNone(so.total)
        self.assertEqual(so.meta["missing_keys"], ())

    def test_flex_energy_missing_line(self):
        toml = copy_fixture("so_flex")
        path = output(toml, "energy.dat")
        path.write_text("".join(l for l in path.read_text().splitlines(True)
                                if not l.startswith("Sx")))
        self.assertEqual(read_energy(toml).meta["missing_keys"], ("sx",))

    def test_flex_energy_zero_steps(self):
        with self.assertRaises(MissingOutputError):
            read_energy(fixture("flex_1orb_zero_steps"))


class TestBondSummary(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        for name in ("flex_bond", "flex_bond_sidecar", "flex_so_bond",
                     "flex_so_bond_sidecar", "flex_so_bond_chi", "flex_bond_zero_steps",
                     "rpa_1orb_reduced"):
            fixture(name)

    def test_bond_summary_schema3(self):
        toml = fixture("flex_bond").resolve()
        with payloads_not_loaded():
            s = read_bond_archive_summary(toml)
        self.assertIsInstance(s, BondArchiveSummary)
        self.assertEqual(s.schema, 3)
        self.assertIs(s.spin_orbital, False)
        self.assertEqual(s.layout, "npz")
        self.assertIsNone(s.block_layout)
        self.assertEqual(s.n_channels, 7)
        self.assertEqual(s.norb, 2)
        self.assertIsNone(s.nd)
        self.assertEqual(s.nmat, 16)
        self.assertEqual(s.cell_shape, (4, 4, 1))
        self.assertEqual(s.beta, 1.0)
        self.assertEqual(s.delta_r.shape, (7, 3))
        self.assertEqual(tuple(s.delta_r[0]), (0, 0, 0))
        self.assertTrue(s.types and all(isinstance(t, str) for t in s.types))
        self.assertIs(s.scf_converged, True)
        self.assertEqual(s.scf_iterations, 23)
        self.assertEqual(s.member_shapes["chi_s_w"], (16, 16, 28, 28))
        self.assertEqual(s.member_shapes["S_bond"], (16, 28, 28))
        self.assertEqual(s.sidecar_files, ())
        self.assertIsNone(s.provenance)
        self.assertEqual(s.source, output(toml, "longitudinal_bond.npz"))
        assert_deep_frozen(s)
        with self.assertRaises(dataclasses.FrozenInstanceError):
            s.meta = {}

    def test_bond_summary_schema4(self):
        toml = fixture("flex_so_bond")
        with payloads_not_loaded():
            s = read_bond_archive_summary(toml)
        self.assertEqual(s.schema, 4)
        self.assertIs(s.spin_orbital, True)
        self.assertEqual(s.layout, "npz")
        self.assertEqual(s.n_channels, 5)
        self.assertEqual(s.norb, 1)
        self.assertEqual(s.nd, 2)
        self.assertEqual(s.nmat, 16)
        self.assertEqual(s.beta, 4.0)
        self.assertEqual(s.block_layout, "sz_packed")
        self.assertIs(s.scf_converged, False)
        self.assertIsNone(s.scf_iterations)
        self.assertEqual(s.provenance.stage, "flex_so_bond")
        self.assertEqual(s.provenance.kind, "bond")
        self.assertTrue(any(k.startswith("chi_w@") for k in s.member_shapes))
        assert_deep_frozen(s)

    def test_bond_block_layout_matches_chi(self):
        toml = fixture("flex_so_bond_chi")
        s = read_bond_archive_summary(toml)
        with np.load(output(toml, "chiq.npz")) as data:
            self.assertEqual(s.block_layout, str(data["block_layout"]))
        toml = copy_fixture("flex_so_bond_chi")
        rewrite_npz(output(toml, "chiq.npz"), block_layout=np.str_("dense"))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_bond_archive_summary(toml)
        self.assertIn("block_layout", str(cm.exception))
        self.assertIn("chiq.npz", str(cm.exception))

    def test_bond_schema_rows(self):
        toml = copy_fixture("flex_bond")
        path = output(toml, "longitudinal_bond.npz")
        rewrite_npz(path, bond_archive_schema=np.int64(2))
        with self.assertRaises(UnsupportedLayoutError) as cm:
            read_bond_archive_summary(toml)
        self.assertIn("legacy=True", str(cm.exception))
        s = read_bond_archive_summary(toml, legacy=True)
        self.assertEqual(s.schema, 2)
        self.assertEqual([n["marker"] for n in s.meta["legacy_notes"]],
                         ["bond_archive_schema"])
        for change in ({"bond_archive_schema": np.int64(1)}, {}):
            with self.subTest(change=change):
                toml = copy_fixture("flex_bond")
                path = output(toml, "longitudinal_bond.npz")
                rewrite_npz(path, drop=() if change else ("bond_archive_schema",),
                            **change)
                for legacy in (False, True):
                    with self.assertRaises(UnsupportedLayoutError) as cm:
                        read_bond_archive_summary(toml, legacy=legacy)
                    self.assertNotIn("legacy=True", str(cm.exception))

    def test_bond_schema3_sidecar(self):
        toml = fixture("flex_bond_sidecar").resolve()
        files = (output(toml, "longitudinal_bond_chi_s_w.npy"),
                 output(toml, "longitudinal_bond_chi_c_w.npy"))
        with payloads_not_loaded():
            s = read_bond_archive_summary(toml)
        self.assertEqual(s.layout, "sidecar")
        self.assertEqual(s.sidecar_files, files)
        self.assertEqual(s.member_shapes["chi_s_w"], (16, 16, 28, 28))
        self.assertEqual(s.member_shapes["chi_c_w"], (16, 16, 28, 28))
        self.assertEqual(read_scf_status(toml).status, "converged")

        def copy():
            t = copy_fixture("flex_bond_sidecar").resolve()
            return t, output(t, "longitudinal_bond.npz"), \
                output(t, "longitudinal_bond_chi_s_w.npy")

        t, index, side = copy()
        rewrite_npz(index, chi_s_w_file=np.str_("../x.npy"))
        with self.assertRaisesRegex(UnsupportedLayoutError, "plain file name"):
            read_bond_archive_summary(t)
        t, index, side = copy()
        side.unlink()
        with self.assertRaises(MissingOutputError) as cm:
            read_bond_archive_summary(t)
        self.assertEqual(cm.exception.path, side)
        self.assertIn("next to the archive", cm.exception.hint)
        t, index, side = copy()
        raw = bytearray(side.read_bytes())
        raw[:6] = b"XXXXXX"
        side.write_bytes(bytes(raw))
        with self.assertRaisesRegex(UnsupportedLayoutError, "header"):
            read_bond_archive_summary(t)
        t, index, side = copy()
        side.write_bytes(side.read_bytes()[:-16])
        with self.assertRaisesRegex(UnsupportedLayoutError, "truncated"):
            read_bond_archive_summary(t)
        for bad, pattern in ((np.zeros((16, 16, 28, 28), dtype=np.complex64), "dtype"),
                             (np.zeros((16, 16, 28, 27), dtype=complex), "shape"),
                             (np.zeros((14, 16, 28, 28), dtype=complex), "nmat")):
            with self.subTest(pattern=pattern):
                t, index, side = copy()
                np.save(side, bad)
                with self.assertRaisesRegex(UnsupportedLayoutError, pattern):
                    read_bond_archive_summary(t)

    def test_bond_missing_sidecar_refused(self):
        toml = fixture("flex_so_bond_sidecar")
        s = read_bond_archive_summary(toml)
        self.assertEqual(s.layout, "sidecar")
        self.assertEqual(len(s.sidecar_files), 3)
        for f in s.sidecar_files:
            self.assertTrue(f.is_file())
            self.assertIn(f.name.split(".")[0], s.member_shapes)
        toml = copy_fixture("flex_so_bond_sidecar").resolve()
        victim = output(toml, s.sidecar_files[0].name)
        victim.unlink()
        for read in (read_bond_archive_summary, read_scf_status):
            with self.subTest(read=read.__name__):
                with self.assertRaises(MissingOutputError) as cm:
                    read(toml)
                self.assertEqual(cm.exception.path, victim)
                self.assertIn("next to the archive", cm.exception.hint)
        # the summary meets the missing file in H-wave's own structure check
        # (fingerprint.validate_structure), whose refusal is mapped
        from hwave.results.flex import _summarize_bond
        from hwave.results.run import open_run
        from hwave.solver import fingerprint
        run = open_run(toml)
        calls = []
        check = fingerprint.validate_structure

        def spy(*args, **kwargs):
            calls.append(kwargs.get("sidecar_dir"))
            return check(*args, **kwargs)

        with mock.patch.object(fingerprint, "validate_structure", spy):
            with self.assertRaises(MissingOutputError) as cm:
                _summarize_bond(run, run.path("longitudinal_bond"), legacy=False)
        self.assertEqual(calls, [str(victim.parent)])
        self.assertEqual(cm.exception.path, victim)
        self.assertEqual(cm.exception.meta["check"], "sidecar")

    def test_bond_momentum_mismatch_refused(self):
        for name in ("flex_bond", "flex_so_bond"):
            for member in ("wavevector_index", "wavevector_unit"):
                with self.subTest(name=name, member=member):
                    toml = copy_fixture(name)
                    path = output(toml, "longitudinal_bond.npz")
                    value = load_member(path, member)
                    if member == "wavevector_index":
                        value[[1, 2]] = value[[2, 1]]
                    else:
                        value = value * 1.01
                    rewrite_npz(path, **{member: value})
                    with self.assertRaises(UnsupportedLayoutError) as cm:
                        read_scf_status(toml)
                    text = str(cm.exception)
                    self.assertIn("files from different runs", text)
                    self.assertIn("longitudinal_bond.npz", text)
                    self.assertIn("green.npz", text)
            with self.subTest(name=name, member="duplicated row"):
                toml = copy_fixture(name)
                path = output(toml, "longitudinal_bond.npz")
                value = load_member(path, "wavevector_index")
                value[2] = value[1]
                rewrite_npz(path, wavevector_index=value)
                with self.assertRaisesRegex(UnsupportedLayoutError, "exactly once"):
                    read_bond_archive_summary(toml)

    def test_bond_momentum_convention(self):
        for name in ("flex_bond", "flex_so_bond"):
            for change in ("deleted", "e_minus_ikR", "array"):
                with self.subTest(name=name, change=change):
                    toml = copy_fixture(name)
                    path = output(toml, "longitudinal_bond.npz")
                    if change == "deleted":
                        rewrite_npz(path, drop=("momentum_convention",))
                    elif change == "array":
                        rewrite_npz(path, momentum_convention=np.array(["e_plus_ikR"]))
                    else:
                        rewrite_npz(path, momentum_convention=np.str_(change))
                    for read in (read_bond_archive_summary, read_scf_status):
                        with self.assertRaises(UnsupportedLayoutError) as cm:
                            read(toml)
                        self.assertIn("momentum_convention", str(cm.exception))
                    if change == "deleted":
                        # every bond archive H-wave writes carries the
                        # marker: no assumption is made, also with legacy
                        with self.assertRaises(UnsupportedLayoutError) as cm:
                            read_bond_archive_summary(toml, legacy=True)
                        self.assertIn("not written by H-wave", str(cm.exception))
                        self.assertNotIn("legacy=True", str(cm.exception))
        # also a payload even under q -> -q (here zero) gets no assumption
        toml = copy_fixture("flex_bond")
        path = output(toml, "longitudinal_bond.npz")
        zeros = {m: np.zeros_like(load_member(path, m))
                 for m in ("chi_s_w", "chi_c_w", "S_bond", "C_bond")}
        rewrite_npz(path, drop=("momentum_convention",), **zeros)
        with self.assertRaisesRegex(UnsupportedLayoutError, "not written by H-wave"):
            read_bond_archive_summary(toml, legacy=True)

    def test_bond_temperature_refused(self):
        for name in ("flex_bond", "flex_so_bond"):
            with self.subTest(name=name):
                toml = copy_fixture(name)
                edit_toml(toml, lambda c: c["mode"]["param"].update(
                    T=c["mode"]["param"]["T"] * 1.5))
                with self.assertRaisesRegex(UnsupportedLayoutError, "beta"):
                    read_bond_archive_summary(toml)

    def test_bond_markers_are_the_writers(self):
        from hwave.results.flex import BOND_FREQ_AXIS
        from hwave.solver import so_bond_archive
        from hwave.solver.eliashberg import bond_io
        self.assertEqual(BOND_FREQ_AXIS[3], bond_io._FREQ_AXIS)
        self.assertEqual(BOND_FREQ_AXIS[4], so_bond_archive.FREQ_AXIS)
        toml = copy_fixture("flex_bond")
        rewrite_npz(output(toml, "longitudinal_bond.npz"),
                    freq_axis=np.str_("uniform_boson_centered"))
        with self.assertRaisesRegex(UnsupportedLayoutError, "freq_axis"):
            read_bond_archive_summary(toml)

    def test_bond_not_configured(self):
        with self.assertRaises(MissingOutputError):
            read_bond_archive_summary(fixture("flex_2orb_reduced"))
        with self.assertRaises(MissingOutputError):
            read_bond_archive_summary(fixture("flex_bond_zero_steps"))
        with self.assertRaises(UnsupportedLayoutError):
            read_bond_archive_summary(fixture("rpa_1orb_reduced"))


class TestFrozen(unittest.TestCase):

    def test_frozen(self):
        objs = [read_flex_green(fixture("flex_2orb_reduced")),
                read_flex_sigma(fixture("flex_bond")),
                read_flex_green(fixture("so_flex")),
                read_spin_charge(fixture("flex_2orb_general"))]
        for obj in objs:
            with self.subTest(obj=type(obj).__name__):
                assert_deep_frozen(obj)
                with self.assertRaises(dataclasses.FrozenInstanceError):
                    obj.meta = {}

    def test_exports(self):
        for name in ("FlexGreen", "FlexSigma", "read_flex_green", "read_flex_sigma",
                     "BondArchiveSummary", "read_bond_archive_summary"):
            with self.subTest(name=name):
                self.assertIn(name, results.__all__)
                self.assertTrue(hasattr(results, name))


if __name__ == "__main__":
    unittest.main()
