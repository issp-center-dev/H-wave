"""RPA's ``green_init`` band is UHFk's ``T + Hartree[G] + Fock[G]`` (issue #278).

``RPA._calc_trans_mod`` assembles the one-body band of a ``[file.input]
green_init`` Green function. It used to add the Hartree term only, so the
band differed from the ``trans_mod`` UHFk writes for the same G wherever a
Fock term contributes (CoulombInter, Hund, Ising, Exchange, off-site PairHop).

Oracle (independent of the RPA code under test): UHFk's own Hamiltonian
construction ``UHFk._make_ham`` (Fock on) applied to the same G -- directly
on the k-space Hamiltonian for the plain lattice, and through the files UHFk
writes (``_save_trans_mod`` / ``_save_green``, read back by
``RPA.read_init``) for the sublattice and spin-orbital set-ups. The test
G is a generic Hermitian real-space Green function with off-site content, in
three spin structures: spin-independent, spin-diagonal with unequal spins,
and spin-mixing.

UHFk projects its Hamiltonian onto the block structure it detects from T and
the interaction tables; a UHF solution has a G with that block structure, so
the projection is a no-op there. The generic test G does not, so the oracle
runs ``_make_ham`` with a single block (no projection).

Tests must be run from the repository root.
"""

import json
import os
import tempfile
import unittest

import numpy as np

import hwave.qlmsio.read_input_k as read_input_k
import hwave.solver.rpa as sol_rpa
import hwave.solver.uhfk as sol_uhfk
from hwave.solver import fold, spin_orbital

LOG = {"print_level": 0, "print_step": 1}

# per row kind: (rx, ry, a, b, value) on two orbitals
ROW_KINDS = {
    "onsite_intra": [(0, 0, 0, 0, 0.7), (0, 0, 1, 1, 0.5)],
    "onsite_inter": [(0, 0, 0, 1, 0.3), (0, 0, 1, 0, 0.3)],
    "offsite_intra": [(1, 0, 0, 0, 0.3), (-1, 0, 0, 0, 0.3)],
    "offsite_inter": [(1, 0, 0, 1, 0.3), (-1, 0, 1, 0, 0.3),
                      (0, 1, 1, 1, 0.2), (0, -1, 1, 1, 0.2)],
}
TYPES = ("CoulombIntra", "CoulombInter", "Hund", "Ising", "Exchange",
         "PairLift", "PairHop", "Coulomb")
# (type, row kind) whose Fock term (UHFk flag_fock) is nonzero for a
# spin-independent G (the issue #278 table); used to show that the
# comparison sees the Fock term. Coulomb's on-site intra-orbital rows are its
# CoulombIntra part (no Fock term).
def _fock_carrying(typ, kind):
    if typ == "Coulomb":
        return kind != "onsite_intra"
    return typ in ("CoulombInter", "Hund", "Ising", "Exchange")


# ---------------------------------------------------------------------------
# model files
# ---------------------------------------------------------------------------

def _write_table(path, title, norb, rows):
    """H-wave wannier90-like table; rows (rx, ry, a, b, value), 0-based
    orbitals. Rows on the same (R, a, b) are summed by the reader."""
    rvecs = sorted({(r[0], r[1], 0) for r in rows})
    with open(path, "w") as f:
        f.write("{}\n{}\n{}\n".format(title, norb, len(rvecs)))
        for i in range(0, len(rvecs), 15):
            f.write(" ".join("1" for _ in rvecs[i:i + 15]) + "\n")
        for (rx, ry, a, b, v) in rows:
            v = complex(v)
            f.write("{} {} 0 {} {} {!r} {!r}\n".format(
                rx, ry, a + 1, b + 1, v.real, v.imag))


def _write_geometry(path, norb):
    with open(path, "w") as f:
        f.write("1.0 0.0 0.0\n0.0 1.0 0.0\n0.0 0.0 1.0\n{}\n".format(norb))
        for a in range(norb):
            f.write("0.0 0.0 0.0\n" if a == 0 else "0.5 0.5 0.0\n")


def _transfer_rows(norb):
    rows = []
    for a in range(norb):
        for (rx, ry) in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            rows.append((rx, ry, a, a, -1.0))
    if norb == 2:
        rows += [(0, 0, 0, 1, 0.3 + 0.2j), (0, 0, 1, 0, 0.3 - 0.2j),
                 (1, 0, 0, 1, 0.1 + 0.05j), (-1, 0, 1, 0, 0.1 - 0.05j)]
    return rows


def _so_transfer_rows(norb_phys):
    """Spin-orbital transfer, interleaved index 2*orb + spin, with an
    on-site spin-orbit (spin-mixing) term."""
    rows = []
    for (rx, ry, a, b, v) in _transfer_rows(norb_phys):
        for s in range(2):
            rows.append((rx, ry, 2 * a + s, 2 * b + s, v))
    if norb_phys == 1:
        return rows
    soc = 0.15j
    rows += [(0, 0, 0, 3, soc), (0, 0, 3, 0, np.conj(soc)),
             (0, 0, 1, 2, -soc), (0, 0, 2, 1, np.conj(-soc))]
    return rows


def _model(d, typ_rows, *, so=False, norb=2):
    """Write geometry, transfer and the interaction tables ``typ_rows``
    ({type: rows}) into ``d``; returns the [file.input] dict."""
    _write_geometry(os.path.join(d, "geom.dat"), 2 * norb if so else norb)
    if so:
        _write_table(os.path.join(d, "transfer.dat"), "transfer", 2 * norb,
                     _so_transfer_rows(norb))
    else:
        _write_table(os.path.join(d, "transfer.dat"), "transfer", norb,
                     _transfer_rows(norb))
    inter = {"path_to_input": d, "Geometry": "geom.dat",
             "Transfer": "transfer.dat"}
    for typ, rows in typ_rows.items():
        name = typ.lower() + ".dat"
        _write_table(os.path.join(d, name), typ, norb, rows)
        inter[typ] = name
    return {"path_to_input": d, "interaction": inter}


# ---------------------------------------------------------------------------
# Green functions
# ---------------------------------------------------------------------------

def _green(shape, norb, spin, seed=7):
    """Real-space G (nvol, 2*norb, 2*norb), spin-block order, Hermitian in
    the sense G_ab(r) = conj(G_ba(-r)), with on-site and off-site content.
    ``spin``: "free" (up == down, no mixing), "diag" (unequal spins, no
    mixing) or "mixing" (general)."""
    nx, ny, nz = shape
    nvol, nd = nx * ny * nz, 2 * norb
    rng = np.random.default_rng(seed)
    a = (rng.normal(size=(nvol, nd, nd))
         + 1j * rng.normal(size=(nvol, nd, nd))) * 0.1
    a[0] += 0.4 * np.eye(nd)
    if spin != "mixing":
        a = a.reshape(nvol, 2, norb, 2, norb)
        a[:, 0, :, 1, :] = 0.0
        a[:, 1, :, 0, :] = 0.0
        if spin == "free":
            a[:, 1, :, 1, :] = a[:, 0, :, 0, :]
        a = a.reshape(nvol, nd, nd)
    # r -> -r on the periodic grid
    idx = np.arange(nvol).reshape(nx, ny, nz)
    rev = np.flip(np.roll(idx, -1, axis=(0, 1, 2)), axis=(0, 1, 2)).ravel()
    return 0.5 * (a + np.conj(np.swapaxes(a[rev], -1, -2)))


# ---------------------------------------------------------------------------
# solvers
# ---------------------------------------------------------------------------

def _uhfk(fin, cell, sub=(1, 1, 1), so=False):
    mode = {"mode": "UHFk", "flag_fock": True,
            "param": {"T": 0.1, "CellShape": list(cell), "SubShape": list(sub),
                      "Ncond": 2, "IterationMax": 1}}
    if so:
        mode["enable_spin_orbital"] = True
    u = sol_uhfk.UHFk(read_input_k.QLMSkInput(fin).get_param("ham"), LOG, mode)
    u._make_ham_trans()
    u._make_ham_inter()
    u._detect_blocks()
    u.block_info = [np.arange(u.nd)]      # no block projection (see module doc)
    return u


def _rpa(fin, cell, sub=(1, 1, 1), so=False, orbital_site=None):
    param = {"T": 0.1, "CellShape": list(cell), "SubShape": list(sub),
             "Nmat": 8, "filling": 0.5}
    if orbital_site is not None:
        param["orbital_site"] = list(orbital_site)
    mode = {"mode": "RPA", "calc_scheme": "general", "param": param}
    if so:
        mode["enable_spin_orbital"] = True
    return sol_rpa.RPA(read_input_k.QLMSkInput(fin).get_param("ham"), LOG, mode)


def _max_diff(a, b):
    return float(np.max(np.abs(np.asarray(a) - np.asarray(b))))


CELL = (4, 3, 1)
SUB_CELL = (8, 4, 1)          # folded to (4, 4, 1) by SubShape (2, 1, 1)
TOL = 1e-12


class TestGreenInitBandIsUHFkBand(unittest.TestCase):
    """Plain lattice: RPA's green_init band equals UHFk._make_ham (Fock on)
    of the same G, for every interaction type, row kind, spin structure and
    orbital_site set-up."""

    def test_each_type_row_kind_and_spin_structure(self):
        nvol, nd = CELL[0] * CELL[1], 4
        checked, fock_seen = 0, 0
        for typ in TYPES:
            for kind, rows in ROW_KINDS.items():
                with tempfile.TemporaryDirectory() as d:
                    fin = _model(d, {typ: rows})
                    try:
                        u = _uhfk(fin, CELL)
                    except (ValueError, SystemExit):
                        continue          # declaration refused by the reader
                    for spin in ("free", "diag", "mixing"):
                        G = _green(CELL, 2, spin)
                        u.Green = G.reshape(nvol, 2, 2, 2, 2).copy()
                        u.iflag_fock = True
                        u._make_ham()
                        ref = np.array(u.ham, copy=True)
                        u.iflag_fock = False
                        u._make_ham()
                        hartree_only = np.array(u.ham, copy=True)
                        for site in (None, (0, 1)):
                            r = _rpa(fin, CELL, orbital_site=site)
                            band = r._calc_trans_mod(G.copy())
                            with self.subTest(type=typ, rows=kind, spin=spin,
                                              site=site):
                                self.assertLess(_max_diff(band, ref), TOL)
                                # Hermitian band
                                self.assertLess(_max_diff(
                                    band, np.conj(np.swapaxes(band, -1, -2))), TOL)
                            checked += 1
                        if spin == "free" and _fock_carrying(typ, kind):
                            gap = _max_diff(ref, hartree_only)
                            self.assertGreater(gap, 1e-3, (typ, kind))
                            fock_seen += 1
        self.assertGreater(checked, 150)
        self.assertGreater(fock_seen, 15)

    def test_offsite_pairhop(self):
        """Off-site PairHop: RPA's vertex drops it (issue #157), but UHFk's
        mean field keeps it, and so does the green_init band (before #278
        the band carried no off-site PairHop term at all)."""
        nvol = CELL[0] * CELL[1]
        G = _green(CELL, 2, "free")
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, {"PairHop": ROW_KINDS["offsite_inter"]})
            u = _uhfk(fin, CELL)
            u.Green = G.reshape(nvol, 2, 2, 2, 2).copy()
            u._make_ham()
            r = _rpa(fin, CELL)
            band = r._calc_trans_mod(G.copy())
            bare = r._calc_trans_mod(np.zeros_like(G))
            self.assertLess(_max_diff(band, u.ham), TOL)
            self.assertGreater(_max_diff(band, bare), 1e-3)

    def test_all_types_together(self):
        nvol = CELL[0] * CELL[1]
        typ_rows = {t: ROW_KINDS["offsite_inter"] + ROW_KINDS["onsite_inter"]
                    for t in ("CoulombInter", "Hund", "Ising", "Exchange",
                              "PairLift", "PairHop")}
        typ_rows["CoulombIntra"] = ROW_KINDS["onsite_intra"]
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, typ_rows)
            u = _uhfk(fin, CELL)
            r = _rpa(fin, CELL)
            for spin in ("free", "diag", "mixing"):
                G = _green(CELL, 2, spin, seed=11)
                u.Green = G.reshape(nvol, 2, 2, 2, 2).copy()
                u._make_ham()
                with self.subTest(spin=spin):
                    self.assertLess(_max_diff(r._calc_trans_mod(G.copy()),
                                              u.ham), TOL)

    def test_inputs_not_modified(self):
        for so in (False, True):
            with self.subTest(spin_orbital=so):
                self._inputs_not_modified(so)

    def _inputs_not_modified(self, so):
        # the spin-orbital branch used to add the mean field into a view of
        # ham_trans_r, so a second call saw it twice
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, {"CoulombInter": ROW_KINDS["offsite_inter"]}, so=so)
            r = _rpa(fin, CELL, so=so)
            G = _green(CELL, 2, "free")
            g_before = G.copy()
            t_before = np.array(r.ham_info.ham_trans_r, copy=True)
            a = r._calc_trans_mod(G)
            b = r._calc_trans_mod(G)
            np.testing.assert_array_equal(G, g_before)
            np.testing.assert_array_equal(r.ham_info.ham_trans_r, t_before)
            np.testing.assert_array_equal(a, b)


def _write_uhfk_files(u, d):
    u._make_ham()
    u._save_trans_mod(os.path.join(d, "tm.npz"))
    u._save_green(os.path.join(d, "g.npz"))
    return {"path_to_input": d, "trans_mod": "tm.npz", "green_init": "g.npz"}


ALL_TYPES = {
    "CoulombIntra": ROW_KINDS["onsite_intra"],
    "CoulombInter": ROW_KINDS["offsite_inter"] + ROW_KINDS["onsite_inter"],
    "Hund": ROW_KINDS["offsite_inter"] + ROW_KINDS["onsite_inter"],
    "Ising": ROW_KINDS["offsite_intra"] + ROW_KINDS["onsite_inter"],
    "Exchange": ROW_KINDS["offsite_inter"] + ROW_KINDS["onsite_inter"],
    "PairLift": ROW_KINDS["onsite_inter"],
    "PairHop": ROW_KINDS["offsite_inter"] + ROW_KINDS["onsite_inter"],
}


class TestGreenInitEqualsTransModThroughFiles(unittest.TestCase):
    """The files UHFk writes for one G -- trans_mod and green -- read back
    by RPA define the same band (sublattice fold and spin-orbital remap
    included)."""

    def _check(self, cell, sub, so, typ_rows):
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, typ_rows, so=so)
            u = _uhfk(fin, cell, sub, so=so)
            r = _rpa(fin, cell, sub, so=so)
            norb_orig = 2
            for spin in ("free", "diag", "mixing"):
                G0 = _green(cell, norb_orig, spin, seed=3)   # original lattice
                cellvol = cell[0] * cell[1] * cell[2]
                if so:
                    Gi = spin_orbital.spinblock_to_interleaved(G0, norb_orig)
                    Gu = Gi.reshape(cellvol, 1, 2 * norb_orig, 1, 2 * norb_orig)
                else:
                    Gu = G0.reshape(cellvol, 2, norb_orig, 2, norb_orig)
                if u.has_sublattice:
                    Gu = u._reshape_green(Gu)
                u.Green = np.ascontiguousarray(Gu)
                info = r.read_init(_write_uhfk_files(u, d))
                band = r._calc_trans_mod(info["green_init"])
                with self.subTest(spin=spin):
                    self.assertLess(_max_diff(band, info["trans_mod"]), TOL)

    def test_sublattice(self):
        self._check(SUB_CELL, (2, 1, 1), False, ALL_TYPES)

    def test_sublattice_each_type(self):
        for typ, rows in ALL_TYPES.items():
            with self.subTest(type=typ):
                self._check(SUB_CELL, (2, 1, 1), False, {typ: rows})

    def test_spin_orbital(self):
        self._check(CELL, (1, 1, 1), True, ALL_TYPES)

    def test_spin_orbital_each_type(self):
        for typ, rows in ALL_TYPES.items():
            with self.subTest(type=typ):
                self._check(CELL, (1, 1, 1), True, {typ: rows})

    def test_spin_orbital_sublattice(self):
        self._check(SUB_CELL, (2, 1, 1), True, ALL_TYPES)


class TestSublatticeMeanField(unittest.TestCase):
    """Issue #294: compare both files to the *internal* UHFk band.

    Comparing the two files only to each other misses a shared loss of
    information when both are read through the primitive unit cell.
    """

    def test_converged_hubbard_states(self):
        # Half-filled square lattice, |t| = 1, U = 8. Seed a Néel state
        # and a stripe state in UHFk's two respective spin layouts.
        for so, cell, sub, up in (
                (False, (6, 6, 1), (2, 2, 1), [0.9, 0.1, 0.1, 0.9]),
                (True, (6, 3, 1), (2, 1, 1), [0.9, 0.1])):
            with self.subTest(so=so), tempfile.TemporaryDirectory() as d:
                fin = _model(d, {"CoulombIntra": [(0, 0, 0, 0, 8.0)]}, so=so, norb=1)
                mode = {"mode": "UHFk", "flag_fock": True, "enable_spin_orbital": so,
                        "param": {"CellShape": list(cell), "SubShape": list(sub),
                                  "Ncond": int(np.prod(cell)), "T": 0.1, "Mix": 0.6,
                                  "EPS": 12, "IterationMax": 100}}
                u = sol_uhfk.UHFk(read_input_k.QLMSkInput(fin).get_param("ham"), LOG, mode)
                seed = u._initial_green_zero()
                occ = np.stack([up, 1 - np.array(up)], axis=1 if so else 0)
                seed[0] = np.diag(occ.ravel()).reshape(seed.shape[1:])
                path = os.path.join(d, "seed.npz")
                np.savez(path, green_sublattice=seed, momentum_convention="e_plus_ikR")
                with np.load(path) as initial:
                    u.solve({"initial": initial}, d)
                self.assertTrue(u.scf_converged)
                # The ordered solution is not representable by a single site.
                self.assertGreater(_max_diff(u.Green, u._reshape_green(
                    u._deflate_green(u.Green))), 0.5)

                u._save_trans_mod(os.path.join(d, "tm.npz"))
                u._save_green(os.path.join(d, "g.npz"))
                r = _rpa(fin, cell, sub, so=so)
                info = r.read_init({"path_to_input": d, "trans_mod": "tm.npz",
                                    "green_init": "g.npz"})
                expected = u.ham
                if so:
                    # [site0 up/down, site1 up/down] -> [up sites, down sites]
                    idx = [0, 2, 1, 3]
                    expected = expected[:, idx, :][:, :, idx]
                for band in (info["trans_mod"], r._calc_trans_mod(info["green_init"])):
                    # UHFk stores H before the last Green update.
                    np.testing.assert_allclose(band, expected, rtol=0, atol=1e-8)
                    np.testing.assert_allclose(band, band.conj().swapaxes(1, 2),
                                               rtol=0, atol=TOL)

    def test_legacy_spin_orbital_full_members(self):
        # Complex spin mixing in a two-orbital cell. Keep the old
        # green_convention, but strip the new lattice metadata.
        with tempfile.TemporaryDirectory() as d:
            sub = (2, 1, 1)
            fin = _model(d, ALL_TYPES, so=True)
            u = _uhfk(fin, SUB_CELL, sub, so=True)
            r = _rpa(fin, SUB_CELL, sub, so=True)
            G = _green(u.shape, r.norb, "mixing")
            u.Green = spin_orbital.spinblock_to_interleaved(G, r.norb).reshape(
                u.nvol, 1, u.nd, 1, u.nd)
            files = _write_uhfk_files(u, d)
            for key in ("green_init", "trans_mod"):
                path = os.path.join(d, files[key])
                with np.load(path) as data:
                    old = {k: data[k] for k in data.files if not k.startswith("uhfk_")}
                np.savez(path, **old)
            with self.assertLogs(sol_rpa.logger, level="WARNING") as msgs:
                info = r.read_init(files)
            self.assertIn("no UHFk lattice metadata", " ".join(msgs.output))
            np.testing.assert_array_equal(info["green_init"], G)
            expected = spin_orbital.interleaved_to_spinblock(u.ham, r.norb)
            self.assertLess(_max_diff(info["trans_mod"], expected), TOL)
            self.assertLess(_max_diff(r._calc_trans_mod(G), expected), TOL)

            # The primitive array identifies the source SubShape, so another
            # cell cannot silently drop the order.
            for target in ((1, 1, 1), (1, 2, 1), (2, 2, 1)):
                other = _rpa(fin, SUB_CELL, target, so=True)
                for key in ("green_init", "trans_mod"):
                    with self.subTest(target=target, key=key), \
                            self.assertRaisesRegex(ValueError, "SubShape"):
                        other.read_init({"path_to_input": d, key: files[key]})

    def test_changing_subshape_requires_translation_symmetry(self):
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, ALL_TYPES)
            u = _uhfk(fin, SUB_CELL, (2, 1, 1))
            # The same volume with a different orientation, and a primitive cell.
            for target in ((1, 2, 1), (1, 1, 1)):
                r = _rpa(fin, SUB_CELL, target)
                with self.subTest(target=target):
                    u.Green = _green(u.shape, u.norb, "mixing").reshape(
                        u.nvol, 2, u.norb, 2, u.norb)
                    files = _write_uhfk_files(u, d)
                    for key in ("green_init", "trans_mod"):
                        with self.assertRaisesRegex(ValueError, "SubShape"):
                            r.read_init({"path_to_input": d, key: files[key]})
                    # A state folded from the original lattice can be refolded.
                    G = _green(SUB_CELL, 2, "mixing")
                    u.Green = u._reshape_green(G.reshape(-1, 2, 2, 2, 2))
                    info = r.read_init(_write_uhfk_files(u, d))
                    ref = r._reshape_green(G) if r.lattice.has_sublattice else G
                    np.testing.assert_array_equal(info["green_init"], ref.reshape(
                        r.lattice.nvol, r.nd, r.nd))
                    self.assertLess(_max_diff(info["trans_mod"],
                                              r._calc_trans_mod(info["green_init"])), TOL)

    def test_changing_subshape_checks_the_staggered_part(self):
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, {}, norb=1)
            u = _uhfk(fin, SUB_CELL, (2, 1, 1))
            r = _rpa(fin, SUB_CELL)
            path = os.path.join(d, "tm.npz")

            def save(shift, stagger):
                u.ham = np.array(bare)
                u.ham += shift * np.eye(u.nd)
                u.ham[:, 1, 1] += stagger
                u._save_trans_mod(path)

            u.Green = np.zeros((u.nvol, 2, u.norb, 2, u.norb), dtype=complex)
            u._make_ham()
            bare = np.array(u.ham)
            # A large common energy shift must not hide a staggered field.
            for shift in (0.0, 1e6):
                save(shift, 0.05)
                with self.assertRaisesRegex(ValueError, "SubShape"):
                    r._read_trans_mod(path)
                # The residual asymmetry of a converged symmetric state.
                save(shift, 1e-5)
                with self.assertLogs(sol_rpa.logger, level="WARNING") as msgs:
                    r._read_trans_mod(path)
                self.assertIn("refolding", " ".join(msgs.output))
            for bad in (np.nan, np.inf):
                save(0.0, bad)
                with self.assertRaisesRegex(ValueError, "non-finite"):
                    r._read_trans_mod(path)
            # A field below the rounding error of a huge shift.
            save(1e15, 0.5)
            with self.assertRaisesRegex(ValueError, "SubShape"):
                r._read_trans_mod(path)
            # A band of zero width: the scale itself is round-off.
            hopping, bare = bare, np.zeros_like(bare)
            save(1.0, 1e-15)
            r._read_trans_mod(path)
            save(1.0, 1e-9)
            with self.assertRaisesRegex(ValueError, "SubShape"):
                r._read_trans_mod(path)
            bare = hopping
            # Round-off is not a warning.
            save(0.0, 1e-16)
            with self.assertLogs(sol_rpa.logger, level="INFO") as msgs:
                r._read_trans_mod(path)
            self.assertFalse([m for m in msgs.output if m.startswith("WARNING")])

    def test_converged_paramagnet_on_the_primitive_cell(self):
        # A decaying staggered start leaves a site asymmetry of about the
        # SCF tolerance; the primitive cell must still read the state.
        cell, sub = (6, 6, 1), (2, 2, 1)
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, {"CoulombIntra": [(0, 0, 0, 0, 1.0)]}, norb=1)
            mode = {"mode": "UHFk", "flag_fock": True, "enable_spin_orbital": False,
                    "param": {"CellShape": list(cell), "SubShape": list(sub),
                              "Ncond": int(np.prod(cell)), "T": 0.5, "Mix": 0.5,
                              "EPS": 6, "IterationMax": 1000}}
            u = sol_uhfk.UHFk(read_input_k.QLMSkInput(fin).get_param("ham"), LOG, mode)
            seed = u._initial_green_zero()
            up = np.array([0.52, 0.48, 0.48, 0.52])
            seed[0] = np.diag(np.concatenate([up, 1 - up])).reshape(seed.shape[1:])
            path = os.path.join(d, "seed.npz")
            np.savez(path, green_sublattice=seed, momentum_convention="e_plus_ikR")
            with np.load(path) as initial:
                u.solve({"initial": initial}, d)
            self.assertTrue(u.scf_converged)
            spread = _max_diff(u.Green, u._reshape_green(u._deflate_green(u.Green)))
            self.assertGreater(spread, 1e-12)
            files = _write_uhfk_files(u, d)
            r = _rpa(fin, cell)
            with self.assertLogs(sol_rpa.logger, level="WARNING"):
                info = r.read_init(files)
            self.assertLess(_max_diff(info["trans_mod"],
                                      r._calc_trans_mod(info["green_init"])), 1e-2)

    def test_changing_subshape_spin_orbital(self):
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, ALL_TYPES, so=True)
            u = _uhfk(fin, SUB_CELL, (2, 1, 1), so=True)
            r = _rpa(fin, SUB_CELL, so=True)
            G = _green(SUB_CELL, 2, "mixing")
            folded = u._reshape_green(spin_orbital.spinblock_to_interleaved(G, 2).reshape(
                -1, 1, 4, 1, 4))
            u.Green = folded
            info = r.read_init(_write_uhfk_files(u, d))
            np.testing.assert_array_equal(info["green_init"], G)
            self.assertLess(_max_diff(info["trans_mod"], r._calc_trans_mod(G)), TOL)
            u.Green = np.array(folded)
            u.Green[0, 0, -1, 0, -1] += 0.1
            files = _write_uhfk_files(u, d)
            for key in ("green_init", "trans_mod"):
                with self.subTest(key=key), self.assertRaisesRegex(ValueError, "SubShape"):
                    r.read_init({"path_to_input": d, key: files[key]})

    def test_order_refusal_advice_for_a_solver_without_sublattice(self):
        # The Hartree-Fock FLEX rejects a SubShape, so do not recommend one.
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, ALL_TYPES)
            u = _uhfk(fin, SUB_CELL, (2, 1, 1))
            u.Green = _green(u.shape, 4, "mixing").reshape(-1, 2, 4, 2, 4)
            path = os.path.join(d, _write_uhfk_files(u, d)["trans_mod"])
            r = _rpa(fin, SUB_CELL)
            for name in (None, "flex_hartree_fock", "longitudinal_bond_channels"):
                if name:
                    setattr(r, name, True)
                with self.subTest(name=name), self.assertRaisesRegex(
                        ValueError, "This FLEX has no sublattice" if name else
                        r"set \[mode.param\] SubShape = \[2, 1, 1\]"):
                    r._read_trans_mod(path)
                if name:
                    delattr(r, name)

    def test_legacy_members_of_another_volume(self):
        # Without lattice metadata, the source SubShape is identified from the
        # arrays, and a symmetric state is refolded onto the current one.
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, ALL_TYPES)
            u = _uhfk(fin, SUB_CELL, (2, 1, 1))
            G = _green(SUB_CELL, 2, "mixing")
            u.Green = u._reshape_green(G.reshape(-1, 2, 2, 2, 2))
            files = _write_uhfk_files(u, d)
            for key in ("green_init", "trans_mod"):
                path = os.path.join(d, files[key])
                with np.load(path) as data:
                    old = {k: data[k] for k in data.files if not k.startswith("uhfk_")}
                np.savez(path, **old)
            r = _rpa(fin, SUB_CELL, (2, 2, 1))
            with self.assertLogs(sol_rpa.logger, level="WARNING") as msgs:
                info = r.read_init(files)
            self.assertIn("SubShape = [2, 1, 1]", " ".join(msgs.output))
            np.testing.assert_array_equal(info["green_init"], r._reshape_green(G).reshape(
                r.lattice.nvol, r.nd, r.nd))
            self.assertLess(_max_diff(info["trans_mod"],
                                      r._calc_trans_mod(info["green_init"])), TOL)

    def test_legacy_members_of_another_orientation(self):
        # (2, 1, 1) and (1, 2, 1) give the same array shapes. The primitive
        # array shows which one wrote a file without lattice metadata.
        for so in (False, True):
            with self.subTest(so=so), tempfile.TemporaryDirectory() as d:
                fin = _model(d, ALL_TYPES, so=so)
                u = _uhfk(fin, SUB_CELL, (2, 1, 1), so=so)
                G = _green(SUB_CELL, 2, "mixing")
                raw = spin_orbital.spinblock_to_interleaved(G, 2) if so else G
                ns = 1 if so else 2
                u.Green = u._reshape_green(raw.reshape(-1, ns, 4 // ns, ns, 4 // ns))
                files = _write_uhfk_files(u, d)
                for key in ("green_init", "trans_mod"):
                    path = os.path.join(d, files[key])
                    with np.load(path) as data:
                        old = {k: data[k] for k in data.files if not k.startswith("uhfk_")}
                    np.savez(path, **old)
                r = _rpa(fin, SUB_CELL, (1, 2, 1), so=so)
                with self.assertLogs(sol_rpa.logger, level="WARNING") as msgs:
                    info = r.read_init(files)
                self.assertIn("SubShape = [2, 1, 1]", " ".join(msgs.output))
                np.testing.assert_array_equal(info["green_init"], r._reshape_green(G).reshape(
                    r.lattice.nvol, r.nd, r.nd))
                self.assertLess(_max_diff(info["trans_mod"],
                                          r._calc_trans_mod(info["green_init"])), TOL)

    def test_legacy_members_of_an_ambiguous_orientation(self):
        # A potential on the second in-cell site alone is absent from the
        # primitive array, which then fits both orientations.
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, {}, norb=1)
            u = _uhfk(fin, SUB_CELL, (2, 1, 1))
            path = os.path.join(d, "tm.npz")
            u.Green = np.zeros((u.nvol, 2, u.norb, 2, u.norb), dtype=complex)
            u._make_ham()
            u.ham[...] = 0.0

            def save(second):
                for s in range(2):
                    u.ham[:, 2 * s + 1, 2 * s + 1] = second
                u._save_trans_mod(path)
                with np.load(path) as data:
                    marked = dict(data)
                np.savez(path, **{k: v for k, v in marked.items()
                                  if not k.startswith("uhfk_")})
                return marked

            marked = save(0.5)
            for sub in ((1, 2, 1), (2, 1, 1)):
                with self.subTest(sub=sub), self.assertRaisesRegex(
                        ValueError, "more than one SubShape"):
                    _rpa(fin, SUB_CELL, sub)._read_trans_mod(path)
            # The metadata settles it.
            np.savez(path, **marked)
            band = _rpa(fin, SUB_CELL, (2, 1, 1))._read_trans_mod(path)
            np.testing.assert_allclose(band, np.broadcast_to(
                np.diag([0, 0.5, 0, 0.5]), band.shape), rtol=0, atol=TOL)
            # A symmetric state is the same matrix in both orientations.
            for s in range(2):
                u.ham[:, 2 * s, 2 * s] = 0.5
            save(0.5)
            for sub in ((1, 2, 1), (2, 1, 1)):
                with self.subTest(sub=sub), \
                        self.assertLogs(sol_rpa.logger, level="WARNING"):
                    band = _rpa(fin, SUB_CELL, sub)._read_trans_mod(path)
                np.testing.assert_allclose(band, np.broadcast_to(
                    0.5 * np.eye(4), band.shape), rtol=0, atol=TOL)

    def test_reject_non_finite_members(self):
        # Each member that is read or compared, with and without metadata.
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, ALL_TYPES)
            u = _uhfk(fin, SUB_CELL, (2, 1, 1))
            G = _green(SUB_CELL, 2, "mixing")
            u.Green = u._reshape_green(G.reshape(-1, 2, 2, 2, 2))
            files = _write_uhfk_files(u, d)
            for key, name in (("green_init", "green"), ("trans_mod", "trans_mod")):
                path = os.path.join(d, files[key])
                with np.load(path) as data:
                    good = dict(data)
                for member, target, meta in (
                        (name + "_sublattice", (2, 1, 1), True),
                        (name + "_sublattice", (2, 1, 1), False),
                        (name, (2, 1, 1), False),
                        (name + "_sublattice", (1, 1, 1), True),
                        (name, (1, 1, 1), True),
                        (name, (1, 1, 1), False)):
                    for bad in (np.nan, np.inf):
                        old = {k: np.array(v) for k, v in good.items()
                               if meta or not k.startswith("uhfk_")}
                        old[member].flat[-1] = bad
                        np.savez(path, **old)
                        r = _rpa(fin, SUB_CELL, target)
                        with self.subTest(member=member, target=target, meta=meta, bad=bad), \
                                self.assertRaisesRegex(ValueError, "non-finite"):
                            r._read_uhfk_matrix(path, name)
                np.savez(path, **good)

    def test_legacy_members_of_the_other_spin_mode(self):
        with tempfile.TemporaryDirectory() as d_so, tempfile.TemporaryDirectory() as d_no:
            fins = {True: _model(d_so, {}, so=True), False: _model(d_no, {})}
            for so, d in ((True, d_so), (False, d_no)):
                u = _uhfk(fins[so], SUB_CELL, (2, 1, 1), so=so)
                ns = 1 if so else 2
                G = _green(u.shape, 4, "mixing")
                if so:
                    G = spin_orbital.spinblock_to_interleaved(G, 4)
                u.Green = G.reshape(u.nvol, ns, u.nd // ns, ns, u.nd // ns)
                files = _write_uhfk_files(u, d)
                for key in ("green_init", "trans_mod"):
                    path = os.path.join(d, files[key])
                    with np.load(path) as data:
                        old = {k: data[k] for k in data.files if not k.startswith("uhfk_")}
                    np.savez(path, **old)
                    for target in ((2, 1, 1), (1, 1, 1), (2, 2, 1)):
                        r = _rpa(fins[not so], SUB_CELL, target, so=not so)
                        with self.subTest(so=so, key=key, target=target), \
                                self.assertRaisesRegex(ValueError, "spin-orbital mode"):
                            r.read_init({"path_to_input": d, key: files[key]})

    def test_legacy_band_that_fits_both_spin_modes(self):
        # Decoupled in-cell sites: the arrays do not show the index order.
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, {})
            path = os.path.join(d, "tm.npz")
            r = _rpa(fin, SUB_CELL, (2, 1, 1))
            for levels, accepted in (([0.5, 0.5], True), ([0.0, 0.5], False)):
                full = np.zeros((r.lattice.nvol, 8, 8), dtype=complex)
                full[0] = np.diag(np.tile(levels, 4))
                primitive = np.zeros((r.lattice.cellvol, 4, 4), dtype=complex)
                primitive[0] = np.diag(np.tile(levels, 2))
                np.savez(path, trans_mod=primitive, trans_mod_sublattice=full,
                         momentum_convention="e_plus_ikR")
                with self.subTest(levels=levels):
                    if accepted:
                        np.testing.assert_allclose(
                            r._read_trans_mod(path),
                            np.broadcast_to(full[0], full.shape), rtol=0, atol=TOL)
                    else:
                        with self.assertRaisesRegex(ValueError, "also fits"):
                            r._read_trans_mod(path)

    def test_legacy_full_member_alone(self):
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, ALL_TYPES)
            u = _uhfk(fin, SUB_CELL, (2, 1, 1))
            G = _green(SUB_CELL, 2, "mixing")
            u.Green = u._reshape_green(G.reshape(-1, 2, 2, 2, 2))
            files = _write_uhfk_files(u, d)
            for key, name in (("green_init", "green"), ("trans_mod", "trans_mod")):
                path = os.path.join(d, files[key])
                with np.load(path) as data:
                    good = {k: data[k] for k in data.files if not k.startswith("uhfk_")}
                r = _rpa(fin, SUB_CELL, (2, 1, 1))
                np.savez(path, **{k: v for k, v in good.items() if k != name})
                with self.subTest(key=key), self.assertRaisesRegex(ValueError, "neither"):
                    r._read_uhfk_matrix(path, name)
                for bad in (good[name][:-1], good[name].ravel(),
                            good[name].reshape(1, -1, *good[name].shape[-1:])):
                    np.savez(path, **{**good, name: bad})
                    with self.subTest(key=key, shape=bad.shape), self.assertRaisesRegex(
                            ValueError, "does not match expected"):
                        r._read_uhfk_matrix(path, name)

    def test_legacy_green_of_a_hamiltonian_unfold(self):
        # Before #35, UHFk wrote "green" unfolded as a Hamiltonian, without
        # the marker. The full member is still good for the same SubShape.
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, ALL_TYPES)
            u = _uhfk(fin, SUB_CELL, (2, 1, 1))
            G = _green(u.shape, 4, "mixing").reshape(-1, 2, 4, 2, 4)
            u.Green = G
            path = os.path.join(d, _write_uhfk_files(u, d)["green_init"])
            with np.load(path) as data:
                good = dict(data)
            old = dict(green=fold.unfold_layout(
                           G, cellshape=SUB_CELL, subshape=(2, 1, 1), norb_orig=2, ns=2,
                           hamiltonian=True),
                       green_sublattice=good["green_sublattice"],
                       momentum_convention=good["momentum_convention"])
            np.savez(path, **old)
            got = _rpa(fin, SUB_CELL, (2, 1, 1))._read_uhfk_matrix(path, "green")
            np.testing.assert_array_equal(got, G.reshape(got.shape))
            for target in ((1, 2, 1), (1, 1, 1)):
                with self.subTest(target=target), self.assertRaises(SystemExit):
                    _rpa(fin, SUB_CELL, target)._read_uhfk_matrix(path, "green")
            # The marker excludes this layout.
            np.savez(path, green_convention="green_slot_first", **old)
            with self.assertRaisesRegex(ValueError, "does not fit"):
                _rpa(fin, SUB_CELL, (2, 1, 1))._read_uhfk_matrix(path, "green")

    def test_legacy_green_with_spin_axes_shows_the_spin_mode(self):
        # Decoupled sites fit both index orders, but either 5D member tells.
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, {})
            r = _rpa(fin, SUB_CELL, (2, 1, 1))
            path = os.path.join(d, "green.npz")
            full = np.zeros((r.lattice.nvol, 8, 8), dtype=complex)
            full[0] = np.diag(np.tile([0.2, 0.7], 4))
            primitive = np.zeros((r.lattice.cellvol, 4, 4), dtype=complex)
            primitive[0] = np.diag(np.tile([0.2, 0.7], 2))
            full5 = full.reshape(-1, 2, 4, 2, 4)
            primitive5 = primitive.reshape(-1, 2, 2, 2, 2)
            for f, p, accepted in ((full5, primitive5, True), (full, primitive5, True),
                                   (full5, primitive, True), (full, primitive, False)):
                np.savez(path, green=p, green_sublattice=f, momentum_convention="e_plus_ikR",
                         green_convention="green_slot_first")
                with self.subTest(full=f.ndim, primitive=p.ndim):
                    if accepted:
                        np.testing.assert_array_equal(r._read_uhfk_matrix(path, "green"), full)
                    else:
                        with self.assertRaisesRegex(ValueError, "also fits"):
                            r._read_uhfk_matrix(path, "green")

    def test_legacy_converged_symmetric_state_that_fits_two_subshapes(self):
        # Residual asymmetry of the SCF, invisible in the primitive array.
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, {}, norb=1)
            u = _uhfk(fin, SUB_CELL, (2, 1, 1))
            path = os.path.join(d, "tm.npz")
            u.Green = np.zeros((u.nvol, 2, u.norb, 2, u.norb), dtype=complex)
            u._make_ham()
            for second, accepted in ((1.0 + 1e-9, True), (1.0001, True), (1.1, False)):
                u.ham[...] = np.diag([1.0, second, 1.0, second])
                u.ham[:, 0, 0] += 0.3
                u.ham[:, 1, 1] += 0.3
                u._save_trans_mod(path)
                with np.load(path) as data:
                    old = {k: data[k] for k in data.files if not k.startswith("uhfk_")}
                np.savez(path, **old)
                for sub in ((1, 2, 1), (2, 1, 1), (1, 1, 1)):
                    r = _rpa(fin, SUB_CELL, sub)
                    with self.subTest(second=second, sub=sub):
                        if accepted:
                            # The asymmetry has no known direction: drop it.
                            with self.assertLogs(sol_rpa.logger, level="WARNING") as msgs:
                                band = r._read_trans_mod(path)
                            text = " ".join(msgs.output)
                            self.assertIn("SubShape = [1, 2, 1], [2, 1, 1]", text)
                            self.assertIn("small asymmetry is dropped", text)
                            # Neither candidate is advised as the SubShape.
                            self.assertIn("SubShape of the UHFk run is not known", text)
                            self.assertNotIn("set [mode.param] SubShape", text)
                            nd = r.nd // 2
                            np.testing.assert_allclose(band, np.broadcast_to(
                                np.diag([1.3] * nd + [1.0] * nd), band.shape),
                                rtol=0, atol=TOL)
                        else:
                            with self.assertRaisesRegex(ValueError, "more than one SubShape"):
                                r._read_trans_mod(path)

    def test_primitive_green_needs_the_fold_marker(self):
        # Older files put the within-cell offset on the other orbital.
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, ALL_TYPES)
            u = _uhfk(fin, SUB_CELL, (2, 1, 1))
            u.Green = u._reshape_green(_green(SUB_CELL, 2, "mixing").reshape(-1, 2, 2, 2, 2))
            path = os.path.join(d, _write_uhfk_files(u, d)["green_init"])
            with np.load(path) as data:
                old = {k: data[k] for k in ("green", "green_sublattice", "momentum_convention")}
            np.savez(path, **old)
            with self.assertRaises(SystemExit):
                _rpa(fin, SUB_CELL)._read_green(path)
            # UHFk without a SubShape writes no marker: name the SubShape
            np.savez(path, **{k: v for k, v in old.items() if k != "green_sublattice"})
            with self.assertLogs(sol_rpa.logger, "ERROR") as log, \
                    self.assertRaises(SystemExit):
                _rpa(fin, SUB_CELL, (2, 1, 1))._read_green(path)
            self.assertIn("SubShape = [2, 1, 1]", log.output[0])

    def test_reject_incompatible_full_member(self):
        with tempfile.TemporaryDirectory() as d:
            sub = (2, 1, 1)
            fin = _model(d, ALL_TYPES)
            u = _uhfk(fin, SUB_CELL, sub)
            r = _rpa(fin, SUB_CELL, sub)
            u.Green = _green(u.shape, u.norb, "mixing").reshape(u.nvol, 2, u.norb, 2, u.norb)
            _write_uhfk_files(u, d)
            path = os.path.join(d, "g.npz")
            with np.load(path) as data:
                good = dict(data)
            for key, value, error in (
                    ("uhfk_cellshape", (4, 8, 1), "CellShape"),
                    ("uhfk_subshape", (3, 1, 1), "SubShape"),
                    ("uhfk_spin_orbital", True, "spin-orbital"),
                    ("green_sublattice", u.Green[:-1], "shape"),
                    ("green_sublattice", u.Green.reshape(u.nvol, 1, 2 * u.norb, 1, 2 * u.norb),
                     "spin axes"),
                    ("momentum_convention", "e_minus_ikR", "momentum_convention")):
                with self.subTest(key=key), self.assertRaisesRegex(ValueError, error):
                    np.savez(path, **{**good, key: value})
                    r._read_green(path)
            for missing in ("green_sublattice", "uhfk_subshape"):
                np.savez(path, **{k: v for k, v in good.items() if k != missing})
                with self.subTest(missing=missing), self.assertRaisesRegex(ValueError, "UHFk"):
                    r._read_green(path)

    def test_primitive_file_records_its_cell(self):
        """green.npz of a run without a SubShape (#523)."""
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, ALL_TYPES)
            u = _uhfk(fin, CELL)
            u.Green = _green(CELL, 2, "free").reshape(-1, 2, 2, 2, 2)
            path = os.path.join(d, _write_uhfk_files(u, d)["green_init"])
            r = _rpa(fin, CELL)
            with np.load(path) as data:
                good = dict(data)
            got = r._read_green(path)
            np.savez(path, **{k: v for k, v in good.items() if not k.startswith("uhfk_")})
            np.testing.assert_array_equal(got, r._read_green(path))
            for key, value, error in (
                    ("uhfk_cellshape", CELL[::-1], "CellShape"),
                    ("uhfk_spin_orbital", True, "spin-orbital")):
                with self.subTest(key=key), self.assertRaisesRegex(ValueError, error):
                    np.savez(path, **{**good, key: value})
                    r._read_green(path)

    def test_seed_lattice(self):
        """The settings recorded by hwave.initial (#522) are used like those
        of UHFk."""
        def as_seed(path, **extra):
            with np.load(path) as data:
                m = dict(data)
            for marker, key in (("uhfk_cellshape", "cellshape"), ("uhfk_subshape", "subshape"),
                                ("uhfk_spin_orbital", "spin_orbital")):
                m[key] = np.array(json.dumps(np.asarray(m.pop(marker)).tolist()))
            np.savez(path, initial_state_schema=np.array("1"), **m, **extra)

        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, ALL_TYPES)
            # No sublattice: 4x3 and 3x4 have arrays of the same shape.
            u = _uhfk(fin, CELL)
            u.Green = _green(CELL, 2, "free").reshape(-1, 2, 2, 2, 2)
            path = os.path.join(d, _write_uhfk_files(u, d)["green_init"])
            want = _rpa(fin, CELL)._read_green(path)
            # A transfer file without its full matrix stays refused.
            with np.load(path) as data:
                m = dict(data)
            tm = os.path.join(d, "marked.npz")
            np.savez(tm, trans_mod=m["green"], **{k: m[k] for k in fold.UHFK_LATTICE_MARKERS})
            with self.assertRaisesRegex(ValueError, "missing UHFk member trans_mod_sublattice"):
                _rpa(fin, CELL)._read_trans_mod(tm)

            as_seed(path)
            np.testing.assert_array_equal(_rpa(fin, CELL)._read_green(path), want)
            with self.assertRaisesRegex(ValueError, "CellShape"):
                _rpa(fin, CELL[::-1])._read_green(path)
            with np.load(path) as data:
                seed = dict(data)
            for word, extra in (
                    ("unexpected member green_sublattice", {"green_sublattice": 2 * seed["green"]}),
                    ("initial_state_schema 999", {"initial_state_schema": np.array("999")}),
                    ("unicode string", {"initial_state_schema": np.array(1)}),
                    ("unicode string", {"cellshape": np.array(CELL)})):
                np.savez(path, **{**seed, **extra})
                with self.subTest(word=word), self.assertRaisesRegex(ValueError, word):
                    _rpa(fin, CELL)._read_green(path)

            # In a SubShape: a seed has the fold marker, the UHFk file has not.
            G = _green(SUB_CELL, 2, "mixing")
            u = _uhfk(fin, SUB_CELL)
            u.Green = G.reshape(-1, 2, 2, 2, 2)
            _write_uhfk_files(u, d)
            r = _rpa(fin, SUB_CELL, (2, 1, 1))
            with self.assertRaises(SystemExit):
                r._read_green(path)
            as_seed(path, green_convention="green_slot_first")
            got = r._read_green(path)
            np.testing.assert_array_equal(got, r._reshape_green(G).reshape(got.shape))

            u = _uhfk(fin, SUB_CELL, (2, 1, 1))
            symmetric = u._reshape_green(_green(SUB_CELL, 2, "mixing").reshape(-1, 2, 2, 2, 2))
            ordered = _green(u.shape, u.norb, "mixing").reshape(symmetric.shape)
            for name, green in (("symmetric", symmetric), ("ordered", ordered)):
                u.Green = green
                _write_uhfk_files(u, d)
                as_seed(path)
                with self.subTest(state=name):
                    # the full matrix, and no search for the SubShape
                    r = _rpa(fin, SUB_CELL, (2, 1, 1))
                    with self.assertNoLogs(sol_rpa.logger, "WARNING"):
                        got = r._read_green(path)
                    np.testing.assert_array_equal(got, green.reshape(got.shape))
                for target in ((1, 2, 1), (1, 1, 1)):
                    r = _rpa(fin, SUB_CELL, target)
                    with self.subTest(state=name, target=target):
                        if name == "symmetric":
                            r._read_green(path)
                        else:
                            with self.assertRaisesRegex(ValueError, "SubShape"):
                                r._read_green(path)


class TestEpsilonKUsesTheBand(unittest.TestCase):
    """The band that reaches RPA's H0(k) (``_calc_epsilon_k``) from
    green_init equals the one from the trans_mod UHFk writes for the same G."""

    def test_green_init_and_trans_mod_give_same_h0(self):
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, ALL_TYPES)
            u = _uhfk(fin, CELL)
            G = _green(CELL, 2, "free", seed=5)
            u.Green = G.reshape(-1, 2, 2, 2, 2).copy()
            files = _write_uhfk_files(u, d)
            r = _rpa(fin, CELL)
            info = r.read_init(files)
            r._calc_epsilon_k({"green_init": info["green_init"]})
            h_gi, mode_gi = np.array(r.H0_k, copy=True), r.spin_mode
            r._calc_epsilon_k({"trans_mod": info["trans_mod"]})
            self.assertEqual(mode_gi, r.spin_mode)
            self.assertLess(_max_diff(h_gi, r.H0_k), TOL)


class TestComplexBondOrientation(unittest.TestCase):
    """Orientation of the Fock term on a complex, R-asymmetric bond: a
    complex transfer t on (R, a, b) = (R, 0, 1) (and its Hermitian partner
    at (-R, 1, 0)) with a CoulombInter (or Hund) row on the same (R, a, b),
    G from a converged UHFk run. The Fock correction of the green_init band
    sits on exactly the entries the transfer occupies -- the same bond, not
    the reversed one -- and equals UHFk's mean field of the same G. A real,
    R-symmetric G could not tell the two orientations apart."""

    CELL = (5, 4, 1)

    def _case(self, t, R, V, typ):
        import hwave.qlms as qlms
        nvol, nd = self.CELL[0] * self.CELL[1], 4
        Rm = (-R[0], -R[1])
        with tempfile.TemporaryDirectory() as d:
            _write_geometry(os.path.join(d, "geom.dat"), 2)
            _write_table(os.path.join(d, "transfer.dat"), "transfer", 2,
                         [(0, 0, 0, 0, 0.1), (0, 0, 1, 1, -0.1),
                          (R[0], R[1], 0, 1, t), (Rm[0], Rm[1], 1, 0, np.conj(t))])
            _write_table(os.path.join(d, "v.dat"), typ, 2,
                         [(R[0], R[1], 0, 1, V), (Rm[0], Rm[1], 1, 0, V)])
            inter = {"path_to_input": d, "Geometry": "geom.dat",
                     "Transfer": "transfer.dat", typ: "v.dat"}
            out = os.path.join(d, "out")
            qlms.run(input_dict={
                "log": {"print_level": 0, "print_step": 1000},
                "mode": {"mode": "UHFk", "flag_fock": True,
                         "param": {"Ncond": 20, "IterationMax": 3000,
                                   "EPS": 12, "Mix": 0.5, "RndSeed": 3,
                                   "T": 0.05, "CellShape": list(self.CELL),
                                   "SubShape": [1, 1, 1]}},
                "file": {"input": {"path_to_input": "", "interaction": inter},
                         "output": {"path_to_output": out, "green": "green"}}})
            fin = {"path_to_input": out, "green_init": "green.npz",
                   "interaction": inter}
            r = _rpa({"path_to_input": d, "interaction": inter}, self.CELL)
            G = r.read_init(fin)["green_init"]
            band = r._calc_trans_mod(G)
            bare = r._calc_trans_mod(np.zeros_like(G))
            u = _uhfk({"path_to_input": d, "interaction": inter}, self.CELL)
            u.Green = G.reshape(nvol, 2, 2, 2, 2).copy()
            u._make_ham()
            self.assertLess(_max_diff(band, u.ham), TOL)

        def to_r(hk):
            return (np.fft.fftn(np.asarray(hk).reshape(*self.CELL, nd, nd),
                                axes=(0, 1, 2)) / nvol).reshape(*self.CELL, nd, nd)
        t_r, f_r = to_r(bare), to_r(band - bare)
        support = lambda x: {tuple(int(i) for i in idx) for idx in
                             zip(*np.nonzero(np.abs(x) > 1e-8))
                             if tuple(idx[:3]) != (0, 0, 0)}
        t_sup, f_sup = support(t_r), support(f_r)
        self.assertTrue(f_sup)
        self.assertLessEqual(f_sup, t_sup)       # same bond entries as t
        # the declared (R, 0, 1) entry, spin up, carries both
        key = (R[0] % self.CELL[0], R[1] % self.CELL[1], 0, 0, 1)
        self.assertIn(key, t_sup)
        self.assertIn(key, f_sup)

    def test_coulombinter_r10(self):
        self._case(0.4 + 0.3j, (1, 0), 0.5, "CoulombInter")

    def test_coulombinter_r11(self):
        self._case(0.2 - 0.45j, (1, 1), 0.7, "CoulombInter")

    def test_hund_r10(self):
        self._case(0.4 + 0.3j, (1, 0), 0.5, "Hund")


class TestRPAOffsitePairHopVertexDrop(unittest.TestCase):
    """RPA's own vertex (not the band): PairHop rows that are off-site --
    declared R != 0, or R = 0 between orbitals of different sites per
    orbital_site -- are reported and dropped from the vertex (issue #157),
    judged on the DECLARED rows."""

    def _vertex(self, rows, site=None):
        import logging
        with tempfile.TemporaryDirectory() as d:
            fin = _model(d, {"PairHop": rows})
            records = []
            handler = logging.Handler()
            handler.emit = records.append
            lg = logging.getLogger("hwave.solver.rpa")
            lg.addHandler(handler)
            try:
                r = _rpa(fin, CELL, orbital_site=site)
            finally:
                lg.removeHandler(handler)
        dropped = any("PairHop declares" in rec.getMessage() for rec in records)
        return dropped, float(np.max(np.abs(r.ham_info.ham_inter_q)))

    def test_locality(self):
        onsite = [(0, 0, 0, 1, 0.3), (0, 0, 1, 0, 0.3)]
        # on-site: kept
        dropped, w = self._vertex(onsite)
        self.assertFalse(dropped)
        self.assertGreater(w, 1e-3)
        # same rows, orbitals on different sites: dropped
        dropped, w = self._vertex(onsite, site=(0, 1))
        self.assertTrue(dropped)
        self.assertEqual(w, 0.0)
        # declared R = (Nx, 0): off-site although it folds onto R = 0
        dropped, w = self._vertex([(CELL[0], 0, 0, 1, 0.3),
                                   (-CELL[0], 0, 1, 0, 0.3)])
        self.assertTrue(dropped)
        self.assertEqual(w, 0.0)


if __name__ == "__main__":
    unittest.main()
