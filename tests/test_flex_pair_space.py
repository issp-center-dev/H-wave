"""General-scheme FLEX on the same-site pair space (#394).

A run whose pair space restricts (two sites, or a folded cell) must give
the same results as the same input with ``flex_pair_space = "full"``: the
self-energy, the Green function, the chemical potential, the occupations
in ``energy.dat`` and the susceptibilities (the restricted run writes the
pair-space block, compared with the same block of the full run; the full
layout on request is tested in test_flex_pair_space_archive.py).
"""
import copy
import logging
import os

import numpy as np
import pytest

import hwave.qlms as qlms

RTOL, ATOL = 1e-10, 1e-12

# --------------------------------------------------------------------------
# fixtures: wannier90-like files


def _w90(path, title, norb, rows):
    rvecs = sorted({r for r, _, _, _ in rows})
    lines = [title, str(norb), str(len(rvecs)), " ".join(["1"] * len(rvecs))]
    for r, a, b, v in rows:
        lines.append("{} {} {} {} {} {:.12f} 0.0".format(*r, a + 1, b + 1, v))
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def _sym(rows):
    """Close a row list under (R, a, b) -> (-R, b, a)."""
    out = {}
    for r, a, b, v in rows:
        out[(r, a, b)] = v
        out[(tuple(-x for x in r), b, a)] = v
    return [(r, a, b, v) for (r, a, b), v in sorted(out.items())]


def _write_two_site(d, offsite=False, u=2.0):
    """Two sites x two orbitals per cell (orbitals 0, 1 on site 0; 2, 3 on
    site 1), Kanamori interactions on each site; ``offsite`` adds density
    interactions between the sites (R = 0 and R != 0)."""
    geom = ("1 0 0\n0 1 0\n0 0 1\n4\n0 0 0\n0 0 0\n0.5 0 0\n0.5 0 0\n")
    with open(os.path.join(d, "geom.dat"), "w") as f:
        f.write(geom)
    z, x, y = (0, 0, 0), (1, 0, 0), (0, 1, 0)
    t = [(z, 0, 1, 0.3), (z, 2, 3, 0.3),
         (z, 0, 2, -1.0), (z, 1, 3, -0.8), (z, 0, 3, 0.2), (z, 1, 2, 0.15),
         (x, 2, 0, -1.0), (x, 3, 1, -0.8), (x, 3, 0, 0.1),
         (y, 0, 0, -0.5), (y, 1, 1, -0.4), (y, 2, 2, -0.5), (y, 3, 3, -0.4),
         (z, 1, 1, 0.2), (z, 3, 3, 0.25)]
    t = [row for row in t if not (row[0] == z and row[1] == row[2])]
    rows = _sym(t) + [(z, 1, 1, 0.2), (z, 3, 3, 0.25)]
    _w90(os.path.join(d, "transfer.dat"), "transfer", 4, rows)
    _w90(os.path.join(d, "coulombintra.dat"), "coulombintra", 4,
         [(z, a, a, u) for a in range(4)])
    inter = [(z, 0, 1, 1.2), (z, 2, 3, 1.1)]
    if offsite:
        inter += [(z, 0, 2, 0.4), (z, 1, 3, 0.3), (x, 2, 0, 0.35), (y, 0, 0, 0.2),
                  (y, 3, 3, 0.25), (x, 3, 1, 0.15)]
    _w90(os.path.join(d, "coulombinter.dat"), "coulombinter", 4, _sym(inter))
    files = {"Geometry": "geom.dat", "Transfer": "transfer.dat",
             "CoulombIntra": "coulombintra.dat", "CoulombInter": "coulombinter.dat"}
    for key, val in (("Hund", 0.3), ("Exchange", 0.2), ("PairHop", 0.1)):
        name = key.lower() + ".dat"
        _w90(os.path.join(d, name), key, 4, _sym([(z, 0, 1, val), (z, 2, 3, 0.9 * val)]))
        files[key] = name
    return files


def _write_one_site(d, norb, intercell=False):
    """A one-site cell of ``norb`` (1 or 2) orbitals on a square lattice;
    ``intercell`` adds a nearest-neighbour density interaction (which
    becomes an R = 0 inter-copy row under folding)."""
    pos = "\n".join(["0 0 0"] * norb)
    with open(os.path.join(d, "geom.dat"), "w") as f:
        f.write("1 0 0\n0 1 0\n0 0 1\n{}\n{}\n".format(norb, pos))
    z, x, y = (0, 0, 0), (1, 0, 0), (0, 1, 0)
    t = [(x, a, a, -1.0) for a in range(norb)] + [(y, a, a, -0.7) for a in range(norb)]
    if norb == 2:
        t += [(z, 0, 1, 0.3), (x, 0, 1, 0.2)]
    rows = _sym(t)
    if norb == 2:
        rows += [(z, 1, 1, 0.2)]
    _w90(os.path.join(d, "transfer.dat"), "transfer", norb, rows)
    _w90(os.path.join(d, "coulombintra.dat"), "coulombintra", norb,
         [(z, a, a, 2.0) for a in range(norb)])
    files = {"Geometry": "geom.dat", "Transfer": "transfer.dat",
             "CoulombIntra": "coulombintra.dat"}
    inter = []
    if norb == 2:
        inter += [(z, 0, 1, 1.0)]
        _w90(os.path.join(d, "hund.dat"), "Hund", norb, _sym([(z, 0, 1, 0.25)]))
        files["Hund"] = "hund.dat"
    if intercell:
        inter += [(x, a, a, 0.4) for a in range(norb)] + [(y, 0, 0, 0.3)]
    if inter:
        _w90(os.path.join(d, "coulombinter.dat"), "coulombinter", norb, _sym(inter))
        files["CoulombInter"] = "coulombinter.dat"
    return files


_OUTPUTS = {"energy": "energy.dat", "sigma": "sigma", "green": "green",
            "chi0q": "chi0q", "chiq_s": "chiq_s", "chiq_c": "chiq_c"}


def _run(d, files, param, pair_space, outdir, initial=None):
    p = {"T": 0.5, "CellShape": [4, 2, 1], "SubShape": [1, 1, 1], "Nmat": 32,
         "filling": 0.45, "IterationMax": 6, "Mix": 0.5, "EPS": 14}
    p.update(param)
    if pair_space is not None:
        p["flex_pair_space"] = pair_space
    inp_files = {"path_to_input": d}
    inp_files.update(files)
    inp = {"path_to_input": d, "interaction": inp_files}
    if initial:
        inp.update(initial)
    out = os.path.join(d, outdir)
    outputs = dict(_OUTPUTS, path_to_output=out)
    inp_dict = {"log": {"print_level": 0},
                "mode": {"mode": "FLEX", "calc_scheme": "general", "param": p},
                "file": {"input": inp, "output": outputs}}
    qlms.run(input_dict=copy.deepcopy(inp_dict))
    return out


def _energy(path):
    vals = {}
    with open(path) as f:
        for line in f:
            parts = line.split()
            if len(parts) >= 2:
                try:
                    vals[parts[0]] = float(parts[-1])
                except ValueError:
                    pass
    return vals


def _load(out):
    res = {"energy": _energy(os.path.join(out, "energy.dat"))}
    for key in ("sigma", "green", "chi0q", "chiq_s", "chiq_c"):
        with np.load(os.path.join(out, key + ".npz")) as f:
            res[key] = {k: np.array(f[k]) for k in f.files}
    return res


def _p_block(full, members):
    """The P x P block of a full-layout chi, on the pair list of a compact
    archive's members."""
    norb = int(members["norb"])
    pi = members["pair_index"]
    flat = pi[:, 0] * norb + pi[:, 1]
    f = full.reshape(full.shape[:2] + (norb * norb, norb * norb))
    return f[:, :, flat[:, None], flat[None, :]]


def _assert_same(a, b, rtol=RTOL, atol=ATOL):
    assert a["energy"].keys() == b["energy"].keys()
    for k, v in a["energy"].items():
        np.testing.assert_allclose(v, b["energy"][k], rtol=rtol, atol=atol, err_msg=k)
    dev = {}
    for key, main in (("sigma", "sigma"), ("green", "green"), ("chi0q", "chi0q"),
                      ("chiq_s", "chiq_s"), ("chiq_c", "chiq_c")):
        x, y = a[key][main], b[key][main]
        if str(a[key].get("chi_orbital_layout", "")) == "pairs":
            # the compact archive of the restricted run: the P x P block
            y = _p_block(y, a[key])
        assert x.shape == y.shape, key
        np.testing.assert_allclose(x, y, rtol=rtol, atol=atol, err_msg=key)
        dev[key] = float(np.max(np.abs(x - y)))
    return dev


def _pair(tmp_path, files_fn, param, caplog=None, n_expected=None):
    d = str(tmp_path)
    files = files_fn(d)
    with caplog.at_level(logging.INFO, logger="hwave.solver.flex"):
        caplog.clear()
        out_r = _run(d, files, param, None, "restricted")
        msgs = [r.getMessage() for r in caplog.records]
    hit = [m for m in msgs if m.startswith("general FLEX: pair space restricted to")]
    assert hit, "the restricted path did not engage"
    if n_expected is not None:
        assert "restricted to {} of".format(n_expected) in hit[0], hit[0]
    out_f = _run(d, files, param, "full", "full")
    dev = _assert_same(_load(out_r), _load(out_f))
    print("max deviation restricted vs full:", dev)
    return out_r, out_f


def test_two_site_uniform(tmp_path, caplog, monkeypatch):
    import hwave.solver.flex as flex_mod
    from hwave.solver.pair_space import restrict
    seen = []
    orig = flex_mod.FLEX.save_results

    def spy(self, *a, **k):
        seen.append(None if self._pair_space is None else
                    (self._pair_space, self._chi0q_p, self._chi_s, self._chi_c))
        return orig(self, *a, **k)
    monkeypatch.setattr(flex_mod.FLEX, "save_results", spy)
    out_r, out_f = _pair(tmp_path, _write_two_site, {"orbital_site": [0, 0, 1, 1]}, caplog,
                         n_expected=8)
    assert seen[0] is not None and seen[1] is None
    ps, c0, cs, cc = seen[0]
    full = _load(out_f)
    for arr, key in ((c0, "chi0q"), (cs, "chiq_s"), (cc, "chiq_c")):
        ref = full[key][key]
        assert arr.shape == ref.shape[:2] + (ps.n, ps.n)
        ref_p = restrict(ref.reshape(ref.shape[:2] + (16, 16)), ps)
        np.testing.assert_allclose(arr, ref_p, rtol=RTOL, atol=ATOL)


def test_folded(tmp_path, caplog):
    _pair(tmp_path, lambda d: _write_one_site(d, 2),
          {"SubShape": [2, 1, 1]}, caplog, n_expected=8)


def test_folded_one_orbital(tmp_path, caplog):
    _pair(tmp_path, lambda d: _write_one_site(d, 1),
          {"SubShape": [2, 1, 1], "CellShape": [4, 4, 1]}, caplog, n_expected=2)


def test_offsite_density(tmp_path, caplog):
    _pair(tmp_path, lambda d: _write_two_site(d, offsite=True),
          {"orbital_site": [0, 0, 1, 1]}, caplog, n_expected=8)


def test_folded_intercopy_density(tmp_path, caplog):
    _pair(tmp_path, lambda d: _write_one_site(d, 2, intercell=True),
          {"SubShape": [2, 1, 1]}, caplog, n_expected=8)


def test_ir(tmp_path, caplog):
    pytest.importorskip("sparse_ir")
    _pair(tmp_path, _write_two_site,
          {"orbital_site": [0, 0, 1, 1], "matsubara_basis": "ir", "Nmat": 64,
           "ir_wmax": 20.0}, caplog, n_expected=8)


def test_hf_phase_b(tmp_path, caplog):
    _pair(tmp_path, lambda d: _write_two_site(d, offsite=True),
          {"orbital_site": [0, 0, 1, 1], "flex_hartree_fock": True}, caplog, n_expected=8)


def test_warm_start_cross(tmp_path):
    """A full-space sigma seeds a restricted run and vice versa; both land
    on the cold fixed point."""
    d = str(tmp_path)
    files = _write_two_site(d)
    conv = {"orbital_site": [0, 0, 1, 1], "IterationMax": 300, "EPS": 11}
    seed = {"orbital_site": [0, 0, 1, 1], "IterationMax": 3}
    cold = _load(_run(d, files, conv, "full", "cold"))
    for seeded_by, run_as in ((None, "full"), ("full", None)):
        name = "seed_{}".format(seeded_by or "auto")
        out_seed = _run(d, files, seed, seeded_by, name)
        out = _run(d, files, conv, run_as, name + "_run",
                   initial={"sigma_init": os.path.relpath(
                       os.path.join(out_seed, "sigma.npz"), d)})
        warm = _load(out)
        np.testing.assert_allclose(warm["sigma"]["sigma"], cold["sigma"]["sigma"],
                                   rtol=0, atol=1e-8)
        assert warm["energy"].keys() == cold["energy"].keys()
        for k, v in warm["energy"].items():
            np.testing.assert_allclose(v, cold["energy"][k], rtol=0, atol=1e-8, err_msg=k)


def test_support_fallback(tmp_path, caplog, monkeypatch):
    from hwave.solver import pair_space
    monkeypatch.setattr(pair_space, "support_within", lambda *a, **k: False)
    d = str(tmp_path)
    files = _write_two_site(d)
    param = {"orbital_site": [0, 0, 1, 1]}
    seen = {}
    import hwave.solver.flex as flex_mod
    orig = flex_mod.FLEX.save_results

    def spy(self, *a, **k):
        seen["pair_space"] = self._pair_space
        return orig(self, *a, **k)
    monkeypatch.setattr(flex_mod.FLEX, "save_results", spy)
    with caplog.at_level(logging.INFO, logger="hwave.solver.flex"):
        out_r = _run(d, files, param, None, "fallback")
    warn = [r for r in caplog.records if r.levelno == logging.WARNING and r.getMessage()
            .startswith("general FLEX: the interaction reaches pairs outside the same-site set")]
    assert warn
    assert "pair_space" in seen and seen["pair_space"] is None
    out_f = _run(d, files, param, "full", "full")
    # the fallback is the full path (two identical full runs need not agree
    # to the bit on every BLAS, so the round-off tolerance applies)
    _assert_same(_load(out_r), _load(out_f))


def test_full_mode_is_existing_path(tmp_path, monkeypatch):
    """``"full"`` on a two-site input never touches the restricted helpers."""
    from hwave.solver import bubble, pair_space, second_order
    import hwave.solver.flex as flex_mod

    def boom(*a, **k):
        raise AssertionError("a restricted helper ran in full mode")
    monkeypatch.setattr(bubble, "contract_general_pairs", boom)
    monkeypatch.setattr(pair_space, "rebuild_full_chi", boom)
    monkeypatch.setattr(pair_space, "restrict", boom)
    monkeypatch.setattr(pair_space, "support_within", boom)
    monkeypatch.setattr(pair_space, "pair_transpose_index", boom)
    monkeypatch.setattr(pair_space, "self_energy_blocks", boom)
    monkeypatch.setattr(second_order, "restrict_factors", boom)
    monkeypatch.setattr(flex_mod.FLEX, "_sigma_contract_pairs", boom)
    d = str(tmp_path)
    files = _write_two_site(d, offsite=True)
    _run(d, files, {"orbital_site": [0, 0, 1, 1]}, "full", "full")
    _run(d, files, {"orbital_site": [0, 0, 1, 1], "flex_hartree_fock": True}, "full", "full_hf")


# --------------------------------------------------------------------------
# unit level


def test_pair_transpose_index():
    from hwave.solver.pair_space import PairSpace, pair_transpose_index
    labels = np.array([0, 0, 1, 1, 1])
    norb = 5
    a, b = np.meshgrid(np.arange(norb), np.arange(norb), indexing="ij")
    keep = labels[a] == labels[b]
    pairs = np.stack([a[keep], b[keep]], axis=1)
    ps = PairSpace(norb=norb, pairs=pairs, flat=pairs[:, 0] * norb + pairs[:, 1],
                   site_labels=labels)
    t = pair_transpose_index(ps)
    np.testing.assert_array_equal(ps.pairs[t], ps.pairs[:, ::-1])
    np.testing.assert_array_equal(t[t], np.arange(ps.n))


def test_rebuild_full_chi_matches_full_solve():
    from hwave.solver.pair_space import PairSpace, rebuild_full_chi
    rng = np.random.default_rng(3)
    norb = 3
    labels = np.array([0, 0, 1])
    a, b = np.meshgrid(np.arange(norb), np.arange(norb), indexing="ij")
    keep = labels[a] == labels[b]
    pairs = np.stack([a[keep], b[keep]], axis=1)
    flat = pairs[:, 0] * norb + pairs[:, 1]
    ps = PairSpace(norb=norb, pairs=pairs, flat=flat, site_labels=labels)
    N2, n = norb * norb, len(flat)
    nmat, nvol = 3, 2
    chi0 = 0.1 * (rng.standard_normal((nmat, nvol, N2, N2))
                  + 1j * rng.standard_normal((nmat, nvol, N2, N2)))
    U = np.zeros((nvol, N2, N2), dtype=complex)
    U[:, flat[:, None], flat[None, :]] = rng.standard_normal((nvol, n, n))
    for sign in (-1.0, 1.0):
        H = sign * U
        full = np.linalg.solve(np.eye(N2) + chi0 @ H[None], chi0)
        chi0_pp = chi0[:, :, flat[:, None], flat[None, :]]
        chi_p = np.linalg.solve(np.eye(n) + chi0_pp @ H[None][:, :, flat[:, None], flat[None, :]],
                                chi0_pp)
        got = rebuild_full_chi(chi0.reshape(nmat, nvol, norb, norb, norb, norb), chi_p,
                               U[:, flat[:, None], flat[None, :]], ps, sign)
        assert got.shape == (nmat, nvol, norb, norb, norb, norb)
        np.testing.assert_allclose(got.reshape(nmat, nvol, N2, N2), full, rtol=0, atol=1e-13)


def test_restricted_w2_equals_full_block():
    """The second-order kernel on P equals the P x P block of the full one,
    and is zero outside it."""
    from hwave.solver import second_order
    from hwave.solver.offsite import split_locality
    from hwave.solver.pair_space import restrict
    import hwave.qlmsio.read_input_k as read_input_k
    import tempfile
    d = tempfile.mkdtemp()
    files = _write_two_site(d, offsite=True)
    idict = {"path_to_input": d}
    idict.update(files)
    ham_info = read_input_k.QLMSkInput({"path_to_input": d, "interaction": idict}).get_param("ham")
    import hwave.solver.flex as flex_mod
    s = flex_mod.FLEX(ham_info, {}, {"mode": "FLEX", "calc_scheme": "general",
                                     "param": {"T": 0.5, "CellShape": [3, 2, 1],
                                               "SubShape": [1, 1, 1], "Nmat": 8, "filling": 0.45,
                                               "orbital_site": [0, 0, 1, 1]}})
    ps = s._pair_space
    assert ps is not None and ps.n == 8
    split = split_locality(s.ham_info, s.lattice, site=s.ham_info.orbital_site)
    full = second_order.build_factors(split, s.lattice, 4)
    fp = second_order.restrict_factors(full, ps)
    assert fp is not None and fp.nd == 8
    rng = np.random.default_rng(1)
    nvol = s.lattice.nvol
    chi = rng.standard_normal((2, nvol, 16, 16)) + 1j * rng.standard_normal((2, nvol, 16, 16))
    w_full = second_order.dense_w2(chi, full)
    w_p = second_order.dense_w2(np.ascontiguousarray(restrict(chi, ps)), fp)
    np.testing.assert_allclose(w_p, restrict(w_full, ps), rtol=0, atol=1e-13)
    outside = np.ones(16, dtype=bool)
    outside[ps.flat] = False
    assert np.all(w_full[..., outside, :] == 0) and np.all(w_full[..., :, outside] == 0)


# --------------------------------------------------------------------------
# the self-energy contraction on the pair space (#422)


def _sigma_reference(v_rt, green_rt, ps):
    """``E^T (V o G_P) E`` with ``G_P[i, j] = G[mu_i, nu_j]`` and the one-hot
    ``E[i, m] = delta(m_i, m)``: the dense form of the contraction."""
    first = ps.pairs[:, 0]
    E = np.zeros((ps.n, ps.norb))
    E[np.arange(ps.n), ps.pairs[:, 1]] = 1.0
    x = green_rt[..., first[:, None], first[None, :]]
    x *= v_rt[np.newaxis]
    return np.matmul(np.matmul(E.T, x), E)


def _contractor(ps, piece_bytes=None):
    from hwave.solver.flex import FLEX
    solver = object.__new__(FLEX)
    solver._pair_space = ps
    if piece_bytes is not None:
        solver._SIGMA_PAIR_PIECE_BYTES = piece_bytes
    return solver._sigma_contract_pairs


def _random_vg(ps, nblock=1, nfreq=5, nvol=3, hermitian=False, seed=0):
    rng = np.random.default_rng(seed)

    def draw(*shape):
        x = rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
        return x + x.conj().swapaxes(-1, -2) if hermitian else x
    return draw(nfreq, nvol, ps.n, ps.n), draw(nblock, nfreq, nvol, ps.norb, ps.norb)


_SITE_LABELS = {
    "two_sites": [0, 0, 1, 1],
    "interleaved": [0, 1, 0, 1],
    "unequal": [0, 0, 0, 1, 2, 2],
    "unequal_interleaved": [2, 0, 1, 0, 2, 7, 0, 1],
    "one_orbital_sites": [0, 1, 2, 3, 4],
    "one_site": [0, 0, 0],
}


@pytest.mark.parametrize("piece_bytes", [None, 1])
@pytest.mark.parametrize("hermitian", [False, True])
@pytest.mark.parametrize("nblock, nfreq", [(1, 1), (1, 5), (2, 37)])
@pytest.mark.parametrize("labels", list(_SITE_LABELS.values()), ids=list(_SITE_LABELS))
def test_sigma_contraction_matches_reference(labels, nblock, nfreq, hermitian,
                                              piece_bytes):
    from hwave.solver.pair_space import from_site_labels
    ps = from_site_labels(labels)
    v, g = _random_vg(ps, nblock=nblock, nfreq=nfreq, hermitian=hermitian)
    v0, g0 = v.copy(), g.copy()
    ref = _sigma_reference(v, g, ps)
    got = _contractor(ps, piece_bytes)(v, g)
    assert got.shape == ref.shape and got.dtype == ref.dtype
    np.testing.assert_allclose(got, ref, rtol=0, atol=1e-13 * np.abs(ref).max())
    # the inputs are left alone
    np.testing.assert_array_equal(v, v0)
    np.testing.assert_array_equal(g, g0)


@pytest.mark.parametrize("labels", list(_SITE_LABELS.values()), ids=list(_SITE_LABELS))
def test_sigma_blocks_visit_each_vertex_element_once(labels):
    """The contraction costs ``|P|**2`` products per (frequency, r)."""
    from hwave.solver.pair_space import from_site_labels, self_energy_blocks
    ps = from_site_labels(labels)
    blocks = self_energy_blocks(ps)
    elem = np.concatenate([e.ravel() for _, e in blocks])
    np.testing.assert_array_equal(np.sort(elem), np.arange(ps.n ** 2))
    orb = np.concatenate([o.ravel() for o, _ in blocks])
    np.testing.assert_array_equal(np.sort(orb), np.arange(ps.norb ** 2))


def test_sigma_blocks_need_every_same_site_pair():
    from hwave.solver.pair_space import PairSpace, from_site_labels, self_energy_blocks
    ps = from_site_labels([0, 0, 1])
    for keep in (slice(0, -1), slice(None)):
        flat = ps.flat[keep].copy()
        flat[-1] = 7                    # (2, 1): not a same-site pair
        pairs = np.stack([flat // 3, flat % 3], axis=1)
        with pytest.raises(ValueError, match="same-site pairs"):
            self_energy_blocks(PairSpace(3, pairs, flat, ps.site_labels))


def test_sigma_blocks_follow_the_pair_space():
    """The index arrays of one pair space are not used for another one of
    the same size."""
    from hwave.solver.flex import FLEX
    from hwave.solver.pair_space import from_site_labels
    solver = object.__new__(FLEX)
    for labels in ([0, 0, 1, 1], [0, 1, 0, 1]):
        ps = solver._pair_space = from_site_labels(labels)
        v, g = _random_vg(ps)
        np.testing.assert_allclose(solver._sigma_contract_pairs(v, g),
                                   _sigma_reference(v, g, ps), rtol=1e-12)


@pytest.mark.parametrize("labels", list(_SITE_LABELS.values()), ids=list(_SITE_LABELS))
@pytest.mark.parametrize("piece_bytes", [None, 1])
def test_sigma_contraction_on_a_gpu(labels, piece_bytes):
    from hwave.solver.pair_space import from_site_labels
    from tests.gpu_requirement import gpu_or_skip
    cupy = gpu_or_skip()
    ps = from_site_labels(labels)
    v, g = _random_vg(ps, nblock=2, nfreq=37)
    ref = _sigma_reference(v, g, ps)
    out = _contractor(ps, piece_bytes)(cupy.asarray(v), cupy.asarray(g))
    assert isinstance(out, cupy.ndarray)
    np.testing.assert_allclose(cupy.asnumpy(out), ref, rtol=0,
                               atol=1e-13 * np.abs(ref).max())


def test_sigma_contraction_stays_on_the_device():
    """No array goes back to the host, and the index arrays go to the device
    once (on the CPU stand-in for the device)."""
    from hwave.solver.pair_space import from_site_labels, self_energy_blocks
    from tests.fake_device import fake_cupy, is_device
    ps = from_site_labels(_SITE_LABELS["unequal_interleaved"])
    v, g = _random_vg(ps, nblock=2)
    ref = _sigma_reference(v, g, ps)
    contract = _contractor(ps)
    np.testing.assert_allclose(contract(v, g), ref, rtol=1e-12)     # numpy first
    with fake_cupy() as cp:
        vd, gd = cp.asarray(v), cp.asarray(g)
        cp.reset()
        out = contract(vd, gd)
        assert is_device(out)
        assert {t[0] for t in cp.transfers} == {"h2d"}
        assert len(cp.transfers) == 2 * len(self_energy_blocks(ps))
        cp.reset()
        again = contract(vd, gd)
        assert cp.transfers == []
        np.testing.assert_allclose(cp.asnumpy(out), ref, rtol=1e-12)
        np.testing.assert_array_equal(cp.asnumpy(again), cp.asnumpy(out))


@pytest.mark.parametrize("labels", [[0, 0, 1, 1], [0, 1, 0, 1], [0, 1, 2, 3, 4, 5, 6, 7]])
def test_sigma_contraction_peak_memory(labels):
    """The working memory of a ``V`` cut into pieces stays below that of
    the dense form."""
    import tracemalloc
    from hwave.solver.pair_space import from_site_labels
    ps = from_site_labels(labels)
    v, g = _random_vg(ps, nfreq=64, nvol=32)
    contract = _contractor(ps, piece_bytes=1)
    peak = []
    for fn in (lambda: _sigma_reference(v, g, ps), lambda: contract(v, g)):
        tracemalloc.start()
        try:
            fn()
            peak.append(tracemalloc.get_traced_memory()[1])
        finally:
            tracemalloc.stop()
    assert peak[1] < peak[0], peak


@pytest.mark.parametrize("basis", ["uniform", "ir"])
def test_sigma_contraction_in_a_solve(tmp_path, monkeypatch, basis):
    """Every contraction of a run equals the dense form, with the index
    arrays built once per solve and dropped at its end."""
    import hwave.solver.flex as flex_mod
    from hwave.solver import pair_space
    param = {"orbital_site": [0, 0, 1, 1], "IterationMax": 3}
    if basis == "ir":
        pytest.importorskip("sparse_ir")
        param.update({"matsubara_basis": "ir", "Nmat": 64, "ir_wmax": 20.0})
    solvers, built = [], []
    contract, build = flex_mod.FLEX._sigma_contract_pairs, pair_space.self_energy_blocks

    def checked(self, v_rt, green_rt):
        out = contract(self, v_rt, green_rt)
        ref = _sigma_reference(v_rt, green_rt, self._pair_space)
        np.testing.assert_allclose(out, ref, rtol=0, atol=1e-13 * np.abs(ref).max())
        solvers.append(self)
        return out

    def counted(ps):
        built.append(ps)
        return build(ps)
    monkeypatch.setattr(flex_mod.FLEX, "_sigma_contract_pairs", checked)
    monkeypatch.setattr(pair_space, "self_energy_blocks", counted)
    d = str(tmp_path)
    _run(d, _write_two_site(d), param, None, "out")
    assert len(solvers) >= 3
    assert len(built) == 1
    assert solvers[0]._pair_sigma_index is None


# --------------------------------------------------------------------------
# the static RPA pole indicator on the pair space (#394)


class TestPoleIndicatorOnPairSpace:
    """The spectrum of -chi0 W on the full space is the P-block spectrum
    plus exact zeros, so a restricted run reports max(lambda_P, 0)."""

    @staticmethod
    def _fake(pair_space):
        from types import SimpleNamespace
        from hwave.solver.flex import FLEX
        import types
        fake = SimpleNamespace(
            lattice=SimpleNamespace(shape=(4, 1, 1)), _pair_space=pair_space,
            _stoner_inputs=None, _onsite_pole=None,
            _ONSITE_POLE_CONSEQUENCE=FLEX._ONSITE_POLE_CONSEQUENCE)
        fake._pad_pole_entry = types.MethodType(FLEX._pad_pole_entry, fake)
        return fake

    @staticmethod
    def _restricted():
        from types import SimpleNamespace
        return SimpleNamespace(is_full=False)

    def _stoner(self, fake, sign):
        from unittest import mock
        import hwave.solver.flex as flex_mod
        n, nvol = 3, 4
        scale = np.arange(1, nvol + 1, dtype=float)[:, None, None]
        chi0 = (scale * np.eye(n)[None])[None].astype(complex)    # (nmat=1, nvol, n, n)
        w = sign * np.broadcast_to(np.eye(n), (nvol, n, n))
        with mock.patch.object(flex_mod._diag, "static_boson_index", lambda s: (0, True)):
            return flex_mod.FLEX._stoner_factors(fake, chi0, (("spin", w),))

    def test_pole_all_negative(self):
        # every P-block eigenvalue is -(iq + 1) <= 0: reported exactly 0.0,
        # at the q of the P-block maximum (iq = 0)
        got = self._stoner(self._fake(self._restricted()), +1.0)["spin"]
        assert got[0] == 0.0
        assert got[1] == (0.0, 0.0, 0.0)
        # the full-space path is untouched (a negative value stays negative)
        ref = self._stoner(self._fake(None), +1.0)["spin"]
        assert ref[0] == -1.0

    def test_pole_positive_unchanged(self):
        got = self._stoner(self._fake(self._restricted()), -1.0)["spin"]
        ref = self._stoner(self._fake(None), -1.0)["spin"]
        assert got[0] == ref[0] == 4.0
        assert got[1] == ref[1] == (0.75, 0.0, 0.0)

    def test_final_check_padded(self):
        from hwave.solver.flex import FLEX
        fake = self._fake(self._restricted())
        n, nvol = 3, 4
        scale = np.arange(1, nvol + 1, dtype=float)[:, None, None]
        c = (scale * np.eye(n)[None]).astype(complex)
        w = np.broadcast_to(np.eye(n), (nvol, n, n))
        fake._stoner_inputs = (c, (("spin", w),), (4, 1, 1), True)
        fake._stoner_scale = 1.0
        FLEX._check_final_onsite_pole(fake)
        assert fake._onsite_pole.indicators["spin"][0] == 0.0
        assert not fake._onsite_pole.past

    def test_pole_matches_full_positive(self, tmp_path):
        files_r, out_r, out_f = self._past_pole_pair(tmp_path)
        for ch in ("spin", "charge"):
            a = np.load(os.path.join(out_r, "chiq_s.npz"))
            b = np.load(os.path.join(out_f, "chiq_s.npz"))
            np.testing.assert_allclose(a["rpa_pole_indicator_" + ch],
                                       b["rpa_pole_indicator_" + ch], rtol=1e-10)
            np.testing.assert_array_equal(a["rpa_pole_q_" + ch], b["rpa_pole_q_" + ch])

    def test_pole_keys_archive(self, tmp_path):
        files_r, out_r, out_f = self._past_pole_pair(tmp_path)
        for name in ("chiq_s", "chiq_c"):
            a = np.load(os.path.join(out_r, name + ".npz"))
            b = np.load(os.path.join(out_f, name + ".npz"))
            # the compact archive keeps every member of the full one (the
            # pole keys included) and adds the pair list
            assert set(a.files) - set(b.files) == {
                "pair_index", "pair_site_labels", "norb", "pair_space_version"}
            assert set(b.files) <= set(a.files)
            assert str(a["chi_orbital_layout"]) == "pairs"
            for k in b.files:
                if k.startswith("rpa_"):
                    np.testing.assert_allclose(a[k], b[k], rtol=1e-10, err_msg=k)
            assert bool(a["rpa_past_pole"]) is True

    @staticmethod
    def _past_pole_pair(tmp_path):
        d = str(tmp_path)
        files = _write_two_site(d, u=6.0)
        param = {"orbital_site": [0, 0, 1, 1], "T": 0.2, "filling": 0.5, "IterationMax": 3}
        out_r = _run(d, files, param, None, "restricted")
        out_f = _run(d, files, param, "full", "full")
        return files, out_r, out_f
