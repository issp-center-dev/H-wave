import numpy as np
import pytest
from tests.gpu_requirement import gpu_or_skip


def _min_input(**eli):
    base = {
        "mode": {"param": {"Nmat": 8, "T": 0.1, "CellShape": [4, 4, 1]}},
        "file": {"output": {"path_to_output": "."}},
        "eliashberg": {"chi0q_mode": "flex"},
    }
    base["eliashberg"].update(eli)
    return base


def test_frequency_default_is_static(monkeypatch):
    from hwave.solver.eliashberg import config as sc_config
    assert sc_config._eliashberg_frequency(_min_input()) == "static"


def test_frequency_invalid_value_raises():
    from hwave.solver.eliashberg import config as sc_config
    with pytest.raises(ValueError, match="frequency"):
        sc_config._eliashberg_frequency(_min_input(frequency="dynamical"))


def test_dynamic_requires_flex():
    from hwave.solver.eliashberg import config as sc_config
    inp = _min_input(frequency="dynamic")
    inp["eliashberg"]["chi0q_mode"] = "load"
    with pytest.raises(ValueError, match="flex"):
        sc_config._validate_dynamic_prereqs(inp)


def test_dynamic_requires_even_nmat():
    from hwave.solver.eliashberg import config as sc_config
    inp = _min_input(frequency="dynamic")
    inp["mode"]["param"]["Nmat"] = 7
    with pytest.raises(ValueError, match="even"):
        sc_config._validate_dynamic_prereqs(inp)


def test_gpu_requested_parses_bool_and_string():
    from hwave.solver.eliashberg import dynamic as ed
    assert ed._gpu_requested({"gpu": True}) is True
    assert ed._gpu_requested({"gpu": False}) is False
    assert ed._gpu_requested({}) is False
    # programmatic string configs: only truthy strings enable GPU
    assert ed._gpu_requested({"gpu": "true"}) is True
    assert ed._gpu_requested({"gpu": "false"}) is False   # not bool("false")==True
    assert ed._gpu_requested({"gpu": "0"}) is False


def _write_flex_fixture(tmp_path, nmat=8, norb=1, Nx=2, Ny=2, Nz=1):
    nvol = Nx*Ny*Nz; nd = norb*norb
    rng = np.random.default_rng(3)
    def rc(shape): return rng.standard_normal(shape)+1j*rng.standard_normal(shape)
    # chi is in orbital-pair space (nd = norb^2), i.e. the general/full-vertex
    # "myo" convention; tag it so the loader treats it as orbital-pair (no
    # spin-orbital block extraction).
    np.savez(tmp_path/"chiq_s.npz", chiq_s=rc((nmat, nvol, nd, nd)),
             chi_convention="myo", chi_orbital_layout="acbd", momentum_convention="e_plus_ikR")
    np.savez(tmp_path/"chiq_c.npz", chiq_c=rc((nmat, nvol, nd, nd)),
             chi_convention="myo", chi_orbital_layout="acbd", momentum_convention="e_plus_ikR")
    np.savez(tmp_path/"green.npz",  green=rc((1, nmat, nvol, norb, norb)), momentum_convention="e_plus_ikR")
    return dict(nmat=nmat, norb=norb, Nx=Nx, Ny=Ny, Nz=Nz)



def _write_symmetric_flex_fixture(tmp_path, nmat=8, Nx=2, Ny=2, T=0.5):
    """A one-orbital FLEX archive whose dynamic singlet kernel CONSERVES the
    channel's even-frequency sector, so the eigenvalue solver has a channel
    eigenpair to report: G(k, iw) = 1/(iw - e_k) on the run's fermionic
    grid, and real susceptibilities even in the bosonic frequency (the
    archive's ascending order, nu_m = 2 pi T (m - nmat/2)). The charge
    channel dominates, so the singlet vertex is attractive and the leading
    channel eigenvalue is positive. (The random archive of
    ``_write_flex_fixture`` conserves no parity and has no channel
    eigenpair.)"""
    nvol = Nx * Ny
    kx = 2 * np.pi * np.arange(Nx) / Nx
    ky = 2 * np.pi * np.arange(Ny) / Ny
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    eps = (-2.0 * (np.cos(KX) + 0.5 * np.cos(KY)) - 0.3).reshape(nvol)
    wf = (2 * (np.arange(nmat) - nmat // 2) + 1) * np.pi * T
    wb = 2 * (np.arange(nmat) - nmat // 2) * np.pi * T
    green = 1.0 / (1j * wf[:, None] - eps[None, :])
    cq = (0.6 + 0.25 * (np.cos(KX) + np.cos(KY))).reshape(nvol)
    chis = 0.1 * cq[None, :] / (1.0 + 0.3 * wb[:, None] ** 2)
    chic = 2.0 * cq[None, :] / (1.0 + 0.5 * wb[:, None] ** 2)
    for name, chi in (("chiq_s", chis), ("chiq_c", chic)):
        np.savez(tmp_path / (name + ".npz"),
                 **{name: chi.reshape(nmat, nvol, 1, 1).astype(complex)},
                 chi_convention="myo", chi_orbital_layout="acbd",
                 momentum_convention="e_plus_ikR")
    np.savez(tmp_path / "green.npz", green=green.reshape(1, nmat, nvol, 1, 1),
             momentum_convention="e_plus_ikR")
    return dict(nmat=nmat, norb=1, Nx=Nx, Ny=Ny, Nz=1)

def test_load_flex_chi_dynamic_shapes(tmp_path):
    from hwave.solver.eliashberg import dynamic as ed
    m = _write_flex_fixture(tmp_path)
    inp = {"mode": {"param": {"Nmat": m["nmat"]}},
           "file": {"output": {"path_to_output": str(tmp_path)}},
           "eliashberg": {"chi0q_mode": "flex"}}
    chis, chic, green, conv = ed.load_flex_chi_dynamic(inp, m["norb"], m["Nx"], m["Ny"], m["Nz"])
    assert chis.shape == (m["Nx"], m["Ny"], m["Nz"], 1, 1, m["nmat"])
    assert green.shape == (m["norb"], m["norb"], m["Nx"], m["Ny"], m["Nz"], m["nmat"])
    assert conv in ("kuroki", "myo")


def test_load_flex_chi_dynamic_grid_mismatch(tmp_path):
    from hwave.solver.eliashberg import dynamic as ed
    m = _write_flex_fixture(tmp_path, nmat=8)
    # overwrite green with a different nmat
    np.savez(tmp_path/"green.npz", green=(np.zeros((1, 6, 4, 1, 1), complex)), momentum_convention="e_plus_ikR")
    inp = {"mode": {"param": {"Nmat": 8}},
           "file": {"output": {"path_to_output": str(tmp_path)}},
           "eliashberg": {"chi0q_mode": "flex"}}
    with pytest.raises(ValueError, match="nmat"):
        ed.load_flex_chi_dynamic(inp, 1, 2, 2, 1)


def test_npz_freq_size_reads_header_without_loading(tmp_path):
    """_npz_freq_size returns the stored frequency-axis length from the NPZ
    header (chi: axis 0; green: axis 1) without materializing the array."""
    from hwave.solver.eliashberg import dynamic as ed
    _write_flex_fixture(tmp_path, nmat=12, norb=1, Nx=2, Ny=2, Nz=1)
    assert ed._npz_freq_size(str(tmp_path / "chiq_s.npz"),
                             ("chiq_s", "chiq"), axis=0) == 12
    assert ed._npz_freq_size(str(tmp_path / "green.npz"),
                             ("green",), axis=1) == 12


def test_npz_freq_size_returns_none_on_bad_or_missing(tmp_path):
    """Header probe is best-effort: an absent file, a non-NPZ file, or a missing
    key all return None (so the caller falls back to the config grid and the
    loader raises the real error) rather than a new header-parser failure."""
    from hwave.solver.eliashberg import dynamic as ed
    assert ed._npz_freq_size(str(tmp_path / "nope.npz"),
                             ("chiq_s",), axis=0) is None
    (tmp_path / "garbage.npz").write_bytes(b"not a zip file")
    assert ed._npz_freq_size(str(tmp_path / "garbage.npz"),
                             ("chiq_s",), axis=0) is None
    _write_flex_fixture(tmp_path, nmat=8)
    assert ed._npz_freq_size(str(tmp_path / "chiq_s.npz"),
                             ("absent_key",), axis=0) is None


def test_npz_freq_size_returns_none_if_numpy_header_api_changes(tmp_path, monkeypatch):
    """The probe uses numpy.lib.format internals; if a future numpy renames them
    (AttributeError), the best-effort probe must still return None (fall back to
    the loader) rather than crash."""
    from hwave.solver.eliashberg import dynamic as ed
    from numpy.lib import format as npformat
    _write_flex_fixture(tmp_path, nmat=8)

    def _boom(*a, **k):
        raise AttributeError("simulated numpy internal API change")

    monkeypatch.setattr(npformat, "read_magic", _boom)
    assert ed._npz_freq_size(str(tmp_path / "chiq_s.npz"),
                             ("chiq_s",), axis=0) is None


def test_grid_mismatch_detected_before_loading(monkeypatch, tmp_path):
    """Issue #41: a FLEX file whose stored nmat exceeds the config Nmat must be
    rejected from the NPZ headers BEFORE the full arrays are allocated -- the
    memory guard sizes on the real file, not the smaller config."""
    from hwave.solver.eliashberg import io as sc_io
    from hwave.solver.eliashberg import dynamic as ed
    _write_flex_fixture(tmp_path, nmat=16, norb=1, Nx=2, Ny=2, Nz=1)

    called = {"loaded": False}

    def _must_not_run(*a, **k):
        called["loaded"] = True
        raise AssertionError("loader ran before the header-based grid check")

    monkeypatch.setattr(sc_io, "_load_flex_susceptibilities_full", _must_not_run)

    inp = {"mode": {"param": {"Nmat": 8}},   # config < file (16)
           "file": {"output": {"path_to_output": str(tmp_path)}},
           "eliashberg": {"chi0q_mode": "flex"}}
    with pytest.raises(ValueError, match="nmat"):
        ed.load_flex_chi_dynamic(inp, 1, 2, 2, 1)
    assert called["loaded"] is False


def _write_flex_so_fixture(tmp_path, nmat=8, norb=1, Nx=2, Ny=2, Nz=1):
    """FLEX chi in spin-orbital space (nd_chi = norb*2) to exercise the
    spin-orbital block-expansion path of the static loader."""
    nvol = Nx * Ny * Nz
    nd_so = norb * 2
    rng = np.random.default_rng(5)

    def rc(shape):
        return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)

    def paramagnetic():
        """Spin-redundant, the way a paramagnetic reduced run really stores it:
        identical spin blocks, zero cross blocks. The loader refuses anything
        else, since only the up-spin block survives the embedding."""
        block = rc((nmat, nvol, norb, norb))
        chi = np.zeros((nmat, nvol, nd_so, nd_so), dtype=complex)
        chi[..., :norb, :norb] = block
        chi[..., norb:, norb:] = block
        return chi

    np.savez(tmp_path / "chiq_s.npz", chiq_s=paramagnetic(), momentum_convention="e_plus_ikR")
    np.savez(tmp_path / "chiq_c.npz", chiq_c=paramagnetic(), momentum_convention="e_plus_ikR")
    np.savez(tmp_path / "green.npz", green=rc((1, nmat, nvol, norb, norb)), momentum_convention="e_plus_ikR")
    return dict(nmat=nmat, norb=norb, Nx=Nx, Ny=Ny, Nz=Nz)


def test_expand_flex_chi_kuroki_norb2_extracts_spin_orbital_block():
    """A norb=2 reduced (kuroki) FLEX chi has nd_chi = norb*ns = 4 = norb^2, so
    the spin-orbital layout is INDISTINGUISHABLE from an orbital-pair layout by
    shape alone. _expand_flex_chi must use the 'kuroki' convention to extract
    the spin-up block and embed it at the DENSITY-PAIR positions -- not treat
    the raw 4x4 spin-orbital matrix as an orbital-pair susceptibility.

    The reduced index is a density pair, so the extracted X[a,b] is
    chi_{(a,a),(b,b)} and belongs at flat position [a*norb+a, b*norb+b]. See
    tests/test_flex_reduced_eliashberg.py for the placement rationale and the
    physical regression that pins it."""
    from hwave.solver.eliashberg import io as sc_io
    norb, ns, Nx, Ny, Nz, nfreq = 2, 2, 2, 2, 1, 3
    nvol, nd_so, nd = Nx * Ny * Nz, norb * 2, norb * norb
    rng = np.random.default_rng(11)
    chi_raw = (rng.standard_normal((nfreq, nvol, nd_so, nd_so))
               + 1j * rng.standard_normal((nfreq, nvol, nd_so, nd_so)))

    out = sc_io._expand_flex_chi(chi_raw, norb, Nx, Ny, Nz, convention="kuroki")

    # expected: extract up-spin block [:norb, :norb], embed at density pairs
    chi6 = chi_raw.reshape(nfreq, Nx, Ny, Nz, nd_so, nd_so)
    orb = chi6[:, :, :, :, :norb, :norb]
    expected = np.zeros((nfreq, Nx, Ny, Nz, nd, nd), dtype=complex)
    for a in range(norb):
        for b in range(norb):
            expected[:, :, :, :, a * norb + a, b * norb + b] = orb[..., a, b]
    np.testing.assert_allclose(out, expected)
    # and it must NOT equal the raw 4x4 (the buggy orbital-pair interpretation)
    assert not np.allclose(out, chi6)


def test_expand_flex_chi_myo_norb2_is_orbital_pair():
    """A norb=2 general (myo) FLEX chi is already orbital-pair (nd_chi=norb^2);
    _expand_flex_chi must pass it through unchanged."""
    from hwave.solver.eliashberg import io as sc_io
    norb, Nx, Ny, Nz, nfreq = 2, 2, 2, 1, 3
    nvol, nd = Nx * Ny * Nz, norb * norb
    rng = np.random.default_rng(12)
    chi_raw = (rng.standard_normal((nfreq, nvol, nd, nd))
               + 1j * rng.standard_normal((nfreq, nvol, nd, nd)))

    out = sc_io._expand_flex_chi(chi_raw, norb, Nx, Ny, Nz, convention="myo")
    np.testing.assert_allclose(out, chi_raw.reshape(nfreq, Nx, Ny, Nz, nd, nd))


def test_expand_flex_chi_norb2_unknown_convention_raises():
    """For the shape-ambiguous norb=2 case, an unknown/typo convention must
    raise -- not silently fall through to the spin-orbital extraction (which
    would corrupt the pairing vertex)."""
    from hwave.solver.eliashberg import io as sc_io
    norb, Nx, Ny, Nz, nfreq = 2, 2, 2, 1, 2
    nvol, nd = Nx * Ny * Nz, norb * norb
    chi_raw = np.zeros((nfreq, nvol, nd, nd), dtype=complex)
    with pytest.raises(ValueError, match="chi_convention"):
        sc_io._expand_flex_chi(chi_raw, norb, Nx, Ny, Nz, convention="bogus")


def test_expand_flex_chi_dimension_matches_neither_raises():
    """A chi dimension matching neither norb^2 nor norb*ns must raise clearly
    (e.g. norb=3 with nd_chi=5)."""
    from hwave.solver.eliashberg import io as sc_io
    norb, Nx, Ny, Nz, nfreq = 3, 2, 1, 1, 2
    nvol, nd_bad = Nx * Ny * Nz, 5
    chi_raw = np.zeros((nfreq, nvol, nd_bad, nd_bad), dtype=complex)
    with pytest.raises(ValueError, match="matches neither"):
        sc_io._expand_flex_chi(chi_raw, norb, Nx, Ny, Nz, convention="kuroki")


# --- unambiguous-shape-vs-tag agreement (norb != 2, so shape alone already
# determines the layout; the convention tag must still AGREE, otherwise the
# tag is forwarded downstream and silently selects the wrong S/C matrices) ---

@pytest.mark.parametrize("norb,Nx,Ny,Nz", [(1, 2, 1, 1), (3, 2, 1, 1)])
def test_expand_flex_chi_unambiguous_spin_orbital_tagged_myo_raises(
        norb, Nx, Ny, Nz):
    """Shape says spin-orbital (nd_chi == norb*ns != norb^2) but the file is
    tagged 'myo' (orbital-pair): must raise, not silently extract-and-forward
    the contradicting 'myo' tag to the S/C-matrix selection downstream."""
    from hwave.solver.eliashberg import io as sc_io
    nvol, nd_so, nfreq = Nx * Ny * Nz, norb * 2, 2
    rng = np.random.default_rng(100 + norb)
    chi_raw = (rng.standard_normal((nfreq, nvol, nd_so, nd_so))
               + 1j * rng.standard_normal((nfreq, nvol, nd_so, nd_so)))
    with pytest.raises(ValueError, match="chi_convention"):
        sc_io._expand_flex_chi(chi_raw, norb, Nx, Ny, Nz, convention="myo")


@pytest.mark.parametrize("norb,Nx,Ny,Nz", [(1, 2, 1, 1), (3, 2, 1, 1)])
def test_expand_flex_chi_unambiguous_orbital_pair_tagged_kuroki_raises(
        norb, Nx, Ny, Nz):
    """Shape says orbital-pair (nd_chi == norb^2 != norb*ns) but the file is
    tagged 'kuroki' (spin-orbital): must raise, not silently pass the raw
    matrix through under the contradicting 'kuroki' tag."""
    from hwave.solver.eliashberg import io as sc_io
    nvol, nd, nfreq = Nx * Ny * Nz, norb * norb, 2
    rng = np.random.default_rng(200 + norb)
    chi_raw = (rng.standard_normal((nfreq, nvol, nd, nd))
               + 1j * rng.standard_normal((nfreq, nvol, nd, nd)))
    with pytest.raises(ValueError, match="chi_convention"):
        sc_io._expand_flex_chi(chi_raw, norb, Nx, Ny, Nz, convention="kuroki")


@pytest.mark.parametrize("norb,Nx,Ny,Nz", [(1, 2, 1, 1), (3, 2, 1, 1)])
def test_expand_flex_chi_unambiguous_spin_orbital_tagged_kuroki_still_works(
        norb, Nx, Ny, Nz):
    """Shape says spin-orbital and the tag agrees ('kuroki'): extraction must
    still succeed exactly as before this guard was added."""
    from hwave.solver.eliashberg import io as sc_io
    nvol, nd_so, nd, nfreq = Nx * Ny * Nz, norb * 2, norb * norb, 2
    rng = np.random.default_rng(300 + norb)
    chi_raw = (rng.standard_normal((nfreq, nvol, nd_so, nd_so))
               + 1j * rng.standard_normal((nfreq, nvol, nd_so, nd_so)))

    out = sc_io._expand_flex_chi(chi_raw, norb, Nx, Ny, Nz, convention="kuroki")

    chi6 = chi_raw.reshape(nfreq, Nx, Ny, Nz, nd_so, nd_so)
    orb = chi6[:, :, :, :, :norb, :norb]
    expected = np.zeros((nfreq, Nx, Ny, Nz, nd, nd), dtype=complex)
    for a in range(norb):
        for b in range(norb):
            expected[:, :, :, :, a * norb + a, b * norb + b] = orb[..., a, b]
    assert out.shape == (nfreq, Nx, Ny, Nz, nd, nd)
    np.testing.assert_allclose(out, expected)


@pytest.mark.parametrize("norb,Nx,Ny,Nz", [(1, 2, 1, 1), (3, 2, 1, 1)])
def test_expand_flex_chi_unambiguous_orbital_pair_tagged_myo_still_works(
        norb, Nx, Ny, Nz):
    """Shape says orbital-pair and the tag agrees ('myo'): pass-through must
    still succeed exactly as before this guard was added."""
    from hwave.solver.eliashberg import io as sc_io
    nvol, nd, nfreq = Nx * Ny * Nz, norb * norb, 2
    rng = np.random.default_rng(400 + norb)
    chi_raw = (rng.standard_normal((nfreq, nvol, nd, nd))
               + 1j * rng.standard_normal((nfreq, nvol, nd, nd)))

    out = sc_io._expand_flex_chi(chi_raw, norb, Nx, Ny, Nz, convention="myo")

    assert out.shape == (nfreq, Nx, Ny, Nz, nd, nd)
    np.testing.assert_allclose(out, chi_raw.reshape(nfreq, Nx, Ny, Nz, nd, nd))


def test_static_loader_untagged_norb2_defaults_kuroki_and_extracts(tmp_path):
    """A legacy untagged norb=2 chi (nd_chi=4) defaults to 'kuroki' and MUST be
    spin-orbital-extracted at the loader level -- the regression the shape-only
    heuristic missed."""
    from hwave.solver.eliashberg import io as sc_io
    norb, ns, Nx, Ny, Nz, nmat = 2, 2, 2, 1, 1, 4
    nvol, nd_so, nd = Nx * Ny * Nz, norb * 2, norb * norb
    rng = np.random.default_rng(21)

    def rc(shape):
        return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)

    def paramagnetic():
        # Spin-redundant, as a real paramagnetic reduced run stores it; the
        # loader refuses anything else.
        block = rc((nmat, nvol, norb, norb))
        chi = np.zeros((nmat, nvol, nd_so, nd_so), dtype=complex)
        chi[..., :norb, :norb] = block
        chi[..., norb:, norb:] = block
        return chi

    # no chi_convention tag -> _read_flex_chi_raw defaults to "kuroki"
    np.savez(tmp_path / "chiq_s.npz", chiq_s=paramagnetic(), momentum_convention="e_plus_ikR")
    np.savez(tmp_path / "chiq_c.npz", chiq_c=paramagnetic(), momentum_convention="e_plus_ikR")
    inp = {"mode": {"param": {"Nmat": nmat}},
           "file": {"output": {"path_to_output": str(tmp_path)}},
           "eliashberg": {"chi0q_mode": "flex"}}

    chis, chic, _, conv = sc_io._load_flex_susceptibilities(inp, norb, Nx, Ny, Nz)
    assert conv == "kuroki"
    assert chis.shape == (Nx, Ny, Nz, nd, nd)
    # verify it is the spin-orbital extraction, not the raw 4x4 passthrough
    raw_s = np.load(tmp_path / "chiq_s.npz")["chiq_s"]
    chi6 = raw_s.reshape(nmat, Nx, Ny, Nz, nd_so, nd_so)[nmat // 2]
    orb = chi6[:, :, :, :norb, :norb]
    expected = np.zeros((Nx, Ny, Nz, nd, nd), dtype=complex)
    for a in range(norb):
        for b in range(norb):
            expected[:, :, :, a * norb + a, b * norb + b] = orb[..., a, b]
    np.testing.assert_allclose(chis, expected)


def _flex_input(tmp_path, nmat):
    return {"mode": {"param": {"Nmat": nmat}},
            "file": {"output": {"path_to_output": str(tmp_path)}},
            "eliashberg": {"chi0q_mode": "flex"}}


def test_static_flex_loader_matches_full_then_slice(tmp_path):
    """The static FLEX loader must return exactly the static-frequency slice of
    the full-frequency loader (correctness preserved by the slice-first path)."""
    from hwave.solver.eliashberg import io as sc_io
    m = _write_flex_so_fixture(tmp_path)
    inp = _flex_input(tmp_path, m["nmat"])
    chis, chic, _, conv = sc_io._load_flex_susceptibilities(
        inp, m["norb"], m["Nx"], m["Ny"], m["Nz"])
    chis_w, chic_w, _, conv_w = sc_io._load_flex_susceptibilities_full(
        inp, m["norb"], m["Nx"], m["Ny"], m["Nz"])
    center = m["nmat"] // 2
    np.testing.assert_allclose(chis, chis_w[..., center])
    np.testing.assert_allclose(chic, chic_w[..., center])
    assert conv == conv_w


def test_static_flex_loader_expands_single_frequency(tmp_path, monkeypatch):
    """The static loader must slice the static frequency BEFORE the spin-orbital
    expansion -- expanding one frequency, not the full Nmat axis (the memory
    regression). The full loader still expands the whole axis."""
    from hwave.solver.eliashberg import io as sc_io
    m = _write_flex_so_fixture(tmp_path, nmat=8)
    inp = _flex_input(tmp_path, m["nmat"])

    seen = []
    real_expand = sc_io._expand_flex_chi

    def _spy(chi_raw, *a, **k):
        seen.append(chi_raw.shape[0])    # leading axis = frequency count
        return real_expand(chi_raw, *a, **k)

    monkeypatch.setattr(sc_io, "_expand_flex_chi", _spy)
    sc_io._load_flex_susceptibilities(inp, m["norb"], m["Nx"], m["Ny"], m["Nz"])

    assert seen and max(seen) == 1, \
        "static loader expanded {} frequencies (want 1)".format(max(seen))


def test_full_loader_embeds_kuroki_chi_on_density_pairs(tmp_path):
    """The DYNAMIC loader must apply the same density-pair embedding as the
    static one, on EVERY frequency.

    The dynamic Eliashberg kernel reads chi through
    _load_flex_susceptibilities_full, so a reduced (kuroki) chi mis-embedded
    here corrupts the pairing vertex at all frequencies -- and unlike the static
    case there is no 'load' route to cross-check it against. See
    tests/test_flex_reduced_eliashberg.py for why the density-pair placement is
    the only faithful one."""
    from hwave.solver.eliashberg import io as sc_io
    # norb=2: with the default norb=1 the old and new embeddings coincide and
    # the off-density assertion below iterates over an EMPTY index list, so this
    # regression asserted nothing about the placement it advertises.
    m = _write_flex_so_fixture(tmp_path, nmat=6, norb=2)
    inp = _flex_input(tmp_path, m["nmat"])
    norb, Nx, Ny, Nz = m["norb"], m["Nx"], m["Ny"], m["Nz"]
    nd, nd_so = norb * norb, norb * 2

    chis_w, chic_w, _, conv = sc_io._load_flex_susceptibilities_full(
        inp, norb, Nx, Ny, Nz)
    assert conv == "kuroki"

    raw = np.load(tmp_path / "chiq_s.npz")["chiq_s"]
    chi6 = raw.reshape(m["nmat"], Nx, Ny, Nz, nd_so, nd_so)
    for w in range(m["nmat"]):
        X = chi6[w, :, :, :, :norb, :norb]
        for a in range(norb):
            for b in range(norb):
                np.testing.assert_allclose(
                    chis_w[..., a * norb + a, b * norb + b, w], X[..., a, b],
                    err_msg="frequency {} density pair ({},{})".format(w, a, b))
    # off-density components must be exactly zero at every frequency
    density = [a * norb + a for a in range(norb)]
    off = [i for i in range(nd) if i not in density]
    if off:
        assert np.max(np.abs(chis_w[..., off, :, :])) == 0.0
        assert np.max(np.abs(chic_w[..., :, off, :])) == 0.0


def test_expand_flex_chi_returns_host_numpy(tmp_path):
    """GPU safety: the expansion is the SINGLE shared implementation and runs on
    host numpy before anything is moved to the device (the static path builds
    Vs_q first and transfers afterwards). Returning a host ndarray is what makes
    the GPU and CPU runs bit-identical here, so pin it."""
    from hwave.solver.eliashberg import io as sc_io
    norb, Nx, Ny, Nz, nfreq = 2, 2, 1, 1, 2
    nd_so = norb * 2
    chi_raw = np.zeros((nfreq, Nx * Ny * Nz, nd_so, nd_so), dtype=complex)
    out = sc_io._expand_flex_chi(chi_raw, norb, Nx, Ny, Nz, convention="kuroki")
    assert isinstance(out, np.ndarray)
    assert type(out).__module__ == "numpy"


def test_check_memory_aborts_over_limit():
    from hwave.solver.eliashberg import dynamic as ed
    with pytest.raises(MemoryError, match="mem_limit_gb"):
        ed.check_memory(norb=2, Nk=1024, nmat=512, mem_limit_gb=0.01)
    ed.check_memory(norb=1, Nk=4, nmat=8, mem_limit_gb=0)  # disabled: no raise


def test_memory_guard_runs_before_loading(monkeypatch):
    """The memory guard must abort BEFORE _load_flex_susceptibilities_full
    allocates the full-frequency chi/green arrays (fail-before-allocating):
    a too-tight mem_limit must raise MemoryError without the loader running."""
    from hwave.solver.eliashberg import io as sc_io
    from hwave.solver.eliashberg import dynamic as ed
    called = {"loaded": False}

    def _must_not_run(*args, **kwargs):
        called["loaded"] = True
        raise AssertionError("loader ran before the memory guard")

    monkeypatch.setattr(sc_io, "_load_flex_susceptibilities_full", _must_not_run)

    inp = {"mode": {"param": {"Nmat": 512}},
           "file": {"output": {"path_to_output": "."}},
           "eliashberg": {"chi0q_mode": "flex", "mem_limit_gb": 0.01}}
    with pytest.raises(MemoryError, match="mem_limit_gb"):
        ed.load_flex_chi_dynamic(inp, 2, 8, 8, 1)
    assert called["loaded"] is False


def test_dynamic_vertex_matches_static_per_frequency():
    from hwave.solver.eliashberg import vertex as sc_vertex
    from hwave.solver.eliashberg import dynamic as ed
    norb, Nx, Ny, Nz, nmat = 1, 2, 2, 1, 4
    nd = norb*norb
    rng = np.random.default_rng(5)
    chis_w = rng.standard_normal((Nx, Ny, Nz, nd, nd, nmat)) + 0j
    chic_w = rng.standard_normal((Nx, Ny, Nz, nd, nd, nmat)) + 0j
    U = rng.standard_normal((norb, norb, Nx, Ny, Nz)) + 0j
    inter_k = {"CoulombIntra": U}
    Vw = ed.compute_vertices_flex_dynamic(chis_w, chic_w, inter_k, norb,
                                          Nx, Ny, Nz, pairing_type="singlet",
                                          convention="kuroki")
    # compare frequency l against the static routine fed that single slice
    for l in range(nmat):
        Vstat = sc_vertex._compute_vertices_flex(chis_w[..., l], chic_w[..., l], inter_k,
                                          norb, Nx, Ny, Nz, pairing_type="singlet",
                                          convention="kuroki")
        assert np.allclose(Vw[..., l], Vstat, atol=1e-12)


def test_kernel_single_k_matches_dense_freq_operator():
    from hwave.solver.eliashberg import dynamic as ed
    from hwave.solver import matsubara as ms
    norb, Nx, Ny, Nz, nmat = 1, 1, 1, 1, 4
    beta = 8.0
    rng = np.random.default_rng(7)
    V = (rng.standard_normal((1, 1, 1, 1, Nx, Ny, Nz, nmat))
         + 1j*rng.standard_normal((1, 1, 1, 1, Nx, Ny, Nz, nmat)))
    G2 = (rng.standard_normal((1, 1, 1, 1, Nx, Ny, Nz, nmat))
          + 1j*rng.standard_normal((1, 1, 1, 1, Nx, Ny, Nz, nmat)))
    phi = (rng.standard_normal((1, 1, Nx, Ny, Nz, nmat))
           + 1j*rng.standard_normal((1, 1, Nx, Ny, Nz, nmat)))
    out = ed.eliashberg_kernel_dynamic(V, G2, phi, norb, beta)
    # dense freq operator at single k (q=0): -(1/1) Bfi diag(Vtau) Bf diag(G2) phi
    I = np.eye(nmat, dtype=complex)
    Bf = np.stack([ms.fermion_to_tau(I[i], axis=0) for i in range(nmat)], 1)
    Bfi = np.stack([ms.tau_to_fermion(I[i], axis=0) for i in range(nmat)], 1)
    Bb = np.stack([ms.boson_to_tau(I[i], axis=0) for i in range(nmat)], 1)
    Vtau = Bb @ V.reshape(nmat)
    op = -(Bfi @ (Vtau[:, None] * Bf) * G2.reshape(nmat)[None, :])
    expected = (op @ phi.reshape(nmat)).reshape(1, 1, Nx, Ny, Nz, nmat)
    assert np.allclose(out, expected, atol=1e-10)


def test_kernel_precomputed_vertex_rt_matches():
    """The pairing vertex's (q, i nu) -> (r, tau) transform is phi-independent,
    so it can be hoisted out of the power-iteration/Arnoldi matvec: applying
    the kernel with the precomputed real-space/tau vertex (``Vs_rt``) must
    match the plain call that transforms ``Vs_q_w`` internally. (Comparison is
    at fp64 round-off, not bit-identity: numpy's FFT/einsum results vary in
    the last bits with buffer alignment, so even two identical kernel calls
    are not bit-reproducible.)"""
    from hwave.solver.eliashberg import dynamic as ed
    norb, Nx, Ny, Nz, nmat = 2, 2, 2, 1, 8
    beta = 7.0
    rng = np.random.default_rng(23)

    def rc(shape):
        return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)

    V_w = rc((norb, norb, norb, norb, Nx, Ny, Nz, nmat))
    G2_w = rc((norb, norb, norb, norb, Nx, Ny, Nz, nmat))
    phi = rc((norb, norb, Nx, Ny, Nz, nmat))

    ref = ed.eliashberg_kernel_dynamic(V_w, G2_w, phi, norb, beta)
    V_rt = ed.vertex_qw_to_rt(V_w)
    out = ed.eliashberg_kernel_dynamic(None, G2_w, phi, norb, beta,
                                       Vs_rt=V_rt)
    np.testing.assert_allclose(out, ref, rtol=1e-12, atol=1e-12)


def test_kernel_fft_workers_matches_serial():
    """The scipy-parallel spatial FFT path (workers=-1) matches the serial
    numpy path to machine precision. (scipy's FFT backend may differ from
    numpy's in the last bits, hence allclose rather than bit equality.)"""
    from hwave.solver.eliashberg import dynamic as ed
    if ed._SFFT is None:
        pytest.skip("scipy.fft unavailable")
    norb, Nx, Ny, Nz, nmat = 2, 1, 8, 8, 8
    rng = np.random.default_rng(31)

    def rc(shape):
        return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)

    V = rc((norb, norb, norb, norb, Nx, Ny, Nz, nmat))
    G2 = rc((norb, norb, norb, norb, Nx, Ny, Nz, nmat))
    phi = rc((norb, norb, Nx, Ny, Nz, nmat))
    serial = ed.eliashberg_kernel_dynamic(
        None, G2, phi, norb, 5.0,
        Vs_rt=ed.vertex_qw_to_rt(V, workers=1), workers=1)
    par = ed.eliashberg_kernel_dynamic(
        None, G2, phi, norb, 5.0,
        Vs_rt=ed.vertex_qw_to_rt(V, workers=-1), workers=-1)
    assert np.max(np.abs(serial - par)) < 1e-11


def test_frequency_inner_is_full_vdot():
    from hwave.solver.eliashberg import dynamic as ed
    rng = np.random.default_rng(11)
    a = rng.standard_normal((2, 2, 2, 2, 1, 3)) + 1j*rng.standard_normal((2, 2, 2, 2, 1, 3))
    b = rng.standard_normal(a.shape) + 1j*rng.standard_normal(a.shape)
    assert np.isclose(ed.frequency_inner(a, b), np.vdot(a, b))


@pytest.mark.parametrize("norb", [1, 2])
def test_g2_dynamic_sums_to_static(norb):
    from hwave.solver.eliashberg import kernel as sc_kernel
    from hwave.solver.eliashberg import dynamic as ed
    Nx, Ny, Nz, nmat = 2, 2, 1, 8
    rng = np.random.default_rng(6)
    # uniquely-populated (non-symmetric in orbital) green so an l-axis
    # transposition cannot pass the norb=2 case
    green = (rng.standard_normal((norb, norb, Nx, Ny, Nz, nmat))
             + 1j*rng.standard_normal((norb, norb, Nx, Ny, Nz, nmat)))
    beta = 10.0
    g2w = ed.calc_g2_dynamic(green, beta)
    assert g2w.shape == (norb, norb, norb, norb, Nx, Ny, Nz, nmat)
    # tail=False: the summand pin is about the shared construction, and the
    # static tail correction (issue #86) is a property of the frequency SUM,
    # which the dynamic path never takes.
    g2_static = sc_kernel._calc_g2(green, beta, tail=False)
    assert np.allclose(g2w.sum(axis=-1), g2_static, atol=1e-12)
    # component check (independent of the sum): reproduce a single element
    green_inv = np.roll(green[:, :, ::-1, ::-1, ::-1, ::-1], (1, 1, 1), (2, 3, 4))
    l2, l5, l3, l6, k, n = 0, min(1, norb-1), min(1, norb-1), 0, 3, 5
    kx, ky, kz = 1, 0, 0
    assert np.isclose(
        g2w[l2, l5, l3, l6, kx, ky, kz, n],
        green[l2, l5, kx, ky, kz, n] * green_inv[l3, l6, kx, ky, kz, n] / beta,
        atol=1e-12)


def _write_geom_transfer_coulomb(input_dir, norb=1, imag_x=0.0):
    import os
    os.makedirs(input_dir, exist_ok=True)
    with open(os.path.join(input_dir, "geom.dat"), "w") as f:
        f.write("1.0 0.0 0.0\n0.0 1.0 0.0\n0.0 0.0 1.0\n")
        f.write("{}\n".format(norb))
        for _ in range(norb):
            f.write("0.0 0.0 0.0\n")
    with open(os.path.join(input_dir, "transfer.dat"), "w") as f:
        f.write("Transfer\n{}\n5\n 1 1 1 1 1\n".format(norb))
        for orb in range(norb):
            f.write("  1  0  0  {0}  {0}  1.0 {1}\n".format(orb + 1, imag_x))
            f.write(" -1  0  0  {0}  {0}  1.0 {1}\n".format(orb + 1, -imag_x))
            f.write("  0  1  0  {0}  {0}  1.0 0.0\n".format(orb + 1))
            f.write("  0 -1  0  {0}  {0}  1.0 0.0\n".format(orb + 1))
    with open(os.path.join(input_dir, "coulombintra.dat"), "w") as f:
        f.write("CoulombIntra\n{}\n1\n 1\n".format(norb))
        for orb in range(norb):
            f.write("  0  0  0  {0}  {0}  2.0 0.0\n".format(orb + 1))


def test_solve_dynamic_smoke_returns_finite_lambda(tmp_path):
    """End-to-end smoke: solve_dynamic runs on a tiny generated FLEX fixture
    and returns a finite leading eigenvalue. (Full static-limit / dense-oracle
    acceptance is Task 7.) The ARPACK solver is used: on this random
    fixture no power iteration converges, and a non-converged iteration
    reports NaN (``test_outputs_written``)."""
    import os
    from hwave.solver.eliashberg import dynamic as ed
    input_dir = str(tmp_path / "input")
    output_dir = str(tmp_path / "output")
    os.makedirs(output_dir, exist_ok=True)
    _write_geom_transfer_coulomb(input_dir, norb=1)
    m = _write_symmetric_flex_fixture(tmp_path / "output", nmat=8)

    inp = {
        "mode": {"param": {"T": 0.5, "CellShape": [2, 2, 1],
                           "SubShape": [1, 1, 1], "Nmat": m["nmat"],
                           "filling": 0.5}},
        "file": {"input": {"interaction": {
                    "path_to_input": input_dir,
                    "Geometry": "geom.dat", "Transfer": "transfer.dat",
                    "CoulombIntra": "coulombintra.dat"}},
                 "output": {"path_to_output": output_dir}},
        "eliashberg": {"chi0q_mode": "flex", "frequency": "dynamic",
                       "solver_mode": "eigenvalue", "num_eigenvalues": 4},
    }
    lam = ed.solve_dynamic(inp)
    assert np.isfinite(lam)
    assert os.path.exists(os.path.join(output_dir, "eigenvalue.dat"))
    assert os.path.exists(os.path.join(output_dir, "gap_dynamic.npz"))
    assert bool(np.load(os.path.join(output_dir, "gap_dynamic.npz"))
                ["eigen_converged"]) is True


def test_spectral_shift_forwarded_through_solve_dynamic(tmp_path, monkeypatch):
    """[eliashberg] spectral_shift must plumb through solve_dynamic into
    sc._solve_leading (the arnoldi eigenvalue path)."""
    import os
    from hwave.solver.eliashberg import eigen as sc_eigen
    from hwave.solver.eliashberg import dynamic as ed
    input_dir = str(tmp_path / "input")
    output_dir = str(tmp_path / "output")
    os.makedirs(output_dir, exist_ok=True)
    _write_geom_transfer_coulomb(input_dir, norb=1)
    m = _write_flex_fixture(tmp_path / "output", nmat=8, norb=1, Nx=2, Ny=2, Nz=1)

    captured = {}
    real_solve = sc_eigen._solve_leading

    def spy(*args, **kwargs):
        captured["spectral_shift"] = kwargs.get("spectral_shift")
        return real_solve(*args, **kwargs)
    monkeypatch.setattr(sc_eigen, "_solve_leading", spy)

    inp = {
        "mode": {"param": {"T": 0.5, "CellShape": [2, 2, 1],
                           "SubShape": [1, 1, 1], "Nmat": m["nmat"],
                           "filling": 0.5}},
        "file": {"input": {"interaction": {
                    "path_to_input": input_dir,
                    "Geometry": "geom.dat", "Transfer": "transfer.dat",
                    "CoulombIntra": "coulombintra.dat"}},
                 "output": {"path_to_output": output_dir}},
        "eliashberg": {"chi0q_mode": "flex", "frequency": "dynamic",
                       "solver_mode": "eigenvalue", "eigenvalue_method": "arnoldi",
                       "num_eigenvalues": 4, "spectral_shift": "auto"},
    }
    ed.solve_dynamic(inp)
    assert captured.get("spectral_shift") == "auto"


def test_iteration_spectral_shift_labels_eigenvalue_dat(tmp_path):
    """Review fix I-2 and the non-convergence contract: on the dynamic
    solver_mode='iteration' path the eigenvalue.dat file itself must say what
    its number is. This fixture does not converge in max_iter=50 steps -- with
    the default spectral_shift ("auto") or without one ("none") -- so the
    number is NaN, ``eigen_converged=false`` is recorded, and the note says
    it is NOT an eigenvalue; it never claims a VALIDATED signed eigenvalue."""
    import os
    from hwave.solver.eliashberg import dynamic as ed
    input_dir = str(tmp_path / "input")
    output_dir = str(tmp_path / "output")
    os.makedirs(output_dir, exist_ok=True)
    _write_geom_transfer_coulomb(input_dir, norb=1)
    m = _write_flex_fixture(tmp_path / "output", nmat=8, norb=1, Nx=2, Ny=2, Nz=1)

    base_config = {
        "mode": {"param": {"T": 0.5, "CellShape": [2, 2, 1],
                           "SubShape": [1, 1, 1], "Nmat": m["nmat"],
                           "filling": 0.5}},
        "file": {"input": {"interaction": {
                    "path_to_input": input_dir,
                    "Geometry": "geom.dat", "Transfer": "transfer.dat",
                    "CoulombIntra": "coulombintra.dat"}},
                 "output": {"path_to_output": output_dir}},
        "eliashberg": {"chi0q_mode": "flex", "frequency": "dynamic",
                       "solver_mode": "iteration", "max_iter": 50},
    }

    for shift, label in ((None, "spectral_shift='auto'"),
                         ("none", "no spectral_shift")):
        config = dict(base_config)
        config["eliashberg"] = dict(base_config["eliashberg"])
        if shift is not None:
            config["eliashberg"]["spectral_shift"] = shift
        lam = ed.solve_dynamic(config)
        assert np.isnan(lam)
        with open(os.path.join(output_dir, "eigenvalue.dat")) as f:
            content = f.read()
        # the [eliashberg] keys are read in any case (issue #345)
        config["eliashberg"] = {k.title(): v
                                for k, v in config["eliashberg"].items()}
        assert np.isnan(ed.solve_dynamic(config))
        with open(os.path.join(output_dir, "eigenvalue.dat")) as f:
            assert f.read() == content
        assert "# eigen_converged=false" in content
        assert label in content
        assert "NOT an eigenvalue" in content
        assert "VALIDATED" not in content
        values = [l for l in content.splitlines() if not l.startswith("#")]
        assert np.isnan(float(values[0]))


def test_kernel_cupy_matches_numpy():
    """The dynamic kernel applied to cupy arrays (GPU) must reproduce the
    numpy result to fp64 round-off, and stay on the device."""
    cupy = gpu_or_skip()
    from hwave.solver.eliashberg import dynamic as ed
    norb, Nx, Ny, Nz, nmat = 2, 4, 2, 1, 8
    beta = 7.0
    rng = np.random.default_rng(29)

    def rc(shape):
        return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)

    V_w = rc((norb, norb, norb, norb, Nx, Ny, Nz, nmat))
    G2_w = rc((norb, norb, norb, norb, Nx, Ny, Nz, nmat))
    phi = rc((norb, norb, Nx, Ny, Nz, nmat))

    ref = ed.eliashberg_kernel_dynamic(V_w, G2_w, phi, norb, beta)

    V_rt_g = ed.vertex_qw_to_rt(cupy.asarray(V_w))
    assert isinstance(V_rt_g, cupy.ndarray)
    out_g = ed.eliashberg_kernel_dynamic(None, cupy.asarray(G2_w),
                                         cupy.asarray(phi), norb, beta,
                                         Vs_rt=V_rt_g)
    assert isinstance(out_g, cupy.ndarray)
    np.testing.assert_allclose(cupy.asnumpy(out_g), ref, atol=1e-10)
    # a host-side (numpy) trial gap must also be accepted (the iterative
    # solvers hand the matvec numpy vectors)
    out_h = ed.eliashberg_kernel_dynamic(None, cupy.asarray(G2_w),
                                         phi, norb, beta, Vs_rt=V_rt_g)
    np.testing.assert_allclose(cupy.asnumpy(out_h), ref, atol=1e-10)


def _dynamic_input_dict(input_dir, output_dir, nmat, extra_eliashberg=None):
    # ARPACK: on this random fixture no power iteration converges (it would
    # report NaN), and these tests compare finite eigenvalues
    eli = {"chi0q_mode": "flex", "frequency": "dynamic",
           "solver_mode": "eigenvalue", "num_eigenvalues": 4}
    if extra_eliashberg:
        eli.update(extra_eliashberg)
    return {
        "mode": {"param": {"T": 0.5, "CellShape": [2, 2, 1],
                           "SubShape": [1, 1, 1], "Nmat": nmat,
                           "filling": 0.5}},
        "file": {"input": {"interaction": {
                    "path_to_input": input_dir,
                    "Geometry": "geom.dat", "Transfer": "transfer.dat",
                    "CoulombIntra": "coulombintra.dat"}},
                 "output": {"path_to_output": output_dir}},
        "eliashberg": eli,
    }


def test_solve_dynamic_gpu_falls_back_without_cupy(tmp_path, monkeypatch,
                                                   caplog):
    """[eliashberg] gpu=true on a machine without CuPy must warn and produce
    the identical result via the numpy path."""
    import os
    import logging
    from hwave.solver import backend
    from hwave.solver.eliashberg import dynamic as ed
    input_dir = str(tmp_path / "input")
    output_dir = str(tmp_path / "output")
    os.makedirs(output_dir, exist_ok=True)
    _write_geom_transfer_coulomb(input_dir, norb=1)
    m = _write_symmetric_flex_fixture(tmp_path / "output", nmat=8)

    lam_cpu = ed.solve_dynamic(
        _dynamic_input_dict(input_dir, output_dir, m["nmat"]))

    def _no_cupy():
        raise ImportError("No module named 'cupy'")

    monkeypatch.setattr(backend, "_import_cupy", _no_cupy)
    with caplog.at_level(logging.WARNING, logger="qlms"):
        lam_gpu_flag = ed.solve_dynamic(
            _dynamic_input_dict(input_dir, output_dir, m["nmat"],
                                extra_eliashberg={"gpu": True}))
    assert any("cupy" in rec.message.lower() for rec in caplog.records)
    assert np.isclose(lam_gpu_flag, lam_cpu, atol=1e-12)


def test_solve_dynamic_gpu_end_to_end_matches_cpu(tmp_path):
    """gpu=true with a real CUDA device must reproduce the CPU lambda."""
    cupy = gpu_or_skip()
    import os
    from hwave.solver.eliashberg import dynamic as ed
    input_dir = str(tmp_path / "input")
    output_dir = str(tmp_path / "output")
    os.makedirs(output_dir, exist_ok=True)
    _write_geom_transfer_coulomb(input_dir, norb=1)
    # a channel-conserving archive: the run has a channel leader to compare
    m = _write_symmetric_flex_fixture(tmp_path / "output", nmat=8)

    lam_cpu = ed.solve_dynamic(
        _dynamic_input_dict(input_dir, output_dir, m["nmat"]))
    lam_gpu = ed.solve_dynamic(
        _dynamic_input_dict(input_dir, output_dir, m["nmat"],
                            extra_eliashberg={"gpu": True}))
    assert np.isfinite(lam_cpu)
    assert np.isclose(lam_gpu, lam_cpu, atol=1e-10)


def test_solve_dynamic_requires_green(tmp_path):
    """green_w=None (missing green.npz) must fail-fast with a clear message,
    not an AttributeError (Task 3 review gap / spec section 9)."""
    import os
    from hwave.solver.eliashberg import dynamic as ed
    input_dir = str(tmp_path / "input")
    output_dir = str(tmp_path / "output")
    os.makedirs(output_dir, exist_ok=True)
    _write_geom_transfer_coulomb(input_dir, norb=1)
    m = _write_flex_fixture(tmp_path / "output", nmat=8, norb=1, Nx=2, Ny=2, Nz=1)
    os.remove(os.path.join(output_dir, "green.npz"))  # drop the dressed Green

    inp = {
        "mode": {"param": {"T": 0.5, "CellShape": [2, 2, 1],
                           "SubShape": [1, 1, 1], "Nmat": m["nmat"],
                           "filling": 0.5}},
        "file": {"input": {"interaction": {
                    "path_to_input": input_dir,
                    "Geometry": "geom.dat", "Transfer": "transfer.dat",
                    "CoulombIntra": "coulombintra.dat"}},
                 "output": {"path_to_output": output_dir}},
        "eliashberg": {"chi0q_mode": "flex", "frequency": "dynamic"},
    }
    with pytest.raises(ValueError, match="green.npz"):
        ed.solve_dynamic(inp)


# ---------------------------------------------------------------------------
# Task 7: acceptance tests (convention pins), gauge, and outputs
# ---------------------------------------------------------------------------

def _dense_operator(matvec, vec_size, dtype=complex):
    """Reconstruct the dense matrix of a linear ``matvec`` (flat->flat) by
    applying it to each unit basis vector (one column per call)."""
    K = np.empty((vec_size, vec_size), dtype=dtype)
    e = np.zeros(vec_size, dtype=dtype)
    for j in range(vec_size):
        e[:] = 0.0
        e[j] = 1.0
        K[:, j] = matvec(e)
    return K


@pytest.mark.parametrize("norb", [1, 2])
def test_static_limit_matvec_multi_k(norb):
    """PRIMARY convention pin (independent of the dynamic kernel's own
    self-consistency): on a NON-symmetric mesh (Nx=4, Ny=2) the frequency-flat
    limit of ``eliashberg_kernel_dynamic`` must reproduce, component-by-
    component, the STATIC kernel ``sc._eliashberg_kernel_fft`` evaluated with
    ``G2_static = sum_n G2_w``. This pins the spatial fold and the -(1/N)
    normalization against the static reference, not against a self-extraction.
    Nk=1 would hide both the fold and the 1/N, so the mesh must be multi-k and
    non-symmetric (q = k - k' is then not self-symmetric).

    The ``norb=2`` case additionally pins the multi-orbital orbital einsums
    (``'iljmxyzn,lmxyzn->ijxyzn'`` and ``'abcdxyzt,bcxyzt->adxyzt'``) against the
    INDEPENDENT static 4-index kernel. Because ``V0``/``G2`` are drawn from
    distinct random complex values per orbital-index combination (never
    symmetrized), they are NOT invariant under the orbital-index swaps those
    einsums perform, so an accidental orbital transposition would change the
    result and fail this assertion."""
    from hwave.solver.eliashberg import kernel as sc_kernel
    from hwave.solver.eliashberg import dynamic as ed
    Nx, Ny, Nz, nmat = 4, 2, 1, 4
    beta = 7.0  # unused by the kernel; G2 is passed raw to both paths
    rng = np.random.default_rng(20 + norb)

    def rc(shape):
        return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)

    # frequency-flat vertex: build one bosonic slice, broadcast across nmat.
    # ORBITAL-NON-SYMMETRIC: each (l1,l2,l3,l4) combo gets an independent random
    # value, so an accidental orbital transposition WOULD change the result.
    V0 = rc((norb, norb, norb, norb, Nx, Ny, Nz))            # (l1,l2,l3,l4,q)
    V_w = np.broadcast_to(V0[..., np.newaxis],
                          V0.shape + (nmat,)).copy()
    # frequency-resolved pair bubble (varies with n on purpose), also
    # orbital-non-symmetric
    G2_w = rc((norb, norb, norb, norb, Nx, Ny, Nz, nmat))
    # frequency-flat trial gap
    phi0 = rc((norb, norb, Nx, Ny, Nz))                      # (l1,l2,k)
    phi_w = np.broadcast_to(phi0[..., np.newaxis],
                            phi0.shape + (nmat,)).copy()

    out = ed.eliashberg_kernel_dynamic(V_w, G2_w, phi_w, norb, beta)

    # (i) the output must be frequency-flat
    assert np.max(np.abs(out - out[..., :1])) < 1e-10, \
        "frequency-flat input did not give a frequency-flat output"

    # (ii) each frequency slice equals the static matvec with G2_static
    G2_static = G2_w.sum(axis=-1)                            # sum over n
    static_out = sc_kernel._eliashberg_kernel_fft(V0, G2_static, phi0, norb)
    for n in range(nmat):
        assert np.max(np.abs(out[..., n] - static_out)) < 1e-10, \
            "dynamic kernel does not match the static kernel in the flat limit"


@pytest.mark.parametrize("norb,Nx,Ny,Nz,nmat", [
    (1, 2, 2, 1, 4),   # dense oracle, norb=1
    (2, 2, 1, 1, 2),   # dense oracle, norb=2 (catches orbital transposition)
])
def test_dense_oracle(norb, Nx, Ny, Nz, nmat):
    """Build the dense operator column-by-column by applying
    ``eliashberg_kernel_dynamic`` to unit basis vectors, take its full spectrum
    with ``scipy.linalg.eig``, and assert the leading eigenvalue (largest real
    part, per ``sc._order_eigenpairs``) equals the shared driver's leading
    eigenvalue. Uses a NONZERO-nu synthetic vertex so the tau-product frequency
    structure is exercised. norb=2 catches an orbital-index transposition."""
    import scipy.linalg
    from hwave.solver.eliashberg import eigen as sc_eigen
    from hwave.solver.eliashberg import dynamic as ed
    from scipy.sparse.linalg import LinearOperator
    rng = np.random.default_rng(31 + norb)
    beta = 5.0

    def rc(shape):
        return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)

    V_w = rc((norb, norb, norb, norb, Nx, Ny, Nz, nmat))   # nonzero-nu vertex
    G2_w = rc((norb, norb, norb, norb, Nx, Ny, Nz, nmat))
    Nk = Nx * Ny * Nz
    gap_shape = (norb, norb, Nx, Ny, Nz, nmat)
    vec_size = norb * norb * Nk * nmat

    def _matvec(x):
        return ed.eliashberg_kernel_dynamic(
            V_w, G2_w, x.reshape(gap_shape), norb, beta).ravel()

    # dense operator + full spectrum
    K = _dense_operator(_matvec, vec_size)
    dense_vals = scipy.linalg.eig(K, right=False)
    dense_leading = dense_vals[np.argmax(dense_vals.real)]

    # shared driver (same path solve_dynamic uses for the eigenvalue family)
    op = LinearOperator((vec_size, vec_size), matvec=_matvec, dtype=complex)
    lam, _, info = sc_eigen._solve_leading(
        lambda: (op, vec_size), vec_size, "arnoldi",
        num_eigenvalues=vec_size - 2)

    assert np.isclose(lam, dense_leading, atol=1e-10), \
        "driver leading eigenvalue {} != dense leading {}".format(
            lam, dense_leading)


@pytest.mark.parametrize("solver_mode", ["arnoldi", "shift-invert-gmres"])
def test_solve_leading_tiny_operator_uses_dense_fallback(solver_mode):
    """ARPACK cannot handle LinearOperator eigenproblems with k >= N - 1.
    The smallest dynamic grid has vec_size=2, so the shared eigenvalue driver
    must use a dense fallback instead of calling eigs."""
    from hwave.solver.eliashberg import eigen as sc_eigen
    from scipy.sparse.linalg import LinearOperator

    dense = np.array([[2.0, 0.0],
                      [0.0, -3.0]], dtype=complex)
    op = LinearOperator((2, 2), matvec=lambda x: dense @ x, dtype=complex)

    lam, vec, info = sc_eigen._solve_leading(
        lambda: (op, 2), 2, solver_mode, num_eigenvalues=10)

    assert np.isclose(lam, 2.0)
    assert info["eigenvalues"].shape == (2,)
    assert np.allclose(dense @ vec, lam * vec)


def test_analytic_flat_diagonal():
    """Closed-form pin: a frequency-flat, orbital-diagonal, k-uniform vertex V0
    with a k-uniform (but frequency-resolved) diagonal pair bubble G2(n) makes
    the k-space kernel rank-one; its single nonzero eigenvalue is the uniform
    gap with lambda = -V0 * sum_n G2(n). (The 1/N spatial fold is cancelled by
    the sum over the Nk-fold uniform mesh.) Assert the driver reproduces it."""
    from hwave.solver.eliashberg import eigen as sc_eigen
    from hwave.solver.eliashberg import dynamic as ed
    from scipy.sparse.linalg import LinearOperator
    norb, Nx, Ny, Nz, nmat = 1, 2, 2, 1, 4
    beta = 3.0
    Nk = Nx * Ny * Nz
    rng = np.random.default_rng(42)

    v0 = -1.3 + 0.0j                                    # real vertex value
    g = rng.standard_normal(nmat) + 1j * rng.standard_normal(nmat)  # G2(n)
    # V frequency-flat, k-uniform, orbital-diagonal (norb=1 => scalar)
    V_w = np.full((norb, norb, norb, norb, Nx, Ny, Nz, nmat), v0, dtype=complex)
    # G2 k-uniform, frequency-resolved
    G2_w = np.empty((norb, norb, norb, norb, Nx, Ny, Nz, nmat), dtype=complex)
    for n in range(nmat):
        G2_w[..., n] = g[n]

    gap_shape = (norb, norb, Nx, Ny, Nz, nmat)
    vec_size = norb * norb * Nk * nmat

    def _matvec(x):
        return ed.eliashberg_kernel_dynamic(
            V_w, G2_w, x.reshape(gap_shape), norb, beta).ravel()

    op = LinearOperator((vec_size, vec_size), matvec=_matvec, dtype=complex)
    lam, _, _ = sc_eigen._solve_leading(
        lambda: (op, vec_size), vec_size, "arnoldi",
        num_eigenvalues=vec_size - 2)

    lam_expected = -v0 * g.sum()
    assert np.isclose(lam, lam_expected, atol=1e-9), \
        "analytic lambda mismatch: {} vs {}".format(lam, lam_expected)


def test_gauge_deterministic():
    """_fix_gauge is invariant to a random global phase: L2-normalize over all
    components, then rotate so the largest-|magnitude| component is real-
    positive (lexicographic tie-break). Applying an arbitrary phase before
    _fix_gauge must reproduce the same array."""
    from hwave.solver.eliashberg import dynamic as ed
    rng = np.random.default_rng(77)
    phi = (rng.standard_normal((2, 2, 3, 2, 1, 4))
           + 1j * rng.standard_normal((2, 2, 3, 2, 1, 4)))

    a = ed._fix_gauge(phi)
    theta = 1.2345
    b = ed._fix_gauge(np.exp(1j * theta) * phi)
    assert np.allclose(a, b, atol=1e-12)

    # gauge property: unit norm, and the largest-|magnitude| entry is real>0
    assert np.isclose(np.linalg.norm(a), 1.0, atol=1e-12)
    flat = a.ravel()
    piv = flat[np.argmax(np.abs(flat))]
    assert piv.real > 0 and abs(piv.imag) < 1e-12

    # explicit equal-magnitude tie-break: two components share the exact max
    # magnitude (|1.0| == |1j| == 1); the argmax-first rule must pick the FIRST
    # in C-order ravel and make IT real-positive (deterministically).
    tie = np.zeros((2, 2, 1, 1, 1, 1), dtype=complex)
    tie[0, 0, 0, 0, 0, 0] = 1.0    # C-order index 0 (first tied component)
    tie[0, 1, 0, 0, 0, 0] = 1j     # C-order index 1 (second tied component)
    g = ed._fix_gauge(tie)
    # deterministic under a global phase rotation
    g2 = ed._fix_gauge(np.exp(1j * 0.7) * tie)
    assert np.allclose(g, g2, atol=1e-12)
    gflat = g.ravel()
    # the FIRST tied component was made real-positive
    assert gflat[0].real > 0 and abs(gflat[0].imag) < 1e-12
    # and it is (one of) the max-|magnitude| entries
    assert np.isclose(abs(gflat[0]), np.max(np.abs(gflat)), atol=1e-12)


def test_outputs_written(tmp_path):
    """solve_dynamic writes gap_dynamic.npz (with the required metadata keys)
    and a gap.dat whose first line starts with '#' and marks frequency=dynamic."""
    import os
    from hwave.solver.eliashberg import dynamic as ed
    input_dir = str(tmp_path / "input")
    output_dir = str(tmp_path / "output")
    os.makedirs(output_dir, exist_ok=True)
    _write_geom_transfer_coulomb(input_dir, norb=1)
    m = _write_flex_fixture(tmp_path / "output", nmat=8, norb=1, Nx=2, Ny=2, Nz=1)

    inp = {
        "mode": {"param": {"T": 0.5, "CellShape": [2, 2, 1],
                           "SubShape": [1, 1, 1], "Nmat": m["nmat"],
                           "filling": 0.5}},
        "file": {"input": {"interaction": {
                    "path_to_input": input_dir,
                    "Geometry": "geom.dat", "Transfer": "transfer.dat",
                    "CoulombIntra": "coulombintra.dat"}},
                 "output": {"path_to_output": output_dir}},
        "eliashberg": {"chi0q_mode": "flex", "frequency": "dynamic",
                       "pairing_type": "singlet",
                       "solver_mode": "iteration", "max_iter": 50},
    }
    lam = ed.solve_dynamic(inp)
    # no power iteration converges on this random fixture: the run reports
    # NaN and says so in every output (the gap is the last iterate)
    assert np.isnan(lam)

    npz = np.load(os.path.join(output_dir, "gap_dynamic.npz"))
    assert set(npz.files) == {
        "gap", "iomega", "T", "pairing_type", "frequency",
        "eigenvalue", "axis_order", "normalization",
        "momentum_convention", "gap_sector_weights",
        "gap_sector_labels", "sector_selection",
        "eigenvalue_selection", "eigen_converged"}, \
        "unexpected gap_dynamic.npz key set: {}".format(sorted(npz.files))
    # the iteration path records its selection criterion (issue #202)
    assert str(npz["eigenvalue_selection"]) == "iteration"
    assert bool(npz["eigen_converged"]) is False
    assert np.isnan(float(npz["eigenvalue"]))
    # this synthetic archive does not conserve either parity, so the iteration
    # runs unprojected -- and says so
    assert str(npz["sector_selection"]) == "none"
    # the returned gap's composition over the four (k, frequency) sectors
    labels = [str(x) for x in npz["gap_sector_labels"]]
    assert labels == ["even_k_even_w", "odd_k_even_w", "even_k_odd_w",
                      "odd_k_odd_w"]
    weights = np.asarray(npz["gap_sector_weights"], dtype=float)
    assert np.isclose(weights.sum(), 1.0, atol=1e-10)
    # a 2x2x1 grid carries no odd-k function, so both odd-k sectors are empty
    # (this synthetic random archive does not commute with the frequency
    # reversal, so the iteration runs unprojected and the gap keeps an
    # odd-frequency admixture -- which is what the weights now record)
    assert weights[1] == 0.0 and weights[3] == 0.0
    recomputed = ed.gap_sector_weights(npz["gap"])
    assert np.allclose(weights, [recomputed[lab] for lab in labels], atol=1e-12)
    assert str(npz["frequency"]) == "dynamic"
    assert npz["iomega"].shape == (m["nmat"],)
    assert npz["gap"].shape == (1, 1, 2, 2, 1, m["nmat"])

    with open(os.path.join(output_dir, "gap.dat")) as fh:
        first = fh.readline()
    assert first.startswith("#")
    assert "frequency=dynamic" in first
    assert "eigen_converged=false" in first


# ---------------------------------------------------------------------------
# Task 8: slow end-to-end through the REAL FLEX pipeline + gap symmetry
# ---------------------------------------------------------------------------

def _run_real_flex(input_dir, output_dir, T, Nmat, cell_shape):
    """Drive a REAL FLEX solve through hwave.qlms.run so that genuine
    full-frequency chiq_s.npz / chiq_c.npz and a dressed green.npz are written
    to ``output_dir``. This is deliberately NOT the synthetic
    ``_write_flex_fixture`` (hand-written random npz) used by the fast smoke
    tests -- the e2e must exercise the actual FLEX self-consistency so the
    dynamic Eliashberg reads physically consistent susceptibilities and Green.
    ``green`` is named in [file.output] because FLEX only writes green.npz when
    an output key for it is present.
    """
    import hwave.qlms as qlms
    inp = {
        "mode": {"mode": "FLEX", "calc_scheme": "reduced",
                 "param": {"T": T, "mu": 0.0, "CellShape": cell_shape,
                           "SubShape": [1, 1, 1], "Nmat": Nmat,
                           "IterationMax": 300, "Mix": 0.2, "EPS": 6}},
        "file": {"input": {"path_to_input": "",
                           "interaction": {"path_to_input": input_dir,
                                           "Geometry": "geom.dat",
                                           "Transfer": "transfer.dat",
                                           "CoulombIntra": "coulombintra.dat"}},
                 "output": {"path_to_output": output_dir,
                            "chiq_s": "chiq_s", "chiq_c": "chiq_c",
                            "green": "green"}},
    }
    qlms.run(input_dict=inp)


def _eliashberg_input(input_dir, output_dir, T, Nmat, cell_shape, **eli):
    inp = {
        "mode": {"param": {"T": T, "CellShape": cell_shape,
                           "SubShape": [1, 1, 1], "Nmat": Nmat,
                           "filling": 0.5}},
        "file": {"input": {"interaction": {"path_to_input": input_dir,
                                           "Geometry": "geom.dat",
                                           "Transfer": "transfer.dat",
                                           "CoulombIntra": "coulombintra.dat"}},
                 "output": {"path_to_output": output_dir}},
        "eliashberg": {"chi0q_mode": "flex", "pairing_type": "singlet",
                       "solver_mode": "iteration", "max_iter": 300,
                       "spectral_shift": "none"},
    }
    inp["eliashberg"].update(eli)
    return inp


def _gauge_fix_k(vec):
    """Gauge-fix a flat complex gap-over-k vector the same way
    ``ed._fix_gauge`` does: L2-normalize, then rotate the largest-|amplitude|
    component to be real-positive (argmax gives the deterministic C-order
    tie-break). Both eigenvectors are only defined up to a complex scale, so
    this is required before any component-wise comparison."""
    v = np.asarray(vec).astype(complex, copy=True)
    nrm = np.linalg.norm(v)
    if nrm > 0:
        v /= nrm
    piv = v.ravel()[int(np.argmax(np.abs(v)))]
    if piv != 0:
        v /= (piv / abs(piv))
    return v


def _parse_static_gap(path, norb=1):
    """Parse sc._save_results' gap.dat (norb=1: kx ky kz Re Im per row) into a
    flat k-ordered complex vector, in the SAME (ix,iy,iz) C-order that both the
    static writer and the dynamic gap array use."""
    assert norb == 1
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.split()
            rows.append(complex(float(p[3]), float(p[4])))
    return np.array(rows)


def test_integral_float_num_eigenvalues_reaches_arpack_as_int(tmp_path, monkeypatch):
    """``num_eigenvalues = 4.0`` solves like ``4``: ARPACK, which can crash
    the interpreter on a float ``k``, only sees integers."""
    import os
    import hwave.sc as sc
    from hwave.solver.eliashberg import eigen
    input_dir, output_dir = str(tmp_path / "input"), str(tmp_path / "output")
    os.makedirs(output_dir)
    _write_geom_transfer_coulomb(input_dir, norb=1)
    _run_real_flex(input_dir, output_dir, 0.5, 8, [4, 4, 1])
    real, seen = eigen.eigs, []

    def eigs(*args, **kwargs):
        seen.append(kwargs["k"])
        assert type(kwargs["k"]) is int
        return real(*args, **kwargs)

    monkeypatch.setattr(eigen, "eigs", eigs)
    for frequency in ("static", "dynamic"):
        lam = []
        for value in (4, 4.0):
            seen.clear()
            lam.append(sc.calc_eliashberg(_eliashberg_input(
                input_dir, output_dir, 0.5, 8, [4, 4, 1], frequency=frequency,
                solver_mode="eigenvalue", num_eigenvalues=value)))
            assert 4 in seen
        np.testing.assert_allclose(lam[1], lam[0], rtol=1e-8)


@pytest.mark.slow
def test_end_to_end_dynamic_matches_static_symmetry(tmp_path):
    """Slow END-TO-END guarantee through the REAL FLEX pipeline.

    Unlike the fast smoke tests above (which feed a hand-written synthetic
    ``_write_flex_fixture``), this drives the ACTUAL FLEX solver:

      1. generate a tiny 1-orbital square-lattice Hubbard model (U=2.0),
      2. run a real FLEX solve via ``hwave.qlms.run`` -> genuine full-frequency
         ``chiq_s.npz`` / ``chiq_c.npz`` + dressed ``green.npz`` (nmat=8),
      3. run ``sc.calc_eliashberg`` STATIC (frequency omitted/"static") on that
         output -> lambda_static + static gap,
      4. run ``sc.calc_eliashberg`` DYNAMIC (frequency="dynamic") on the SAME
         output -> lambda_dynamic + gap_dynamic.npz,
      5. assert finite lambda, all output files exist, and the dynamic gap's
         low-|w_n| slice reproduces the static gap's k-space sign/nodal pattern.

    Grid/temperature: CellShape=[4,4,1] (Nk=16), Nmat=8, T=0.5, U=2.0. FLEX
    converges in well under a second at these sizes; this is the smallest grid
    that keeps a genuine k-structured gap (an anisotropic s-wave here, values
    ~0.97..1.0 over k) rather than a perfectly flat one.

    WHICH mode is compared: the unshifted power iteration (spectral_shift =
    "none"). The dominant eigenvalue of this repulsive kernel is NEGATIVE
    (static -0.93, the on-site s-wave mode), so both iterations stop on the
    sign-alternating two-cycle and report NaN with eigen_converged = false;
    the gap they write is the cycling iterate, i.e. the eigenvector of that
    dominant repulsive mode. The test therefore compares the DOMINANT mode of
    the static and dynamic kernels (the physical leading eigenvalues are
    nearly degenerate extended-s / d-wave modes on this tiny grid and are
    selected differently by the two kernels, so they are not comparable here).

    Gap-symmetry invariant (robustness vs. rigor):

      * Both the static gap phi_stat(k) and each central-frequency slice of the
        dynamic gap phi_dyn(k, iw_n) are eigenvectors defined only up to a
        complex scale, so each is independently gauge-fixed (``_gauge_fix_k``,
        same convention as ``ed._fix_gauge``) before comparison.
      * PRIMARY (the brief's invariant): the SIGN of every k-component whose
        |amplitude| exceeds 20% of the per-slice max must agree between static
        and dynamic. Thresholding on |amp| is what makes it robust -- the sign
        of a near-zero component is numerical noise, so a strict all-k
        elementwise-sign match would be brittle; the threshold keeps only the
        physically meaningful components. This still catches any k where the
        dynamic low-frequency limit would flip the pairing sign vs. the static
        solver (the classic s- vs d-wave nodal distinction).
      * SECONDARY (extra teeth, so the sign test is not vacuous on a nodeless
        gap): the gauge-fixed dynamic central slice must also lie within 5%
        relative-L2 of the static gap. The genuine frequency renormalization of
        the lowest-|w_n| slice is <1% at these parameters, so 5% is a wide
        margin against linear-algebra backend jitter yet fails on any gross
        k-structure corruption or a single-k sign flip (which would push the
        relative-L2 to O(1)).
      * The two central slices (n = Nmat//2-1 and Nmat//2) must be complex
        conjugates: phi(k,-w_n) = conj phi(k,w_n) is an exact symmetry of the
        linearized gap and holds here to ~1e-16.
    """
    import os
    import hwave.sc as sc

    input_dir = str(tmp_path / "input")
    output_dir = str(tmp_path / "output")
    os.makedirs(output_dir, exist_ok=True)
    _write_geom_transfer_coulomb(input_dir, norb=1)

    T = 0.5
    Nmat = 8
    cell_shape = [4, 4, 1]

    # --- Step 2: REAL FLEX solve -> full-frequency chiq_s/chiq_c + green ---
    _run_real_flex(input_dir, output_dir, T, Nmat, cell_shape)
    for fn in ("chiq_s.npz", "chiq_c.npz", "green.npz"):
        assert os.path.exists(os.path.join(output_dir, fn)), \
            "FLEX did not write {}".format(fn)
    # confirm the FLEX outputs carry the FULL frequency axis (nmat=8)
    assert np.load(os.path.join(output_dir, "chiq_s.npz"))["chiq_s"].shape[0] == Nmat
    assert np.load(os.path.join(output_dir, "green.npz"))["green"].shape[1] == Nmat

    # --- Step 3: STATIC Eliashberg on the real FLEX output ---
    # separate output filenames so the static run's own outputs survive the
    # dynamic run (which writes gap.dat / eigenvalue.dat).
    sc.calc_eliashberg(_eliashberg_input(
        input_dir, output_dir, T, Nmat, cell_shape,
        output_gap="gap_static.dat", output_eigenvalue="eigenvalue_static.dat"))
    assert os.path.exists(os.path.join(output_dir, "gap_static.dat"))
    assert os.path.exists(os.path.join(output_dir, "eigenvalue_static.dat"))
    gap_static = _gauge_fix_k(_parse_static_gap(
        os.path.join(output_dir, "gap_static.dat")))

    # --- Step 4: DYNAMIC Eliashberg on the SAME real FLEX output ---
    lam_dynamic = sc.calc_eliashberg(_eliashberg_input(
        input_dir, output_dir, T, Nmat, cell_shape, frequency="dynamic"))
    # the two-cycle of the negative dominant mode: no eigenvalue is reported
    assert np.isnan(lam_dynamic)
    assert os.path.exists(os.path.join(output_dir, "gap.dat"))
    assert os.path.exists(os.path.join(output_dir, "gap_dynamic.npz"))

    npz = np.load(os.path.join(output_dir, "gap_dynamic.npz"))
    assert bool(npz["eigen_converged"]) is False
    gap_dyn = npz["gap"]                        # (1, 1, Nx, Ny, Nz, nmat)
    assert gap_dyn.shape == (1, 1, 4, 4, 1, Nmat)
    assert str(npz["frequency"]) == "dynamic"

    # --- Step 5: gap-symmetry invariant on the two central Matsubara slices ---
    central = (Nmat // 2 - 1, Nmat // 2)
    slices = {}
    for n0 in central:
        gd = _gauge_fix_k(gap_dyn[0, 0, :, :, 0, n0].ravel())
        slices[n0] = gd

        # gauge-fixed slice is (numerically) real
        assert np.max(np.abs(gd.imag)) < 1e-8, \
            "dynamic central slice n0={} not real after gauge fix".format(n0)

        # PRIMARY: sign pattern agrees on the physically meaningful components
        thr = 0.2 * np.max(np.abs(gd))
        mask = np.abs(gd) > thr
        assert np.array_equal(np.sign(gd.real[mask]),
                              np.sign(gap_static.real[mask])), \
            ("dynamic (n0={}) and static gap sign patterns disagree on "
             "|amp|>20%max components".format(n0))

        # SECONDARY: normalized shapes agree within a wide margin
        rel = np.linalg.norm(gd - gap_static) / np.linalg.norm(gap_static)
        assert rel < 0.05, \
            ("dynamic (n0={}) central slice deviates {:.3%} from the static "
             "gap (>5%); k-structure not reproduced".format(n0, rel))

    # exact linearized-gap conjugation symmetry between the two central slices
    a = gap_dyn[0, 0, :, :, 0, central[0]].ravel()
    b = gap_dyn[0, 0, :, :, 0, central[1]].ravel()
    assert (np.linalg.norm(a - np.conj(b)) / np.linalg.norm(a)) < 1e-8, \
        "phi(k,-w_n) != conj phi(k,w_n) across the two central slices"


# ---------------------------------------------------------------------------
# Channel-parity selection for the dynamic (frequency-resolved) gap.
# Regression for: solve_dynamic's eigenvalue path returned ARPACK's raw
# largest-|lambda| WITHOUT the static path's channel-parity filter, so on real
# FLEX data (bp-ICl2 8.3 GPa UV) it reported an even-frequency, odd-(k,orbital)
# mode -- combined parity -1, i.e. the TRIPLET sector -- for a singlet request.
# ---------------------------------------------------------------------------

def _rand_gap(norb=2, Nx=1, Ny=4, Nz=1, nmat=4, seed=0):
    rng = np.random.default_rng(seed)
    shape = (norb, norb, Nx, Ny, Nz, nmat)
    return (rng.standard_normal(shape) + 1j * rng.standard_normal(shape))


def _Pk(g):
    """Delta_{ba}(-k, iw_n): the momentum reversal, carrying the orbital
    transpose (as on the static path)."""
    from hwave.solver.kgrid import reverse_fft_axes
    return np.swapaxes(reverse_fft_axes(g, (2, 3, 4)), 0, 1)


def _Pw(g):
    """Delta_{ab}(k, -iw_n): the plain frequency reversal. Invariance under it
    is what "even frequency" means."""
    return g[..., ::-1]


# (sign under Pk, sign under Pw) of each of the four sectors the combined
# parity operator P = Pk Pw splits into.
_SECTOR_SIGNS = (("even_k_even_w", (1.0, 1.0)),
                 ("odd_k_even_w", (-1.0, 1.0)),
                 ("even_k_odd_w", (1.0, -1.0)),
                 ("odd_k_odd_w", (-1.0, -1.0)))


def _sector_project(g, sector):
    sk, sw = dict(_SECTOR_SIGNS)[sector]
    return 0.25 * (g + sk * _Pk(g) + sw * _Pw(g) + sk * sw * _Pk(_Pw(g)))


def _pure_sector(shape, sector, seed):
    """A normalized random state living purely in one of the four sectors."""
    rng = np.random.default_rng(seed)
    g = rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
    v = _sector_project(g, sector)
    return v / np.linalg.norm(v)


def test_reverse_kw_is_an_involution():
    from hwave.solver.eliashberg import dynamic as ed
    g = _rand_gap(seed=1)
    g2 = ed._reverse_kw_and_orbital(ed._reverse_kw_and_orbital(g))
    assert np.allclose(g2, g, atol=1e-12)


def test_parity_projectors_split_even_odd():
    """The channel projectors select the EVEN-FREQUENCY sectors: (even k,
    even w) for singlet, (odd k, even w) for triplet. The two odd-frequency
    sectors -- also allowed by the combined parity -- belong to neither."""
    from hwave.solver.eliashberg import dynamic as ed
    shape = (2, 2, 4, 4, 1, 8)
    ge = _pure_sector(shape, "even_k_even_w", 2)    # conventional singlet
    go = _pure_sector(shape, "odd_k_even_w", 3)     # conventional triplet
    # even-k/even-w gap is fixed by the singlet projector, killed by triplet
    assert np.allclose(ed._project_parity_dynamic(ge, "singlet"), ge, atol=1e-12)
    assert np.linalg.norm(ed._project_parity_dynamic(ge, "triplet")) < 1e-10
    # odd-k/even-w gap is fixed by the triplet projector, killed by singlet
    assert np.allclose(ed._project_parity_dynamic(go, "triplet"), go, atol=1e-12)
    assert np.linalg.norm(ed._project_parity_dynamic(go, "singlet")) < 1e-10
    # parity labels
    assert ed._is_parity_dynamic(ge, "singlet")
    assert not ed._is_parity_dynamic(ge, "triplet")
    assert ed._is_parity_dynamic(go, "triplet")
    assert not ed._is_parity_dynamic(go, "singlet")
    # the odd-frequency sectors are in NEITHER channel (they were reported as
    # singlet / triplet by the combined-parity-only projector of issue #209)
    for sector, seed in (("even_k_odd_w", 4), ("odd_k_odd_w", 5)):
        gq = _pure_sector(shape, sector, seed)
        for pt in ("singlet", "triplet"):
            assert np.linalg.norm(ed._project_parity_dynamic(gq, pt)) < 1e-10
            assert not ed._is_parity_dynamic(gq, pt)


def test_channel_projectors_are_even_frequency():
    """Structure of the two channel projectors and of gap_sector_weights."""
    from hwave.solver.eliashberg import dynamic as ed
    shape = (2, 2, 4, 4, 1, 8)
    rng = np.random.default_rng(17)
    g = rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
    s = ed._project_parity_dynamic(g, "singlet")
    t = ed._project_parity_dynamic(g, "triplet")
    # singlet: even under the (k, orbital) reversal AND under the plain
    # frequency reversal w -> -w (which is what "even frequency" means)
    assert np.allclose(_Pk(s), s, atol=1e-12)
    assert np.allclose(s[..., ::-1], s, atol=1e-12)
    assert np.allclose(_Pw(s), s, atol=1e-12)
    # triplet: odd under (k, orbital), still even in frequency
    assert np.allclose(_Pk(t), -t, atol=1e-12)
    assert np.allclose(t[..., ::-1], t, atol=1e-12)
    assert np.allclose(_Pw(t), t, atol=1e-12)
    # idempotent and mutually orthogonal
    assert np.allclose(ed._project_parity_dynamic(s, "singlet"), s, atol=1e-12)
    assert np.allclose(ed._project_parity_dynamic(t, "triplet"), t, atol=1e-12)
    assert np.linalg.norm(ed._project_parity_dynamic(s, "triplet")) < 1e-12
    assert np.linalg.norm(ed._project_parity_dynamic(t, "singlet")) < 1e-12
    # gap_sector_weights: unit vectors on the four pure states, sum 1 in general
    for i, (label, _signs) in enumerate(_SECTOR_SIGNS):
        w = ed.gap_sector_weights(_pure_sector(shape, label, 100 + i))
        assert set(w) == {lab for lab, _ in _SECTOR_SIGNS}
        assert np.isclose(w[label], 1.0, atol=1e-10)
        for other, _ in _SECTOR_SIGNS:
            if other != label:
                assert abs(w[other]) < 1e-10
    wg = ed.gap_sector_weights(g)
    assert np.isclose(sum(wg.values()), 1.0, atol=1e-10)
    # a zero gap reports all-zero weights instead of dividing by zero
    wz = ed.gap_sector_weights(np.zeros(shape, dtype=complex))
    assert all(v == 0.0 for v in wz.values())


def test_singlet_projector_is_bit_identical_where_pk_is_the_identity():
    """On a grid where every k is its own inverse and there is one orbital,
    Pk is the identity, so the SINGLET projector reduces exactly to the
    historical (1 + P)/2 -- bit for bit, which is what keeps such runs
    numerically unchanged. The TRIPLET sector is empty there: its projector is
    identically zero, not the historical (1 - P)/2."""
    from hwave.solver.eliashberg import dynamic as ed
    shape = (1, 1, 2, 2, 1, 8)
    rng = np.random.default_rng(5)
    g = rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
    historical = 0.5 * (g + ed._reverse_kw_and_orbital(g))
    assert np.array_equal(ed._project_parity_dynamic(g, "singlet"), historical)
    assert np.array_equal(ed._project_parity_dynamic(g, "triplet"),
                          np.zeros(shape, dtype=complex))
    # ... and the historical odd projector is NOT zero, so the two genuinely
    # differ for the triplet
    assert np.linalg.norm(0.5 * (g - ed._reverse_kw_and_orbital(g))) > 0.0


def test_reorder_promotes_channel_parity_eigenpair():
    """The odd mode has the larger eigenvalue but the singlet request must
    surface the (even k, even w) eigenpair as leading."""
    from hwave.solver.eliashberg import dynamic as ed
    gap_shape = (2, 2, 4, 4, 1, 8)
    ge = _pure_sector(gap_shape, "even_k_even_w", 31)   # singlet
    go = _pure_sector(gap_shape, "odd_k_even_w", 32)    # triplet
    vecs = np.column_stack([go.ravel(), ge.ravel()])   # odd first (col 0)
    vals = np.array([2.0 + 0j, 1.0 + 0j])              # odd has larger lambda
    rvals, rvecs, match, selection = ed._reorder_eigenpairs_by_parity_dynamic(
        vals, vecs, gap_shape, "singlet")
    assert selection == "channel"
    # even (lambda=1) promoted to leading; match flags reordered with it
    assert np.isclose(rvals[0].real, 1.0)
    assert bool(match[0]) is True
    assert bool(match[1]) is False
    assert np.allclose(rvecs[:, 0], ge.ravel(), atol=1e-12)


def test_reorder_prefers_even_frequency_state():
    """Regression for issue #209: an odd-frequency (even k, odd w) mode has
    combined parity -1 and the old projector promoted it for a triplet
    request even though it is not a conventional triplet. The channels are
    now the even-frequency sectors, so that mode matches NEITHER channel."""
    from hwave.solver.eliashberg import dynamic as ed
    gap_shape = (1, 1, 4, 4, 1, 8)
    A = _pure_sector(gap_shape, "even_k_odd_w", 41)    # odd frequency
    B = _pure_sector(gap_shape, "odd_k_even_w", 42)    # conventional triplet
    C = _pure_sector(gap_shape, "even_k_even_w", 43)   # conventional singlet
    # distinct sectors are orthogonal
    for x, y in ((A, B), (A, C), (B, C)):
        assert abs(np.vdot(x.ravel(), y.ravel())) < 1e-12
    vecs = np.column_stack([A.ravel(), C.ravel(), B.ravel()])
    vals = np.array([0.9 + 0j, 0.7 + 0j, 0.5 + 0j])    # descending

    rvals, rvecs, match, selection = ed._reorder_eigenpairs_by_parity_dynamic(
        vals, vecs, gap_shape, "triplet")
    assert selection == "channel"
    assert np.isclose(rvals[0].real, 0.5)
    assert bool(match[0]) is True
    assert int(match.sum()) == 1                       # A is NOT a triplet
    assert np.allclose(rvecs[:, 0], B.ravel(), atol=1e-12)

    rvals, rvecs, match, selection = ed._reorder_eigenpairs_by_parity_dynamic(
        vals, vecs, gap_shape, "singlet")
    assert selection == "channel"
    assert np.isclose(rvals[0].real, 0.7)
    assert bool(match[0]) is True
    assert int(match.sum()) == 1                       # A is NOT a singlet
    assert np.allclose(rvecs[:, 0], C.ravel(), atol=1e-12)


def test_projected_iteration_returns_even_frequency_triplet():
    """The projected power iteration for a triplet request converges on the
    (odd k, even w) state (lambda = 0.5), not on the larger odd-frequency
    eigenvalue (0.9), and reports the sector weights of what it returned."""
    from hwave.solver.eliashberg import dynamic as ed
    gap_shape = (1, 1, 4, 4, 1, 8)
    A = _pure_sector(gap_shape, "even_k_odd_w", 51).ravel()
    B = _pure_sector(gap_shape, "odd_k_even_w", 52).ravel()

    def matvec(x):
        x = np.asarray(x).ravel()
        ca, cb = np.vdot(A, x), np.vdot(B, x)
        rest = x - ca * A - cb * B
        return 0.9 * ca * A + 0.5 * cb * B + 0.01 * rest

    # p_x-like seed: sin(kx), flat in frequency -> (odd k, even w)
    kx = 2.0 * np.pi * np.arange(gap_shape[2]) / gap_shape[2]
    phi0 = np.zeros(gap_shape, dtype=complex)
    phi0 += np.sin(kx)[np.newaxis, np.newaxis, :, np.newaxis, np.newaxis,
                       np.newaxis]
    phi0 /= np.linalg.norm(phi0)
    # a small odd-frequency admixture: the combined-parity-only projector of
    # issue #209 keeps it (A also has combined parity -1) and the iteration
    # then converges on lambda = 0.9; the even-frequency projector removes it.
    phi0 = phi0 + 0.05 * A.reshape(gap_shape)

    out = ed.run_leading_eigenproblem(
        matvec, gap_shape,
        {"solver_mode": "iteration", "max_iter": 500,
         "convergence_tol": 1e-8, "alpha": 0.5},
        "triplet", phi0=phi0, seed_vec=None, use_ir=False, axF=None, nmat=8)
    assert len(out) == 9
    lam, gap_w, _evs, _match, _note, _leak, weights, projection, \
        eig_selection = out
    assert projection == "channel"
    assert eig_selection == "iteration"
    assert np.isclose(lam, 0.5, atol=1e-6)
    assert weights["odd_k_even_w"] > 0.999
    assert weights["even_k_odd_w"] < 1e-6
    assert np.isclose(sum(weights.values()), 1.0, atol=1e-10)


class _Op:
    """Minimal LinearOperator stand-in for the leakage probes."""

    def __init__(self, fn):
        self.fn = fn

    def matvec(self, x):
        return self.fn(x)


def test_channel_leakage_zero_for_sector_preserving_operator():
    """``_channel_leakage`` is ~0 for a kernel that maps the channel sector
    into itself, and O(1) for one that maps it out of the sector -- including
    a kernel that respects the combined parity but mixes the frequency
    parity, which ``_parity_leakage`` cannot see."""
    from hwave.solver.eliashberg import dynamic as ed
    shape = (1, 1, 4, 4, 1, 8)

    # diagonal in the sector basis: every sector is an eigenspace
    def diag(x):
        g = np.asarray(x).reshape(shape)
        out = np.zeros_like(g)
        for i, (label, _s) in enumerate(_SECTOR_SIGNS):
            out = out + (0.3 + 0.1 * i) * _sector_project(g, label)
        return out.ravel()

    for pt in ("singlet", "triplet"):
        assert ed._channel_leakage(_Op(diag), shape, pt) < 1e-12
        assert ed._parity_leakage(_Op(diag), shape, pt) < 1e-12

    # swap one (even k, even w) vector with one (odd k, odd w) vector: both
    # have combined parity +1, so the COMBINED probe sees nothing, while the
    # singlet channel sector is mapped straight out of itself
    u = _pure_sector(shape, "even_k_even_w", 61).ravel()
    v = _pure_sector(shape, "odd_k_odd_w", 62).ravel()

    def swap(x):
        x = np.asarray(x).ravel()
        cu, cv = np.vdot(u, x), np.vdot(v, x)
        # the 0.01 * rest term keeps the image non-degenerate on a probe that
        # is orthogonal to both u and v (a zero image would make the norm
        # fraction meaningless)
        return cu * v + cv * u + 0.01 * (x - cu * u - cv * v)

    assert ed._parity_leakage(_Op(swap), shape, "singlet") < 1e-12
    assert ed._channel_leakage(_Op(swap), shape, "singlet") > 0.9


def test_channel_leakage_is_none_and_the_iteration_refuses_an_empty_sector():
    """On a 2-point-per-axis one-orbital grid no odd-k function exists, so the
    triplet sector is empty: ``_channel_leakage`` reports ``None`` (not the
    0.0 that would read as "perfectly preserved") and the iteration refuses
    with a message that names the grid, not a generic seed failure."""
    import pytest
    from hwave.solver.eliashberg import dynamic as ed
    shape = (1, 1, 2, 2, 1, 8)

    def matvec(x):
        return np.asarray(x).ravel()

    assert ed._channel_leakage(_Op(matvec), shape, "triplet") is None
    # the singlet sector on the same grid is NOT empty
    assert ed._channel_leakage(_Op(matvec), shape, "singlet") == 0.0

    rng = np.random.default_rng(3)
    phi0 = (rng.standard_normal(shape) + 1j * rng.standard_normal(shape))
    with pytest.raises(ValueError, match="empty on this k grid"):
        ed.run_leading_eigenproblem(
            matvec, shape, {"solver_mode": "iteration", "max_iter": 3},
            "triplet", phi0=phi0, seed_vec=None, use_ir=False, axF=None,
            nmat=8)


def test_iteration_from_an_eigenvector_reports_that_no_step_ran(caplog):
    """An initial gap that is an eigenvector of the kernel ends the iteration
    before its first step; the warning and the note say so instead of "not
    converged after 0 steps" (issue #345)."""
    import logging
    from hwave.solver.eliashberg import dynamic as ed
    shape = (1, 1, 4, 4, 1, 8)
    phi0 = _pure_sector(shape, "even_k_even_w", 71)
    with caplog.at_level(logging.WARNING, logger="qlms.eliashberg_dynamic"):
        out = ed.run_leading_eigenproblem(
            lambda x: 0.4 * np.asarray(x).ravel(), shape,
            {"solver_mode": "iteration", "max_iter": 50}, "singlet",
            phi0=phi0, seed_vec=None, use_ir=False, axF=None, nmat=8)
    assert np.isnan(out[0])
    notes = [x for x in out if isinstance(x, str) and "iteration" in x]
    assert any("no power iteration ran" in x for x in notes), out[2:]
    assert "no power iteration ran" in caplog.text
    assert "0 steps" not in caplog.text + "".join(notes)


def test_iteration_with_max_iter_zero_reports_that_no_step_ran(caplog):
    import logging
    from hwave.solver.eliashberg import dynamic as ed
    shape = (1, 1, 4, 4, 1, 8)
    scale = 1.0 + np.cos(2 * np.pi * np.arange(4) / 4)[:, None, None, None]
    phi0 = _pure_sector(shape, "even_k_even_w", 71)
    with caplog.at_level(logging.WARNING):
        out = ed.run_leading_eigenproblem(
            lambda x: (scale * np.asarray(x).reshape(shape)).ravel(), shape,
            {"solver_mode": "iteration", "max_iter": 0}, "singlet",
            phi0=phi0, seed_vec=None, use_ir=False, axF=None, nmat=8)
    assert np.isnan(out[0])
    note, = [x for x in out if isinstance(x, str) and "solver_mode=" in x]
    assert "no power iteration ran (max_iter = 0)" in note
    assert caplog.text.count("ower iteration ran (max_iter = 0)") == 2
    for text in (caplog.text, note.split(": ", 1)[1]):
        for word in ("0 steps", "last iterate", "spectral_shift"):
            assert word not in text


def test_iteration_falls_back_to_combined_parity_projection(caplog):
    """A kernel that commutes with the combined parity but mixes the frequency
    parity must not have its eigenproblem restricted to the even-frequency
    sector: the iteration projects onto the combined-parity sector instead,
    says so, and records ``sector_selection = "combined_parity"``. Its leader
    is reported because the channel dominates it (weight 0.598)."""
    import logging
    from hwave.solver.eliashberg import dynamic as ed
    shape = (1, 1, 4, 4, 1, 8)
    u = _pure_sector(shape, "even_k_even_w", 71).ravel()
    v = _pure_sector(shape, "odd_k_odd_w", 72).ravel()

    def matvec(x):
        x = np.asarray(x).ravel()
        cu, cv = np.vdot(u, x), np.vdot(v, x)
        rest = x - cu * u - cv * v
        return 0.4 * cu * u + cu * v + cv * u + 0.01 * rest

    phi0 = (0.6 * u + 0.8 * v).reshape(shape)

    with caplog.at_level(logging.WARNING, logger="qlms.eliashberg_dynamic"):
        out = ed.run_leading_eigenproblem(
            matvec, shape,
            {"solver_mode": "iteration", "max_iter": 500,
             "convergence_tol": 1e-10, "alpha": 0.5},
            "singlet", phi0=phi0, seed_vec=None, use_ir=False, axF=None,
            nmat=8)
    assert len(out) == 9
    lam, _gap, _evs, _match, _note, leak, weights, selection, _eig_sel = out
    assert selection == "combined_parity"
    assert leak is not None and leak < 1e-10       # combined parity IS a symmetry
    assert any("frequency parity is not a symmetry" in r.message
               for r in caplog.records), caplog.text
    # the eigenvalue is a genuine eigenvalue of the kernel (of [[0.4, 1],
    # [1, 0]] on u, v), and the gap is the even/odd-frequency mixture that
    # eigenvector is
    assert np.isclose(lam, 0.2 + np.sqrt(1.04), atol=1e-6)
    assert np.isclose(weights["even_k_even_w"], lam**2 / (1 + lam**2),
                      atol=1e-6)
    assert weights["odd_k_odd_w"] > 0.4


def test_triplet_continuous_under_tiny_imaginary_hopping(tmp_path):
    """#404: a tiny symmetry breaking must not promote an odd-frequency mode."""
    import hwave.sc as sc

    values = []
    for i, eps in enumerate((0.0, 1e-6)):
        folder = tmp_path / str(i)
        _write_geom_transfer_coulomb(str(folder), imag_x=eps)
        args = (str(folder), str(folder), 0.2, 64, [8, 8, 1])
        _run_real_flex(*args)
        inp = _eliashberg_input(*args, frequency="dynamic",
                                solver_mode="eigenvalue", pairing_type="triplet")
        del inp["eliashberg"]["spectral_shift"]  # default Arnoldi and listing length
        values.append(sc.calc_eliashberg(inp))
        with np.load(folder / "gap_dynamic.npz") as data:
            assert data["eigen_converged"]
            assert str(data["sector_selection"]) == "channel"
            assert data["gap_sector_weights"][1] > 0.99
    assert values[0] == pytest.approx(0.017872, abs=1e-6)
    assert values[1] == pytest.approx(values[0], abs=1e-8)


def test_channel_weight_requires_strict_majority():
    from hwave.solver.eliashberg import dynamic as ed
    # k = 0, two frequencies. A gap (1, 0) has exactly half its weight
    # in the singlet. Changing the sign of the second entry crosses 1/2.
    shape = (1, 1, 1, 1, 1, 2)
    for y, expected in ((-0.1, False), (0., False), (1e-16, False), (1e-10, True), (0.1, True)):
        gap = np.array([1., y]).reshape(shape)
        assert bool(ed._is_parity_dynamic(gap, "singlet")) == expected


def test_channel_weight_uses_output_grid_for_ir():
    from hwave.solver.eliashberg import dynamic as ed

    class Axis:
        def nodes_to_uniform_with_constant(self, gap, nmat, label=None):
            # Give the outer (odd) values more weight than the inner
            # (even) values on the output grid.
            assert nmat == 6
            return gap[..., [0, 0, 1, 2, 3, 3]]

    shape = (1, 1, 1, 1, 1, 4)
    vecs = np.array([[1., 1.2, 1.2, -1.], [1., 1., 1., 1.]]).T
    vals = np.array([0.9, 0.3])
    assert ed._is_parity_dynamic(vecs[:, 0].reshape(shape), "singlet")
    ordered, _, match, selection = ed._reorder_eigenpairs_by_parity_dynamic(
        vals, vecs, shape, "singlet", ir_axis=Axis(), nmat=6)
    assert selection == "channel" and ordered[0] == 0.3
    np.testing.assert_array_equal(match, [True, False])


def test_odd_frequency_alone_is_not_a_channel_match():
    """Neither a pure odd mode nor contamination from the other combined
    sector supplies the requested even component, even on a mixing kernel."""
    from hwave.solver.eliashberg import dynamic as ed
    shape = (1, 1, 4, 4, 1, 8)
    odd = _pure_sector(shape, "odd_k_odd_w", 81).ravel()
    other = _pure_sector(shape, "odd_k_even_w", 82).ravel()
    even = _pure_sector(shape, "even_k_even_w", 83).ravel()
    vecs = np.column_stack([odd, odd + 0.4 * other, odd + 1e-10 * even])
    vals = np.array([3., 2., 1.])
    rv, rc, match, selection = ed._reorder_eigenpairs_by_parity_dynamic(
        vals, vecs, shape, "singlet")
    assert selection == "none" and not match.any()
    np.testing.assert_array_equal(rv, vals)
    np.testing.assert_array_equal(rc, vecs)


@pytest.mark.parametrize("channel", ["singlet", "triplet"])
@pytest.mark.parametrize("coupling", ["opposite", "same", "mixed"])
def test_dynamic_sector_independent_of_listing_length(channel, coupling):
    """#404: a shorter listing cannot change which sector is eligible."""
    from hwave.solver.eliashberg import dynamic as ed
    shape = (1, 1, 4, 4, 1, 8)
    even, odd = "even_k_even_w", "odd_k_odd_w"
    other = "odd_k_even_w"
    if channel == "triplet":
        even, odd, other = other, "even_k_odd_w", even
    a, b = _orthonormal_in_sector(shape, even, 2, 33)
    u, v = _orthonormal_in_sector(shape, odd, 2, 47)
    p, q, r = _orthonormal_in_sector(shape, other, 3, 90)

    def matvec(x):
        # -0.9 and -0.8 hide the channel's +0.5 from a three-pair LM
        # solve. The +1 mode is either purely odd or genuinely mixed.
        x = np.asarray(x).ravel()
        y = 0.5 * a * np.vdot(a, x)
        y -= 0.9 * p * np.vdot(p, x) + 0.8 * q * np.vdot(q, x)
        if coupling == "mixed":
            # A 60% channel weight passes the strict-majority test,
            # even though it fails the previous 90%-of-norm test.
            m = np.sqrt(0.6) * b + np.sqrt(0.4) * u
            return y + m * np.vdot(m, x)
        # Break channel conservation elsewhere in the spectrum.
        c = v if coupling == "same" else r
        y += 0.01 * (b * np.vdot(c, x) + c * np.vdot(b, x))
        return y + u * np.vdot(u, x)

    def solve(k, **opts):
        info = {}
        out = ed.run_leading_eigenproblem(
            matvec, shape, dict(solver_mode="eigenvalue", num_eigenvalues=k,
                                **opts), channel, phi0=a.reshape(shape),
            seed_vec=None, use_ir=False, axF=None, nmat=8, info_out=info)
        return out, info["eigen_converged"]

    for k in (3, 6):
        out, converged = solve(k)
        assert converged and out[3][0]
        assert out[7] == "channel"
        if coupling == "mixed":
            assert np.isclose(out[0], 1.0)
            assert np.isclose(out[6][even], 0.6)
        else:
            assert np.isclose(out[0], 0.5)
            if k == 3:
                assert out[8] == "LR_retry"
    if coupling != "mixed":
        # Even a largest-real listing can be too short. Do not certify
        # the odd-frequency +1 just because it has the right combined sign.
        out, converged = solve(1, spectral_shift="auto")
        assert not converged and np.isnan(out[0])
        assert out[7:] == ("none", "not-converged")


def test_short_odd_dominated_listing_reports_no_channel(tmp_path):
    """A combined-parity partner alone must not be marked as a match."""
    from hwave.solver.eliashberg import dynamic as ed
    shape = (1, 1, 4, 4, 1, 8)
    a = _pure_sector(shape, "even_k_even_w", 91).ravel()
    b = _pure_sector(shape, "odd_k_odd_w", 92).ravel()
    mode = np.sqrt(0.4) * a + np.sqrt(0.6) * b

    def matvec(x):
        return mode * np.vdot(mode, x)

    info = {}
    out = ed.run_leading_eigenproblem(
        matvec, shape, {"solver_mode": "eigenvalue", "num_eigenvalues": 1},
        "singlet", phi0=a.reshape(shape), seed_vec=None, use_ir=False,
        axF=None, nmat=8, info_out=info)
    lam, _gap, evs, match, note, _leak, _weights, selection, criterion = out
    assert np.isnan(lam) and not info["eigen_converged"]
    assert (selection, criterion) == ("none", "not-converged")
    assert not match.any()
    path = tmp_path / "eigenvalue.dat"
    ed.write_eigenvalue_file(str(path), lam, evs, match, note, selection=selection,
                             eigen_converged=False, eigenvalue_selection=criterion)
    text = path.read_text()
    assert "# sector_selection=none" in text
    assert "# eigen_converged=false" in text
    assert "match(1=channel-parity)" in text


@pytest.mark.parametrize("detuning", [0.0, 0.4])
def test_iteration_reports_no_eigenvalue_of_another_sector(detuning, caplog):
    """The combined-parity iteration converges to the leader of the WIDER
    sector. When the odd-frequency part has half of its weight or more, it is
    not a state of the channel: NaN, not converged (issue #404)."""
    import logging
    from hwave.solver.eliashberg import dynamic as ed
    shape = (1, 1, 4, 4, 1, 8)
    u = _pure_sector(shape, "even_k_even_w", 71).ravel()
    v = _pure_sector(shape, "odd_k_odd_w", 72).ravel()

    def matvec(x):
        x = np.asarray(x).ravel()
        cu, cv = np.vdot(u, x), np.vdot(v, x)
        rest = x - cu * u - cv * v
        return detuning * cv * v + cu * v + cv * u + 0.01 * rest

    info = {}
    with caplog.at_level(logging.WARNING, logger="qlms.eliashberg_dynamic"):
        out = ed.run_leading_eigenproblem(
            matvec, shape,
            {"solver_mode": "iteration", "max_iter": 500,
             "convergence_tol": 1e-10, "alpha": 0.5},
            "singlet", phi0=(0.6 * u + 0.8 * v).reshape(shape), seed_vec=None,
            use_ir=False, axF=None, nmat=8, info_out=info)
    assert np.isnan(out[0]) and info["eigen_converged"] is False
    assert out[7:] == ("combined_parity", "not-converged")
    assert out[6]["odd_k_odd_w"] > 0.5 - 1e-6
    # the value the iteration did find is in the note, not in the result
    lead = 0.5 * detuning + np.sqrt(1 + 0.25 * detuning**2)
    assert "Re(lambda) = {:.6g}".format(lead) in out[4]
    assert any("not the channel's eigenvalue" in r.message
               for r in caplog.records), caplog.text


@pytest.mark.parametrize("node_weight, accepted", [(0.9, True), (0.55, False)])
def test_ir_iteration_is_judged_on_the_output_grid(node_weight, accepted, monkeypatch):
    """The converged iterate of an IR run is judged on the uniform grid of the
    archived gap, and that dense copy is freed before the output stage builds
    its own (the memory estimate counts one of them)."""
    import weakref
    from hwave.solver.eliashberg import dynamic as ed
    shape = (1, 1, 4, 4, 1, 4)
    kx = 2 * np.pi * np.arange(4) / 4
    # singlet, even in frequency: inner nodes; odd in frequency: outer nodes
    u = np.einsum("x,y,w->xyw", np.cos(kx), np.ones(4), [0., 1., 1., 0.]).ravel()
    v = np.einsum("x,y,w->xyw", np.sin(kx), np.ones(4), [-1., 0., 0., 1.]).ravel()
    lead = (np.sqrt(node_weight) * u / np.linalg.norm(u)
            + np.sqrt(1 - node_weight) * v / np.linalg.norm(v))
    assert ed._is_parity_dynamic(lead.reshape(shape), "singlet")
    dense, alive = [], []

    def matvec(x):
        x = np.asarray(x).ravel()
        return 0.99 * lead * np.vdot(lead, x) + 0.01 * x

    class Axis:
        def nodes_to_uniform_with_constant(self, gap, nmat, label=None):
            # the output grid counts the outer nodes twice
            assert nmat == 6
            out = gap[..., [0, 0, 1, 2, 3, 3]]
            dense.append(weakref.ref(out))
            return out

    real_fix_gauge = ed._fix_gauge

    def fix_gauge(gap):
        alive.append(sum(r() is not None for r in dense))
        return real_fix_gauge(gap)

    monkeypatch.setattr(ed, "_fix_gauge", fix_gauge)
    info = {}
    out = ed.run_leading_eigenproblem(
        matvec, shape,
        {"solver_mode": "iteration", "max_iter": 500,
         "convergence_tol": 1e-10, "alpha": 0.5},
        "singlet", phi0=(u + 0.3 * v).reshape(shape), seed_vec=None,
        use_ir=True, axF=Axis(), nmat=6, info_out=info)
    assert out[7] == "combined_parity"
    assert info["eigen_converged"] is accepted
    assert info["no_channel_state"] is not accepted
    if accepted:
        assert out[0] == pytest.approx(1.0, abs=1e-8)
    else:
        assert np.isnan(out[0])
        assert out[6]["even_k_even_w"] == pytest.approx(0.55 / 1.45, abs=1e-6)
    assert len(dense) == 2 and alive[0] == 0


@pytest.fixture(scope="module")
def nearly_symmetric_flex(tmp_path_factory):
    """FLEX runs of the one-orbital Hubbard model (8x8, U = 2, T = 0.2, half
    filling) whose x hop has the imaginary part ``im``: it breaks the k parity
    of the pairing kernel. Returns ``im -> input_dict`` factories."""
    from hwave import qlms
    configs = {}
    for im in (0.0, 1e-6, 1e-4, 1e-2):
        d = tmp_path_factory.mktemp("nearly_symmetric")
        (d / "geom.dat").write_text("1 0 0\n0 1 0\n0 0 1\n1\n0 0 0\n")
        (d / "u.dat").write_text("U\n1\n1\n 1\n0 0 0 1 1 2.0 0.0\n")
        hops = ((1, 0, im), (-1, 0, -im), (0, 1, 0.0), (0, -1, 0.0))
        (d / "transfer.dat").write_text("T\n1\n4\n 1 1 1 1\n" + "".join(
            "%d %d 0 1 1 -1.0 %.12f\n" % h for h in hops))

        def config(d=str(d), **eli):
            return {
                "log": {},
                "mode": {"mode": "FLEX", "param": {
                    "T": 0.2, "CellShape": [8, 8, 1], "SubShape": [1, 1, 1],
                    "Nmat": 64, "filling": 0.5, "IterationMax": 200,
                    "EPS": 8, "Mix": 0.2}},
                "file": {
                    "input": {"path_to_input": d, "interaction": {
                        "path_to_input": d, "Geometry": "geom.dat",
                        "Transfer": "transfer.dat", "CoulombIntra": "u.dat"}},
                    "output": {"path_to_output": d + "/out",
                               "chiq_s": "chiq_s", "chiq_c": "chiq_c",
                               "green": "green", "sigma": "sigma"}},
                "eliashberg": dict({"frequency": "dynamic",
                                    "chi0q_mode": "flex",
                                    "pairing_type": "triplet"}, **eli)}

        qlms.run(input_dict=config())
        configs[im] = config
    return configs


def _reported(config, **eli):
    """Eigenvalue, selections, convergence and triplet weight of one run."""
    import os
    from hwave import sc
    cfg = config(**eli)
    lam = sc.calc_eliashberg(cfg)
    with np.load(os.path.join(cfg["file"]["output"]["path_to_output"],
                              "gap_dynamic.npz")) as f:
        return (lam, str(f["sector_selection"]),
                str(f["eigenvalue_selection"]), bool(f["eigen_converged"]),
                float(f["gap_sector_weights"][1]))


def test_triplet_eigenvalue_is_continuous_in_the_symmetry_breaking(
        nearly_symmetric_flex):
    """The triplet value 0.01787 of the symmetric model must survive an
    infinitesimal imaginary hop. Its kernel then no longer conserves the
    channel, and the odd-frequency state at 0.08939 (triplet weight ~ 0) is
    in the same combined-parity sector: it was reported instead."""
    ref = _reported(nearly_symmetric_flex[0.0])
    assert ref[1:4] == ("channel", "LR_projected", True)
    assert np.isclose(ref[0], 0.017872, atol=1e-6)
    for im, atol in ((1e-6, 1e-8), (1e-4, 1e-8)):
        lam, sector, _sel, converged, weight = _reported(
            nearly_symmetric_flex[im])
        assert converged and sector == "channel"
        assert weight > 0.999999
        assert np.isclose(lam, ref[0], atol=atol, rtol=0)
    # a finite breaking moves the value by O(im^2)
    lam, sector, _sel, converged, weight = _reported(
        nearly_symmetric_flex[1e-2])
    assert converged and sector == "channel"
    assert np.isclose(lam, 0.0178662, atol=1e-6)
    assert 0.999 < weight < 1.0


@pytest.mark.parametrize("im", [1e-6, 1e-2])
def test_nearly_symmetric_value_does_not_depend_on_the_listing(
        nearly_symmetric_flex, im):
    """Whatever num_eigenvalues and spectral_shift are, the run reports the
    same value or none: a list too short to hold a triplet state is NaN."""
    ref = _reported(nearly_symmetric_flex[im])[0]
    for eli in ({"num_eigenvalues": 16}, {"num_eigenvalues": 24},
                {"num_eigenvalues": 20, "spectral_shift": "auto"}):
        lam, sector, _sel, converged, _w = _reported(
            nearly_symmetric_flex[im], **eli)
        assert converged and sector == "channel", eli
        assert np.isclose(lam, ref, atol=1e-9, rtol=0), eli
    for eli in ({"num_eigenvalues": 2}, {"num_eigenvalues": 4},
                {"num_eigenvalues": 4, "spectral_shift": "auto"}):
        lam, sector, sel, converged, weight = _reported(
            nearly_symmetric_flex[im], **eli)
        assert np.isnan(lam) and not converged, eli
        assert (sector, sel) == ("none", "not-converged"), eli
        assert weight < 0.5, eli


@pytest.mark.parametrize("im, filling, temp, nmat, target, expected, label", [
    (0.00, 0.5, 0.5, 8, 0.01046, 0.02299590724, "LR_projected"),
    (0.01, 0.5, 0.5, 8, 0.01046, 0.02299810471, "LR"),
    (0.00, 0.2, 0.2, 16, None, 0.00126225393, "LR_projected"),
])
def test_unseeded_shift_invert_on_hubbard(tmp_path, im, filling, temp, nmat,
                                           target, expected, label):
    """#439: even a converged state with unit channel weight can be subleading.

    The reference values are from dense diagonalization of the 4x4
    Hubbard kernel. With an automatic target the doped case used to
    report a negative value (-0.01712) instead of the positive leader.
    """
    from hwave import qlms, sc

    folder = str(tmp_path)
    _write_geom_transfer_coulomb(folder, imag_x=im)
    inp = _eliashberg_input(folder, folder, temp, nmat, [4, 4, 1],
                            frequency="dynamic", pairing_type="singlet",
                            solver_mode="eigenvalue", num_eigenvalues=3)
    inp["mode"].update(mode="FLEX", calc_scheme="reduced")
    inp["mode"]["param"].update(filling=filling, EPS=8, IterationMax=300, Mix=0.2)
    inp["file"]["input"]["path_to_input"] = folder
    inp["file"]["output"].update(chiq_s="chiq_s", chiq_c="chiq_c",
                                 green="green", sigma="sigma")
    stats = qlms.run(input_dict=inp)
    assert stats["scf_converged"] and not stats["rpa_past_pole"]
    inp["eliashberg"]["eigenvalue_method"] = "shift-invert-gmres"
    if target is not None:
        inp["eliashberg"]["sigma_shift"] = target
    else:
        del inp["eliashberg"]["num_eigenvalues"]  # automatic target and default listing
    lam = sc.calc_eliashberg(inp)
    assert lam == pytest.approx(expected, abs=1e-8)
    with np.load(tmp_path / "gap_dynamic.npz") as z:
        assert z["eigen_converged"] and str(z["eigenvalue_selection"]) == label
        assert "eigenvalue_seed_branch" not in z.files
        assert z["eigenvalue"] == pytest.approx(lam)
    text = (tmp_path / "eigenvalue.dat").read_text()
    assert "# eigenvalue_selection: " + label in text
    assert "sigma_shift ignored" in text


def test_nearly_symmetric_shift_invert_and_iteration(nearly_symmetric_flex):
    """Unseeded shift-invert reports the triplet leader; the power iteration
    converges to the odd-frequency leader of the combined-parity sector and
    says that the triplet eigenvalue was not determined."""
    ref = _reported(nearly_symmetric_flex[0.0])[0]
    si = {"eigenvalue_method": "shift-invert-gmres", "sigma_shift": 0.02}
    it = {"solver_mode": "iteration", "init_gap": "p_x"}
    for im in (0.0, 1e-6):
        lam, sector, _sel, converged, _w = _reported(
            nearly_symmetric_flex[im], **si)
        assert converged and sector == "channel"
        assert np.isclose(lam, ref, atol=1e-7, rtol=0)
    lam, sector, sel, converged, _w = _reported(
        nearly_symmetric_flex[0.0], **it)
    assert converged and (sector, sel) == ("channel", "iteration")
    assert np.isclose(lam, ref, atol=1e-5, rtol=0)
    lam, sector, sel, converged, weight = _reported(
        nearly_symmetric_flex[1e-6], **it)
    assert np.isnan(lam) and not converged
    assert (sector, sel) == ("combined_parity", "not-converged")
    assert weight < 1e-6


def test_solve_dynamic_eigenvalue_writes_match_column(tmp_path):
    """solve_dynamic (eigenvalue path) tags eigenvalue.dat with the
    channel-parity match column and returns an in-sector leading gap."""
    import os
    from hwave.solver.eliashberg import dynamic as ed
    input_dir = str(tmp_path / "input")
    output_dir = str(tmp_path / "output")
    os.makedirs(output_dir, exist_ok=True)
    _write_geom_transfer_coulomb(input_dir, norb=1)
    m = _write_symmetric_flex_fixture(tmp_path / "output", nmat=8)
    inp = {
        "mode": {"param": {"T": 0.5, "CellShape": [2, 2, 1],
                           "SubShape": [1, 1, 1], "Nmat": m["nmat"],
                           "filling": 0.5}},
        "file": {"input": {"interaction": {
                    "path_to_input": input_dir,
                    "Geometry": "geom.dat", "Transfer": "transfer.dat",
                    "CoulombIntra": "coulombintra.dat"}},
                 "output": {"path_to_output": output_dir}},
        "eliashberg": {"chi0q_mode": "flex", "frequency": "dynamic",
                       "pairing_type": "singlet",
                       "solver_mode": "eigenvalue", "num_eigenvalues": 6},
    }
    lam = ed.solve_dynamic(inp)
    assert np.isfinite(lam)
    with open(os.path.join(output_dir, "eigenvalue.dat")) as fh:
        lines = fh.read().splitlines()
    # wiring: the channel match column is written (this kernel conserves
    # the channel's even-frequency sector, so it is labelled as such)
    assert any("match(1=channel even-frequency sector)" in ln for ln in lines)
    # parse the per-eigenvalue table (index Re Im |ev| match)
    rows = [ln.split() for ln in lines
            if ln and not ln.startswith("#") and len(ln.split()) == 5]
    assert rows, "expected a 5-column eigenvalue table with the match flag"
    matches = [int(r[4]) for r in rows]
    res = [float(r[1]) for r in rows]
    # selection: this channel-conserving fixture has channel eigenpairs, and
    # the reported leading lambda is the FIRST channel row, placed at index 0.
    # (A run in which no computed eigenpair passes the channel match reports
    # NaN instead; see TestDynamicNoChannelEigenpair.)
    assert any(matches)
    first_match = matches.index(1)
    assert np.isclose(lam, res[first_match]), \
        "leading lambda is not the first channel eigenvalue"
    assert matches[0] == 1


def test_project_seed_dynamic_guard():
    """Seed projection raises when the seed has no component in the requested
    sector (mirrors sc._solve_iteration's guard), else returns a normalized
    in-sector seed."""
    from hwave.solver.eliashberg import dynamic as ed
    shape = (2, 2, 4, 4, 1, 8)
    ge = _pure_sector(shape, "even_k_even_w", 71)   # singlet sector
    go = _pure_sector(shape, "odd_k_even_w", 72)    # triplet sector
    # even seed survives the singlet projection, in-sector and non-zero, and is
    # returned WITHOUT renormalization (mirrors static _solve_iteration).
    s = ed._project_seed_dynamic(ge, "singlet")
    assert np.linalg.norm(s) > 0
    assert np.allclose(s, ge, atol=1e-12)   # ge is already in-sector
    assert ed._is_parity_dynamic(s, "singlet")
    # a pure odd-k seed has no singlet component -> raise
    import pytest
    with pytest.raises(ValueError, match="sector"):
        ed._project_seed_dynamic(go, "singlet")
    # and so does an odd-FREQUENCY seed, for either channel
    for sector, seed in (("even_k_odd_w", 73), ("odd_k_odd_w", 74)):
        gq = _pure_sector(shape, sector, seed)
        for pt in ("singlet", "triplet"):
            with pytest.raises(ValueError, match="sector"):
                ed._project_seed_dynamic(gq, pt)


def test_parity_leakage_zero_for_commuting_operator():
    """_parity_leakage ~ 0 for an operator that commutes with parity (identity)
    and O(1) for one that maps into the opposite sector."""
    from hwave.solver.eliashberg import dynamic as ed
    gap_shape = (2, 2, 1, 4, 1, 4)

    class _Op:
        def __init__(self, fn): self.fn = fn
        def matvec(self, x): return self.fn(x)

    ident = _Op(lambda x: x)
    assert ed._parity_leakage(ident, gap_shape, "singlet") < 1e-12

    # elementwise multiply by an (odd k, even w) field d: it maps a singlet
    # probe to a triplet image (and vice versa), i.e. the kernel does NOT
    # commute with the channel projection, so every probe leaks fully into the
    # opposite channel sector.
    d = _pure_sector(gap_shape, "odd_k_even_w", 13)
    def mult(x):
        return (d * x.reshape(gap_shape)).ravel()
    assert ed._parity_leakage(_Op(mult), gap_shape, "singlet") > 0.9


class TestIrKeepStaticChiBoolParsing:
    """`ir_keep_static_chi` must be coerced with backend.as_bool so a
    programmatic dict config carrying a string like "false"/"off"/"0" is not
    read as True by plain bool("false"). TOML booleans arrive as real bools
    and must keep working (issue #62)."""

    def test_disabled_values(self):
        from hwave.solver.eliashberg.dynamic import _ir_keep_static_requested
        for v in (False, "false", "False", "off", "0", "no", "", 0):
            assert _ir_keep_static_requested({"ir_keep_static_chi": v}) is False, v

    def test_enabled_values(self):
        from hwave.solver.eliashberg.dynamic import _ir_keep_static_requested
        for v in (True, "true", "True", "on", "1", "yes", 1):
            assert _ir_keep_static_requested({"ir_keep_static_chi": v}) is True, v

    def test_default_is_false(self):
        from hwave.solver.eliashberg.dynamic import _ir_keep_static_requested
        assert _ir_keep_static_requested({}) is False


# ---------------------------------------------------------------------------
# Eigenvector-continuation seed (v0) — track one physical branch across an
# exceptional point of the non-Hermitian kernel, where the algebraically
# largest eigenvalue can jump between a real and a complex branch.
# ---------------------------------------------------------------------------

def test_order_by_seed_overlap_picks_overlapping_branch():
    from hwave.solver.eliashberg import eigen as sc_eigen
    vecs = np.eye(4, dtype=complex)[:, :3]        # e0, e1, e2
    vals = np.array([2.0 + 0j, 0.5 + 0j, 1.0 + 0j])   # largest-real is e0 (2.0)
    seed = vecs[:, 1].copy()                       # overlaps e1 (eigenvalue 0.5)
    v, w = sc_eigen._order_by_seed_overlap(vals, vecs, seed)
    assert np.isclose(v[0], 0.5)                    # picks the seeded branch, not 2.0
    assert np.allclose(w[:, 0], vecs[:, 1])
    # a zero seed falls back to real-part ordering
    v2, _ = sc_eigen._order_by_seed_overlap(vals, vecs, np.zeros(4, dtype=complex))
    assert np.isclose(v2[0], 2.0)


def _dyn_input(tmp_path, extra_eli, symmetric=False):
    import os
    input_dir = str(tmp_path / "input")
    output_dir = str(tmp_path / "output")
    os.makedirs(output_dir, exist_ok=True)
    _write_geom_transfer_coulomb(input_dir, norb=1)
    m = (_write_symmetric_flex_fixture(tmp_path / "output", nmat=8)
         if symmetric else
         _write_flex_fixture(tmp_path / "output", nmat=8, norb=1, Nx=2, Ny=2,
                             Nz=1))
    # spectral_shift="auto" selects by the largest real part up front. On
    # the random 2x2x1 archive (symmetric=False), which is
    # repulsive-dominant, it saves the automatic largest-real re-solve
    # (issue #202) that seeded and un-seeded runs alike would otherwise run
    # (issue #392). The channel-conserving archive (symmetric=True) has a
    # positive channel leader, and the setting is harmless there.
    eli = {"chi0q_mode": "flex", "frequency": "dynamic",
           "pairing_type": "singlet", "solver_mode": "eigenvalue",
           "num_eigenvalues": 6, "spectral_shift": "auto"}
    eli.update(extra_eli)
    return {
        "mode": {"param": {"T": 0.5, "CellShape": [2, 2, 1],
                           "SubShape": [1, 1, 1], "Nmat": m["nmat"],
                           "filling": 0.5}},
        "file": {"input": {"interaction": {
                    "path_to_input": input_dir,
                    "Geometry": "geom.dat", "Transfer": "transfer.dat",
                    "CoulombIntra": "coulombintra.dat"}},
                 "output": {"path_to_output": output_dir}},
        "eliashberg": eli}, output_dir


def test_solve_dynamic_seeded_run_keeps_the_largest_real_leader(tmp_path):
    """With eigenvalue_method = "arnoldi" a saved gap (seed_eigenvector) is
    only the start vector (issue #392), through solve_dynamic and its files:
    a seed that is an in-sector singlet state ORTHOGONAL to the leader (a
    neighbouring branch) still gives the unseeded run's largest-real lambda,
    selection and gap. Before the fix the seed ordered the eigenpairs by its
    overlap and the run reported another eigenvalue. Self-seeding gives the
    same answer too. Branch tracking by the seed's overlap is the
    shift-invert path's
    (TestDynamicArnoldiSelection.test_shift_invert_seed_tracks_the_overlapping_branch)."""
    import os
    from hwave.solver.eliashberg import dynamic as ed
    # a channel-conserving fixture, unshifted (no spectral_shift), so the
    # old code took the seed-ordered which='LM' path
    inp, out = _dyn_input(tmp_path, {}, symmetric=True)
    inp["eliashberg"].pop("spectral_shift")
    lam0 = ed.solve_dynamic(inp)
    gap_path = os.path.join(out, "gap_dynamic.npz")
    with np.load(gap_path) as d:
        z = {k: np.array(d[k]) for k in d.files}
    sel0, gap0 = str(z["eigenvalue_selection"]), z["gap"]

    rng = np.random.default_rng(3920)
    r = rng.standard_normal(gap0.shape) + 1j * rng.standard_normal(gap0.shape)
    seed = np.asarray(ed._project_parity_dynamic(r, "singlet"))
    u = gap0.ravel() / np.linalg.norm(gap0)
    seed = seed - np.vdot(u, seed.ravel()) * u.reshape(gap0.shape)
    z["gap"] = seed
    os.makedirs(str(tmp_path / "seed"), exist_ok=True)
    other = str(tmp_path / "seed" / "seed.npz")
    np.savez(other, **z)

    for name, path in (("other", other), ("self", gap_path)):
        inp2, out2 = _dyn_input(tmp_path / name, {"seed_eigenvector": path},
                                symmetric=True)
        inp2["eliashberg"].pop("spectral_shift")
        lam = ed.solve_dynamic(inp2)
        assert np.isclose(lam, lam0, rtol=1e-8), (name, lam, lam0)
        with np.load(os.path.join(out2, "gap_dynamic.npz")) as d:
            assert str(d["eigenvalue_selection"]) == sel0
            g = np.array(d["gap"]).ravel()
        ov = abs(np.vdot(u, g / np.linalg.norm(g)))
        assert ov > 1.0 - 1e-6, (name, ov)


def test_solve_dynamic_seeded_shift_invert_records_the_seed_branch(tmp_path):
    """Issue #392 review: a seeded shift-invert run reports the seed-tracked
    branch; eigenvalue.dat carries the note and gap_dynamic.npz the
    eigenvalue_seed_branch key, with the selection label still
    "shift-invert". An unseeded shift-invert run carries neither."""
    import os
    from hwave.solver.eliashberg import dynamic as ed
    extra = {"eigenvalue_method": "shift-invert-gmres", "spectral_shift": None}
    inp, out = _dyn_input(tmp_path, extra, symmetric=True)
    inp["eliashberg"].pop("spectral_shift")
    ed.solve_dynamic(inp)
    gap_path = os.path.join(out, "gap_dynamic.npz")
    with np.load(gap_path) as z:
        assert "eigenvalue_seed_branch" not in z.files
        assert str(z["eigenvalue_selection"]) == "LR_projected"
    assert ed.SEED_BRANCH_NOTE not in open(
        os.path.join(out, "eigenvalue.dat")).read()
    inp2, out2 = _dyn_input(tmp_path / "b",
                            dict(extra, seed_eigenvector=gap_path),
                            symmetric=True)
    inp2["eliashberg"].pop("spectral_shift")
    ed.solve_dynamic(inp2)
    txt = open(os.path.join(out2, "eigenvalue.dat")).read()
    assert "# eigenvalue_selection: shift-invert\n" in txt
    assert ed.SEED_BRANCH_NOTE in txt
    with np.load(os.path.join(out2, "gap_dynamic.npz")) as z:
        assert str(z["eigenvalue_selection"]) == "shift-invert"
        assert str(z["eigenvalue_seed_branch"]) == ed.SEED_BRANCH_NOTE


def test_seeded_arnoldi_and_iteration_log_the_seed_role(caplog):
    """An arnoldi run that receives a seed_eigenvector says at INFO that it
    is used only as the start vector; the power iteration says it ignores
    it."""
    import logging
    from hwave.solver.eliashberg import dynamic as ed
    shape = (1, 1, 4, 4, 1, 8)
    seed = _pure_sector(shape, "even_k_even_w", 7).ravel()

    def matvec(x):
        return 0.5 * np.asarray(x).ravel()
    for mode, needle in (("eigenvalue", "only as the ARPACK start vector"),
                         ("iteration", "ignores seed_eigenvector")):
        caplog.clear()
        with caplog.at_level(logging.INFO, logger="qlms.eliashberg_dynamic"):
            ed.run_leading_eigenproblem(
                matvec, shape, {"solver_mode": mode, "num_eigenvalues": 2},
                "singlet", phi0=_pure_sector(shape, "even_k_even_w", 8),
                seed_vec=seed, use_ir=False, axF=None, nmat=shape[-1])
        assert any(needle in r.getMessage() for r in caplog.records), mode
        caplog.clear()
        with caplog.at_level(logging.INFO, logger="qlms.eliashberg_dynamic"):
            ed.run_leading_eigenproblem(
                matvec, shape, {"solver_mode": mode, "num_eigenvalues": 2},
                "singlet", phi0=_pure_sector(shape, "even_k_even_w", 8),
                seed_vec=None, use_ir=False, axF=None, nmat=shape[-1])
        assert not any(needle in r.getMessage() for r in caplog.records)


def test_seed_gap_nmat_mismatch_raises(tmp_path):
    import os
    from hwave.solver.eliashberg import dynamic as ed
    # a seed gap with a different Nmat than the run
    bad = str(tmp_path / "bad_seed.npz")
    np.savez(bad, gap=np.zeros((1, 1, 2, 2, 1, 6), dtype=complex))  # Nmat=6
    inp, _ = _dyn_input(tmp_path, {"seed_eigenvector": bad})        # run Nmat=8
    with pytest.raises(ValueError, match="Nmat"):
        ed.solve_dynamic(inp)


# ---------------------------------------------------------------------------
# Issue #202: the dynamic Arnoldi leading eigenvalue must not depend on
# num_eigenvalues. A plain arnoldi set (which='LM', largest MAGNITUDE) can miss
# a small POSITIVE channel eigenvalue that is masked by larger repulsive
# (negative) ones; the driver must re-solve once with spectral_shift="auto"
# (which='LR', largest REAL part) and report that instead.
# ---------------------------------------------------------------------------
import os as _os
import shutil as _shutil
import tempfile as _tempfile
import logging as _logging
import unittest as _unittest
from contextlib import contextmanager as _contextmanager
from unittest import mock as _mock
from tests.solver_checks import solver_checks_only


@_contextmanager
def _capture_dynamic_warnings():
    """Capture WARNING records of the ``qlms.eliashberg_dynamic`` logger with a
    handler attached directly to it, and force its level, so the assertion does
    not depend on logging state another module left behind in the full
    ``unittest discover`` run (assertLogs alone is fragile under that order)."""
    lg = _logging.getLogger("qlms.eliashberg_dynamic")
    records = []

    class _Collect(_logging.Handler):
        def emit(self, record):
            records.append(record)

    handler = _Collect()
    handler.setLevel(_logging.WARNING)
    prev_level = lg.level
    lg.addHandler(handler)
    lg.setLevel(_logging.WARNING)
    try:
        yield records
    finally:
        lg.removeHandler(handler)
        lg.setLevel(prev_level)


def _orthonormal_in_sector(shape, sector, n, seed0):
    """``n`` orthonormal random states, all living purely in ``sector``."""
    vecs = []
    for i in range(n):
        v = _pure_sector(shape, sector, seed0 + i).ravel()
        for u in vecs:
            v = v - np.vdot(u, v) * u
        nrm = np.linalg.norm(v)
        assert nrm > 1e-8, "sector too small for {} vectors".format(n)
        vecs.append(v / nrm)
    return vecs


def _diagonal_kernel(basis, eigs, rest_scale):
    """A kernel diagonal in ``basis`` (eigenvalue ``eigs[i]`` on ``basis[i]``)
    and equal to ``rest_scale`` on the orthogonal complement."""
    def matvec(x):
        x = np.asarray(x).ravel().astype(complex)
        out = np.zeros_like(x)
        rest = x.copy()
        for u, lam in zip(basis, eigs):
            c = np.vdot(u, x)
            out = out + lam * c * u
            rest = rest - c * u
        return out + rest_scale * rest
    return matvec


class TestDynamicArnoldiSelection(_unittest.TestCase):
    SHAPE = (1, 1, 4, 4, 1, 8)          # singlet channel = even_k_even_w
    CHANNEL = "even_k_even_w"

    def _run(self, matvec, eli_param, *, seed_vec=None):
        from hwave.solver.eliashberg import dynamic as ed
        return ed.run_leading_eigenproblem(
            matvec, self.SHAPE, eli_param, "singlet",
            phi0=_pure_sector(self.SHAPE, self.CHANNEL, 900),
            seed_vec=seed_vec, use_ir=False, axF=None, nmat=self.SHAPE[-1])

    def _masked_positive_kernel(self):
        # A kernel that CONSERVES the channel sector: the channel holds one
        # small positive eigenvalue (+0.15), and there are TWO larger-REAL
        # OPPOSITE-sector modes (+1.0, +0.8) that a plain which='LM' set surfaces
        # first. The channel projection removes them, so the reported channel
        # eigenvalue is +0.15 regardless of num_eigenvalues (issue #202).
        channel = _orthonormal_in_sector(self.SHAPE, self.CHANNEL, 1, 10)[0]
        op1 = _pure_sector(self.SHAPE, "odd_k_even_w", 20).ravel()
        op2 = _pure_sector(self.SHAPE, "even_k_odd_w", 21).ravel()
        return _diagonal_kernel([channel, op1, op2], [0.15, 1.0, 0.8],
                                rest_scale=0.0)

    def _all_negative_kernel(self):
        # Channel-conserving, but every channel eigenvalue is negative and the
        # complement is far below them: the channel's largest REAL part is the
        # least-negative mode, which the projected solve must report (not a
        # spurious zero from the null space).
        basis = _orthonormal_in_sector(self.SHAPE, self.CHANNEL, 3, 30)
        return (_diagonal_kernel(basis, [-0.9, -0.7, -0.5], rest_scale=-3.0),
                basis)

    def _non_conserving_kernel(self):
        # Maps the channel sector OUT of itself (swap with an odd-frequency
        # mode), so the channel projection is not valid and the run falls back
        # to the unprojected LM -> LR retry.
        u = _pure_sector(self.SHAPE, "even_k_even_w", 40).ravel()
        w = _pure_sector(self.SHAPE, "even_k_odd_w", 41).ravel()

        def matvec(x):
            x = np.asarray(x).ravel().astype(complex)
            cu, cw = np.vdot(u, x), np.vdot(w, x)
            rest = x - cu * u - cw * w
            return 0.9 * cu * w + 0.9 * cw * u + 0.001 * rest
        return matvec

    def test_leading_conjugate_pair_and_seed_tracking(self):
        # Issue #293: put the negative-imaginary partner first by just
        # round-off in Re(lambda). The seed also favours that partner.
        basis = _orthonormal_in_sector(self.SHAPE, self.CHANNEL, 3, 112)
        vals = [0.6 - 0.2j, (0.6 - 1e-14) + 0.2j, 0.1]
        matvec = _diagonal_kernel(basis, vals, rest_scale=0.02)
        seed = basis[0] + 0.02 * basis[1] + 0.01 * basis[2]
        for method in ("arnoldi", "shift-invert-gmres"):
            eli = {"solver_mode": "eigenvalue", "eigenvalue_method": method,
                   "num_eigenvalues": 2}
            if method != "arnoldi":
                eli["sigma_shift"] = 0.55
            for start in (None, seed):
                with self.subTest(method=method, seeded=start is not None):
                    lam, gap, ev, match, note = self._run(matvec, eli, seed_vec=start)[:5]
                    tracked = start is not None and method != "arnoldi"
                    first = 0 if tracked else 1
                    self.assertTrue(all(match))
                    # the scalar is the largest real part, not the real
                    # part of the partner listed first
                    self.assertEqual(lam, ev[0].real if tracked
                                     else max(ev.real))
                    np.testing.assert_allclose(ev, [vals[first], vals[1 - first]],
                                               rtol=0, atol=1e-12)
                    self.assertGreater(abs(np.vdot(basis[first], gap)), 0.999999)
                    self.assertEqual("complex-conjugate pair" in (note or ""), not tracked)

    def test_scalar_is_the_largest_real_part_of_the_pair(self):
        # A difference far above round-off of the solve but inside the
        # pair tolerance shows which member the scalar comes from.
        vals = [0.6 - 0.2j, 0.6 * (1 - 5e-13) + 0.2j, 0.1]
        basis = _orthonormal_in_sector(self.SHAPE, self.CHANNEL, 3, 112)
        lam, gap, ev = self._run(
            _diagonal_kernel(basis, vals, rest_scale=0.02),
            {"solver_mode": "eigenvalue", "num_eigenvalues": 2})[:3]
        self.assertGreater(ev[0].imag, 0)
        self.assertGreater(ev[1].real, ev[0].real)
        self.assertEqual(lam, ev[1].real)
        self.assertGreater(abs(np.vdot(basis[1], gap)), 0.999999)

    def test_pair_beyond_round_off_keeps_the_order_and_says_so(self):
        basis = _orthonormal_in_sector(self.SHAPE, self.CHANNEL, 3, 112)
        for delta, noted in ((1e-10, True), (1e-6, False)):
            with self.subTest(delta=delta):
                vals = [0.6 - 0.2j, 0.6 - delta + 0.2j, 0.1]
                with _capture_dynamic_warnings() as records:
                    lam, gap, ev, _, note = self._run(
                        _diagonal_kernel(basis, vals, rest_scale=0.02),
                        {"solver_mode": "eigenvalue", "num_eigenvalues": 2})[:5]
                self.assertEqual(any("order is kept" in r.getMessage() for r in records), noted)
                self.assertLess(ev[0].imag, 0)
                self.assertEqual(lam, ev[0].real)
                self.assertGreater(abs(np.vdot(basis[0], gap)), 0.999999)
                self.assertEqual("order is kept" in (note or ""), noted)

    def test_only_an_isolated_channel_conjugate_pair_breaks_the_tie(self):
        from hwave.solver.eliashberg import dynamic as ed
        a = 0.5 - 0.1j
        b = a.conjugate()
        for scale in (1.0, 1e-100):
            def pair(values, match):
                return ed._leading_conjugate_pair(scale * np.array(values), match)

            self.assertTrue(pair([a, b, 0.4], [True, True, True]))
            self.assertTrue(pair([a, b, 1e15], [True, True, False]))
            self.assertFalse(pair([a], [True]))
            self.assertFalse(pair([a, b], [True, False]))
            self.assertFalse(pair([a, b - 1e-7], [True, True]))
            self.assertFalse(pair([a, b - 1e-10], [True, True]))
            self.assertTrue(ed._leading_conjugate_pair(
                scale * np.array([a, b - 1e-10]), [True, True],
                rtol=ed._CONJUGATE_PAIR_LOOSE_RTOL))
            self.assertFalse(pair([a, b + 0.01j], [True, True]))
            # the tolerance is relative to the modulus, not to each part
            self.assertTrue(pair([1e-14 - 1j, -1e-14 + 1j], [True, True]))
            self.assertTrue(pair([0.6 - 1e-5j, 0.6 + (1e-5 + 1e-15) * 1j], [True, True]))
            self.assertFalse(pair([0.6 - 1e-5j, 0.6 + 1.001e-5j], [True, True]))
            self.assertFalse(pair([0.5 - 1e-15j, 0.5 + 1e-15j], [True, True]))
            self.assertFalse(pair([a, b, a], [True, True, True]))

    def test_projected_solve_independent_of_num_eigenvalues(self):
        # Reproducing test for issue #202 (fix round 1): on a channel-conserving
        # kernel with larger-real opposite-sector modes, a short and a long
        # num_eigenvalues must report the SAME channel eigenvalue (the sector's
        # true leading, +0.15). Before the projected solve, num_eigenvalues=2
        # reported +1.0 and =6 reported +0.15.
        matvec = self._masked_positive_kernel()
        results = {}
        for k in (2, 6):
            with _capture_dynamic_warnings() as recs:
                out = self._run(matvec, {"solver_mode": "eigenvalue",
                                         "num_eigenvalues": k})
            self.assertEqual(len(out), 9)
            lam, _g, _e, _m, note, _l, _w, sector, selection = out
            results[k] = lam
            self.assertAlmostEqual(lam, 0.15, places=5)
            self.assertEqual(selection, "LR_projected")
            self.assertEqual(sector, "channel")
            # the only note is the listing's: the sector's which='LM' set
            self.assertTrue(note.startswith(
                "eigenvalue listing: the {} largest-magnitude eigenvalues of "
                "the 'singlet' channel sector".format(k)), note)
            self.assertNotIn("\n", note)
            self.assertFalse(any("re-solving" in r.getMessage() for r in recs))
        self.assertAlmostEqual(results[2], results[6], places=8)

    def test_projected_solve_repulsive_channel_reports_least_negative(self):
        matvec, _basis = self._all_negative_kernel()
        with _capture_dynamic_warnings() as recs:
            out = self._run(matvec, {"solver_mode": "eigenvalue",
                                     "num_eigenvalues": 2})
        lam, _g, _e, _m, _note, _l, _w, sector, selection = out
        self.assertAlmostEqual(lam, -0.5, places=5)   # least negative in channel
        self.assertEqual(selection, "LR_projected")
        self.assertEqual(sector, "channel")
        self.assertFalse(any("re-solving" in r.getMessage() for r in recs))

    def test_projected_solve_runs_a_single_leading_solve(self):
        # "no more than one extra solve on any path": the projected path solves
        # the projected operator exactly once (the scale preliminary is a raw
        # ARPACK pass, not a _solve_leading call).
        from hwave.solver.eliashberg import eigen as sc_eigen
        matvec = self._masked_positive_kernel()
        calls = []
        real_solve = sc_eigen._solve_leading

        def counting(*a, **k):
            calls.append(1)
            return real_solve(*a, **k)

        with _mock.patch.object(sc_eigen, "_solve_leading", side_effect=counting):
            self._run(matvec, {"solver_mode": "eigenvalue",
                               "num_eigenvalues": 3})
        self.assertEqual(len(calls), 1, "projected path must not re-solve")

    def test_non_conserving_falls_back_to_unprojected_retry(self):
        matvec = self._non_conserving_kernel()
        calls = []
        from hwave.solver.eliashberg import eigen as sc_eigen
        real_solve = sc_eigen._solve_leading

        def counting(*a, **k):
            calls.append(k.get("spectral_shift"))
            return real_solve(*a, **k)

        with _mock.patch.object(sc_eigen, "_solve_leading", side_effect=counting):
            with _capture_dynamic_warnings() as recs:
                out = self._run(matvec, {"solver_mode": "eigenvalue",
                                         "num_eigenvalues": 2})
        selection = out[8]
        note = out[4]
        # the swap kernel has no channel eigenpair at all: after the re-solve
        # the run reports NaN, labelled "not-converged" (never the solve's
        # "LR_retry" next to a NaN)
        self.assertTrue(np.isnan(out[0]))
        self.assertEqual(out[7], "none")
        self.assertEqual(selection, "not-converged")
        # exactly one extra solve: the plain LM solve then the auto re-solve
        self.assertEqual(len(calls), 2, calls)
        # its shift is sized from the LM set (issue #298): a number >= the
        # largest |lambda|, not "auto", which would repeat the LM solve
        self.assertIsInstance(calls[1], float)
        # the swap kernel's eigenvalues are +-1
        self.assertGreaterEqual(calls[1], 1.0)
        self.assertIsNotNone(note)
        self.assertEqual(
            1, len([r for r in recs
                    if "re-solving with spectral_shift" in r.getMessage()]))

    def _masked_negative_lm_kernel(self, conserving=True):
        # Issue #392: the channel holds a small POSITIVE eigenvalue (+0.15)
        # behind two larger-magnitude NEGATIVE channel modes (-0.9, -0.7), so
        # a which='LM' set of two holds only negative channel eigenvalues.
        # With conserving=False a weak swap of an even- and an odd-frequency
        # state (eigenvalues +-0.01) breaks the channel conservation, so the
        # run takes the unprojected path.
        basis = _orthonormal_in_sector(self.SHAPE, self.CHANNEL, 3, 60)
        diag = _diagonal_kernel(basis, [0.15, -0.9, -0.7], rest_scale=0.0)
        if conserving:
            return diag, basis
        u = _pure_sector(self.SHAPE, "even_k_even_w", 70).ravel()
        for b in basis:
            u = u - np.vdot(b, u) * b
        u = u / np.linalg.norm(u)
        w = _pure_sector(self.SHAPE, "even_k_odd_w", 71).ravel()
        w = w / np.linalg.norm(w)

        def matvec(x):
            x = np.asarray(x).ravel().astype(complex)
            cu, cw = np.vdot(u, x), np.vdot(w, x)
            return diag(x - cu * u - cw * w) + 0.01 * (cu * w + cw * u)
        return matvec, basis

    def test_seeded_run_reports_largest_real_channel_projected(self):
        # Issue #392: a seeded run (hwave_tsweep's continuation) must report
        # the same largest-real leader as the unseeded one. The seed is a
        # neighbouring (negative) branch's eigenvector, so it is only the
        # ARPACK start vector; it does not select the eigenvalue.
        matvec, basis = self._masked_negative_lm_kernel(conserving=True)
        eli = {"solver_mode": "eigenvalue", "num_eigenvalues": 2}
        ref = self._run(matvec, eli)
        self.assertAlmostEqual(ref[0], 0.15, places=5)
        for seed in (basis[1], basis[0] + 0.3 * basis[2]):
            out = self._run(matvec, eli, seed_vec=seed.copy())
            lam, _g, _e, _m, _note, _l, _w, sector, selection = out
            self.assertAlmostEqual(lam, 0.15, places=5)
            self.assertEqual(selection, "LR_projected")
            self.assertEqual(sector, "channel")

    def test_seeded_run_reports_largest_real_unprojected(self):
        # Issue #392 on the unprojected path (the kernel does not conserve
        # the channel): the seeded run must get the same largest-real
        # re-solve as the unseeded run, never the negative which='LM' leader.
        matvec, basis = self._masked_negative_lm_kernel(conserving=False)
        eli = {"solver_mode": "eigenvalue", "num_eigenvalues": 2}
        ref = self._run(matvec, eli)
        self.assertAlmostEqual(ref[0], 0.15, places=5)
        self.assertEqual(ref[8], "LR_retry")
        for seed in (basis[1], basis[0] + 0.3 * basis[2]):
            with _capture_dynamic_warnings():
                out = self._run(matvec, eli, seed_vec=seed.copy())
            lam, _g, _e, _m, note, _l, _w, sector, selection = out
            self.assertAlmostEqual(lam, 0.15, places=5)
            self.assertNotEqual(selection, "LM")
            self.assertEqual(selection, "LR_retry")
            self.assertEqual(sector, "channel")
            self.assertIn("spectral_shift='auto'", note)

    def test_unprojected_retry_makes_no_second_lm_solve(self):
        # Issue #298: the first which='LM' set holds the largest |lambda|, so
        # the re-solve's shift needs no spectral-radius solve of its own
        from hwave.solver.eliashberg import eigen as sc_eigen
        real_eigs, solves = sc_eigen.eigs, []

        def eigs(A, *a, **k):
            solves.append(k["which"])
            return real_eigs(A, *a, **k)

        matvec, _basis = self._masked_negative_lm_kernel(conserving=False)
        with _mock.patch.object(sc_eigen, "eigs", eigs), _capture_dynamic_warnings():
            out = self._run(matvec, {"solver_mode": "eigenvalue", "num_eigenvalues": 2})
        self.assertAlmostEqual(out[0], 0.15, places=5)
        self.assertEqual(out[8], "LR_retry")
        self.assertEqual(solves, ["LM", "LR"])

    def test_seeded_run_uses_the_seed_as_start_vector(self):
        # the seed still reaches ARPACK as its start vector (v0): on the
        # projected path as its sector part, on the unprojected one as is
        from hwave.solver.eliashberg import eigen as sc_eigen
        for conserving in (True, False):
            matvec, basis = self._masked_negative_lm_kernel(conserving)
            seed = basis[1].copy()
            starts = []
            real_solve = sc_eigen._solve_leading

            def spy(*a, **k):
                starts.append(k.get("start_vec"))
                self.assertIsNone(k.get("seed_vec"))
                return real_solve(*a, **k)

            with _mock.patch.object(sc_eigen, "_solve_leading",
                                    side_effect=spy):
                with _capture_dynamic_warnings():
                    self._run(matvec, {"solver_mode": "eigenvalue",
                                       "num_eigenvalues": 2}, seed_vec=seed)
            self.assertTrue(starts)
            for s in starts:
                self.assertIsNotNone(s)
                self.assertGreater(np.linalg.norm(s), 0.5)

    def _projected_start(self, seed):
        from hwave.solver.eliashberg import eigen as sc_eigen
        matvec, _basis = self._masked_negative_lm_kernel(conserving=True)
        starts = []
        real_solve = sc_eigen._solve_leading

        def spy(*a, **k):
            starts.append(k.get("start_vec"))
            return real_solve(*a, **k)

        with _mock.patch.object(sc_eigen, "_solve_leading", side_effect=spy):
            out = self._run(matvec, {"solver_mode": "eigenvalue",
                                     "num_eigenvalues": 2}, seed_vec=seed)
        self.assertEqual(out[8], "LR_projected")
        self.assertAlmostEqual(out[0], 0.15, places=5)
        return starts

    def _hidden_channel_leader_kernel(self, conserving=False):
        # Review I1: the channel holds 0.5 and a complex pair 0.05 +- 0.9i; an
        # odd-frequency mode sits at +1.0. With num_eigenvalues = 3 the LM set
        # is {0.05 +- 0.9i, 1.0}: its largest real part (1.0) passes the
        # global LM bound, and the first channel match (0.05) is positive,
        # yet the channel's largest real part is 0.5. conserving=False adds a
        # weak even/odd swap (+-0.01) so the solve is unprojected.
        ch = _orthonormal_in_sector(self.SHAPE, self.CHANNEL, 4, 80)
        odd = _orthonormal_in_sector(self.SHAPE, "even_k_odd_w", 2, 90)
        rot = np.array([[0.05, 0.9], [-0.9, 0.05]])

        def matvec(x):
            x = np.asarray(x).ravel().astype(complex)
            c = [np.vdot(u, x) for u in ch]
            d = [np.vdot(u, x) for u in odd]
            out = 0.5 * c[0] * ch[0] + 1.0 * d[0] * odd[0]
            r = rot @ np.array([c[1], c[2]])
            out = out + r[0] * ch[1] + r[1] * ch[2]
            if not conserving:
                out = out + 0.01 * (c[3] * odd[1] + d[1] * ch[3])
            return out
        return matvec, ch

    def test_unprojected_lm_certifies_the_channel_leader(self):
        # the per-channel form of the LM bound: the reported channel leader
        # must have Re >= the smallest |lambda| of the LM set, else the run
        # re-solves for the largest real part (seeded or not)
        matvec, ch = self._hidden_channel_leader_kernel(conserving=False)
        for seed in (None, ch[1].copy()):
            with self.subTest(seeded=seed is not None):
                with _capture_dynamic_warnings():
                    out = self._run(matvec, {"solver_mode": "eigenvalue",
                                             "num_eigenvalues": 3},
                                    seed_vec=seed)
                lam, _g, _e, _m, note, _l, _w, sector, selection = out
                self.assertAlmostEqual(lam, 0.5, places=6)
                self.assertEqual(sector, "channel")
                self.assertEqual(selection, "LR_retry")
                self.assertIn("spectral_shift='auto'", note)
        # a larger LM set already certifies it: no re-solve, label LM
        out = self._run(matvec, {"solver_mode": "eigenvalue",
                                 "num_eigenvalues": 6})
        self.assertAlmostEqual(out[0], 0.5, places=6)

    def test_projected_solve_certifies_the_channel_leader(self):
        # the projected (in-sector) solve is certified by the shared driver's
        # own LM bound on the sector operator: same kernel, conserving
        matvec, _ch = self._hidden_channel_leader_kernel(conserving=True)
        out = self._run(matvec, {"solver_mode": "eigenvalue",
                                 "num_eigenvalues": 2})
        self.assertAlmostEqual(out[0], 0.5, places=6)
        self.assertEqual(out[8], "LR_projected")

    def test_projected_start_is_the_seeds_sector_part(self):
        # a seed with in-sector and out-of-sector parts: only Q^H seed (the
        # sector coordinates of its in-sector part) reaches the sector solve
        from hwave.solver.eliashberg import dynamic as ed
        _to_full, to_reduced, dim = ed._channel_sector_basis(self.SHAPE,
                                                             "singlet")
        inside = _pure_sector(self.SHAPE, self.CHANNEL, 501).ravel()
        outside = (_pure_sector(self.SHAPE, "odd_k_even_w", 502).ravel()
                   + _pure_sector(self.SHAPE, "even_k_odd_w", 503).ravel())
        seed = 0.6 * inside + 2.0 * outside
        before = seed.copy()
        starts = self._projected_start(seed)
        self.assertTrue(starts)
        for st in starts:
            st = np.asarray(st)
            self.assertEqual(st.shape, (dim,))
            np.testing.assert_allclose(st, to_reduced(seed), atol=1e-13)
            np.testing.assert_allclose(st, to_reduced(0.6 * inside),
                                       atol=1e-13)
            self.assertAlmostEqual(np.linalg.norm(st),
                                   0.6 * np.linalg.norm(inside), places=10)
        np.testing.assert_array_equal(seed, before)

    def test_projected_start_falls_back_below_the_threshold(self):
        # an in-sector part below 1e-8 of the seed's norm: the sector solve
        # starts from the generic vector (start_vec None), as unseeded
        inside = _pure_sector(self.SHAPE, self.CHANNEL, 511).ravel()
        outside = _pure_sector(self.SHAPE, "odd_k_even_w", 512).ravel()
        for eps, unseeded in ((1e-10, True), (1e-6, False)):
            with self.subTest(eps=eps):
                seed = (outside / np.linalg.norm(outside)
                        + eps * inside / np.linalg.norm(inside))
                starts = self._projected_start(seed)
                self.assertTrue(starts)
                for st in starts:
                    self.assertIs(st is None, unseeded)

    def test_shift_invert_seed_tracks_the_overlapping_branch(self):
        # With a shift-invert method the seed keeps its historical role: among
        # the returned eigenpairs (-0.9 and -0.7 near sigma_shift = -0.85) it
        # selects the one overlapping it (-0.9), not the returned set's
        # largest real part (-0.7). Without the seed the solver must
        # recover the true channel leader (-0.5), outside this pair.
        matvec, basis = self._all_negative_kernel()
        eli = {"solver_mode": "eigenvalue", "num_eigenvalues": 2,
               "eigenvalue_method": "shift-invert-gmres",
               "sigma_shift": -0.85}
        lam_unseeded = self._run(matvec, eli)[0]
        self.assertAlmostEqual(lam_unseeded, -0.5, places=5)
        info = {}
        from hwave.solver.eliashberg import dynamic as ed
        out = ed.run_leading_eigenproblem(
            matvec, self.SHAPE, eli, "singlet",
            phi0=_pure_sector(self.SHAPE, self.CHANNEL, 900),
            seed_vec=basis[0].copy(), use_ir=False, axF=None,
            nmat=self.SHAPE[-1], info_out=info)
        lam, gap, _e, _m, note, _l, _w, sector, selection = out
        self.assertAlmostEqual(lam, -0.9, places=5)
        self.assertEqual(selection, "shift-invert")
        # the outputs say the value is the seed-tracked branch (issue #392
        # review); the unseeded run carries no such note
        self.assertIs(info.get("seed_tracked_branch"), True)
        self.assertIn(ed.SEED_BRANCH_NOTE, note)
        self.assertEqual(ed.seed_branch_meta(info),
                         {"eigenvalue_seed_branch": ed.SEED_BRANCH_NOTE})
        info0 = {}
        out0 = ed.run_leading_eigenproblem(
            matvec, self.SHAPE, eli, "singlet",
            phi0=_pure_sector(self.SHAPE, self.CHANNEL, 900),
            seed_vec=None, use_ir=False, axF=None, nmat=self.SHAPE[-1],
            info_out=info0)
        self.assertFalse(info0.get("seed_tracked_branch", False))
        self.assertNotIn(ed.SEED_BRANCH_NOTE, out0[4] or "")
        self.assertEqual(ed.seed_branch_meta(info0), {})
        self.assertEqual(sector, "channel")
        ov = abs(np.vdot(basis[0], np.asarray(gap).ravel())) \
            / np.linalg.norm(gap)
        self.assertGreater(ov, 0.999)

    def test_dense_path_reports_dense_selection(self):
        # A 2-dimensional operator routes through _solve_leading's dense path,
        # which is a largest-real solve, not "LM"; the provenance must say so and
        # no redundant re-solve may run (should_fix #3/#4). A seed keeps the run
        # on the unprojected path so the dense selection is what is reported.
        from hwave.solver.eliashberg import dynamic as ed
        from hwave.solver.eliashberg import eigen as sc_eigen
        shape = (1, 1, 1, 1, 1, 2)
        M = np.array([[0.3, 0.1], [0.05, 0.2]], dtype=complex)

        def matvec(x):
            return M @ np.asarray(x).ravel()

        phi0 = np.ones(shape, dtype=complex)
        phi0 /= np.linalg.norm(phi0)
        seed = np.array([1.0, 0.0], dtype=complex)
        calls = []
        real_solve = sc_eigen._solve_leading

        def counting(*a, **k):
            calls.append(1)
            return real_solve(*a, **k)

        with _mock.patch.object(sc_eigen, "_solve_leading", side_effect=counting):
            with _capture_dynamic_warnings() as recs:
                out = ed.run_leading_eigenproblem(
                    matvec, shape, {"solver_mode": "eigenvalue",
                                    "num_eigenvalues": 2},
                    "singlet", phi0=phi0, seed_vec=seed, use_ir=False, axF=None,
                    nmat=2)
        self.assertEqual(out[8], "dense-LR")
        self.assertEqual(len(calls), 1, "dense path must not re-solve")
        self.assertFalse(any("re-solving" in r.getMessage() for r in recs))

    def test_eigenvalue_selection_in_file_header_and_npz(self):
        from hwave.solver.eliashberg import dynamic as ed
        tmp = _tempfile.mkdtemp()
        try:
            gap = np.zeros(self.SHAPE, dtype=complex)
            gap[0, 0, 0, 0, 0, self.SHAPE[-1] // 2] = 1.0
            kx = np.linspace(0.0, 2 * np.pi, self.SHAPE[2], endpoint=False)
            ky = np.linspace(0.0, 2 * np.pi, self.SHAPE[3], endpoint=False)
            kz = np.linspace(0.0, 2 * np.pi, self.SHAPE[4], endpoint=False)
            ed.write_dynamic_outputs(
                tmp, gap, 0.15, 0.5, "singlet", kx, ky, kz, 2.0,
                eigenvalue_selection="LR_projected")
            with np.load(_os.path.join(tmp, "gap_dynamic.npz"),
                         allow_pickle=False) as d:
                self.assertIn("eigenvalue_selection", d.files)
                self.assertEqual(str(d["eigenvalue_selection"]), "LR_projected")
            ev_path = _os.path.join(tmp, "eigenvalue.dat")
            ed.write_eigenvalue_file(ev_path, 0.15, None, None, None,
                                     eigenvalue_selection="LR_projected")
            with open(ev_path) as fh:
                text = fh.read()
            self.assertIn("# eigenvalue_selection: LR_projected", text)
            # omitted when None
            ev_path2 = _os.path.join(tmp, "eigenvalue2.dat")
            ed.write_eigenvalue_file(ev_path2, 0.15, None, None, None)
            with open(ev_path2) as fh:
                self.assertNotIn("eigenvalue_selection", fh.read())
        finally:
            _shutil.rmtree(tmp, ignore_errors=True)


# --- issue #203: on-site static chi kept as a flat operator, like the bond ---

def _write_static_dominated_flex(outdir, C0, Nx=4, Ny=4, Nz=1, nmat=256,
                                 beta=2.0):
    """A FLEX output whose spin susceptibility is STATIC-DOMINATED: a large
    frequency-flat component ``C0`` plus a small dynamic bump. This is the
    near-critical regime issue #57/#203 care about; on the IR path the flat
    component must be retained as an operator, not aliased into the bosonic
    fit. green is a plain non-interacting Green function on the cos band."""
    import os
    os.makedirs(outdir, exist_ok=True)
    nvol = Nx * Ny * Nz
    kx = 2 * np.pi * np.arange(Nx) / Nx
    ky = 2 * np.pi * np.arange(Ny) / Ny
    eps = (-2 * (np.cos(kx)[:, None] + np.cos(ky)[None, :])).reshape(nvol)
    nf = 2 * np.arange(nmat) + 1 - nmat
    wf = nf * np.pi / beta
    green = np.empty((1, nmat, nvol, 1, 1), dtype=complex)
    for v in range(nvol):
        green[0, :, v, 0, 0] = 1.0 / (1j * wf - eps[v])
    nb = 2 * np.arange(nmat) - nmat
    wb = nb * np.pi / beta
    g = 1.5
    dyn = 0.3 / (1.0 + (wb / g) ** 2)
    chis = np.empty((nmat, nvol, 1, 1), dtype=complex)
    chic = np.empty((nmat, nvol, 1, 1), dtype=complex)
    for v in range(nvol):
        chis[:, v, 0, 0] = C0 + dyn              # large flat + small dynamic
        chic[:, v, 0, 0] = 0.05 + 0.02 / (1.0 + (wb / g) ** 2)
    np.savez(os.path.join(outdir, "chiq_s.npz"), chiq_s=chis,
             chi_convention="myo", chi_orbital_layout="acbd",
             momentum_convention="e_plus_ikR")
    np.savez(os.path.join(outdir, "chiq_c.npz"), chiq_c=chic,
             chi_convention="myo", chi_orbital_layout="acbd",
             momentum_convention="e_plus_ikR")
    np.savez(os.path.join(outdir, "green.npz"), green=green,
             momentum_convention="e_plus_ikR")


def _solve_dynamic_lambda(indir, outdir, basis="uniform", keep_static=False,
                          ir_wmax=10.0):
    """The DOMINANT (largest-magnitude) eigenvalue of the dynamic kernel.

    The flat component of this fixture makes that eigenvalue large and
    negative, so the unshifted power iteration (spectral_shift = "none")
    stops on the sign-alternating two-cycle and reports NaN; the signed
    Rayleigh quotient of the cycling iterate -- the dominant eigenvalue the
    issue #203 comparison is about -- is read from the driver's record."""
    from unittest import mock
    from hwave.solver.eliashberg import eigen as sc_eigen
    from hwave.solver.eliashberg import dynamic as ed
    records = []
    real = sc_eigen._solve_leading

    def spy(*a, **k):
        out = real(*a, **k)
        records.append(out[2])
        return out

    eli = {"chi0q_mode": "flex", "frequency": "dynamic",
           "pairing_type": "singlet", "solver_mode": "iteration",
           "num_eigenvalues": 1, "max_iter": 200, "spectral_shift": "none"}
    if basis != "uniform":
        eli["matsubara_basis"] = basis
        eli["ir_wmax"] = ir_wmax
        if keep_static:
            eli["ir_keep_static_chi"] = True
    inp = {"mode": {"param": {"T": 0.5, "CellShape": [4, 4, 1],
                              "SubShape": [1, 1, 1], "Nmat": 256,
                              "filling": 0.5}},
           "file": {"input": {"interaction": {
                        "path_to_input": indir, "Geometry": "geom.dat",
                        "Transfer": "transfer.dat",
                        "CoulombIntra": "coulombintra.dat"}},
                    "output": {"path_to_output": outdir}},
           "eliashberg": eli}
    with mock.patch.object(sc_eigen, "_solve_leading", spy):
        lam = ed.solve_dynamic(inp)
    info = records[-1]
    if info.get("two_cycle"):
        assert np.isnan(lam)
        return info["cycle_eigenvalue"]
    return lam


def test_ir_keep_static_chi_matches_uniform_for_large_flat_component(tmp_path):
    """Issue #203: with a static-dominated spin susceptibility, the IR path
    with ir_keep_static_chi retains the flat component as an operator (like the
    bond path) and its leading eigenvalue AGREES with the uniform-grid result.
    Dropping the constant instead (no keep_static) loses the static weight and
    gives a badly wrong eigenvalue -- and the OLD keep behaviour, which added
    the flat constant back onto every frequency node, aliased it into the
    bosonic IR fit and was also wrong."""
    pytest.importorskip("sparse_ir")
    import os
    indir = str(tmp_path / "in")
    os.makedirs(indir, exist_ok=True)
    _write_geom_transfer_coulomb(indir, norb=1)
    out_u = str(tmp_path / "out_u")
    out_ir = str(tmp_path / "out_ir")
    out_ir_nk = str(tmp_path / "out_ir_nk")
    for d in (out_u, out_ir, out_ir_nk):
        _write_static_dominated_flex(d, C0=3.0)

    lam_u = _solve_dynamic_lambda(indir, out_u, "uniform")
    lam_ir = _solve_dynamic_lambda(indir, out_ir, "ir", keep_static=True)
    lam_ir_nokeep = _solve_dynamic_lambda(indir, out_ir_nk, "ir",
                                          keep_static=False)

    assert np.isfinite(lam_u) and np.isfinite(lam_ir)
    # the retained flat operator reproduces the uniform-grid eigenvalue
    assert abs(lam_ir - lam_u) / abs(lam_u) < 2e-2, \
        "lam_ir={} lam_u={}".format(lam_ir, lam_u)
    # dropping the large static component instead is far off: keeping it matters
    assert abs(lam_ir_nokeep - lam_u) / abs(lam_u) > 0.2, \
        "dropping the static component should be wrong: nokeep={} u={}".format(
            lam_ir_nokeep, lam_u)


def test_tsweep_parser_reads_the_dynamic_leader(tmp_path):
    """hwave_tsweep's parser on a dynamic on-site eigenvalue.dat: the parsed
    value and row 0 equal the solver's returned leader."""
    import os
    from hwave import tsweep
    from hwave.solver.eliashberg import dynamic as ed
    input_dir = str(tmp_path / "input")
    output_dir = str(tmp_path / "output")
    os.makedirs(output_dir, exist_ok=True)
    _write_geom_transfer_coulomb(input_dir, norb=1)
    m = _write_symmetric_flex_fixture(tmp_path / "output", nmat=8)
    lam = ed.solve_dynamic(_dynamic_input_dict(input_dir, output_dir,
                                               m["nmat"]))
    path = os.path.join(output_dir, "eigenvalue.dat")
    re, _im, _match = tsweep.parse_leading_eig(path)
    assert abs(re - lam) <= 1e-7 * max(1.0, abs(lam))
    rows = [l.split() for l in open(path)
            if l.strip() and not l.startswith("#") and len(l.split()) >= 4]
    assert int(rows[0][0]) == 0
    assert abs(float(rows[0][1]) - lam) <= 1e-7 * max(1.0, abs(lam))


# --- issue #318: the projected channel solve in the sector's own coordinates --

def _channel_projector_matrix(shape, pairing_type):
    """Dense matrix of ``_project_parity_dynamic`` on flat vectors."""
    from hwave.solver.eliashberg import dynamic as ed
    n = int(np.prod(shape))
    eye = np.eye(n, dtype=complex)
    return np.column_stack([ed._project_parity_dynamic(
        eye[:, j].reshape(shape), pairing_type).ravel() for j in range(n)])


# odd and even k grids, odd and even Nmat, one to three orbitals, grids on
# which every k is its own inverse (an empty single-orbital triplet sector)
_SECTOR_SHAPES = ((1, 1, 4, 4, 1, 8), (1, 1, 5, 3, 1, 6), (2, 2, 4, 1, 1, 4),
                  (2, 2, 3, 2, 1, 2), (1, 1, 2, 1, 1, 4), (3, 3, 2, 2, 1, 4),
                  (1, 1, 4, 1, 1, 5), (2, 2, 2, 2, 2, 3))


class TestChannelSectorBasis(_unittest.TestCase):
    """``_channel_sector_basis`` is an isometry Q onto the channel's
    even-frequency sector: Q^H Q = I and Q Q^H = P (the channel projector),
    with ``to_reduced`` = Q^H."""

    def test_isometry_onto_the_channel_sector(self):
        from hwave.solver.eliashberg import dynamic as ed
        rng = np.random.default_rng(318)
        for shape in _SECTOR_SHAPES:
            for pairing_type in ("singlet", "triplet"):
                with self.subTest(shape=shape, pairing_type=pairing_type):
                    to_full, to_red, dim = ed._channel_sector_basis(
                        shape, pairing_type)
                    P = _channel_projector_matrix(shape, pairing_type)
                    self.assertEqual(dim, int(round(np.trace(P).real)))
                    n = P.shape[0]
                    x = rng.standard_normal(n) + 1j * rng.standard_normal(n)
                    if dim == 0:
                        self.assertEqual(np.linalg.norm(P), 0.0)
                        continue
                    eye = np.eye(dim, dtype=complex)
                    Q = np.column_stack([np.asarray(to_full(eye[:, j])).ravel()
                                         for j in range(dim)])
                    self.assertEqual(Q.shape, (n, dim))
                    np.testing.assert_allclose(Q.conj().T @ Q, eye,
                                               atol=1e-14)
                    np.testing.assert_allclose(Q @ Q.conj().T, P, atol=1e-14)
                    np.testing.assert_allclose(to_red(x), Q.conj().T @ x,
                                               atol=1e-14)
                    np.testing.assert_allclose(to_full(to_red(x)), P @ x,
                                               atol=1e-14)


def _reference_sector_maps(shape, pairing_type):
    """The sector maps written directly with the channel projector (two
    applications of ``_project_parity_dynamic`` per round trip): the
    reference the precomputed gather/scatter maps must reproduce."""
    from hwave.solver.eliashberg import dynamic as ed
    n = int(np.prod(shape))
    flat = np.arange(n)
    idx = flat.reshape(shape)
    pk = np.ascontiguousarray(ed._reverse_k_and_orbital_dynamic(idx)).ravel()
    pw = np.ascontiguousarray(ed._reverse_w_dynamic(idx)).ravel()
    rep_of = np.minimum(np.minimum(flat, pk), np.minimum(pw, pk[pw]))
    reps = np.unique(rep_of)

    def P(v):
        return np.asarray(ed._project_parity_dynamic(
            np.asarray(v).reshape(shape), pairing_type)).ravel()
    e = np.zeros(n)
    e[reps] = 1.0
    norm2 = np.zeros(n)
    np.add.at(norm2, rep_of, np.abs(P(e)) ** 2)
    w = np.sqrt(norm2[reps])
    keep = w > 1.0e-12
    reps, w = reps[keep], w[keep]

    def to_full(c):
        g = np.zeros(n, dtype=complex)
        g[reps] = np.asarray(c).ravel() / w
        return P(g)

    def to_red(v):
        return P(v)[reps] / w
    return to_full, to_red, int(reps.size)


class TestChannelSectorMapsMatchTheProjector(_unittest.TestCase):
    """The precomputed sector maps equal the projector-based ones to
    round-off (<= 1e-15 relative), on every shape and channel."""

    def test_maps_equal_the_projector_form(self):
        from hwave.solver.eliashberg import dynamic as ed
        rng = np.random.default_rng(3180)
        for shape in _SECTOR_SHAPES + ((1, 1, 8, 8, 1, 16),
                                       (2, 2, 6, 4, 1, 10)):
            for pairing_type in ("singlet", "triplet"):
                with self.subTest(shape=shape, pairing_type=pairing_type):
                    f, r, d = ed._channel_sector_basis(shape, pairing_type)
                    f0, r0, d0 = _reference_sector_maps(shape, pairing_type)
                    self.assertEqual(d, d0)
                    n = int(np.prod(shape))
                    v = rng.standard_normal(n) + 1j * rng.standard_normal(n)
                    c = rng.standard_normal(d) + 1j * rng.standard_normal(d)
                    a, b = np.asarray(r(v)), np.asarray(r0(v))
                    self.assertEqual(a.shape, (d,))
                    self.assertLessEqual(np.max(np.abs(a - b), initial=0.0),
                                         1e-15 * np.linalg.norm(v))
                    a, b = np.asarray(f(c)), np.asarray(f0(c))
                    self.assertEqual(a.shape, (n,))
                    self.assertLessEqual(np.max(np.abs(a - b), initial=0.0),
                                         1e-15 * max(np.linalg.norm(c), 1.0))


def _sector_conserving_kernel(shape, pairing_type, sector_block, other_block,
                              seed=0):
    """A kernel that conserves the channel sector: ``sector_block`` (a
    ``(d, d)`` matrix, or a callable ``d -> matrix``) on an orthonormal basis
    of the sector, ``other_block`` likewise on its complement. Returns the
    dense matrix and the sector basis."""
    P = _channel_projector_matrix(shape, pairing_type)
    U, s, _ = np.linalg.svd(P)
    r = int((s > 1e-8).sum())
    B, C = U[:, :r], U[:, r:]
    A = sector_block(r) if callable(sector_block) else sector_block
    D = (other_block(C.shape[1]) if callable(other_block)
         else other_block * np.eye(C.shape[1]))
    return B @ A @ B.conj().T + C @ D @ C.conj().T, B


class TestReducedChannelSolve(_unittest.TestCase):
    """The projected dynamic solve runs the shared largest-real-part driver on
    the channel sector's own coordinates (issue #318): the operator has the
    sector's dimension, the reported leader is the sector's largest real
    part, and a failed solve follows the shared contract."""

    SHAPE = (1, 1, 4, 4, 1, 4)

    def _run(self, M, pairing_type, shape=None, **eli):
        from hwave.solver.eliashberg import dynamic as ed
        shape = shape or self.SHAPE
        info = {}
        rng = np.random.default_rng(5)
        phi0 = ed._project_seed_dynamic(
            rng.standard_normal(shape) + 1j * rng.standard_normal(shape),
            pairing_type)
        eli = dict({"solver_mode": "eigenvalue", "num_eigenvalues": 4}, **eli)
        out = ed.run_leading_eigenproblem(
            lambda x: M @ np.asarray(x).ravel(), shape, eli, pairing_type,
            phi0=phi0, seed_vec=None, use_ir=False, axF=None,
            nmat=shape[-1], info_out=info)
        return out, info

    @staticmethod
    def _random_block(seed, scale=1.0, shift=0.0):
        def make(d):
            rng = np.random.default_rng(seed)
            return (shift * np.eye(d) + scale * (rng.standard_normal((d, d))
                    + 1j * rng.standard_normal((d, d))) / np.sqrt(d))
        return make

    def test_solve_runs_on_the_sector_dimension(self):
        from hwave.solver.eliashberg import eigen as sc_eigen
        from hwave.solver.eliashberg import dynamic as ed
        for pairing_type in ("singlet", "triplet"):
            with self.subTest(pairing_type=pairing_type):
                M, _B = _sector_conserving_kernel(
                    self.SHAPE, pairing_type, self._random_block(1),
                    self._random_block(2, scale=3.0))
                sizes = []
                real_solve = sc_eigen._solve_leading

                def spy(make_operator, vec_size, *a, **k):
                    sizes.append(vec_size)
                    return real_solve(make_operator, vec_size, *a, **k)
                with _mock.patch.object(sc_eigen, "_solve_leading", side_effect=spy):
                    out, _info = self._run(M, pairing_type)
                self.assertEqual(out[8], "LR_projected")
                _f, _r, dim = ed._channel_sector_basis(self.SHAPE,
                                                       pairing_type)
                self.assertEqual(sizes, [dim])
                self.assertLess(dim, M.shape[0])

    def test_leader_is_the_dense_sector_leader(self):
        """Non-normal sector blocks under a complement of larger magnitude
        and larger real part: the reported value is the sector's largest
        real part to round-off, and the returned gap is its eigenvector."""
        from hwave.solver.eliashberg import dynamic as ed
        for pairing_type in ("singlet", "triplet"):
            for seed in (3, 4):
                with self.subTest(pairing_type=pairing_type, seed=seed):
                    M, B = _sector_conserving_kernel(
                        self.SHAPE, pairing_type, self._random_block(seed),
                        self._random_block(seed + 10, scale=2.0, shift=2.0))
                    ev = np.linalg.eigvals(B.conj().T @ M @ B)
                    lead = ev[np.argmax(ev.real)]
                    out, info = self._run(M, pairing_type)
                    self.assertEqual(out[8], "LR_projected")
                    self.assertEqual(out[7], "channel")
                    self.assertIs(info["eigen_converged"], True)
                    self.assertLess(abs(out[0] - lead.real), 1e-10)
                    g = np.asarray(out[1]).ravel()
                    g = g / np.linalg.norm(g)
                    # the gap lies in the channel sector ...
                    np.testing.assert_allclose(
                        ed._project_parity_dynamic(g.reshape(self.SHAPE),
                                                   pairing_type).ravel(),
                        g, atol=1e-10)
                    # ... and is the leading eigenvector of the kernel
                    self.assertLess(np.linalg.norm(M @ g - lead * g), 1e-8)

    def test_repulsive_channel_below_a_large_complement(self):
        """Channel spectrum {-10, -12} under a complement at +100: the
        channel's largest real part, -10, is reported."""
        def block(d):
            return np.diag([-10.0] + [-12.0] * (d - 1)).astype(complex)
        for pairing_type in ("singlet", "triplet"):
            for other in (100.0, 0.5, -50.0):
                with self.subTest(pairing_type=pairing_type, other=other):
                    M, _B = _sector_conserving_kernel(
                        self.SHAPE, pairing_type, block, other)
                    out, info = self._run(M, pairing_type)
                    self.assertAlmostEqual(out[0], -10.0, delta=1e-10)
                    self.assertEqual(out[8], "LR_projected")
                    self.assertIs(info["eigen_converged"], True)

    def test_failed_sector_solve_follows_the_shared_contract(self):
        """Every ARPACK call of the sector solve fails (non-convergence,
        another ARPACK error, non-finite eigenvalues): the sector is
        diagonalized densely up to _DENSE_FALLBACK_MAX; above it the run
        reports NaN, "not-converged", eigen_converged = false, with a finite
        gap in the channel sector."""
        from hwave.solver.eliashberg import eigen as sc_eigen
        import scipy.sparse.linalg as spl
        from hwave.solver.eliashberg import dynamic as ed
        def no_conv(A, k=6, **kw):
            raise spl.ArpackNoConvergence("forced", np.array([]),
                                          np.array([]))

        def other_error(A, k=6, **kw):
            raise spl.ArpackError(-3)

        def non_finite(A, k=6, **kw):
            return (np.full(k, np.nan, complex),
                    np.full((A.shape[0], k), np.nan, complex))
        for pairing_type in ("singlet", "triplet"):
            M, B = _sector_conserving_kernel(
                self.SHAPE, pairing_type, self._random_block(7),
                self._random_block(8, scale=2.0))
            ev = np.linalg.eigvals(B.conj().T @ M @ B)
            lead = float(ev.real.max())
            for failing in (no_conv, other_error, non_finite):
                for dense_max in (sc_eigen._DENSE_FALLBACK_MAX, 1):
                    with self.subTest(pairing_type=pairing_type,
                                      failing=failing.__name__,
                                      dense_max=dense_max), \
                            _mock.patch.object(sc_eigen, "eigs", failing), \
                            _mock.patch.object(spl, "eigs", failing), \
                            _mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX",
                                               dense_max):
                        out, info = self._run(M, pairing_type)
                        if dense_max > 1:
                            self.assertLess(abs(out[0] - lead), 1e-10)
                            self.assertEqual(out[8], "LR_projected")
                            self.assertIs(info["eigen_converged"], True)
                        else:
                            self.assertTrue(np.isnan(out[0]))
                            self.assertEqual(out[8], "not-converged")
                            self.assertIs(info["eigen_converged"], False)
                            g = np.asarray(out[1]).ravel()
                            self.assertTrue(np.all(np.isfinite(g)))
                            self.assertGreater(np.linalg.norm(g), 0.0)
                            np.testing.assert_allclose(
                                ed._project_parity_dynamic(
                                    g.reshape(self.SHAPE),
                                    pairing_type).ravel(), g, atol=1e-10)

    def test_listing_note_names_the_listed_set(self):
        """eigenvalue.dat says which set the projected listing holds: the
        sector's largest magnitudes for a plain solve, its largest real
        parts after the automatic re-solve or with a user spectral_shift.
        eigenvalue_selection stays "LR_projected" in every case."""
        import tempfile
        from hwave.solver.eliashberg import dynamic as ed
        def repulsive(d):
            return np.diag([-10.0] + [-12.0] * (d - 1)).astype(complex)
        cases = (
            # (sector block, eli overrides, expected listing text)
            (self._random_block(11, shift=2.0), {},
             "largest-magnitude eigenvalues of the 'singlet' channel sector "
             "(which='LM')"),
            (repulsive, {},
             "largest-real-part eigenvalues of the 'singlet' channel sector, "
             "re-solved with spectral_shift='auto'"),
            (self._random_block(11, shift=2.0), {"spectral_shift": "auto"},
             "largest-real-part eigenvalues of the 'singlet' channel sector "
             "(spectral_shift = auto applied)"),
            (self._random_block(11, shift=2.0), {"spectral_shift": 7.5},
             "largest-real-part eigenvalues of the 'singlet' channel sector "
             "(spectral_shift = 7.5 applied)"),
        )
        for block, eli, text in cases:
            with self.subTest(eli=eli, text=text):
                M, B = _sector_conserving_kernel(self.SHAPE, "singlet", block,
                                                 0.5)
                out, info = self._run(M, "singlet", **eli)
                lam, _g, evs, match, note = out[:5]
                self.assertEqual(out[8], "LR_projected")
                self.assertIn("eigenvalue listing: the {} ".format(len(evs))
                              + text, note)
                ev = np.linalg.eigvals(B.conj().T @ M @ B)
                if "largest-magnitude" in text:
                    want = ev[np.argsort(-np.abs(ev))[:len(evs)]]
                else:
                    want = ev[np.argsort(-ev.real)[:len(evs)]]
                np.testing.assert_allclose(np.sort_complex(np.asarray(evs)),
                                           np.sort_complex(want), atol=1e-8)
                tmp = tempfile.mkdtemp()
                try:
                    path = _os.path.join(tmp, "eigenvalue.dat")
                    ed.write_eigenvalue_file(
                        path, lam, evs, match, note,
                        eigenvalue_selection=out[8], selection=out[7])
                    with open(path) as fh:
                        text_out = fh.read()
                    self.assertIn("# eigenvalue listing: the {} ".format(
                        len(evs)) + text, text_out)
                    self.assertIn("# eigenvalue_selection: LR_projected",
                                  text_out)
                finally:
                    _shutil.rmtree(tmp, ignore_errors=True)

    def test_no_listing_note_without_a_listing(self):
        """A failed sector solve (NaN, "not-converged") names no set."""
        from hwave.solver.eliashberg import eigen as sc_eigen
        import scipy.sparse.linalg as spl
        M, _B = _sector_conserving_kernel(self.SHAPE, "singlet",
                                          self._random_block(12), 0.5)

        def failing(A, k=6, **kw):
            raise spl.ArpackNoConvergence("forced", np.array([]),
                                          np.array([]))
        with _mock.patch.object(sc_eigen, "eigs", failing), \
                _mock.patch.object(sc_eigen, "_DENSE_FALLBACK_MAX", 1):
            out, _info = self._run(M, "singlet")
        self.assertEqual(out[8], "not-converged")
        self.assertTrue(out[4] is None or "eigenvalue listing" not in out[4])
        # below the dense limit the same failure is diagonalized densely,
        # and the listing says so
        with _mock.patch.object(sc_eigen, "eigs", failing):
            out, _info = self._run(M, "singlet")
        self.assertEqual(out[8], "LR_projected")
        self.assertIn("largest-real-part eigenvalues of the 'singlet' channel "
                      "sector (dense diagonalization of the sector)", out[4])

    def test_user_spectral_shift_reaches_the_sector_solve(self):
        """The sector solve uses the user's spectral_shift (largest real part
        of the shifted sector operator), like the static sector solve."""
        from hwave.solver.eliashberg import eigen as sc_eigen
        M, B = _sector_conserving_kernel(
            self.SHAPE, "singlet", self._random_block(9),
            self._random_block(10, scale=2.0))
        ev = np.linalg.eigvals(B.conj().T @ M @ B)
        for shift in ("auto", 7.5, None):
            with self.subTest(shift=shift):
                seen = []
                real_solve = sc_eigen._solve_leading

                def spy(*a, **k):
                    seen.append(k.get("spectral_shift"))
                    return real_solve(*a, **k)
                eli = {} if shift is None else {"spectral_shift": shift}
                with _mock.patch.object(sc_eigen, "_solve_leading", side_effect=spy):
                    out, _info = self._run(M, "singlet", **eli)
                self.assertEqual(seen, [shift])
                self.assertLess(abs(out[0] - ev.real.max()), 1e-10)


@pytest.mark.parametrize("spin_orbital,bond", [(False, False), (True, False), (False, True)])
@solver_checks_only()
def test_malformed_thread_count_is_refused_first(spin_orbital, bond, monkeypatch):
    """HWAVE_RPA_THREADS is checked with fft_workers, before anything is read."""
    from hwave.solver.eliashberg import dynamic as ed
    monkeypatch.setenv("HWAVE_RPA_THREADS", "many")
    config = _min_input(frequency="dynamic")
    config["mode"]["enable_spin_orbital"] = spin_orbital
    config["eliashberg"]["bond_channels"] = bond
    with pytest.raises(ValueError, match="HWAVE_RPA_THREADS"):
        ed.solve_dynamic(config)
