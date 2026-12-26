"""End-to-end dynamic pair-space solves on a two-site FLEX model (#424)."""
import numpy as np
import pytest

from hwave.solver.eliashberg import dynamic, io
from tests.test_flex_pair_space import _write_two_site
from tests.test_sc_pair_space_archive import DYNAMIC, _assert_same, _dynamic, _flex_pair, _sc_input


@pytest.mark.parametrize("ir", [False, True])
def test_compact_triplet_keeps_intersite_gap(tmp_path, monkeypatch, ir):
    """The vertex is restricted on its particle-hole pairs. The two
    orbitals of a Cooper pair can still belong to different sites."""
    eli = dict(DYNAMIC, pairing_type="triplet", init_gap="p_x")
    if ir:
        pytest.importorskip("sparse_ir")
        # Fit a uniform archive and carry the charge channel's flat
        # susceptibility through the instantaneous vertex.
        eli.update(matsubara_basis="ir", ir_wmax=12.0, ir_keep_static_chi=True,
                   zero_chi_s=True)
    d = str(tmp_path)
    files = _write_two_site(d, offsite=True)
    sites = [0, 0, 1, 1]
    param = {"orbital_site": sites, "IterationMax": 100, "EPS": 10,
             "mixing_scheme": "anderson"}
    compact, full = _flex_pair(d, files, param)
    reference = _dynamic(_sc_input(d, files, full, eli, param={"orbital_site": sites}))

    def forbidden(*args, **kwargs):
        pytest.fail("compact solve expanded chi or built the full pair bubble")

    monkeypatch.setattr(io, "_embed_pair_block", forbidden)
    monkeypatch.setattr(dynamic, "calc_g2_dynamic", forbidden)
    result = _dynamic(_sc_input(d, files, compact, eli))
    _assert_same(reference, result)
    gap = result[1]
    intersite = np.not_equal.outer(sites, sites)
    assert np.linalg.norm(gap[intersite]) > 0.1 * np.linalg.norm(gap)


def test_pole_includes_zeros_outside_pair_space():
    from hwave.solver.pair_space import embed, from_site_labels

    ps = from_site_labels([0, 1])
    w = np.broadcast_to(np.eye(2), (2, 1, 1, 2, 2))
    # Spin passes the pole. In charge all retained eigenvalues are
    # negative with a maximum at q=1/2, but the full result is 0 at q=0.
    chi = w * np.array([0.4, 0.2])[:, None, None, None, None]
    static = {"spin": -2.0 * w, "charge": chi}
    compact = dynamic.check_archive_pole(static, (w, w), (2, 1, 1), "test", pair_space=ps)
    full = dynamic.check_archive_pole({k: embed(v, ps) for k, v in static.items()},
                                      (embed(w, ps),) * 2, (2, 1, 1), "test")
    assert full.indicators["charge"] == (0.0, (0.0, 0.0, 0.0), 0.0)
    assert compact.indicators == full.indicators
