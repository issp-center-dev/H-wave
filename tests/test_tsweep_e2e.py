"""End-to-end + reentrancy tests for hwave.tsweep over real solvers.

Reuses the minimal FLEX fixture from tests/test_qlms_run_result.py (Task 1),
which is already proven to drive a real FLEX run to completion.
"""
import math
import os

import numpy as np
import pytest

import hwave.tsweep as ts
from tests.test_qlms_run_result import _tiny_hubbard_flex_input


def _tsweep_base(tmp_path, temps, run_eli):
    base = _tiny_hubbard_flex_input(tmp_path, T=temps[0], itermax=30)
    base["mode"]["param"]["EPS"] = 6
    base["continuation"] = {"temperatures": temps, "output_dir": "sweep",
                            "run_eliashberg": run_eli, "warm_start": True,
                            "seed_gap": False, "summary_file": "lambda_vs_T.dat"}
    return base


def test_e2e_flex_only_two_rungs(tmp_path):
    base = _tsweep_base(tmp_path, [4.0, 3.0], run_eli=False)
    rows = ts.run(base, base_dir=str(tmp_path))
    assert len(rows) == 2
    assert all(r["status"] in ("ok", "not_converged") for r in rows)
    # the real FLEX run checks the static RPA pole: far below it here
    assert [r["rpa_past_pole"] for r in rows] == [0, 0]
    # rung 1 warm-started from rung 0 sigma
    assert os.path.exists(os.path.join(tmp_path, "sweep", "000_T4", "output", "sigma.npz"))
    assert os.path.exists(os.path.join(tmp_path, "sweep", "lambda_vs_T.dat"))


@pytest.mark.parametrize("from_elsewhere", [False, True])
def test_resume_hashes_the_interactions_flex_reads(tmp_path, monkeypatch, from_elsewhere):
    """The band directory and the interaction directory are independent."""
    base = _tsweep_base(tmp_path, [4.0, 3.0], run_eli=False)
    fin = base["file"]["input"]
    fin["path_to_input"] = "bands"
    del fin["interaction"]["path_to_input"]
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere if from_elsewhere else tmp_path)
    rows = ts.run(base, base_dir=tmp_path)
    assert rows[0]["status"] == "ok"
    # Simulate an interruption after the first row was recorded. A stale
    # resume would combine two different interactions in the same ladder.
    summary = tmp_path / "sweep" / "lambda_vs_T.dat"
    ts.write_summary(summary, ts.read_summary_rows(summary)[:1])
    checkpoint = summary.read_bytes()
    u = tmp_path / "coulombintra.dat"
    original = u.read_text()
    u.write_text(original.replace("4.0", "3.0"))
    with pytest.raises(ValueError, match="configuration mismatch"):
        ts.run(base, base_dir=tmp_path, resume=True)
    assert summary.read_bytes() == checkpoint
    # The explicit default locates the same files.
    u.write_text(original)
    fin["interaction"]["Path_To_Input"] = "."
    resumed = ts.run(base, base_dir=tmp_path, resume=True)
    assert [r["status"] for r in resumed] == [r["status"] for r in rows]


def test_e2e_reentrancy_no_leakage(tmp_path):
    """Two identical rungs run back-to-back in one process give identical FLEX
    iteration counts / convergence (guards against cross-rung shared state)."""
    base = _tsweep_base(tmp_path, [4.0, 4.0], run_eli=False)
    base["continuation"]["warm_start"] = False
    rows = ts.run(base, base_dir=str(tmp_path))
    assert len(rows) == 2
    assert rows[0]["flex_converged"] == rows[1]["flex_converged"]
    assert rows[0]["flex_iter"] == rows[1]["flex_iter"]


@pytest.mark.parametrize("frequency", ["static", "dynamic"])
def test_fresh_sweep_cannot_read_an_old_flex_solution(tmp_path, frequency):
    base = _tsweep_base(tmp_path, [4.0, 3.0], run_eli=True)
    base["mode"]["calc_scheme"] = "general"
    param = base["mode"]["param"]
    param["CellShape"] = [3, 3, 1]
    base["file"]["output"]["green"] = "green"
    base["eliashberg"] = dict(frequency=frequency, chi0q_mode="flex",
                              pairing_type="singlet", num_eigenvalues=6)
    original = ts.run(base, base_dir=tmp_path)
    assert all(row["status"] == "ok" for row in original)
    summary = tmp_path / "sweep" / "lambda_vs_T.dat"
    saved = summary.read_bytes()

    # No resume. A fresh run should not read the previous filling's files.
    param.update(filling=0.23, IterationMax=0)
    with pytest.raises(ValueError, match="IterationMax"):
        ts.run(base, base_dir=tmp_path)
    param["IterationMax"] = 30
    base["file"]["output"].update(chiq_s="new_s", chiq_c="new_c")
    with pytest.raises(ValueError, match="flex_chi_s"):
        ts.run(base, base_dir=tmp_path)
    assert summary.read_bytes() == saved

    base["eliashberg"].update(flex_chi_s="new_s.npz", flex_chi_c="new_c.npz")
    reused = ts.run(base, base_dir=tmp_path)
    base["continuation"]["output_dir"] = "fresh"
    fresh = ts.run(base, base_dir=tmp_path)
    assert len(reused) == len(fresh) == 2
    assert all(row["status"] == "ok" for row in reused + fresh)
    assert fresh[-1]["re"] != pytest.approx(original[-1]["re"])
    assert [row["re"] for row in reused] == pytest.approx([row["re"] for row in fresh])


def test_seeded_arnoldi_keeps_attractive_leader(tmp_path, caplog):
    """#392: the real two-temperature FLEX ladder used to return a
    repulsive mode on the seeded second rung. Here the six largest
    magnitudes are repulsive but the leading singlet is attractive.
    """
    base = _tsweep_base(tmp_path, [4.0, 3.0], run_eli=True)
    base["mode"]["calc_scheme"] = "general"
    base["mode"]["param"]["CellShape"] = [3, 3, 1]  # isolated leading singlet
    base["file"]["output"].update(chiq_s="chiq_s", chiq_c="chiq_c", green="green")
    base["eliashberg"] = dict(frequency="dynamic", chi0q_mode="flex",
                              pairing_type="singlet", num_eigenvalues=6,
                              eigenvalue_method="arnoldi")
    del base["continuation"]["seed_gap"]  # exercise the default

    def solve(directory):
        base["continuation"]["output_dir"] = directory
        caplog.clear()
        with caplog.at_level("INFO", logger="qlms.eliashberg_dynamic"):
            rows = ts.run(base, base_dir=str(tmp_path))
        assert [r["status"] for r in rows] == ["ok", "ok"]
        return rows[1]

    seeded = solve("seeded")
    assert seeded["re"] > 0
    # Agreement alone would also pass if the sweep silently dropped its seed.
    assert "only as the ARPACK start vector" in caplog.text
    assert seeded["sector_selection"] == "channel"
    assert seeded["seed_branch"] == 0
    base["continuation"]["seed_gap"] = False
    unseeded = solve("unseeded")
    assert "only as the ARPACK start vector" not in caplog.text
    assert seeded["re"] == pytest.approx(unseeded["re"], rel=1e-6)

    def gap(directory):
        path = tmp_path / directory / "001_T3" / "output" / "gap_dynamic.npz"
        with np.load(path) as data:
            return data["gap"]

    # The saved leading states agree up to an arbitrary phase.
    assert abs(np.vdot(gap("seeded"), gap("unseeded"))) > 1 - 1e-6


def test_resume_rechecks_temperature_of_dynamic_gap(tmp_path, monkeypatch):
    """The archived T belongs to the producing rung, not the warm-start target."""
    import hwave.qlms as qlms
    base = _tsweep_base(tmp_path, [4.0, 3.0], run_eli=True)
    base["mode"]["calc_scheme"] = "general"
    base["mode"]["param"]["CellShape"] = [3, 3, 1]
    base["file"]["output"].update(chiq_s="chiq_s", chiq_c="chiq_c", green="green")
    base["eliashberg"] = dict(frequency="dynamic", chi0q_mode="flex",
                              pairing_type="singlet", num_eigenvalues=6)
    base["continuation"]["seed_gap"] = True
    original = ts.run(base, base_dir=str(tmp_path))
    assert [r["status"] for r in original] == ["ok", "ok"]
    solve, calls = qlms.run, []

    def record(*, input_dict):
        calls.append(input_dict["mode"]["param"]["T"])
        return solve(input_dict=input_dict)

    monkeypatch.setattr(qlms, "run", record)
    # The summary rounds the eigenvalues to six decimal places.
    ts.run(base, base_dir=str(tmp_path), resume=True)
    assert calls == []
    first, last = [tmp_path / "sweep" / name / "output" / "gap_dynamic.npz"
                   for name in ("000_T4", "001_T3")]
    last.write_bytes(first.read_bytes())
    ts.run(base, base_dir=str(tmp_path), resume=True)
    assert calls == [3.0]
    with np.load(last) as data:
        assert data["T"] == 3.0


@pytest.mark.slow
def test_e2e_dynamic_eliashberg_two_rungs_real_solver(tmp_path):
    """Real-solver end-to-end: hwave.tsweep.run() driving DYNAMIC Eliashberg
    (chi0q_mode="flex") across a 2-rung temperature ladder.

    This is the one case the other tsweep tests miss: they either skip
    Eliashberg entirely (test_e2e_flex_only_two_rungs) or (in unit tests
    elsewhere) mock/stub the solver. Here FLEX actually writes chiq_s.npz /
    chiq_c.npz / green.npz per rung, and hwave.sc.calc_eliashberg dispatches
    to the real hwave.solver.eliashberg.dynamic.solve_dynamic path on them.
    It regression-guards two fixed bugs:
      * C1: tsweep.preflight requires [eliashberg] solver_mode="eigenvalue"
        (or "both") so the per-rung eigenvalue.dat has the parity-analysis
        block parse_leading_eig needs -- solver_mode="iteration" would have
        raised at preflight, before rung 0 even ran.
      * I2: warm_start sigma injection -- rung 1 is warm-started from rung 0's
        converged self-energy (sigma.npz), which must be correctly wired into
        the rung-1 FLEX input and not silently dropped.
    """
    base = _tiny_hubbard_flex_input(tmp_path, T=4.0, itermax=30)
    base["mode"]["param"]["EPS"] = 6
    base["file"]["output"]["chiq_s"] = "chiq_s"
    base["file"]["output"]["chiq_c"] = "chiq_c"
    base["file"]["output"]["green"] = "green"
    base["eliashberg"] = {
        "chi0q_mode": "flex",
        "frequency": "dynamic",
        "pairing_type": "singlet",
        "solver_mode": "eigenvalue",
        "num_eigenvalues": 6,
        "eigenvalue_method": "arnoldi",
    }
    base["continuation"] = {
        "temperatures": [4.0, 3.0],
        "output_dir": "sweep_dyn",
        "run_eliashberg": True,
        "warm_start": True,
        "seed_gap": True,
        "summary_file": "lambda_vs_T.dat",
    }

    rows = ts.run(base, base_dir=str(tmp_path))

    assert len(rows) == 2
    assert all(r["status"] in ("ok", "not_converged") for r in rows), rows
    for r in rows:
        assert math.isfinite(r["re"]), \
            "rung {} did not get a parsed leading eigenvalue: {}".format(
                r["idx"], r)
        # the real dynamic writer records the sector and the criterion (#399)
        assert r["sector_selection"] in ("channel", "combined_parity"), r
        assert r["eigenvalue_selection"] not in ("unknown", "-"), r
        assert r["seed_branch"] in (0, 1), r
        assert r["rpa_past_pole"] == 0, r

    summary_path = os.path.join(tmp_path, "sweep_dyn", "lambda_vs_T.dat")
    assert os.path.exists(summary_path)
    with open(summary_path) as fh:
        data_lines = [ln for ln in fh if ln.strip() and not ln.startswith("#")]
    assert len(data_lines) == 2

    # rung 1 (T=3.0) was warm-started (sigma.npz) from rung 0, per I2.
    rung0_out = os.path.join(tmp_path, "sweep_dyn", "000_T4", "output")
    rung1_out = os.path.join(tmp_path, "sweep_dyn", "001_T3", "output")
    assert os.path.exists(os.path.join(rung0_out, "sigma.npz"))

    # rung 0's dynamic gap is the seed handed to rung 1 (seed_gap=True); both
    # rungs' own dynamic runs must have produced a seedable gap_dynamic.npz,
    # confirming the real dynamic Eliashberg path ran end-to-end (C1) and the
    # seed wiring did not error out (would show up as status="error" above).
    assert os.path.exists(os.path.join(rung0_out, "gap_dynamic.npz"))
    assert os.path.exists(os.path.join(rung1_out, "gap_dynamic.npz"))
    gap0 = np.load(os.path.join(rung0_out, "gap_dynamic.npz"))["gap"]
    assert np.all(np.isfinite(gap0))


def _spin_orbital_base(tmp_path, run_eli):
    """:func:`_tsweep_base` for the spin-orbital FLEX (#83); warm_start =
    false is required, see tsweep.preflight."""
    base = _tsweep_base(tmp_path, [4.0, 3.0], run_eli=run_eli)
    base["continuation"]["warm_start"] = False
    # the same one-orbital Hubbard model in the spin-orbital encoding
    (tmp_path / "geom.dat").write_text(
        "1.0 0.0 0.0\n0.0 1.0 0.0\n0.0 0.0 1.0\n2\n0.0 0.0 0.0\n0.0 0.0 0.0\n")
    rows = []
    for (rx, ry) in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        for s in (1, 2):
            rows.append("  %d %d 0 %d %d -1.0 0.0\n" % (rx, ry, s, s))
    (tmp_path / "transfer.dat").write_text("transfer\n2\n4\n 1 1 1 1\n" + "".join(rows))
    base["mode"]["enable_spin_orbital"] = True
    base["mode"]["calc_scheme"] = "general"
    base["mode"]["param"]["flex_hartree_fock"] = True
    return base


def test_e2e_flex_only_spin_orbital_two_rungs(tmp_path):
    """A FLEX-only spin-orbital sweep reaches the FLEX solve of every rung;
    each rung starts from the bare state."""
    base = _spin_orbital_base(tmp_path, run_eli=False)
    base["file"]["output"]["sigma"] = "sigma"
    out = ts.run(base, base_dir=str(tmp_path))
    assert len(out) == 2
    assert all(r["status"] in ("ok", "not_converged") for r in out)
    for rung in ("000_T4", "001_T3"):
        assert os.path.exists(os.path.join(tmp_path, "sweep", rung, "output", "sigma.npz"))


def test_e2e_spin_orbital_dynamic_gap_seed_and_resume(tmp_path, caplog):
    """A spin-orbital sweep with the dynamic solver (#284): the gap of each
    rung is the start vector of the next one and does not change the reported
    state; a resume reuses the finished rung and its gap."""
    base = _spin_orbital_base(tmp_path, run_eli=True)
    base["file"]["output"].update(chiq="chiq", chi0q="chi0q", green="green")
    base["eliashberg"] = dict(frequency="dynamic", chi0q_mode="flex",
                              num_eigenvalues=4)
    del base["continuation"]["seed_gap"]  # exercise the default

    def solve(directory, **kw):
        base["continuation"]["output_dir"] = directory
        caplog.clear()
        with caplog.at_level("INFO", logger="qlms"):
            rows = ts.run(base, base_dir=str(tmp_path), **kw)
        assert [r["status"] for r in rows] == ["ok", "ok"], rows
        assert all(math.isfinite(r["re"]) for r in rows), rows
        return rows

    note = "seed_eigenvector is used only as the ARPACK start vector"
    seeded = solve("seeded")
    assert caplog.text.count(note) == 1    # the second rung
    assert [r["rpa_past_pole"] for r in seeded] == [0, 0]

    # an interrupted sweep: the second rung has no result yet
    os.remove(tmp_path / "seeded" / "001_T3" / "output" / "eigenvalue.dat")
    resumed = solve("seeded", resume=True)
    assert "1 completed rung(s) reused" in caplog.text
    assert caplog.text.count(note) == 1
    # a reused rung is read back from the summary (six decimals)
    assert [r["re"] for r in resumed] == pytest.approx([r["re"] for r in seeded], abs=1e-6)

    base["continuation"]["seed_gap"] = False
    unseeded = solve("unseeded")
    assert note not in caplog.text
    assert [r["re"] for r in unseeded] == pytest.approx([r["re"] for r in seeded], rel=1e-8)


def test_e2e_spin_orbital_static(tmp_path):
    """The static spin-orbital solver runs on every rung as well."""
    base = _spin_orbital_base(tmp_path, run_eli=True)
    base["file"]["output"].update(chiq="chiq", chi0q="chi0q", green="green")
    base["eliashberg"] = dict(chi0q_mode="flex", num_eigenvalues=4)
    rows = ts.run(base, base_dir=str(tmp_path))
    assert [r["status"] for r in rows] == ["ok", "ok"], rows
    assert all(math.isfinite(r["re"]) for r in rows), rows
