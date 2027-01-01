"""Shared fixtures and helpers of the ``hwave.results`` tests.

``fixture(name)`` returns the input TOML of a small H-wave run. The run
happens once per process, in-process (``hwave.qlms.run``) with the working
directory restored afterwards, into a temporary tree that is removed when the
process exits. Call it from ``setUpClass``. Tests that change files work on
``copy_fixture(name)``, a fresh copy of the tree, and never on the cached one.

Fixtures (each later task adds the ones it uses):

* ``uhfr_tutorial``: docs/tutorial/Hubbard/UHFr (Nsite 8, ``2Sz = 0``), with
  greenone.def replaced by the 16 diagonal entries ``(i, s, i, s)``.
* ``uhfr_u8``: tests/uhfr/coulombintra (Nsite 16 on a 4 x 4 square lattice,
  U = 8, ``2Sz`` unset) from its own start (``output_ref/green_init.dat``),
  with greenone.def extended to every ``(i, s, i, t)``, ``s, t`` in
  ``{0, 1}`` (64 entries); a collinear Neel state with a tilted axis,
  converged after 1 step.
* ``uhfr_tutorial_zero_steps``: ``uhfr_tutorial`` with ``IterationMax = 0``:
  only ``scf_status.dat`` is written.
* ``uhfk_cdw``: docs/tutorial/Hubbard/UHFk (V = 4).
* ``uhfk_cdw_legacy``: the input of ``uhfk_cdw`` with the output files of
  tests/uhfk/legacy_output (``green.npz`` and ``eigen.npz`` written before the
  ``momentum_convention`` and ``green_convention`` markers); **not run**.
* ``uhfk_u8``: tests/uhfk/CoulombIntra (U = 8, EPS 12) from its own start
  (``output_ref/green.dat.npz``), with ``[log] print_check = "check.dat"``;
  converged after 1 step.
* ``uhfk_u8_not_converged``: the same with the start removed,
  ``[file.input] initial_mode = "random"`` and ``IterationMax = 5``, as
  tests/test_uhf_scf_status.py::TestConvergence::test_uhfk_not_converged;
  stops after 5 steps without converging.
* ``uhfk_u8_zero_steps``: ``uhfk_u8`` with ``IterationMax = 0``: only
  ``scf_status.dat`` and an empty ``check.dat`` are written.
* ``uhfk_u8_negative_max``: ``uhfk_u8`` with ``IterationMax = -3`` and
  ``trustme_interaction_range = true`` (which lets it through the range
  check): the writer's ``IterationMax -3 treated as 0`` status file and an
  empty ``check.dat``.
* ``uhfk_u8_nan_residual``: ``uhfk_u8_not_converged`` with the solver's
  residual replaced by NaN from the 3rd step on (``UHFk._calc_phys``
  patched during the run, as tests/test_uhf_scf_status.py does): the
  writer's ``residual not finite after step 5`` status file.
* ``uhfk_fm_axis``: tests/uhfk/CoulombIntra with ``Ncond = 5``,
  ``SubShape = [1, 1, 1]`` and a start ``start.npz`` holding a fully
  polarised ferromagnet along the generic axis
  ``u = (0.6, 0.2537, 0.7734)/|.|`` on every cell (charge ``5/16``), as
  tests/test_uhf_transverse_spin.py::TestUHFkRuns::test_uhfk_ferromagnet_generic_axis.
  The Hubbard U keeps the global spin axis of the start, so the converged
  totals are ``(Sx, Sy, Sz) = 2.5 u``.
* ``uhfk_u8_random``: ``uhfk_u8`` with the start removed and
  ``[file.input] initial_mode = "random"``; the builder checks that it took
  more than one step and reached the oracle energy (a zero start stays at
  the paramagnet).
* ``uhfk_u0_t005``: tests/uhfk/CoulombIntra with U = 0, T = 0.05 and a
  random start; the builder checks that its first residual differs from
  that of a zero start.
* ``uhfk_u2_l16``: tests/uhfk/CoulombIntra with CellShape [16, 16, 1],
  SubShape [2, 2, 1], Ncond 256, EPS 14, U = 2, from a Neel start
  ``n(ir, up/down) = 1/2 +- 0.4 (-1)^(irx + iry)``.
* ``uhfk_so_xy``: one cell in spin-orbital mode, two physical orbitals in
  on-site fields ``H = -sigma.n_k`` (:data:`SO_XY_FIELDS`), Ncond 2, EPS 14.
* ``uhfk_2sz_fixed``: tests/uhfk/2sz1 (``2Sz = 1``, Ncond 15): two mu
  groups.
* ``uhfk_2orb_tau``: **not run**; a UHFk input (CellShape = SubShape =
  [2, 1, 1], two orbitals at :data:`TAU_CENTRE`) with a synthetic
  ``green.npz`` whose ``r = 0`` slots are :data:`TAU_RHO`.
* ``rpa_1orb_reduced``: the one-orbital model of sample/RPA/input (t = 1,
  t' = 0.5, U = 4), ``calc_scheme = "reduced"``, T 0.6, mu 0, CellShape
  [8, 8, 1], Nmat 64; ``chi0q`` and ``chiq``.
* ``rpa_1orb_unstable``: ``rpa_1orb_reduced`` with U = 6 (CoulombIntra
  6.0): past the Stoner instability, the static ``chi_s`` is negative over
  part of the zone (minimum -6.0016 at q = (0, 0.375, 0), maximum 9.019 at
  (0.125, -0.25, 0)).
* ``rpa_1orb_chi0_only``: the same without CoulombIntra: ``chiq`` is
  configured but not written.
* ``rpa_1orb_general``: ``rpa_1orb_reduced`` with ``calc_scheme =
  "general"``.
* ``rpa_1orb_window``: ``rpa_1orb_reduced`` with ``matsubara_frequency =
  [30, 34]`` (``freq_index = [30 .. 34]``, the static index 32 at position
  2); ``rpa_1orb_window_nostatic``: the same with ``[0, 3]`` (no static
  frequency stored).
* ``rpa_1orb_from_init``: the ``rpa_1orb_reduced`` model at T 0.3, started
  from ``rpa_1orb_reduced``'s chi0q.npz (written at T 0.6) through
  ``[file.input] chi0q_init = "chi0q_source.npz"``: the outputs keep the
  source's frequency axis, whose temperature no file records.
* ``rpa_1orb_sublattice``: ``rpa_1orb_reduced`` with ``SubShape = [2, 2,
  1]``: 4 orbitals per supercell, q over the 4 x 4 supercell zone.
* ``rpa_zeeman``: the run ``run_rpa_non_so`` of tests/so_provenance_ref/make.py
  as an input file (two orbitals, 2 x 2, general ring RPA, a Zeeman
  Extern with ``coeff_extern = 1``): a spin-diagonal bubble; its archives
  equal the committed ones of tests/so_provenance_ref/run_rpa_non_so.
* ``so_rpa_2orb``: a spin-orbital general RPA run with two physical
  orbitals (complex inter-orbital hopping, a Zeeman field +-0.4 and an
  on-site spin flip on orbital 0; T 0.5, mu 0.4, CellShape [4, 1, 1],
  Nmat 16, U = 4 on both orbitals): the spin-block and interleaved orders
  differ.
* ``flex_so_bond_chi``: ``flex_so_bond`` with ``chi0q`` and ``chiq``
  configured (their archives carry ``block_layout = "sz_packed"``).
* ``flex_so_bond_dense_chi``: the same run of the S_z-mixing fixture
  ``SOC_ALL_TYPES_CPH`` of tests/so_bond_flex_fixtures.py (its archives
  carry ``block_layout = "dense"``).
* ``rpa_legacy``: **not run**; tests/sc/legacy_golden/chi0q.npz (only the
  ``chi0q`` member, ``(128, 16, 1, 1)``, no marker) as ``output/chi0q.npz``
  with an RPA input for its model (tests/rpa/input, CellShape [4, 4, 1],
  T 1, Nmat 128).
* ``flex_2orb_reduced``: docs/tutorial/Hubbard/FLEX/2orb without CoulombInter
  and Hund, ``calc_scheme = "reduced"``, ``energy = "energy.dat"``.
* ``flex_2orb_general``: the same with ``calc_scheme = "general"``.
* ``flex_1orb_dynamic``: docs/tutorial/Hubbard/FLEX/1orb with CellShape
  [4, 4, 1], Nmat 32, ``energy = "energy.dat"`` and a dynamic
  ``[eliashberg]`` table (``chi0q_mode = "flex"``), then hwave_sc.
* ``flex_1orb_zero_steps``: a copy of the ``flex_1orb_dynamic`` tree rerun
  with ``IterationMax = 0`` and no ``[eliashberg]``; the run writes only
  ``scf_status.dat`` (zero steps), so every other file is the earlier run's.
* ``flex_bond``: the docs/tutorial/Hubbard/SC model as a general FLEX run
  with ``flex_hartree_fock``, ``longitudinal_bond_channels`` and
  ``longitudinal_bond_output_full`` (T 1, CellShape [4, 4, 1], Nmat 16,
  filling 0.75); ``chi0q``, ``green``, ``sigma``, ``energy`` and the
  default ``longitudinal_bond.npz``.
* ``flex_bond_zero_steps``: the same with ``IterationMax = 0``: only
  ``energy``, ``green`` and ``sigma`` are written.
* ``flex_bond_sidecar``: ``flex_bond`` with ``longitudinal_bond_output_layout
  = "sidecar"``: the bond archive names ``longitudinal_bond_chi_s_w.npy``
  and ``longitudinal_bond_chi_c_w.npy`` next to it.
* ``flex_bond_five_steps``: ``flex_bond`` with ``IterationMax = 5`` (not
  converged).
* ``flex_hf_ir``: the general FLEX of tests/rpa/input_2orb (CoulombIntra,
  CoulombInter) with ``flex_hartree_fock`` on the IR basis (T 0.5,
  CellShape [4, 4, 1], Nmat 32, ir_wmax 10); densified ``sigma``,
  ``green`` and ``chi0q``.
* ``flex_hf_ir_native``: the same with ``write_densified = false`` (the
  files hold the IR nodes).
* ``flex_hf_dc``: ``flex_hf_ir`` with ``flex_hf_double_counting =
  "fll_noninteracting"``.
* ``flex_so_bond``: the spin-orbital bond FLEX run of
  ``tests.so_bond_flex_fixtures.write_flex_case`` (``ZEEMAN_SZ_ALL``,
  ``longitudinal_bond_output_full = true``, IterationMax 1, so not
  converged), written as an input file: ``green.npz`` and the schema-4
  ``longitudinal_bond.npz``.
* ``flex_so_bond_sidecar``: ``flex_so_bond`` with
  ``longitudinal_bond_output_layout = "sidecar"``: the ``chi_w`` slot
  blocks are ``.npy`` files next to the archive.
* ``sc_static`` / ``sc_static_triplet``: docs/tutorial/Hubbard/SC with
  CellShape [8, 8, 1], Nmat 64: hwave on input.toml, then hwave_sc on
  input.toml and on input_triplet.toml (one tree, two inputs).
* ``sc_static_not_converged``: a copy of the ``sc_static`` tree with
  ``input_nc.toml``: ``solver_mode = "iteration"``, ``max_iter = 3``,
  outputs ``eigenvalue_nc.dat``/``gap_nc.dat`` (nan, ``eigen_converged =
  false``).
* ``sc_1orb_dwave``: a one-orbital square lattice with nearest-neighbour
  hopping only (sample/RPA/input/geom.dat; t = 1 on (+-1, 0, 0) and
  (0, +-1, 0)) and CoulombIntra U = 2, reduced RPA at T 0.3, filling 0.4,
  CellShape [8, 8, 1], Nmat 64 (``chi0q``, ``chiq``), then hwave_sc
  (static, singlet, ``solver_mode = "eigenvalue"``, ``chi0q_mode =
  "load"``, 4 eigenvalues): a pure d_{x^2-y^2} (C4v B1) gap.
* ``sc_legacy``: **not run**; tests/sc/legacy_golden/eigenvalue.dat (no
  ``eigen_converged``) with the ``rpa_legacy`` input plus the
  ``[eliashberg]`` table of tests/sc/legacy_golden/generate_golden.py.
* ``so_rpa``: the spin-orbital model of tests/equivalence_input/spin (one
  physical orbital, on-site spin-flip term 0.35 + 0.15i, U = 1), general
  RPA, T 0.5, filling 0.4, CellShape [4, 1, 1], Nmat 16, then hwave_sc
  (static, ``chi0q_mode = "load"``).
* ``so_flex``: the same model as a FLEX run with ``flex_hartree_fock``
  (IterationMax 200, EPS 8, Mix 0.5; ``green``, ``sigma``, ``energy``),
  then hwave_sc (static, ``chi0q_mode = "flex"``).
* ``so_flex_dc``: ``so_flex`` with ``flex_hf_double_counting =
  "fll_noninteracting"``.
* ``so_flex_dynamic``: a copy of the ``so_flex`` tree with
  ``input_dynamic.toml``: the dynamic hwave_sc solve (``frequency =
  "dynamic"``, ``chi0q_mode = "flex"``, ``solver_mode = "eigenvalue"``),
  writing ``gap_dynamic.npz`` and ``eigenvalue_dynamic.dat``.

Helpers:

* ``_freeze`` (re-exported from ``hwave.results._frozen``): a deep private
  copy with every array marked read-only.
* ``write_uhfk_geometry(path, centres)``: write a UHFk Geometry file.
* ``write_greenone(path, entries)``: write a UHFr OneBodyG file;
  ``run_input(toml)``: rerun a (copied, edited) fixture input.
* ``_run_sc(toml)``: run hwave_sc in-process (``hwave.sc.calc_eliashberg``)
  from the directory of ``toml``.
* ``assert_deep_frozen(obj)``: fails unless every array reachable from
  ``obj`` is read-only (its base arrays too) and every dataclass is frozen.
"""
import atexit
import dataclasses
import itertools
import logging
import os
import shutil
import tempfile
from collections.abc import Mapping
from pathlib import Path

import numpy as np

from hwave.results._frozen import _freeze  # noqa: F401  (shared helper)

REPO = Path(__file__).resolve().parent.parent

_ROOT = None
_CACHE = {}


def _session_root():
    global _ROOT
    if _ROOT is None:
        _ROOT = Path(tempfile.mkdtemp(prefix="hwave-results-"))
        atexit.register(shutil.rmtree, _ROOT, ignore_errors=True)
    return _ROOT


def _copy_inputs(source, dest):
    """Copy an example directory without its outputs and logs."""
    shutil.copytree(source, dest, ignore=shutil.ignore_patterns("output", "run.log"))


def _run(toml):
    """Run H-wave on ``toml`` from its own directory, as ``hwave input.toml``
    run in that directory would; the working directory and the level of the
    ``qlms`` logger are restored afterwards, and so is the root logger
    (``qlms.run`` calls ``logging.basicConfig(level=INFO)``): its level and
    its handlers."""
    import hwave.qlms
    cwd = os.getcwd()
    qlms_logger = logging.getLogger("qlms")
    root_logger = logging.getLogger()
    level = qlms_logger.level
    root_level = root_logger.level
    root_handlers = list(root_logger.handlers)
    qlms_logger.setLevel(logging.WARNING)
    try:
        os.chdir(toml.parent)
        hwave.qlms.run(input_file=toml.name)
    finally:
        os.chdir(cwd)
        qlms_logger.setLevel(level)
        root_logger.setLevel(root_level)
        for handler in list(root_logger.handlers):
            if handler not in root_handlers:
                root_logger.removeHandler(handler)


def _build_uhfr_tutorial(dest):
    _copy_inputs(REPO / "docs" / "tutorial" / "Hubbard" / "UHFr", dest)
    write_greenone(dest / "greenone.def",
                   [(i, s, i, s) for i in range(8) for s in (0, 1)])
    toml = dest / "input.toml"
    _run(toml)
    return toml


def write_greenone(path, entries):
    """Write a UHFr OneBodyG file (five header lines, then ``i s j t`` per
    line) listing ``entries``."""
    rows = ["{:5d} {:5d} {:5d} {:5d}".format(*e) for e in entries]
    header = ["=" * 31, "NCisAjs {:9d}".format(len(rows)), "=" * 31,
              "======== Green functions ======", "=" * 31]
    Path(path).write_text("\n".join(header + rows) + "\n")


def run_input(toml):
    """Run H-wave on ``toml`` as the fixtures do (for tests that rerun a
    copied fixture)."""
    _run(Path(toml))


def _build_uhfr_u8(dest):
    _copy_inputs(REPO / "tests" / "uhfr" / "coulombintra", dest)
    write_greenone(dest / "greenone.def",
                   [(i, s, i, t) for i in range(16) for s in (0, 1) for t in (0, 1)])
    toml = dest / "input.toml"
    _run(toml)
    return toml


def _build_uhfr_tutorial_zero_steps(dest):
    _copy_inputs(REPO / "docs" / "tutorial" / "Hubbard" / "UHFr", dest)
    toml = dest / "input.toml"
    text = toml.read_text()
    if "IterationMax = 1000" not in text:
        raise RuntimeError("the UHFr tutorial input changed: no IterationMax = 1000")
    toml.write_text(text.replace("IterationMax = 1000", "IterationMax = 0"))
    _run(toml)
    return toml


def _build_uhfk_cdw(dest):
    _copy_inputs(REPO / "docs" / "tutorial" / "Hubbard" / "UHFk", dest)
    toml = dest / "input.toml"
    _run(toml)
    return toml


def _build_uhfk_cdw_legacy(dest):
    _copy_inputs(REPO / "docs" / "tutorial" / "Hubbard" / "UHFk", dest)
    shutil.copytree(REPO / "tests" / "uhfk" / "legacy_output", dest / "output")
    return dest / "input.toml"


def _uhfk_u8_input(dest, **param):
    """tests/uhfk/CoulombIntra copied to ``dest`` with ``print_check`` set
    and ``param`` written into ``[mode.param]``; returns (toml, config)."""
    import tomli
    _copy_inputs(REPO / "tests" / "uhfk" / "CoulombIntra", dest)
    toml = dest / "input.toml"
    with open(toml, "rb") as f:
        config = tomli.load(f)
    config["log"]["print_level"] = 0
    config["log"]["print_check"] = "check.dat"
    config["mode"]["param"].update(param)
    return toml, config


def _write_toml(toml, config):
    """Write the two-level tables of an H-wave input (no dependency on a
    TOML writer)."""
    def value(v):
        if isinstance(v, bool):
            return "true" if v else "false"
        if isinstance(v, str):
            return '"{}"'.format(v)
        if isinstance(v, list):
            return "[{}]".format(", ".join(value(x) for x in v))
        return repr(v)

    lines = []

    def table(name, mapping):
        lines.append("[{}]".format(name))
        subtables = []
        for k, v in mapping.items():
            if isinstance(v, dict):
                subtables.append((k, v))
            else:
                lines.append("  {} = {}".format(k, value(v)))
        for k, v in subtables:
            table("{}.{}".format(name, k), v)

    for name, mapping in config.items():
        table(name, mapping)
    toml.write_text("\n".join(lines) + "\n")


def _build_uhfk_u8(dest):
    toml, config = _uhfk_u8_input(dest)
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_uhfk_u8_not_converged(dest):
    toml, config = _uhfk_u8_input(dest, IterationMax=5)
    finput = config["file"]["input"]
    finput.pop("initial", None)
    finput["initial_mode"] = "random"
    _write_toml(toml, config)
    _run(toml)
    # the start really was random: its first step differs from that of a
    # zero start (what a misplaced initial_mode silently gives) and from the
    # committed start (output_ref), which converges in 1 step at E = -7.38962582
    first = _first_check_line(dest)
    zero_dest = dest.parent / (dest.name + "-zero-start")
    zero_toml, zero_config = _uhfk_u8_input(zero_dest, IterationMax=1)
    zero_config["file"]["input"].pop("initial", None)
    _write_toml(zero_toml, zero_config)
    _run(zero_toml)
    zero = _first_check_line(zero_dest)
    if first[1:] == zero[1:] or abs(float(first[2]) + 7.38962582) < 1e-3:
        raise RuntimeError("uhfk_u8_not_converged did not start from a random "
                           "Green function: first step {} (zero start: {})"
                           .format(first, zero))
    return toml


def _first_check_line(dest):
    """The fields of the first line of ``output/check.dat`` under ``dest``."""
    text = (dest / "output" / "check.dat").read_text()
    return [field.strip() for field in text.splitlines()[0].split(",")]


def _build_uhfk_u8_zero_steps(dest):
    toml, config = _uhfk_u8_input(dest, IterationMax=0)
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_uhfk_u8_negative_max(dest):
    toml, config = _uhfk_u8_input(dest, IterationMax=-3,
                                  trustme_interaction_range=True)
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_uhfk_u8_nan_residual(dest):
    from hwave.solver import uhfk
    toml, config = _uhfk_u8_input(dest, IterationMax=5)
    finput = config["file"]["input"]
    finput.pop("initial", None)
    finput["initial_mode"] = "random"
    _write_toml(toml, config)
    orig = uhfk.UHFk._calc_phys
    calls = []

    def patched(this, *args, **kwargs):
        result = orig(this, *args, **kwargs)
        calls.append(1)
        if len(calls) >= 3:
            this.physics["Rest"] = float("nan")
        return result

    uhfk.UHFk._calc_phys = patched
    try:
        _run(toml)
    finally:
        uhfk.UHFk._calc_phys = orig
    return toml


def _build_uhfk_fm_axis(dest):
    toml, config = _uhfk_u8_input(dest, Ncond=5, SubShape=[1, 1, 1])
    n = 5 / 16
    u = np.array([0.6, 0.2537, 0.7734])
    u = u / np.linalg.norm(u)
    sigma = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]),
             np.array([[1, 0], [0, -1]])]
    rho = (n / 2) * (np.eye(2) + sum(c * s for c, s in zip(u, sigma)))
    green = np.zeros((16, 2, 1, 2, 1), dtype=complex)
    green[0, :, 0, :, 0] = rho.T        # G_st = <c^dag_s c_t> = rho_ts
    np.savez(dest / "start.npz", green=green, momentum_convention="e_plus_ikR")
    config["file"]["input"]["initial"] = "start.npz"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _check_line_count(dest):
    """The number of SCF steps recorded in ``output/check.dat``."""
    text = (dest / "output" / "check.dat").read_text()
    return len([line for line in text.splitlines() if line.strip()])


def _energy_values(dest):
    """``{key: float}`` of ``output/energy.dat`` under ``dest``."""
    values = {}
    for line in (dest / "output" / "energy.dat").read_text().splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            values[key.strip()] = float(value)
    return values


def _build_uhfk_u8_random(dest):
    toml, config = _uhfk_u8_input(dest, EPS=12)
    finput = config["file"]["input"]
    finput.pop("initial", None)
    finput["initial_mode"] = "random"
    _write_toml(toml, config)
    _run(toml)
    # the start really was random: a zero start stays at the paramagnet,
    # and the committed start converges in 1 step
    steps = _check_line_count(dest)
    energy = _energy_values(dest)["Energy_Total"]
    if steps <= 1 or abs(energy + 7.38962582304832) > 1e-8:
        raise RuntimeError("uhfk_u8_random did not start from a random Green "
                           "function: {} steps, E = {}".format(steps, energy))
    return toml


def _build_uhfk_u0_t005(dest):
    toml, config = _uhfk_u8_input(dest, T=0.05)
    finput = config["file"]["input"]
    finput.pop("initial", None)
    finput["initial_mode"] = "random"
    _write_toml(toml, config)
    path = dest / "coulombintra.dat"
    text = path.read_text()
    if "8.000000000000" not in text:
        raise RuntimeError("tests/uhfk/CoulombIntra/coulombintra.dat changed")
    path.write_text(text.replace("8.000000000000", "0.000000000000"))
    _run(toml)
    # the start really was random: at U = 0 every start gives the same first
    # Hamiltonian, so the first residual tells the starts apart
    first = _first_check_line(dest)
    zero_dest = dest.parent / (dest.name + "-zero-start")
    zero_toml, zero_config = _uhfk_u8_input(zero_dest, T=0.05, IterationMax=1)
    zero_config["file"]["input"].pop("initial", None)
    _write_toml(zero_toml, zero_config)
    (zero_dest / "coulombintra.dat").write_text(path.read_text())
    _run(zero_toml)
    zero = _first_check_line(zero_dest)
    if first[1] == zero[1] or _check_line_count(dest) <= 1:
        raise RuntimeError("uhfk_u0_t005 did not start from a random Green "
                           "function: first step {} (zero start: {})"
                           .format(first, zero))
    return toml


#: the staggered moment of the start of ``uhfk_u2_l16``, per unit of 1/2
U2_L16_START_POLARISATION = 0.8


def _build_uhfk_u2_l16(dest):
    toml, config = _uhfk_u8_input(dest, CellShape=[16, 16, 1],
                                  SubShape=[2, 2, 1], Ncond=256, EPS=14)
    path = dest / "coulombintra.dat"
    text = path.read_text()
    if "8.000000000000" not in text:
        raise RuntimeError("tests/uhfk/CoulombIntra/coulombintra.dat changed")
    path.write_text(text.replace("8.000000000000", "2.000000000000"))
    # a Neel start: n(ir, up/down) = 1/2 +- 1/2 * 0.8 * (-1)^(irx + iry)
    green = np.zeros((64, 2, 4, 2, 4), dtype=complex)
    for ir in range(4):
        irx, iry = ir % 2, ir // 2
        eps = (-1) ** (irx + iry)
        for sigma, sign in ((0, 1), (1, -1)):
            green[0, sigma, ir, sigma, ir] = \
                0.5 + 0.5 * U2_L16_START_POLARISATION * sign * eps
    np.savez(dest / "start.npz", green_sublattice=green,
             green_convention="green_slot_first",
             momentum_convention="e_plus_ikR")
    config["file"]["input"]["initial"] = "start.npz"
    _write_toml(toml, config)
    _run(toml)
    return toml


#: the field directions of ``uhfk_so_xy``: on-site ``H = -h sigma.n_k`` on
#: physical orbital k, h = 1
SO_XY_FIELDS = (
    np.array([np.cos(0.7), np.sin(0.7), 0.0]),
    np.array([np.cos(2.1), 0.0, np.sin(2.1)]),
)


def _build_uhfk_so_xy(dest):
    dest.mkdir(parents=True)
    (dest / "geom.dat").write_text(
        "1 0 0\n0 1 0\n0 0 1\n4\n" + "0 0 0\n" * 4)
    sigma = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]),
             np.array([[1, 0], [0, -1]])]
    rows = []
    for k, n in enumerate(SO_XY_FIELDS):
        h = -sum(c * s for c, s in zip(n, sigma))       # H = -h sigma.n, h = 1
        for s, t in itertools.product(range(2), range(2)):
            # the coefficient of c^dag_a c_b, 1-based interleaved a = 2k + s + 1
            rows.append("0 0 0 {} {} {:.17g} {:.17g}".format(
                2 * k + s + 1, 2 * k + t + 1, h[s, t].real, h[s, t].imag))
    (dest / "transfer.dat").write_text(
        "field\n4\n1\n 1\n" + "\n".join(rows) + "\n")
    config = {
        "log": {"print_level": 0},
        "mode": {"mode": "UHFk", "enable_spin_orbital": True, "param": {
            "CellShape": [1, 1, 1], "SubShape": [1, 1, 1], "Ncond": 2,
            "T": 0.0, "EPS": 14, "IterationMax": 100}},
        "file": {"input": {"path_to_input": "", "interaction": {
            "path_to_input": "./", "Geometry": "geom.dat",
            "Transfer": "transfer.dat"}},
            "output": {"path_to_output": "output", "energy": "energy.dat",
                       "eigen": "eigen", "green": "green"}},
    }
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_uhfk_2sz_fixed(dest):
    _copy_inputs(REPO / "tests" / "uhfk" / "2sz1", dest)
    toml = dest / "input.toml"
    _run(toml)
    return toml


#: the Green slot ``<c^dag_{k s}(R_ir) c_{k t}(R_ir)>`` of ``uhfk_2orb_tau``
#: per ``(ir, k)``: distinct Hermitian 2 x 2 matrices
TAU_RHO = {
    (0, 0): np.array([[0.70, 0.10 + 0.20j], [0.10 - 0.20j, 0.30]]),
    (0, 1): np.array([[0.40, -0.05 + 0.15j], [-0.05 - 0.15j, 0.55]]),
    (1, 0): np.array([[0.25, 0.30 - 0.10j], [0.30 + 0.10j, 0.65]]),
    (1, 1): np.array([[0.60, -0.20 - 0.05j], [-0.20 + 0.05j, 0.45]]),
}
#: the Geometry centre of both orbitals of ``uhfk_2orb_tau``
TAU_CENTRE = (0.25, 0.5, 0.0)


def write_uhfk_geometry(path, centres):
    """Write a UHFk Geometry file with unit lattice vectors and ``centres``."""
    lines = ["1 0 0", "0 1 0", "0 0 1", str(len(centres))]
    lines += ["{:.17g} {:.17g} {:.17g}".format(*c) for c in centres]
    Path(path).write_text("\n".join(lines) + "\n")


def _build_uhfk_2orb_tau(dest):
    dest.mkdir(parents=True)
    write_uhfk_geometry(dest / "geom.dat", [TAU_CENTRE, TAU_CENTRE])
    config = {
        "mode": {"mode": "UHFk", "param": {
            "CellShape": [2, 1, 1], "SubShape": [2, 1, 1], "Ncond": 2}},
        "file": {"input": {"interaction": {
            "path_to_input": "./", "Geometry": "geom.dat"}},
            "output": {"path_to_output": "output", "green": "green"}},
    }
    toml = dest / "input.toml"
    _write_toml(toml, config)
    sub = np.zeros((1, 2, 4, 2, 4), dtype=complex)
    for (ir, k), rho in TAU_RHO.items():
        aa = k + 2 * ir
        sub[0, :, aa, :, aa] = rho
    # the deflated member (uhfk.py _deflate_green): green[jsite, s, a, t, b]
    # = sub[0, s, a + 2 ir, t, b], with jsite = ir on this 2 x 1 x 1 cell
    green = np.zeros((2, 2, 2, 2, 2), dtype=complex)
    for ir in range(2):
        green[ir] = sub[0, :, 2 * ir:2 * ir + 2, :, 0:2]
    (dest / "output").mkdir()
    np.savez(dest / "output" / "green.npz", green=green, green_sublattice=sub,
             green_convention="green_slot_first",
             momentum_convention="e_plus_ikR")
    return toml


def _run_sc(toml):
    """Run hwave_sc on ``toml`` from its own directory, in-process
    (``hwave.sc.calc_eliashberg``, which returns the eigenvalue instead of
    exiting), with the same restores as :func:`_run`."""
    import tomli
    import hwave.sc
    cwd = os.getcwd()
    root_logger = logging.getLogger()
    root_level = root_logger.level
    root_handlers = list(root_logger.handlers)
    with open(toml, "rb") as f:
        config = tomli.load(f)
    try:
        os.chdir(toml.parent)
        logging.disable(logging.WARNING)
        hwave.sc.calc_eliashberg(config)
    finally:
        logging.disable(logging.NOTSET)
        os.chdir(cwd)
        root_logger.setLevel(root_level)
        for handler in list(root_logger.handlers):
            if handler not in root_handlers:
                root_logger.removeHandler(handler)


def _load_toml(toml):
    import tomli
    with open(toml, "rb") as f:
        return tomli.load(f)


#: the one-orbital square-lattice model of sample/RPA (t = 1, t' = 0.5, U = 4)
_RPA_SAMPLE = REPO / "sample" / "RPA" / "input"


def _rpa_1orb_config(scheme, interaction=True):
    files = {"path_to_input": "./", "Geometry": "geom.dat",
             "Transfer": "transfer.dat"}
    if interaction:
        files["CoulombIntra"] = "coulombintra.dat"
    return {
        "log": {"print_level": 0},
        "mode": {"mode": "RPA", "calc_scheme": scheme, "param": {
            "T": 0.6, "mu": 0.0, "CellShape": [8, 8, 1], "SubShape": [1, 1, 1],
            "Nmat": 64, "matsubara_frequency": "all"}},
        "file": {"input": {"path_to_input": "./", "interaction": files},
                 "output": {"path_to_output": "output", "chi0q": "chi0q",
                            "chiq": "chiq"}},
    }


def _build_rpa_1orb(dest, scheme, interaction=True):
    dest.mkdir(parents=True)
    for name in ("geom.dat", "transfer.dat", "coulombintra.dat"):
        shutil.copy(_RPA_SAMPLE / name, dest / name)
    toml = dest / "input.toml"
    _write_toml(toml, _rpa_1orb_config(scheme, interaction))
    _run(toml)
    return toml


def _build_rpa_1orb_reduced(dest):
    return _build_rpa_1orb(dest, "reduced")


def _build_rpa_1orb_general(dest):
    return _build_rpa_1orb(dest, "general")


def _build_rpa_1orb_unstable(dest):
    # rpa_1orb_reduced with U = 6: past the Stoner instability
    dest.mkdir(parents=True)
    for name in ("geom.dat", "transfer.dat"):
        shutil.copy(_RPA_SAMPLE / name, dest / name)
    text = (_RPA_SAMPLE / "coulombintra.dat").read_text()
    if text.count("4.000000000000") != 1:
        raise RuntimeError("unexpected sample/RPA/input/coulombintra.dat")
    (dest / "coulombintra.dat").write_text(text.replace("4.000000000000",
                                                        "6.000000000000"))
    toml = dest / "input.toml"
    _write_toml(toml, _rpa_1orb_config("reduced"))
    _run(toml)
    return toml


def _build_rpa_1orb_window(dest, window=(30, 34)):
    dest.mkdir(parents=True)
    for name in ("geom.dat", "transfer.dat", "coulombintra.dat"):
        shutil.copy(_RPA_SAMPLE / name, dest / name)
    config = _rpa_1orb_config("reduced")
    config["mode"]["param"]["matsubara_frequency"] = list(window)
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_rpa_1orb_window_nostatic(dest):
    return _build_rpa_1orb_window(dest, window=(0, 3))


def _build_rpa_1orb_from_init(dest):
    # the rpa_1orb_reduced model at T = 0.3 from rpa_1orb_reduced's chi0q
    # (written at T = 0.6): neither file records the source temperature
    dest.mkdir(parents=True)
    for name in ("geom.dat", "transfer.dat", "coulombintra.dat"):
        shutil.copy(_RPA_SAMPLE / name, dest / name)
    shutil.copy(fixture("rpa_1orb_reduced").parent / "output" / "chi0q.npz",
                dest / "chi0q_source.npz")
    config = _rpa_1orb_config("reduced")
    config["mode"]["param"]["T"] = 0.3
    config["file"]["input"]["chi0q_init"] = "chi0q_source.npz"
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_rpa_legacy(dest):
    # not run: the committed pre-marker chi0q (only the chi0q member) with an
    # input for its model (tests/sc/legacy_golden/generate_golden.py)
    dest.mkdir(parents=True)
    for name in ("geom.dat", "transfer.dat", "coulombintra.dat"):
        shutil.copy(REPO / "tests" / "rpa" / "input" / name, dest / name)
    (dest / "output").mkdir()
    shutil.copy(REPO / "tests" / "sc" / "legacy_golden" / "chi0q.npz",
                dest / "output" / "chi0q.npz")
    config = {
        "log": {"print_level": 0},
        "mode": {"mode": "RPA", "param": {
            "T": 1.0, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
            "Nmat": 128, "filling": 0.5}},
        "file": {"input": {"path_to_input": "./", "interaction": {
            "path_to_input": "./", "Geometry": "geom.dat",
            "Transfer": "transfer.dat", "CoulombIntra": "coulombintra.dat"}},
            "output": {"path_to_output": "output", "chi0q": "chi0q"}},
    }
    toml = dest / "input.toml"
    _write_toml(toml, config)
    return toml


def _build_rpa_1orb_sublattice(dest):
    # rpa_1orb_reduced with SubShape [2, 2, 1]: 4 orbitals per supercell, q
    # over the 4 x 4 supercell zone
    dest.mkdir(parents=True)
    for name in ("geom.dat", "transfer.dat", "coulombintra.dat"):
        shutil.copy(_RPA_SAMPLE / name, dest / name)
    config = _rpa_1orb_config("reduced")
    config["mode"]["param"]["SubShape"] = [2, 2, 1]
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_rpa_zeeman(dest):
    # the run of tests/so_provenance_ref/make.py ``run_rpa_non_so`` as an
    # input file: two orbitals on a 2 x 2 lattice, general ring RPA with a
    # Zeeman Extern (spin-diagonal bubble)
    dest.mkdir(parents=True)
    files = {"Geometry": "geom.dat", "Transfer": "transfer.dat",
             "Extern": "extern_zeeman.dat", "CoulombIntra": "coulombintra.dat"}
    for name in files.values():
        shutil.copy(_SPIN_INPUT / name, dest / name)
    config = {
        "log": {"print_level": 0},
        "mode": {"mode": "RPA", "enable_spin_orbital": False,
                 "calc_scheme": "general", "calc_type": "ring", "param": {
                     "T": 1.0, "filling": 0.4, "CellShape": [2, 2, 1],
                     "SubShape": [1, 1, 1], "Nmat": 8,
                     "matsubara_frequency": "all", "coeff_extern": 1.0}},
        "file": {"input": {"path_to_input": ".",
                           "interaction": dict(files, path_to_input=".")},
                 "output": {"path_to_output": "output", "chi0q": "chi0q.npz",
                            "chiq": "chiq.npz"}},
    }
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_rpa_1orb_chi0_only(dest):
    toml = _build_rpa_1orb(dest, "reduced", interaction=False)
    if (dest / "output" / "chiq.npz").exists():
        raise RuntimeError("rpa_1orb_chi0_only wrote chiq.npz without an interaction")
    return toml


def _build_flex_2orb_reduced(dest, scheme="reduced"):
    _copy_inputs(REPO / "docs" / "tutorial" / "Hubbard" / "FLEX" / "2orb", dest)
    toml = dest / "input.toml"
    config = _load_toml(toml)
    config["log"]["print_level"] = 0
    config["mode"]["calc_scheme"] = scheme
    files = config["file"]["input"]["interaction"]
    del files["CoulombInter"], files["Hund"]
    config["file"]["output"]["energy"] = "energy.dat"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_flex_2orb_general(dest):
    return _build_flex_2orb_reduced(dest, scheme="general")


def _flex_1orb_config(dest):
    _copy_inputs(REPO / "docs" / "tutorial" / "Hubbard" / "FLEX" / "1orb", dest)
    toml = dest / "input.toml"
    config = _load_toml(toml)
    config["log"]["print_level"] = 0
    config["mode"]["param"].update(CellShape=[4, 4, 1], Nmat=32)
    config["file"]["output"]["energy"] = "energy.dat"
    return toml, config


def _build_flex_1orb_dynamic(dest):
    toml, config = _flex_1orb_config(dest)
    config["eliashberg"] = {"frequency": "dynamic", "chi0q_mode": "flex",
                            "solver_mode": "eigenvalue", "pairing_type": "singlet",
                            "num_eigenvalues": 4}
    _write_toml(toml, config)
    _run(toml)
    _run_sc(toml)
    return toml


def _build_flex_1orb_zero_steps(dest):
    # over a copy of the flex_1orb_dynamic tree: its outputs stay on disk
    shutil.copytree(fixture("flex_1orb_dynamic").parent, dest)
    toml = dest / "input.toml"
    config = _load_toml(toml)
    config["mode"]["param"]["IterationMax"] = 0
    del config["eliashberg"]
    _write_toml(toml, config)
    output = dest / "output"
    kept = ("chi0q.npz", "green.npz", "sigma.npz", "energy.dat")
    before = {name: (output / name).stat().st_mtime_ns for name in kept}
    # FLEX with IterationMax = 0 writes the convergence status file only
    # (#381: it used to fail in save_results with KeyError 'chi0q')
    _run(toml)
    status = (output / "scf_status.dat").read_text()
    if "iterations = 0\n" not in status or "converged = false\n" not in status:
        raise RuntimeError("flex_1orb_zero_steps: scf_status.dat does not record "
                           "zero steps:\n" + status)
    after = {name: (output / name).stat().st_mtime_ns for name in kept}
    if after != before:
        raise RuntimeError("flex_1orb_zero_steps: the run rewrote an output of the "
                           "earlier run: {}".format(
                               sorted(n for n in kept if after[n] != before[n])))
    return toml


def _flex_bond_config(dest, iteration_max=200):
    _copy_inputs(REPO / "docs" / "tutorial" / "Hubbard" / "SC", dest)
    for name in ("input.toml", "input_triplet.toml", "plot_results.py"):
        (dest / name).unlink()
    return {
        "log": {"print_level": 0},
        "mode": {"mode": "FLEX", "calc_scheme": "general", "param": {
            "orbital_site": [0, 1], "T": 1.0, "CellShape": [4, 4, 1],
            "SubShape": [1, 1, 1], "Nmat": 16, "filling": 0.75,
            "IterationMax": iteration_max, "Mix": 0.5, "EPS": 6,
            "flex_hartree_fock": True, "longitudinal_bond_channels": True,
            "longitudinal_bond_output_full": True}},
        "file": {"input": {"path_to_input": ".", "interaction": {
            "path_to_input": ".", "Geometry": "geom.dat",
            "Transfer": "transfer.dat", "CoulombIntra": "coulombintra.dat",
            "CoulombInter": "coulombinter.dat"}},
            "output": {"path_to_output": "output", "chi0q": "chi0q",
                       "green": "green", "sigma": "sigma",
                       "energy": "energy.dat"}},
    }


def _build_flex_bond(dest):
    config = _flex_bond_config(dest)
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_flex_bond_zero_steps(dest):
    config = _flex_bond_config(dest, iteration_max=0)
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_flex_bond_sidecar(dest):
    # flex_bond with the two channel susceptibilities of the bond archive
    # written as .npy files next to it
    config = _flex_bond_config(dest)
    config["mode"]["param"]["longitudinal_bond_output_layout"] = "sidecar"
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_flex_bond_five_steps(dest):
    # flex_bond stopped after 5 steps (not converged)
    config = _flex_bond_config(dest, iteration_max=5)
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_flex_hf_ir(dest, densified=True, **param_extra):
    _copy_inputs(REPO / "tests" / "rpa" / "input_2orb", dest)
    param = {"T": 0.5, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1], "Nmat": 32,
             "filling": 0.5, "IterationMax": 60, "Mix": 0.5, "EPS": 10,
             "mixing_scheme": "anderson", "flex_hartree_fock": True,
             "matsubara_basis": "ir", "ir_wmax": 10.0}
    if not densified:
        param["write_densified"] = False
    param.update(param_extra)
    config = {
        "log": {"print_level": 0},
        "mode": {"mode": "FLEX", "calc_scheme": "general", "param": param},
        "file": {"input": {"path_to_input": ".", "interaction": {
            "path_to_input": ".", "Geometry": "geom.dat", "Transfer": "transfer.dat",
            "CoulombIntra": "coulombintra.dat", "CoulombInter": "coulombinter.dat"}},
            "output": {"path_to_output": "output", "chi0q": "chi0q", "green": "green",
                       "sigma": "sigma", "energy": "energy.dat"}},
    }
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_flex_hf_ir_native(dest):
    return _build_flex_hf_ir(dest, densified=False)


def _build_flex_hf_dc(dest):
    return _build_flex_hf_ir(dest, flex_hf_double_counting="fll_noninteracting")


def _build_sc_static(dest):
    # one tree, two hwave_sc inputs (input.toml, input_triplet.toml)
    _copy_inputs(REPO / "docs" / "tutorial" / "Hubbard" / "SC", dest)
    tomls = [dest / "input.toml", dest / "input_triplet.toml"]
    for toml in tomls:
        config = _load_toml(toml)
        config["log"]["print_level"] = 0
        config["mode"]["param"].update(CellShape=[8, 8, 1], Nmat=64)
        _write_toml(toml, config)
    _run(tomls[0])
    for toml in tomls:
        _run_sc(toml)
    return tomls[0]


def _build_sc_static_triplet(dest):
    return fixture("sc_static").parent / "input_triplet.toml"


def _build_sc_static_not_converged(dest):
    # a copy of the sc_static tree with a power iteration stopped after 3
    # steps: eigenvalue_nc.dat holds nan with eigen_converged = false
    shutil.copytree(fixture("sc_static").parent, dest)
    toml = dest / "input_nc.toml"
    config = _load_toml(dest / "input.toml")
    config["eliashberg"].update(solver_mode="iteration", max_iter=3,
                                output_gap="gap_nc.dat",
                                output_eigenvalue="eigenvalue_nc.dat")
    _write_toml(toml, config)
    _run_sc(toml)
    return toml


def _sc_1orb_dwave_config():
    return {
        "log": {"print_level": 0},
        "mode": {"mode": "RPA", "calc_scheme": "reduced", "param": {
            "T": 0.3, "filling": 0.4, "CellShape": [8, 8, 1],
            "SubShape": [1, 1, 1], "Nmat": 64}},
        "file": {"input": {"path_to_input": "./", "interaction": {
            "path_to_input": "./", "Geometry": "geom.dat",
            "Transfer": "transfer.dat", "CoulombIntra": "coulombintra.dat"}},
            "output": {"path_to_output": "output", "chi0q": "chi0q",
                       "chiq": "chiq"}},
        "eliashberg": {"solver_mode": "eigenvalue", "chi0q_mode": "load",
                       "pairing_type": "singlet", "num_eigenvalues": 4},
    }


def _build_sc_1orb_dwave(dest):
    # nearest-neighbour hopping only, so the model has the full C4v symmetry
    dest.mkdir(parents=True)
    shutil.copy(_RPA_SAMPLE / "geom.dat", dest / "geom.dat")
    rows = ((-1, 0), (0, -1), (0, 1), (1, 0))
    (dest / "transfer.dat").write_text(
        "Transfer (nearest neighbours)\n1\n4\n 1 1 1 1\n" + "".join(
            "{:4d} {:4d}    0    1    1  1.000000000000  0.000000000000\n".format(*r)
            for r in rows))
    (dest / "coulombintra.dat").write_text(
        "CoulombIntra\n1\n1\n 1\n   0    0    0    1    1   2.000000000000"
        "   0.000000000000\n")
    toml = dest / "input.toml"
    _write_toml(toml, _sc_1orb_dwave_config())
    _run(toml)
    _run_sc(toml)
    return toml


def _build_sc_legacy(dest):
    # not run: the committed eigenvalue.dat written before the eigen
    # reporting contract (no eigen_converged) with the rpa_legacy input and
    # the [eliashberg] table of tests/sc/legacy_golden/generate_golden.py
    shutil.copytree(fixture("rpa_legacy").parent, dest)
    shutil.copy(REPO / "tests" / "sc" / "legacy_golden" / "eigenvalue.dat",
                dest / "output" / "eigenvalue.dat")
    toml = dest / "input.toml"
    config = _load_toml(toml)
    config["eliashberg"] = {"chi0q_mode": "load", "solver_mode": "iteration",
                            "max_iter": 40, "convergence_tol": 1.0e-8}
    _write_toml(toml, config)
    return toml


_SPIN_INPUT = REPO / "tests" / "equivalence_input" / "spin"


def _so_config(dest, mode):
    """The spin-orbital model of the fixtures (one physical orbital, an
    on-site spin-flip term 0.35 + 0.15i, U = 1 on orbital 1)."""
    dest.mkdir(parents=True)
    shutil.copy(_SPIN_INPUT / "geom_so.dat", dest / "geom.dat")
    shutil.copy(_SPIN_INPUT / "transfer_spinful.dat", dest / "transfer.dat")
    (dest / "coulombintra.dat").write_text(
        "CoulombIntra (1 physical orbital)\n1\n1\n1\n"
        " 0 0 0 1 1 1.000000000000 0.000000000000\n")
    return {
        "log": {"print_level": 0},
        "mode": {"mode": mode, "enable_spin_orbital": True,
                 "calc_scheme": "general", "param": {
                     "T": 0.5, "filling": 0.4, "CellShape": [4, 1, 1],
                     "SubShape": [1, 1, 1], "Nmat": 16, "matsubara_frequency": "all"}},
        "file": {"input": {"path_to_input": ".", "interaction": {
            "path_to_input": ".", "Geometry": "geom.dat",
            "Transfer": "transfer.dat", "CoulombIntra": "coulombintra.dat"}},
            "output": {"path_to_output": "output", "chi0q": "chi0q",
                       "chiq": "chiq"}},
    }


def _build_so_rpa(dest):
    config = _so_config(dest, "RPA")
    config["eliashberg"] = {"solver_mode": "eigenvalue", "chi0q_mode": "load",
                            "num_eigenvalues": 4}
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    _run_sc(toml)
    return toml


def _build_so_flex(dest, **param_extra):
    config = _so_config(dest, "FLEX")
    config["mode"]["param"].update(flex_hartree_fock=True, IterationMax=200,
                                   EPS=8, Mix=0.5, **param_extra)
    config["file"]["output"].update(green="green", sigma="sigma",
                                    energy="energy.dat")
    config["eliashberg"] = {"chi0q_mode": "flex"}
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    _run_sc(toml)
    return toml


def _build_so_flex_dc(dest):
    return _build_so_flex(dest, flex_hf_double_counting="fll_noninteracting")


def _build_flex_spin9(dest):
    """The model of ``so_flex`` with its one-body term given as a
    spin-resolved (9-column, ``w90spin/1``) Transfer over one physical
    orbital instead of ``enable_spin_orbital``: FLEX takes its spinful
    route and writes ``Sx`` and ``Sy`` although the run is not
    spin-orbital."""
    config = _so_config(dest, "FLEX")
    del config["mode"]["enable_spin_orbital"]
    (dest / "geom.dat").write_text(
        "1.0 0.0 0.0\n0.0 1.0 0.0\n0.0 0.0 1.0\n1\n0.0 0.0 0.0\n")
    rows = ((1, 0, 0, 0, 0, 0.7, 0.0), (-1, 0, 0, 0, 0, 0.7, 0.0),
            (1, 0, 0, 1, 1, 0.7, 0.0), (-1, 0, 0, 1, 1, 0.7, 0.0),
            (0, 0, 0, 0, 1, 0.35, 0.15), (0, 0, 0, 1, 0, 0.35, -0.15))
    (dest / "transfer.dat").write_text(
        "Transfer spin-resolved (1 orbital) w90spin/1\n1\n3\n1 1 1\n" + "".join(
            "{:2d} {} {} 1 1 {} {} {:.12f} {:.12f}\n".format(*row) for row in rows))
    config["mode"]["param"].update(flex_hartree_fock=True, IterationMax=200,
                                   EPS=8, Mix=0.5)
    config["file"]["output"].update(green="green", sigma="sigma",
                                    energy="energy.dat")
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_so_flex_dynamic(dest):
    # a copy of the so_flex tree with a second input: the dynamic
    # spin-orbital Eliashberg solve of the same FLEX run (gap_dynamic.npz,
    # eigenvalue_dynamic.dat); a copy, so that its gap.dat does not replace
    # the one of so_flex
    shutil.copytree(fixture("so_flex").parent, dest)
    config = _load_toml(dest / "input.toml")
    config["eliashberg"] = {"frequency": "dynamic", "chi0q_mode": "flex",
                            "solver_mode": "eigenvalue", "num_eigenvalues": 4,
                            "output_eigenvalue": "eigenvalue_dynamic.dat"}
    toml = dest / "input_dynamic.toml"
    _write_toml(toml, config)
    _run_sc(toml)
    return toml


#: the one-body rows (R, a, b, t) of ``so_rpa_2orb`` over the PHYSICAL
#: orbitals a, b (spin-independent part); every row has its Hermitian partner
_SO2_ROWS = (((1, 0, 0), 0, 0, 1.0), ((-1, 0, 0), 0, 0, 1.0),
             ((1, 0, 0), 1, 1, 0.6), ((-1, 0, 0), 1, 1, 0.6),
             ((0, 0, 0), 1, 1, 0.3), ((0, 0, 0), 0, 1, 0.5), ((0, 0, 0), 1, 0, 0.5),
             ((1, 0, 0), 0, 1, 0.2 + 0.3j), ((-1, 0, 0), 1, 0, 0.2 - 0.3j))
#: the Zeeman field (+ on spin up) and the on-site spin flip of orbital 0
_SO2_ZEEMAN = 0.4
_SO2_FLIP = 0.15 + 0.1j


def _build_so_rpa_2orb(dest):
    # two physical orbitals in spin-orbital mode (interleaved file index
    # 2 * orb + spin), so that spin-block and interleaved orders differ
    dest.mkdir(parents=True)
    rows = {}
    for R, a, b, t in _SO2_ROWS:
        for spin in (0, 1):
            rows[(R, 2 * a + spin, 2 * b + spin)] = complex(t)
    for a in (0, 1):
        rows[((0, 0, 0), 2 * a, 2 * a)] = complex(_SO2_ZEEMAN)
        rows[((0, 0, 0), 2 * a + 1, 2 * a + 1)] = complex(-_SO2_ZEEMAN)
    rows[((0, 0, 0), 0, 1)] = complex(_SO2_FLIP)
    rows[((0, 0, 0), 1, 0)] = complex(_SO2_FLIP).conjugate()
    cells = sorted({R for R, _, _ in rows})
    lines = ["Transfer (2 physical orbitals, spin-orbital)", "4", str(len(cells)),
             " ".join(["1"] * len(cells))]
    for (R, a, b), t in sorted(rows.items()):
        lines.append("{} {} {} {} {} {:.12f} {:.12f}".format(*R, a + 1, b + 1,
                                                            t.real, t.imag))
    (dest / "transfer.dat").write_text("\n".join(lines) + "\n")
    (dest / "geom.dat").write_text("1 0 0\n0 1 0\n0 0 1\n4\n0 0 0\n0 0 0\n"
                                   "0.5 0 0\n0.5 0 0\n")
    shutil.copy(_SPIN_INPUT / "coulombintra.dat", dest / "coulombintra.dat")
    config = {
        "log": {"print_level": 0},
        "mode": {"mode": "RPA", "enable_spin_orbital": True,
                 "calc_scheme": "general", "param": {
                     "T": 0.5, "mu": 0.4, "CellShape": [4, 1, 1],
                     "SubShape": [1, 1, 1], "Nmat": 16, "matsubara_frequency": "all"}},
        "file": {"input": {"path_to_input": ".", "interaction": {
            "path_to_input": ".", "Geometry": "geom.dat",
            "Transfer": "transfer.dat", "CoulombIntra": "coulombintra.dat"}},
            "output": {"path_to_output": "output", "chi0q": "chi0q",
                       "chiq": "chiq"}},
    }
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_flex_so_bond_chi(dest):
    # flex_so_bond with chi0q and chiq configured: their archives carry
    # the run's bond block layout ("sz_packed")
    from tests import so_bond_flex_fixtures as SBF
    dest.mkdir(parents=True)
    config = SBF.write_flex_case(
        str(dest), SBF.ZEEMAN_SZ_ALL,
        param={"longitudinal_bond_output_full": True},
        output={"green": "green.npz", "longitudinal_bond": "longitudinal_bond.npz",
                "chi0q": "chi0q.npz", "chiq": "chiq.npz"})
    config.setdefault("log", {})["print_level"] = 0
    config["file"]["output"]["path_to_output"] = "output"
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_flex_so_bond_dense_chi(dest):
    # the spin-orbital bond FLEX run of the S_z-mixing SOC_ALL_TYPES_CPH
    # fixture (IterationMax 1) with chi0q and chiq configured: the archives
    # carry block_layout = "dense"
    from tests import so_bond_flex_fixtures as SBF
    dest.mkdir(parents=True)
    config = SBF.write_flex_case(
        str(dest), SBF.SOC_ALL_TYPES_CPH,
        param={"longitudinal_bond_output_full": True},
        output={"green": "green.npz", "longitudinal_bond": "longitudinal_bond.npz",
                "chi0q": "chi0q.npz", "chiq": "chiq.npz"})
    config.setdefault("log", {})["print_level"] = 0
    config["file"]["output"]["path_to_output"] = "output"
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_flex_so_bond(dest, layout=None):
    # the spin-orbital bond FLEX run of tests/so_bond_flex_fixtures.py
    # (IterationMax 1, so not converged), written as an input file
    from tests import so_bond_flex_fixtures as SBF
    dest.mkdir(parents=True)
    param = {"longitudinal_bond_output_full": True}
    if layout is not None:
        param["longitudinal_bond_output_layout"] = layout
    config = SBF.write_flex_case(
        str(dest), SBF.ZEEMAN_SZ_ALL, param=param,
        output={"green": "green.npz", "longitudinal_bond": "longitudinal_bond.npz"})
    config.setdefault("log", {})["print_level"] = 0
    config["file"]["output"]["path_to_output"] = "output"
    toml = dest / "input.toml"
    _write_toml(toml, config)
    _run(toml)
    return toml


def _build_flex_so_bond_sidecar(dest):
    # flex_so_bond with the chi_w slot blocks written as .npy sidecar files
    return _build_flex_so_bond(dest, layout="sidecar")


_BUILDERS = {
    "rpa_1orb_reduced": _build_rpa_1orb_reduced,
    "rpa_1orb_general": _build_rpa_1orb_general,
    "rpa_1orb_unstable": _build_rpa_1orb_unstable,
    "rpa_1orb_window": _build_rpa_1orb_window,
    "rpa_1orb_window_nostatic": _build_rpa_1orb_window_nostatic,
    "rpa_1orb_from_init": _build_rpa_1orb_from_init,
    "rpa_legacy": _build_rpa_legacy,
    "rpa_1orb_sublattice": _build_rpa_1orb_sublattice,
    "rpa_zeeman": _build_rpa_zeeman,
    "so_rpa_2orb": _build_so_rpa_2orb,
    "flex_so_bond_chi": _build_flex_so_bond_chi,
    "flex_2orb_general": _build_flex_2orb_general,
    "flex_so_bond": _build_flex_so_bond,
    "flex_so_bond_dense_chi": _build_flex_so_bond_dense_chi,
    "rpa_1orb_chi0_only": _build_rpa_1orb_chi0_only,
    "flex_2orb_reduced": _build_flex_2orb_reduced,
    "flex_1orb_dynamic": _build_flex_1orb_dynamic,
    "flex_1orb_zero_steps": _build_flex_1orb_zero_steps,
    "flex_bond": _build_flex_bond,
    "flex_bond_zero_steps": _build_flex_bond_zero_steps,
    "flex_bond_sidecar": _build_flex_bond_sidecar,
    "flex_bond_five_steps": _build_flex_bond_five_steps,
    "flex_hf_ir": _build_flex_hf_ir,
    "flex_hf_ir_native": _build_flex_hf_ir_native,
    "flex_hf_dc": _build_flex_hf_dc,
    "flex_so_bond_sidecar": _build_flex_so_bond_sidecar,
    "sc_static": _build_sc_static,
    "sc_1orb_dwave": _build_sc_1orb_dwave,
    "sc_static_triplet": _build_sc_static_triplet,
    "so_rpa": _build_so_rpa,
    "so_flex": _build_so_flex,
    "so_flex_dc": _build_so_flex_dc,
    "flex_spin9": _build_flex_spin9,
    "so_flex_dynamic": _build_so_flex_dynamic,
    "sc_static_not_converged": _build_sc_static_not_converged,
    "sc_legacy": _build_sc_legacy,
    "uhfr_tutorial": _build_uhfr_tutorial,
    "uhfr_u8": _build_uhfr_u8,
    "uhfr_tutorial_zero_steps": _build_uhfr_tutorial_zero_steps,
    "uhfk_cdw": _build_uhfk_cdw,
    "uhfk_cdw_legacy": _build_uhfk_cdw_legacy,
    "uhfk_u8": _build_uhfk_u8,
    "uhfk_u8_not_converged": _build_uhfk_u8_not_converged,
    "uhfk_u8_zero_steps": _build_uhfk_u8_zero_steps,
    "uhfk_u8_negative_max": _build_uhfk_u8_negative_max,
    "uhfk_u8_nan_residual": _build_uhfk_u8_nan_residual,
    "uhfk_fm_axis": _build_uhfk_fm_axis,
    "uhfk_u8_random": _build_uhfk_u8_random,
    "uhfk_u0_t005": _build_uhfk_u0_t005,
    "uhfk_u2_l16": _build_uhfk_u2_l16,
    "uhfk_so_xy": _build_uhfk_so_xy,
    "uhfk_2sz_fixed": _build_uhfk_2sz_fixed,
    "uhfk_2orb_tau": _build_uhfk_2orb_tau,
}


def fixture(name):
    """The input TOML of the fixture ``name``; built on first use."""
    if name not in _CACHE:
        if name not in _BUILDERS:
            raise KeyError("unknown results fixture {!r}".format(name))
        dest = _session_root() / name
        _CACHE[name] = _BUILDERS[name](dest)
    return _CACHE[name]


def copy_fixture(name):
    """A fresh copy of the fixture tree (inputs and outputs) in its own
    temporary directory; returns the TOML of the copy."""
    toml = fixture(name)
    dest = Path(tempfile.mkdtemp(dir=_session_root(), prefix=name + "-")) / "run"
    shutil.copytree(toml.parent, dest)
    return dest / toml.name


def assert_deep_frozen(obj, where="result"):
    """Raise AssertionError unless ``obj`` is deeply frozen: every ndarray
    reachable through mappings, sequences and dataclass fields is read-only,
    along with every ndarray it is a view of, and every dataclass is
    ``frozen=True``."""
    if isinstance(obj, np.ndarray):
        if obj.flags.writeable:
            raise AssertionError("{}: array is writeable".format(where))
        base = obj.base
        while isinstance(base, np.ndarray):
            if base.flags.writeable:
                raise AssertionError("{}: array is a view of a writeable array"
                                     .format(where))
            base = base.base
        if obj.dtype == object:
            for i, item in enumerate(obj.flat):
                assert_deep_frozen(item, "{}.flat[{}]".format(where, i))
        return
    if dataclasses.is_dataclass(obj) and not isinstance(obj, type):
        if not type(obj).__dataclass_params__.frozen:
            raise AssertionError("{}: dataclass {} is not frozen"
                                 .format(where, type(obj).__name__))
        for f in dataclasses.fields(obj):
            assert_deep_frozen(getattr(obj, f.name), "{}.{}".format(where, f.name))
        return
    if isinstance(obj, Mapping):
        for key, value in obj.items():
            assert_deep_frozen(value, "{}[{!r}]".format(where, key))
        return
    if isinstance(obj, (list, tuple)):
        for i, value in enumerate(obj):
            assert_deep_frozen(value, "{}[{}]".format(where, i))
