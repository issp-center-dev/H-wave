"""Public-entry fixtures of the spin-orbital bond-resolved FLEX (issue #270).

The fixture tables extend :mod:`tests.so_bond_entry_fixtures`, whose
conventions apply: interleaved Transfer index, physical-orbital interaction
and Extern indices. The entry fixtures below live on its 4x4x1 mesh with one
physical orbital, except :data:`SU2_MIXED_6` (a 6x1x1 chain, two orbitals):

* :data:`ZEEMAN_SZ_ALL` -- the Zeeman band of ``ZEEMAN_EXTERN`` (an Extern
  field) with every S_z-conserving interaction type, a complex off-site
  PairHop included: the S_z-packed layout;
* :data:`SOC_ALL_TYPES_CPH` -- :data:`SOC_ALL_TYPES` with a complex off-site
  PairHop: the dense layout;
* :data:`ZEEMAN_EXTERN_ONSITE` -- ``ZEEMAN_EXTERN`` with its on-site rows only
  (``B = 1``);
* :data:`SU2_MIXED` -- an interaction table in the compiler's form (two
  physical orbitals, the bonds 0 and +-1 of a chain), spin-rotation
  invariant on mixed bonds; :data:`CHAIN_TRANSFER` -- the chain hopping of
  ``tests/test_sc_bond_pairing_oracle.py`` (one and two orbitals);
* :data:`SU2_MIXED_6` -- the entry fixture of both: the two-orbital chain
  (spin independent) with the :data:`SU2_MIXED` interaction;
* :data:`BENCH_2ORB_PACKED` / :data:`BENCH_2ORB_DENSE` -- the large cases of
  the device-memory rows and of the benchmark: two physical orbitals on a
  16x16x1 mesh, B = 5 (S_z conserved / with spin-flip SOC);
  :func:`bench_small` gives the 8x8x1 small cases of the benchmark.

:func:`write_flex_case` writes the files of a fixture and returns the
``input_dict`` of a FLEX run at a fixed chemical potential (``so = False``
writes the non-spin-orbital files, a spin-independent multi-orbital band
included, :func:`nonso_transfer_rows`); :func:`build_solver` constructs the
solver from it as ``hwave.qlms.run`` does. :func:`run_input` /
:func:`run_flex` solve it (the iteration-hook payloads and the log records
collected in a :class:`RunResult`), :func:`one_map` runs one map and
:func:`converge` the converged state; :func:`run_inputs` gives the run-side
inputs of the bond archive reader for a solved run.

At module level this module imports numpy, the standard library and the
test-side fixture modules only; a helper that drives production code
imports ``hwave`` inside its own body.
"""
import cmath
import logging
import os
import tempfile
from typing import NamedTuple

from tests import so_bond_entry_fixtures as F
from tests.so_bond_entry_fixtures import _nn, _override
from tests.so_bond_oracles import closed_row

__all__ = ["V_CPH", "ZEEMAN_SZ_ALL", "SOC_ALL_TYPES_CPH", "ZEEMAN_EXTERN_ONSITE", "SU2_MIXED",
           "CHAIN_TRANSFER", "SU2_MIXED_6", "nonso_transfer_rows",
           "FLEX_NMAT", "FLEX_T", "onsite_rows", "interaction_tables", "fixture_mu",
           "write_flex_case", "build_solver", "run_inputs", "RunResult", "run_input",
           "run_flex",
           "one_map", "converge",
           "CONVERGE_PARAM", "write_sc_green",
           "BENCH_2ORB_PACKED", "BENCH_2ORB_DENSE", "bench_small"]


def _nn_c(v):
    """A nearest-neighbour row on orbital 0 with a complex coefficient: ``v``
    on +x and +y, ``conj(v)`` on -x and -y (the Hermitian closure of a
    complex PairHop; ``_nn(v)`` with a complex ``v`` is not Hermitian-closed
    and is refused by the compiler)."""
    c = complex(v).conjugate()
    return (((1, 0, 0), (0, 0), v), ((-1, 0, 0), (0, 0), c),
            ((0, 1, 0), (0, 0), v), ((0, -1, 0), (0, 0), c))


#: the complex PairHop coefficient of the complex-PairHop fixtures
V_CPH = 0.43 * cmath.exp(0.7j)

#: the Zeeman band of ZEEMAN_EXTERN with every S_z-conserving interaction type
#: (a complex PairHop included; no PairLift): S_z conserved, the packed layout
ZEEMAN_SZ_ALL = F.ZEEMAN_EXTERN._replace(name="ZEEMAN_SZ_ALL", interactions=(
    ("CoulombIntra", (((0, 0, 0), (0, 0), 0.83),)),
    ("CoulombInter", _nn(0.37)),
    ("Hund", _nn(0.53)),
    ("Ising", _nn(0.11)),
    ("Exchange", _nn(0.31)),
    ("PairHop", _nn_c(V_CPH)),
))

#: SOC_ALL_TYPES with its PairHop rows replaced by the complex ones
SOC_ALL_TYPES_CPH = F.SOC_ALL_TYPES._replace(name="SOC_ALL_TYPES_CPH", interactions=tuple(
    (t, _nn_c(V_CPH) if t == "PairHop" else rows) for t, rows in F.SOC_ALL_TYPES.interactions))


def onsite_rows(fixture, name):
    """``fixture`` with its R = 0 interaction rows only (B = 1)."""
    return fixture._replace(name=name, interactions=tuple(
        (t, tuple(r for r in rows if r[0] == (0, 0, 0)))
        for t, rows in fixture.interactions if any(r[0] == (0, 0, 0) for r in rows)))


#: the band and field of ZEEMAN_EXTERN with its on-site interaction rows only
ZEEMAN_EXTERN_ONSITE = onsite_rows(F.ZEEMAN_EXTERN, "ZEEMAN_EXTERN_ONSITE")


#: a spin-rotation invariant interaction on mixed bonds (norb_phys = 2; the
#: compiler's table form, 0-based orbitals): inter-orbital CoulombInter
#: different at +R and -R, Hund + Ising + Exchange with J_Exchange = J_Hund -
#: 2 J_Ising, real PairHop, on-site CoulombIntra
SU2_MIXED = {
    "CoulombIntra": {((0, 0, 0), (0, 0)): 0.83, ((0, 0, 0), (1, 1)): 0.83},
    "CoulombInter": {**closed_row(1, 0, 1, 0.37), **closed_row(-1, 0, 1, 0.22)},
    "Hund": closed_row(1, 0, 1, 0.53),
    "Ising": closed_row(1, 0, 1, 0.11),
    "Exchange": closed_row(1, 0, 1, 0.53 - 2 * 0.11),
    "PairHop": closed_row(1, 0, 1, 0.43),
}


#: Transfer rows ``(r, a, b): t`` (``t c+_{j,a} c_{j+r,b}``, 0-based orbitals)
#: of the chain of tests/test_sc_bond_pairing_oracle.py (``TRANSFER``): one
#: orbital, a plain chain; two orbitals, mirror- and transpose-asymmetric
CHAIN_TRANSFER = {
    1: {(1, 0, 0): -1.0, (-1, 0, 0): -1.0, (0, 0, 0): 0.1},
    2: {(0, 0, 0): -0.4, (0, 1, 1): 0.6, (0, 0, 1): -0.3, (0, 1, 0): -0.3,
        (1, 0, 1): -1.0, (-1, 1, 0): -1.0, (1, 0, 0): -0.5, (-1, 0, 0): -0.5},
}


def _su2_mixed_6():
    hopping, transfer = [], []
    for (r, a, b), t in sorted(CHAIN_TRANSFER[2].items()):
        R = (r, 0, 0)
        if (a, b) == (0, 0):
            hopping.append((R, t))
        else:
            transfer.extend((R, (2 * a + s, 2 * b + s), t) for s in (0, 1))
    interactions = tuple(
        (typ, tuple(sorted((tuple(R), tuple(ab), v) for (R, ab), v in table.items())))
        for typ, table in SU2_MIXED.items())
    return F.EntryFixture("SU2_MIXED_6", (6, 1, 1), 2, tuple(hopping), tuple(transfer), (),
                          0.0, interactions, 0.4)


#: the two-orbital 6x1x1 chain of :data:`CHAIN_TRANSFER` (spin independent;
#: the inter-orbital and orbital-1 entries as spin-diagonal Transfer rows)
#: with the :data:`SU2_MIXED` interaction
SU2_MIXED_6 = _su2_mixed_6()


def nonso_transfer_rows(fixture):
    """The non-spin-orbital Transfer rows ``(R, (a, b), t)`` of a fixture
    with a spin-independent band: the hopping on orbital 0 and each
    spin-diagonal Transfer entry ``(2a + s, 2b + s)`` read at ``(a, b)``.
    Refuses (``ValueError``) a spin-flip entry, an entry without its equal
    partner on the other spin, or an Extern table."""
    if fixture.extern:
        raise ValueError("nonso_transfer_rows: {} has an Extern table".format(fixture.name))
    rows = {(tuple(R), (0, 0)): complex(t) for R, t in fixture.hopping}
    spin = {}
    for R, (A, B), v in fixture.transfer:
        if A % 2 != B % 2:
            raise ValueError("nonso_transfer_rows: {} has the spin-flip entry {}".format(
                fixture.name, (R, (A, B), v)))
        spin[(tuple(R), (A // 2, B // 2), A % 2)] = complex(v)
    for (R, ab, s), v in spin.items():
        if spin.get((R, ab, 1 - s)) != v:
            raise ValueError("nonso_transfer_rows: {} entry {} is spin dependent".format(
                fixture.name, (R, ab, s, v)))
        if s == 0:
            rows[(R, ab)] = rows.get((R, ab), 0) + v
    return [(R, ab, v) for (R, ab), v in sorted(rows.items())]


def interaction_tables(fixture):
    """The interaction tables of ``fixture`` as the compiler takes them:
    ``{type: {((Rx, Ry, Rz), (a, b)): v}}`` (physical orbitals, 0-based)."""
    return {t: {(tuple(R), tuple(ab)): v for R, ab, v in rows}
            for t, rows in fixture.interactions}


def _nn_ab(a, b, v):
    """Nearest-neighbour rows ``(a, b) = v`` on +x and +y with their partners
    ``(b, a) = conj(v)`` on -x and -y (physical orbitals, Hermitian-closed)."""
    c = complex(v).conjugate() if isinstance(v, complex) else v
    return (((1, 0, 0), (a, b), v), ((-1, 0, 0), (b, a), c),
            ((0, 1, 0), (a, b), v), ((0, -1, 0), (b, a), c))


#: the band of the benchmark fixtures (norb_phys = 2): t1 = -1, t2 = 0.25 on
#: orbital 0 (``hopping``) and, spin diagonal in the interleaved index, a
#: narrower orbital 1 (t1 = -0.8, on-site +0.3) with an inter-orbital
#: nearest-neighbour hybridization 0.2
_BENCH_TRANSFER = tuple(
    [((0, 0, 0), (2 + s, 2 + s), 0.3) for s in (0, 1)]
    + [(R, (2 + s, 2 + s), -0.8) for s in (0, 1)
       for R in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0))]
    + [(R, (2 * a + s, 2 * b + s), 0.2) for s in (0, 1)
       for R in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)) for a, b in ((0, 1), (1, 0))])

#: S_z-conserving interactions of the benchmark fixtures on the bonds 0, +-x,
#: +-y (B = 5), intra- and inter-orbital, a complex PairHop included
_BENCH_INTERACTIONS = (
    ("CoulombIntra", (((0, 0, 0), (0, 0), 0.83), ((0, 0, 0), (1, 1), 0.7))),
    ("CoulombInter", _nn(0.37) + _nn_ab(0, 1, 0.21)),
    ("Hund", _nn_ab(0, 1, 0.26)),
    ("Ising", _nn(0.11)),
    ("Exchange", _nn_ab(0, 1, 0.15)),
    ("PairHop", _nn_c(V_CPH)),
)

#: the benchmark / device-memory fixture of the S_z-packed layout: two
#: physical orbitals (nd = 4) on a 16x16x1 mesh, B = 5 bond channels,
#: spin-diagonal band, S_z-conserving interactions
BENCH_2ORB_PACKED = F.EntryFixture("BENCH_2ORB_PACKED", (16, 16, 1), 2, F._HOPPING,
                                   _BENCH_TRANSFER, (), 0.0, _BENCH_INTERACTIONS, 0.4)
#: the same with the nearest-neighbour spin-flip SOC of ``SOC_ALL_TYPES`` on
#: orbital 0 (the dense layout)
BENCH_2ORB_DENSE = BENCH_2ORB_PACKED._replace(name="BENCH_2ORB_DENSE",
                                              transfer=_BENCH_TRANSFER + F._SOC)


def bench_small(layout):
    """The small benchmark fixture of ``layout`` (``"packed"`` or
    ``"dense"``): :data:`ZEEMAN_SZ_ALL` / ``SOC_ALL_TYPES`` on an 8x8x1
    mesh."""
    base = {"packed": ZEEMAN_SZ_ALL, "dense": F.SOC_ALL_TYPES}[layout]
    return base._replace(name=base.name + "_8X8", shape=(8, 8, 1))


#: the Matsubara count and the temperature of :func:`write_flex_case`
FLEX_NMAT = 16
FLEX_T = 0.25


def fixture_mu(fixture):
    """The chemical potential of ``fixture`` at its filling, from the literal
    band (:func:`tests.so_bond_entry_fixtures.independent_green` at
    ``FLEX_NMAT``, ``beta = 1 / FLEX_T``)."""
    return float(F.independent_green(fixture, nmat=FLEX_NMAT, beta=1.0 / FLEX_T)[1])


def write_flex_case(tmpdir, fixture, *, gate=True, so=True, param=None, mode=None,
                    output=None):
    """Write the input files of ``fixture`` into ``tmpdir`` and return the
    ``input_dict`` of a FLEX run.

    The files are those of :func:`tests.so_bond_entry_fixtures.write_case`
    (``so = False`` writes the non-spin-orbital files of the spin-independent
    hopping; with spin-diagonal Transfer entries the Transfer table is
    :func:`nonso_transfer_rows`). The ``[eliashberg]`` table and ``filling`` are removed and the
    run is set to: ``[mode] mode = "FLEX"``, ``enable_spin_orbital = so``,
    ``calc_scheme = "general"``; ``[mode.param] flex_hartree_fock = true``,
    ``longitudinal_bond_channels = gate``, ``Nmat = FLEX_NMAT``, ``T =
    FLEX_T``, ``mu`` = :func:`fixture_mu` (a fixed chemical potential: no
    ``filling`` / ``Ncond``), ``coeff_tail = 0.0``, ``IterationMax = 1``,
    ``EPS = 12``, ``Mix = 0.5``. ``param`` and ``mode`` override the
    ``[mode.param]`` and ``[mode]`` tables (keys matched
    case-insensitively; a key already present keeps its spelling);
    ``output`` updates ``[file.output]`` as given (its keys are
    case-sensitive, as every FLEX writer reads them)."""
    if mode is not None and any(k.lower() == "param" for k in mode):
        raise ValueError("write_flex_case: pass the [mode.param] overrides as param=")
    if so or not fixture.transfer:
        input_dict = F.write_case(tmpdir, fixture, mode={"enable_spin_orbital": bool(so)})
    else:
        # a spin-independent multi-orbital band: the non-spin-orbital files of
        # the hopping, then the full non-spin-orbital Transfer table
        rows = nonso_transfer_rows(fixture)
        input_dict = F.write_case(tmpdir, fixture._replace(transfer=()),
                                  mode={"enable_spin_orbital": False})
        F._write_table(os.path.join(tmpdir, "transfer.dat"), "Transfer", fixture.norb_phys,
                       rows)
    input_dict.pop("eliashberg", None)
    par = {k: v for k, v in input_dict["mode"]["param"].items() if k.lower() != "filling"}
    _override(par, {"flex_hartree_fock": True, "longitudinal_bond_channels": bool(gate),
                    "Nmat": FLEX_NMAT, "T": FLEX_T, "mu": fixture_mu(fixture),
                    "coeff_tail": 0.0, "IterationMax": 1, "EPS": 12, "Mix": 0.5},
              "[mode.param]")
    _override(par, param, "[mode.param]")
    mode_tbl = _override({"mode": "FLEX", "enable_spin_orbital": bool(so),
                          "calc_scheme": "general"}, mode, "[mode]")
    mode_tbl["param"] = par
    input_dict["mode"] = mode_tbl
    input_dict["file"]["output"].update(output or {})
    return input_dict


def build_solver(input_dict):
    """``(solver, green_info)``: the FLEX solver of ``input_dict`` and the
    reader's Green-function entries, constructed as ``hwave.qlms.run`` does
    (the ``[mode]`` table checked by ``check_mode_tables``, ``[mode.param]``
    wrapped in a ``ParamDict``)."""
    import hwave.qlmsio.read_input_k as read_input_k
    import hwave.solver.flex as flex_mod
    from hwave.qlms import check_mode_tables
    from hwave.solver.base import ParamDict
    info_mode = dict(input_dict["mode"])
    errors = check_mode_tables(info_mode)
    if errors:
        raise ValueError("build_solver: " + "; ".join(errors))
    info_mode["param"] = ParamDict(info_mode.get("param", {}) or {})
    reader = read_input_k.QLMSkInput(input_dict["file"]["input"])
    solver = flex_mod.FLEX(reader.get_param("ham"), {}, info_mode)
    return solver, reader.get_param("green")


def run_inputs(solver):
    """The run-side inputs of ``hwave.solver.so_bond_archive.
    load_so_bond_archive`` for the spin-orbital bond FLEX ``solver`` after
    its solve: ``{"run_band", "run_state", "run_interaction",
    "run_bond"}`` (its band tables, its final state, its compiled
    interaction and the bond inputs of its admission)."""
    from hwave.solver import fingerprint
    return dict(run_band=fingerprint.band_inputs(*solver._so_band_tables()),
                run_state=solver._so_state,
                run_interaction=solver.ham_info.so_context.interaction,
                run_bond=solver._so_admission.bond_inputs)


class _Records(logging.Handler):
    def __init__(self):
        super().__init__(level=logging.INFO)
        self.records = []

    def emit(self, record):
        self.records.append(record)


class RunResult(NamedTuple):
    """One FLEX solve (:func:`run_input`): the solver after ``solve``, the
    ``green_info`` it filled, the iteration-hook payloads (one per map) and
    the ``logging.LogRecord`` s of level INFO and above of the solve."""
    solver: object
    green_info: dict
    payloads: tuple
    records: tuple


def run_input(input_dict):
    """The :class:`RunResult` of one FLEX solve of ``input_dict`` (built by
    :func:`build_solver`; the iteration hook collects every map's payload,
    the root logger's INFO records are captured). Nothing is written."""
    payloads = []
    root = logging.getLogger()
    handler = _Records()
    level = root.level
    solver, green_info = build_solver(input_dict)
    solver._iteration_hook = payloads.append
    root.addHandler(handler)
    root.setLevel(logging.INFO)
    try:
        solver.solve(green_info, input_dict["file"]["output"]["path_to_output"])
    finally:
        root.removeHandler(handler)
        root.setLevel(level)
    return RunResult(solver, green_info, tuple(payloads), tuple(handler.records))


def run_flex(fixture, *, gate=True, param=None):
    """:func:`run_input` of :func:`write_flex_case` (``gate``, ``param``
    forwarded) in a temporary directory."""
    with tempfile.TemporaryDirectory(prefix="so_bond_flex_") as d:
        return run_input(write_flex_case(d, fixture, gate=gate, param=param))


def one_map(fixture, *, gate=True, param=None):
    """``(payload, solver)``: the iteration-hook payload of ONE map
    (``IterationMax = 1``, whatever ``param`` says) of the FLEX run of
    :func:`write_flex_case` (``param`` overrides ``[mode.param]``), and the
    solver after the solve."""
    par = dict(param or {})
    _override(par, {"IterationMax": 1}, "[mode.param]")
    res = run_flex(fixture, gate=gate, param=par)
    if len(res.payloads) != 1:
        raise RuntimeError("one_map: {} payloads".format(len(res.payloads)))
    return res.payloads[0], res.solver


#: the SCF settings of :func:`converge` (``param`` overrides them)
CONVERGE_PARAM = {"IterationMax": 400, "EPS": 12, "mixing_scheme": "anderson", "Mix": 0.5}


def converge(fixture, *, gate=True, param=None):
    """The :class:`RunResult` of the converged FLEX run of
    :func:`write_flex_case` with :data:`CONVERGE_PARAM` (``param``
    overrides both); refuses (``RuntimeError``) a run that did not
    converge."""
    par = dict(CONVERGE_PARAM)
    _override(par, param, "[mode.param]")
    res = run_flex(fixture, gate=gate, param=par)
    if not res.solver.scf_converged:
        raise RuntimeError("converge: {} (gate {}) did not converge in {} iterations".format(
            fixture.name, gate, res.solver.scf_iterations))
    return res


def write_sc_green(tmpdir, fixture, *, param=None, sigma=False):
    """The path of the ``green.npz`` a converged spin-orbital bond FLEX run of
    ``fixture`` writes into ``tmpdir/out``, in filling mode at the state point
    of an hwave_sc static bond run of :func:`tests.so_bond_entry_fixtures.write_case`
    (``T = 0.5``, ``Nmat = 32``, the fixture's ``filling``; ``IterationMax =
    60``, Anderson mixing). ``param`` overrides those ``[mode.param]``
    values; ``sigma = True`` also writes ``sigma.npz`` beside it. The fixed
    ``mu`` of :func:`write_flex_case` is removed (keys matched
    case-insensitively), so the run determines mu from the filling. Refuses
    (``RuntimeError``) a file whose ``scf_converged`` is false."""
    import numpy as np
    overrides = {"T": 0.5, "Nmat": 32, "filling": fixture.filling, "IterationMax": 60,
                 "mixing_scheme": "anderson"}
    overrides.update(param or {})
    output = {"green": "green.npz"}
    if sigma:
        output["sigma"] = "sigma.npz"
    input_dict = write_flex_case(tmpdir, fixture, param=overrides, output=output)
    par = input_dict["mode"]["param"]
    for key in [k for k in par if k.lower() == "mu"]:
        del par[key]
    out = input_dict["file"]["output"]
    os.makedirs(out["path_to_output"], exist_ok=True)
    res = run_input(input_dict)
    res.solver.save_results(out, res.green_info)
    path = os.path.join(out["path_to_output"], "green.npz")
    with np.load(path, allow_pickle=False) as z:
        converged = bool(np.asarray(z["scf_converged"]))
    if not converged:
        raise RuntimeError("write_sc_green: the FLEX run of {} did not converge ({})".format(
            fixture.name, path))
    return path
