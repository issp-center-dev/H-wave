#!/usr/bin/env python3
"""Generate the single-band Onari bond-channel regression fixtures.

By default generate the optional grid comparison at Nmat = 512 in the
ignored cache. Set HWAVE_ONARI_L32_DIR to change its location. This is the
same calculation as running the following test from a fresh cache::

    HWAVE_RUN_SLOW_FIXTURES=1 pytest tests/test_bond_onari_milestone.py -k grid_convergence

The files have a separate name from the old Nmat = 256 ones. At that
cutoff FLEX can converge to a noncausal solution, even with an excellent
residual, a static Stoner factor below one and the required conjugation
symmetry. In particular the committed V = 1.0 and 1.2 arrays fail the
self-energy sign check. Keep them as fixed inputs for testing the static
operator only. Use --legacy-16 with an explicit output directory to inspect
the historical recipe. Its high-V branch may depend on the platform.

Model (single-band square lattice, full C4v point group)
-------------------------------------------------------
* orthorhombic unit lattice, 1 orbital at the origin;
* nearest-neighbour hopping only, ``t = 1`` (no ``t'``: a diagonal hopping on
  only ONE of the two diagonals would break C4 and lift the odd-parity E
  doublet the milestone tracks);
* ``U = 4`` on site, ``V`` on the four nearest-neighbour bonds;
* ``filling = 0.7``, ``T = 0.02`` (``beta = 50``). With two spin states
  per site, this filling gives 1.4 electrons per site.

FLEX run (per V point, independently self-consistent -- Onari's Green function
is self-consistent, so the milestone regenerates it at every V rather than
freezing one green across the sweep)
------------------------------------------------------------------------------
* ``mode = "FLEX"``, ``calc_scheme = "reduced"``;
* Square L x L grid, Nmat = 512 for the three grid sizes.
* Anderson mixing, depth 8, Mix = 0.2, EPS = 10 and IterationMax = 1500.
* flex_stoner_cap = 0.98 limits early iterations past the static pole.
  FLEX requires the full interaction at convergence. Check convergence,
  the static pole flag and the sign of Im Sigma on every positive frequency.
  The historical L = 16 regression inputs used Nmat = 256 without the cap.

Post-processing before writing the fixture
------------------------------------------
The stored array is the FLEX output **projected onto the exact
``(k, w) -> (-k, -w)`` conjugation symmetry** of the model,

    ``G <- 0.5 * (G(k, iw) + conj(G(-k, -iw)))``,

which is what makes the static pair weight ``w = GG`` exactly real, as the v1
Hermitian bond path requires (``check_hermitian_preconditions``). Check causality again
on the projected Green function before saving the file. The test repeats the
check on load.

Usage::

    python3 tests/sc/onari_bond/generate_fixtures.py [outdir] [-L 16|32|48]
    python3 tests/sc/onari_bond/generate_fixtures.py outdir --legacy-16
"""
import argparse
import os
import tempfile

import numpy as np

U = 4.0
T = 0.02
FILLING = 0.7
NMAT = 256
NN = [(-1, 0, 0), (1, 0, 0), (0, -1, 0), (0, 1, 0)]

GRID_NMAT = 512
GRID_SIZES = (16, 32, 48)
GRID_V = (0.0, 0.8, 1.2)
POINTS = [(L, v) for L in GRID_SIZES for v in GRID_V]
LEGACY_POINTS = [(16, v) for v in (0.0, 0.05, 0.4, 0.8, 1.0, 1.2)]


def _write_inputs(dirname, V):
    os.makedirs(dirname, exist_ok=True)
    with open(os.path.join(dirname, "geom.dat"), "w") as f:
        f.write("  1.000000000000   0.000000000000   0.000000000000\n")
        f.write("  0.000000000000   1.000000000000   0.000000000000\n")
        f.write("  0.000000000000   0.000000000000   1.000000000000\n")
        f.write("1\n")
        f.write("    0.000000000000000e+00     0.000000000000000e+00"
                "     0.000000000000000e+00\n")
    with open(os.path.join(dirname, "transfer.dat"), "w") as f:
        f.write("Transfer in wannier90-like format for uhfk\n1\n{}\n"
                .format(len(NN)))
        f.write(" ".join(["1"] * len(NN)) + "\n")
        for r in NN:
            f.write("{:4d} {:4d} {:4d}    1    1   1.000000000000"
                    "   0.000000000000\n".format(*r))
    with open(os.path.join(dirname, "coulombintra.dat"), "w") as f:
        f.write("CoulombIntra in wannier90-like format for uhfk\n1\n1\n 1\n")
        f.write("   0    0    0    1    1   {:.12f}   0.000000000000\n"
                .format(U))
    with open(os.path.join(dirname, "coulombinter.dat"), "w") as f:
        f.write("CoulombInter in wannier90-like format for uhfk\n1\n{}\n"
                .format(len(NN)))
        f.write(" ".join(["1"] * len(NN)) + "\n")
        for r in NN:
            f.write("{:4d} {:4d} {:4d}    1    1   {:.12f}"
                    "   0.000000000000\n".format(r[0], r[1], r[2], V))


def _flex_input(indir, outdir, L):
    return {
        "mode": {"mode": "FLEX", "calc_scheme": "reduced",
                 "param": {"T": T, "filling": FILLING,
                           "CellShape": [L, L, 1], "SubShape": [1, 1, 1],
                           "Nmat": NMAT, "IterationMax": 1500,
                           "Mix": 0.2, "EPS": 10,
                           "mixing_scheme": "anderson", "anderson_depth": 8}},
        "file": {"input": {"path_to_input": "",
                           "interaction": {
                               "path_to_input": indir,
                               "Geometry": "geom.dat",
                               "Transfer": "transfer.dat",
                               "CoulombIntra": "coulombintra.dat",
                               "CoulombInter": "coulombinter.dat"}},
                 "output": {"path_to_output": outdir, "green": "green"}},
    }


def _symmetrize(green_raw, L):
    """Project onto G(k, iw) = conj(G(-k, -iw)); in/out H-wave FLEX layout."""
    nblock, nmat, nvol, norb, _ = green_raw.shape
    g = green_raw[0].reshape(nmat, L, L, 1, norb, norb).transpose(
        4, 5, 1, 2, 3, 0)
    inv = np.roll(g[:, :, ::-1, ::-1, ::-1, ::-1], (1, 1, 1), (2, 3, 4))
    delta = float(np.abs(g - np.conj(inv)).max())
    g = 0.5 * (g + np.conj(inv))
    out = g.transpose(5, 2, 3, 4, 0, 1).reshape(
        1, nmat, nvol, norb, norb).copy()
    return out, delta


def fixture_name(L, V, *, grid=False):
    suffix = "_N{}".format(GRID_NMAT) if grid else ""
    return "green_L{}_V{:.2f}{}.npz".format(L, V, suffix)


def check_causality(green):
    """Check the saved array independently of the iteration residual.

    In this one-band model the chemical potential and dispersion are real.
    Dyson's equation gives Im Sigma = omega - Im(1/G) at each k. The
    reference solutions are strictly negative, well clear of rounding.
    """
    nmat = green.shape[1]
    omega = (2 * np.arange(nmat // 2) + 1) * np.pi * T
    g = green[0, nmat // 2:, :, 0, 0]
    if not np.all(np.isfinite(g)) or np.any(g == 0):
        raise ValueError("invalid Green function in the Onari grid comparison")
    peak = float(np.max(omega[:, None] - (1 / g).imag))
    if not np.isfinite(peak) or peak > 1e-8:
        raise ValueError("noncausal Onari grid fixture: max Im Sigma = {:.6g} "
                         "at positive frequencies".format(peak))
    return peak


def generate(outdir, points=None, *, legacy=False):
    """Write grid-comparison files, or explicitly reproduce the old recipe."""
    import hwave.qlms as qlms

    if points is None:
        points = LEGACY_POINTS if legacy else POINTS
    os.makedirs(outdir, exist_ok=True)
    for L, V in points:
        if legacy and L != 16:
            raise ValueError("legacy fixtures require L = 16")
        with tempfile.TemporaryDirectory(prefix="onari_bond_") as work:
            indir = os.path.join(work, "in")
            _write_inputs(indir, V)
            config = _flex_input(indir, work, L)
            param = config["mode"]["param"]
            if not legacy:
                param.update(Nmat=GRID_NMAT, flex_stoner_cap=0.98)
            result = qlms.run(input_dict=config)
            scf_iterations = int(result["scf_iterations"])
            if not result["scf_converged"] or result.get("rpa_past_pole"):
                raise ValueError("FLEX failed the convergence or static pole "
                                 "check at L={} V={}".format(L, V))
            with np.load(os.path.join(work, "green.npz")) as data:
                raw = data["green"]
        green, delta = _symmetrize(raw, L)
        if not legacy:
            check_causality(raw)
            check_causality(green)
            if not delta < 1e-8:
                raise ValueError("Green conjugation residual {}".format(delta))
        path = os.path.join(outdir, fixture_name(L, V, grid=not legacy))
        np.savez_compressed(
            path, green=green,
            L=L, V=V, U=U, T=T, filling=FILLING, nmat=param["Nmat"],
            symmetrization_residual=delta,
            scf_converged=True, scf_iterations=scf_iterations,
            provenance=("FLEX reduced, anderson(depth=8), Mix=0.2, EPS=10, "
                        "IterationMax=1500; t=1 NN square lattice; "
                        "flex_stoner_cap={}; symmetrized under (k,w)->(-k,-w)"
                        .format(param.get("flex_stoner_cap"))))
        print("{}  (symmetrization residual {:.2e}, scf_iterations {})".format(
            path, delta, scf_iterations))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("outdir", nargs="?", help="output directory")
    parser.add_argument("-L", type=int, choices=GRID_SIZES,
                        help="restrict to one grid size (default: all)")
    parser.add_argument("--legacy-16", action="store_true",
                        help="historical operator inputs, including noncausal states")
    args = parser.parse_args()
    if args.legacy_16 and (not args.outdir or args.L not in (None, 16)):
        parser.error("--legacy-16 requires an output directory and L=16")
    default = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_regenerated")
    outdir = args.outdir or os.environ.get("HWAVE_ONARI_L32_DIR", default)
    points = LEGACY_POINTS if args.legacy_16 else POINTS
    selected = [(L, V) for L, V in points if args.L in (None, L)]
    generate(outdir, selected, legacy=args.legacy_16)
