"""Tiny output files written by the real writer functions of H-wave, for
the ``hwave.results`` tests that need a file no fixture run produces.

Every helper calls the writer the solver itself calls, on a 2 x 2 x 1 k mesh
with one orbital, so the file has exactly the members, header lines and
grammar of a real output; no solver runs.

* ``write_dynamic_gap(dest, extra_meta)``: ``eliashberg.dynamic.write_dynamic_outputs``
  (``gap_dynamic.npz`` and ``gap.dat`` under ``dest``); the in-process FLEX
  bond-pairing writer passes :data:`BOND_PAIRING_META`, the standalone bond
  route of hwave_sc :data:`STANDALONE_BOND_META`.
* ``write_dynamic_eigenvalue(path, header_lines)``:
  ``eliashberg.dynamic.write_eigenvalue_file``.
* ``write_static_outputs(dest, provenance)``: ``eliashberg.output._save_results``
  (``gap.dat`` and ``eigenvalue.dat`` of a power iteration).
"""
import os

import numpy as np

#: the k mesh of every helper
SHAPE = (2, 2, 1)
#: the Matsubara frequencies of the dynamic gap
NMAT = 2

#: the ``extra_meta`` of the in-process FLEX bond-pairing writer
#: (eliashberg/bond_io.py:1064-1080): the FLEX convergence record
BOND_PAIRING_META = {"bond_channels": True, "scf_converged": True,
                     "scf_iterations": 3, "state": "final_green",
                     "bond_residency": "host"}
#: the ``extra_meta`` of the standalone bond route of hwave_sc
#: (eliashberg/bond_io.py:755-770): no FLEX convergence record
STANDALONE_BOND_META = {"bond_channels": True, "bond_archive": "longitudinal_bond.npz",
                        "bond_residency": "host"}


def _k_arrays():
    return tuple(2.0 * np.pi * np.arange(n) / n for n in SHAPE)


def _gap(*frequency):
    rng = np.random.default_rng(7)
    shape = (1, 1) + SHAPE + tuple(frequency)
    return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)


def write_dynamic_gap(dest, extra_meta=None, npz_file="gap_dynamic.npz",
                      gap_file="gap.dat"):
    """Write ``npz_file`` and ``gap_file`` under ``dest`` with
    ``write_dynamic_outputs``; returns the path of the archive."""
    from hwave.solver.eliashberg.dynamic import write_dynamic_outputs
    kx, ky, kz = _k_arrays()
    write_dynamic_outputs(str(dest), _gap(NMAT), 0.25, 0.5, "singlet", kx, ky, kz,
                          2.0, gap_file=gap_file, npz_file=npz_file,
                          extra_meta=extra_meta)
    return os.path.join(str(dest), npz_file)


def write_dynamic_eigenvalue(path, header_lines=()):
    """Write the dynamic leading-eigenvalue file ``path`` with
    ``write_eigenvalue_file``."""
    from hwave.solver.eliashberg.dynamic import write_eigenvalue_file
    write_eigenvalue_file(str(path), 0.25, np.array([0.25, 0.1 + 0.0j]), None,
                          "note line", header_lines=list(header_lines),
                          eigen_converged=True)
    return path


def write_static_outputs(dest, provenance=None, gap_file="gap.dat",
                         eigenvalue_file="eigenvalue.dat"):
    """Write ``gap_file`` and ``eigenvalue_file`` under ``dest`` with
    ``eliashberg.output._save_results`` (a power-iteration result, without
    the eigenvalue analysis); returns ``(gap path, eigenvalue path)``."""
    from hwave.solver.eliashberg.output import _save_results
    kx, ky, kz = _k_arrays()
    _save_results(str(dest), _gap(), 0.25, None, kx, ky, kz, gap_file=gap_file,
                  eigenvalue_file=eigenvalue_file, provenance=provenance,
                  eigen_converged=True)
    return (os.path.join(str(dest), gap_file),
            os.path.join(str(dest), eigenvalue_file))
