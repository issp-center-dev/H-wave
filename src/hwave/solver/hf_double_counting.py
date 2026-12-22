"""Double-counting reference for the Hartree-Fock FLEX.

The reference state is the T = 0 equal-time density matrix ``rho0`` of the
bare band ``H0(k)`` on the run's k mesh, and the correction is the
Hartree-Fock self-energy ``Sigma_HF[rho0]`` evaluated with the run's own
Hartree-Fock kernel. This module only builds and (de)serialises that
reference; it does not apply it.
"""

import hashlib
from dataclasses import dataclass
from typing import Callable, Optional

import numpy as np

from . import hartree_fock as _hf

SCHEMES = ("none", "fll_noninteracting")

_WHO = "flex_hf_double_counting"


@dataclass(frozen=True)
class ZeroTDensity:
    """``density``: the T = 0 :class:`hartree_fock.DensityResult`; ``mu0``:
    the chemical potential that reproduces it (midpoint of the gap, or the
    shell energy when the Fermi level sits on a degenerate shell)."""
    density: _hf.DensityResult
    mu0: float


def _occupations(e, n_target, mu):
    """Occupations (same shape as ``e``) and ``mu0``. Levels within
    ``deg_tol`` of the Fermi level are one shell that shares the remaining
    electrons equally, so the result does not depend on eigensolver order."""
    e = np.asarray(e, dtype=np.float64)
    total = e.size
    deg_tol = 1e-10 * max(1.0, float(np.max(np.abs(e))))
    if mu is not None:
        mu = float(mu)
        occ = np.where(e < mu - deg_tol, 1.0, 0.0)
        occ = np.where(np.abs(e - mu) <= deg_tol, 0.5, occ)
        return occ, mu
    n = float(n_target)
    # a gapped integer filling must give exact 0/1 even with roundoff in n
    nr = round(n)
    if abs(n - nr) <= 1e-10 * max(1.0, float(total)):
        n = float(nr)
    flat = np.sort(e.ravel(), kind="stable")
    if n <= 0.0:
        return np.zeros_like(e), float(flat[0]) - 1.0
    if n >= total:
        return np.ones_like(e), float(flat[-1]) + 1.0
    # last level that receives any weight
    j = int(np.floor(n)) if n != np.floor(n) else int(n) - 1
    e_f = float(flat[j])
    shell = np.abs(e - e_f) <= deg_tol
    below = (e < e_f) & ~shell
    nb = int(np.count_nonzero(below))
    ns = int(np.count_nonzero(shell))
    rem = n - nb
    occ = np.where(below, 1.0, 0.0)
    occ = np.where(shell, rem / ns, occ)
    if rem >= ns:                       # shell full: Fermi level in the gap above
        top = float(np.max(e[shell]))
        above = e[e > top + deg_tol]
        mu0 = 0.5 * (top + float(above.min())) if above.size else top + 1.0
    else:
        mu0 = float(np.mean(e[shell]))
    return occ, mu0


def zero_t_density(H0_k, shape, *, n_target=None, mu=None):
    """T = 0 density of ``H0_k (nvol, n, n)`` as a :class:`ZeroTDensity`.

    Exactly one of ``n_target`` (number of occupied states summed over all k
    and orbitals, i.e. ``DensityResult.n_per_spin``) or ``mu`` is given. An
    ``n_target`` within roundoff of an integer is snapped to it, so a gapped
    filling gives exactly 0/1 occupations.
    """
    if (n_target is None) == (mu is None):
        raise ValueError("{}: give exactly one of n_target and mu".format(_WHO))
    H0 = np.asarray(H0_k)
    if H0.ndim != 3 or H0.shape[1] != H0.shape[2]:
        raise ValueError("{}: H0_k must be (nvol, n, n), got {}".format(_WHO, H0.shape))
    nvol, n = H0.shape[0], H0.shape[1]
    if int(np.prod([int(x) for x in shape])) != nvol:
        raise ValueError("{}: prod(shape) != nvol".format(_WHO))
    if not np.all(np.isfinite(H0)):
        raise ValueError("{}: H0_k contains non-finite values".format(_WHO))
    if mu is not None and not np.isfinite(mu):
        raise ValueError("{}: mu must be finite".format(_WHO))
    if n_target is not None:
        if not np.isfinite(n_target) or not 0.0 <= n_target <= nvol * n:
            raise ValueError(
                "{}: n_target={!r} is outside [0, {}] (states summed over k and orbitals)"
                .format(_WHO, n_target, nvol * n))
    e, U = _hf.heff_eigenpairs(H0, np.zeros_like(H0))
    occ, mu0 = _occupations(e, n_target, mu)
    D_k = np.einsum('kaj,kj,kbj->kab', U, occ, U.conj())
    dens = _hf._density_result(D_k, shape, None, _WHO)
    return ZeroTDensity(density=dens, mu0=float(mu0))


@dataclass(frozen=True)
class DoubleCounting:
    scheme: str
    sigma: np.ndarray        # (1, 1, nvol, n, n) complex128
    mu0: float
    n0: float

    def digest(self) -> str:
        s = np.ascontiguousarray(self.sigma, dtype=np.complex128)
        h = hashlib.sha256()
        h.update(self.scheme.encode())
        h.update(s.tobytes())
        h.update(repr(tuple(s.shape)).encode())
        return h.hexdigest()


def build(scheme, H0_k, shape, hf_map: Callable, *, n_target=None, mu=None) -> Optional[DoubleCounting]:
    """The double-counting record for ``scheme``; ``None`` for ``"none"``.
    ``hf_map`` maps the real-space density ``(nvol, n, n)`` to ``Sigma_HF(k)``
    ``(nvol, n, n)``."""
    if scheme not in SCHEMES:
        raise ValueError("{}: unknown scheme {!r}; accepted: {}"
                         .format(_WHO, scheme, ", ".join(SCHEMES)))
    if scheme == "none":
        return None
    zt = zero_t_density(H0_k, shape, n_target=n_target, mu=mu)
    sig = np.asarray(hf_map(zt.density.rho_r), dtype=np.complex128)
    nvol, n = np.asarray(H0_k).shape[0], np.asarray(H0_k).shape[1]
    sigma = np.array(sig.reshape(1, 1, nvol, n, n), dtype=np.complex128, order="C")
    return DoubleCounting(scheme=scheme, sigma=sigma, mu0=zt.mu0,
                          n0=float(zt.density.n_per_spin))


#: the members of a self-energy archive that hold the record
RECORD_MEMBERS = ("hf_double_counting", "sigma_hf_dc", "hf_dc_mu0", "hf_dc_n0")


def record_members(record) -> dict:
    """The archive members of ``record``; empty for ``None``."""
    if record is None:
        return {}
    return dict(hf_double_counting=record.scheme, sigma_hf_dc=record.sigma,
                hf_dc_mu0=np.float64(record.mu0), hf_dc_n0=np.float64(record.n0))


def refuse_record_without_static(data, path):
    """The record says from which reference ``sigma_static`` is measured: an
    archive holding any of its members without ``sigma_static`` is refused."""
    for name in RECORD_MEMBERS:
        if name in data:
            raise ValueError(
                "{}: the double-counting record (member {}) is present without the "
                "sigma_static it belongs to".format(path, name))


def read_record(data, path, expected_shape) -> Optional[DoubleCounting]:
    """The record from an npz mapping, or ``None`` when absent (no member,
    or the scheme ``"none"`` alone). A missing or malformed member (wrong
    type, shape, non-finite, unreadable) raises ``ValueError`` naming
    ``path`` and the member."""
    def bad(name, why):
        return ValueError("{}: the double-counting record (member {}) is malformed: {}"
                          .format(path, name, why))

    def member(name):
        try:
            return np.asarray(data[name])
        except Exception as exc:        # lazy npz lookup can fail (e.g. pickled objects)
            raise bad(name, "cannot be read ({})".format(exc))

    others = [name for name in RECORD_MEMBERS[1:] if name in data]
    if "hf_double_counting" not in data:
        if others:
            raise bad("hf_double_counting", "missing although {} is present".format(others[0]))
        return None
    raw = member("hf_double_counting")
    if raw.dtype.kind not in "US" or raw.ndim != 0:
        raise bad("hf_double_counting", "not a scalar string")
    scheme = raw[()]
    if raw.dtype.kind == "S":
        try:
            scheme = scheme.decode("ascii")
        except UnicodeDecodeError:
            raise bad("hf_double_counting", "the byte string {!r} is not ASCII"
                      .format(bytes(scheme)))
    scheme = str(scheme).strip().lower()
    if scheme not in SCHEMES:
        raise bad("hf_double_counting", "unknown scheme {!r}; accepted: {}"
                  .format(scheme, ", ".join(SCHEMES)))
    if scheme == "none":
        if others:
            raise bad("hf_double_counting", "scheme 'none' together with {}"
                      .format(", ".join(others)))
        return None
    for name in RECORD_MEMBERS[1:]:
        if name not in others:
            raise bad(name, "missing although the scheme {!r} is recorded".format(scheme))
    sigma = member("sigma_hf_dc")
    if sigma.dtype.kind not in "iufc":
        raise bad("sigma_hf_dc", "dtype {} is not numeric".format(sigma.dtype))
    if tuple(sigma.shape) != tuple(expected_shape):
        raise bad("sigma_hf_dc", "shape {} != expected {}".format(sigma.shape, tuple(expected_shape)))
    # checked after the conversion: extended precision can overflow in it
    with np.errstate(over="ignore"):
        sigma = np.array(sigma, dtype=np.complex128)
    if not np.all(np.isfinite(sigma)):
        raise bad("sigma_hf_dc", "non-finite values")

    def scal(name):
        a = member(name)
        if a.dtype.kind not in "iuf" or a.ndim != 0:
            raise bad(name, "not a real scalar")
        with np.errstate(over="ignore"):
            value = float(a)
        if not np.isfinite(value):
            raise bad(name, "non-finite value")
        return value

    return DoubleCounting(scheme=scheme, sigma=sigma,
                          mu0=scal("hf_dc_mu0"), n0=scal("hf_dc_n0"))
