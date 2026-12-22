"""An independent oracle of the static RPA bare bubble of a one-orbital
model on an L x L square mesh, written from the textbook definition and
sharing no code with H-wave:

    chi0(q) = -(T / L^2) sum_k sum_j G(k + q, i omega_j) G(k, i omega_j),
    G(k, i omega) = 1 / (i omega + mu - eps(k)),

with the ``nmat`` fermionic frequencies ``omega_j = (2j + 1 - nmat) pi T``
(the truncated Matsubara sum H-wave uses, without a tail correction). The
static bubble of a single spin is positive.
"""
import math

import numpy as np

__all__ = ["truncated_bubble", "SAMPLE_RPA_EPS"]


def SAMPLE_RPA_EPS(kx, ky):
    """The band of sample/RPA/input/transfer.dat: t = 1 on (+-1, 0) and
    (0, +-1), t = 0.5 on (1, 1) and (-1, -1)."""
    return 2.0 * (np.cos(kx) + np.cos(ky)) + np.cos(kx + ky)


def truncated_bubble(eps, L, T, nmat, mu, q):
    """The static bubble ``chi0(q)`` (complex) of the band ``eps(kx, ky)`` on
    the L x L mesh ``k = 2 pi n / L`` at temperature ``T`` with ``nmat``
    fermionic frequencies and chemical potential ``mu``; ``q = (qx, qy)``
    in radians."""
    k = 2.0 * math.pi * np.arange(L) / L
    kx, ky = np.meshgrid(k, k, indexing="ij")
    e_k = eps(kx, ky)
    e_kq = eps(kx + q[0], ky + q[1])
    omega = (2.0 * np.arange(nmat) + 1.0 - nmat) * math.pi * T
    iw = 1j * omega[:, None, None]
    g_k = 1.0 / (iw + mu - e_k[None])
    g_kq = 1.0 / (iw + mu - e_kq[None])
    return complex(-(T / L ** 2) * np.sum(g_kq * g_k))
