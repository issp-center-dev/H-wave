"""The same-site pair space of the general-scheme FLEX (#394).

The general scheme works on the ``norb**2`` orbital pairs ``(a, b)`` of
the density channel. Interaction rows that act within one site only
couple pairs of orbitals that sit on the same site (and, under
sublattice folding, in the same fold copy); the pair space ``P`` is the
set of such pairs. Declared density interactions between sites live on
the diagonal pairs ``(a, a)``, which are in ``P`` as well.

This module only defines ``P`` and the gather/scatter helpers; it does
not change any solver path by itself.
"""
from dataclasses import dataclass

import numpy as np

#: accepted values of ``[mode.param] flex_pair_space``
MODES = ("auto", "full")


@dataclass(frozen=True, eq=False)
class PairSpace:
    """A set of orbital pairs of a ``norb``-orbital model.

    ``pairs`` is ``(|P|, 2)`` int64 rows ``(a, b)`` in ascending flat
    order ``a * norb + b``; ``flat`` holds those flat indices;
    ``site_labels`` is one int64 label per (folded) orbital, unique across
    fold copies."""
    norb: int
    pairs: np.ndarray
    flat: np.ndarray
    site_labels: np.ndarray

    @property
    def n(self):
        return int(self.flat.shape[0])

    @property
    def is_full(self):
        return self.n == self.norb * self.norb


def build_pair_space(ham_info, lattice, norb):
    """The pair space of a (possibly folded) ``norb``-orbital model.

    The site labels are those the locality split uses: the
    ``orbital_site`` declaration of ``ham_info`` (one site when absent),
    crossed with the fold copy of each orbital. A folded orbital index is
    ``ri * norb_orig + a`` with ``a`` the pre-fold orbital and ``ri`` the
    fold copy."""
    norb = int(norb)
    norb_orig = int(getattr(ham_info, "norb_orig", norb) or norb)
    if norb_orig <= 0 or norb % norb_orig != 0:
        norb_orig = norb
    site = getattr(ham_info, "orbital_site", None)
    if site is None:
        base = np.zeros(norb_orig, dtype=np.int64)
    else:
        base = np.asarray(site, dtype=np.int64)
        if base.shape != (norb_orig,):
            raise ValueError("orbital_site has {} labels for {} orbitals".format(
                base.size, norb_orig))
    n_sites = int(base.max()) + 1
    orb = np.arange(norb, dtype=np.int64)
    labels = (orb // norb_orig) * n_sites + base[orb % norb_orig]
    a, b = np.meshgrid(orb, orb, indexing="ij")
    keep = labels[a] == labels[b]
    pairs = np.stack([a[keep], b[keep]], axis=1).astype(np.int64)
    flat = (pairs[:, 0] * norb + pairs[:, 1]).astype(np.int64)
    return PairSpace(norb=norb, pairs=pairs, flat=flat, site_labels=labels)


def _norm_axes(axes, ndim):
    return tuple(sorted(int(x) % ndim for x in axes))


def support_within(mat, ps, axes=(-2, -1)):
    """True iff every nonzero entry of ``mat`` lies in ``P x P`` along the
    two pair axes ``axes`` (each of length ``norb**2``)."""
    mat = np.asarray(mat)
    ax = _norm_axes(axes, mat.ndim)
    m = np.moveaxis(mat, ax, (mat.ndim - 2, mat.ndim - 1))
    n2 = ps.norb * ps.norb
    if m.shape[-2:] != (n2, n2):
        raise ValueError("pair axes have shape {}, expected {}".format(
            m.shape[-2:], (n2, n2)))
    inside = np.zeros(n2, dtype=bool)
    inside[ps.flat] = True
    outside = ~inside
    return not (np.any(m[..., outside, :] != 0) or np.any(m[..., :, outside] != 0))


def restrict(arr, ps, axes=(-2, -1)):
    """Gather the ``P x P`` block: each of ``axes`` shrinks to ``|P|``."""
    arr = np.asarray(arr)
    for ax in _norm_axes(axes, arr.ndim):
        arr = np.take(arr, ps.flat, axis=ax)
    return arr


def embed(arr_p, ps, axes=(-2, -1), xp=np):
    """Scatter a restricted array back into zeros of size ``norb**2`` along
    ``axes``. Intended for readers (output, comparisons)."""
    ax = _norm_axes(axes, arr_p.ndim)
    # scatter one axis at a time (a P x P block is an outer product of index sets)
    cur = arr_p
    for a in ax:
        shp = list(cur.shape)
        shp[a] = ps.norb * ps.norb
        nxt = xp.zeros(tuple(shp), dtype=arr_p.dtype)
        sl = [slice(None)] * cur.ndim
        sl[a] = xp.asarray(ps.flat) if xp is not np else ps.flat
        nxt[tuple(sl)] = cur
        cur = nxt
    return cur


def resolve_mode(raw):
    """``"auto"`` or ``"full"`` from the ``flex_pair_space`` value."""
    if isinstance(raw, str) and raw.strip().lower() in MODES:
        return raw.strip().lower()
    raise ValueError("[mode.param] flex_pair_space must be \"auto\" or \"full\", "
                     "got {!r}".format(raw))
