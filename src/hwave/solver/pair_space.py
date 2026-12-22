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
    return from_site_labels(labels)


def from_site_labels(labels):
    """The pair space of the orbitals carrying the site labels ``labels``
    (one per orbital): every pair ``(a, b)`` with ``labels[a] ==
    labels[b]``, in ascending flat order ``a * norb + b``."""
    labels = np.asarray(labels, dtype=np.int64)
    norb = int(labels.shape[0])
    orb = np.arange(norb, dtype=np.int64)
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


def pair_transpose_index(ps):
    """The permutation ``t`` of ``P`` under ``(a, b) -> (b, a)``:
    ``ps.pairs[t[i]] == ps.pairs[i][::-1]``. ``P`` is closed under the
    swap (both orbitals of a pair carry the same site label)."""
    norb = ps.norb
    swapped = ps.pairs[:, 1] * norb + ps.pairs[:, 0]
    pos = np.searchsorted(ps.flat, swapped)
    if np.any(pos >= ps.n) or np.any(ps.flat[np.minimum(pos, ps.n - 1)] != swapped):
        raise ValueError("the pair space is not closed under (a, b) -> (b, a)")
    return pos.astype(np.int64)


def self_energy_blocks(ps):
    """The index arrays of the self-energy contraction on ``P``::

        Sigma_{mn} = sum_{u in site(m), v in site(n)} V_{(u m),(v n)} G_{uv}

    Site ``s`` contributes only the pairs ``(u, m)`` of its own orbitals,
    so the sum splits into one matrix-vector product per site pair ``(s,
    t)``: row ``(m, n)``, column ``(u, v)``, ``|P|**2`` elements in all.
    Sites with the same number of orbitals are batched. The orbitals of a
    site need not be contiguous.

    Returns a list of ``(orb, elem)`` int64 arrays, one for each pair of
    site sizes ``(a, b)``, with ``S`` and ``T`` sites of these sizes:

    - ``orb``, ``(S, T, a*b)``: the flat index ``m * norb + n`` of the row
      ``(m, n)``; the same array indexes ``(u, v)`` of ``G``.
    - ``elem``, ``(S, T, a*b, a*b)``: the flat index ``i * |P| + j`` into
      ``V`` with ``pairs[i] = (u, m)`` and ``pairs[j] = (v, n)``."""
    norb = ps.norb
    sites = [np.flatnonzero(ps.site_labels == s) for s in np.unique(ps.site_labels)]
    if sum(len(s) ** 2 for s in sites) != ps.n:
        raise ValueError("the pair space is not the set of all same-site pairs")
    classes = []
    for size in sorted({len(s) for s in sites}):
        orb = np.array([s for s in sites if len(s) == size], dtype=np.int64)   # (S, a)
        # pos[s, m, u]: the position of the pair (u, m) in P
        flat = orb[:, None, :] * norb + orb[:, :, None]
        pos = np.searchsorted(ps.flat, flat).astype(np.int64)
        if not np.array_equal(ps.flat[np.minimum(pos, ps.n - 1)], flat):
            raise ValueError("the pair space is not the set of all same-site pairs")
        classes.append((orb, pos))
    blocks = []
    for orb_s, pos_s in classes:
        for orb_t, pos_t in classes:
            shape = (len(orb_s), len(orb_t), orb_s.shape[1] * orb_t.shape[1])
            orb = orb_s[:, None, :, None] * norb + orb_t[None, :, None, :]
            elem = (pos_s[:, None, :, None, :, None] * ps.n
                    + pos_t[None, :, None, :, None, :])          # (s, t, m, n, u, v)
            blocks.append((orb.reshape(shape), elem.reshape(shape + shape[-1:])))
    return blocks


def rebuild_full_chi(chi0_full, chi_p, U_pp, ps, sign):
    """The full RPA susceptibility from the full bubble and the solution on
    ``P``, for an interaction supported on ``P x P``.

    The channel is ``chi = [1 + chi0 H]^-1 chi0`` with ``H = sign * U``
    (``sign = -1`` for the spin channel, ``+1`` for the charge channel; the
    convention of :meth:`hwave.solver.flex.FLEX._solve_channels_general`).
    With ``H`` zero outside ``P x P``, the Dyson form ``chi = chi0 -
    chi0 H chi`` closes on the rows ``P``::

        chi_{P,:} = [1 + chi0_{PP} H_{PP}]^-1 chi0_{P,:}
        chi       = chi0 - chi0_{:,P} H_{PP} chi_{P,:}

    ``chi0_full`` is ``(nf, nvol, ...)`` whose trailing axes flatten to
    ``(norb**2, norb**2)``; ``chi_p`` is ``(nf, nvol, n, n)``, the solution
    on ``P``, and is written into the ``P x P`` block of the result (which
    the formula reproduces to round-off), so the block equals the
    restricted solve exactly. ``U_pp`` is ``(nvol, n, n)``. Returns an
    array shaped like ``chi0_full``, on its array module."""
    from hwave.solver import backend as _bk
    xp = _bk.array_module_of(chi0_full)
    shape = chi0_full.shape
    nf, nvol = shape[0], shape[1]
    n2 = ps.norb * ps.norb
    c0 = chi0_full.reshape(nf, nvol, n2, n2)
    flat = xp.asarray(ps.flat)
    H = (float(sign) * xp.asarray(U_pp))[None]                    # (1, nvol, n, n)
    c0_rows = c0[:, :, flat, :]                                    # (nf, nvol, n, N2)
    c0_pp = c0_rows[:, :, :, flat]                                 # (nf, nvol, n, n)
    lhs = xp.eye(ps.n, dtype=np.complex128) + c0_pp @ H
    rows = xp.linalg.solve(lhs, c0_rows)                           # chi_{P,:}
    del lhs, c0_pp
    chi = c0 - (c0[:, :, :, flat] @ H) @ rows
    chi[:, :, flat[:, None], flat[None, :]] = xp.asarray(chi_p)
    return chi.reshape(shape)
