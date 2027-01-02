"""The named lattices and their hopping and interaction shells."""
import math
import operator
from dataclasses import dataclass

import numpy as np

from hwave.model._model import Model, real_number
from hwave.model._tables import both_directions
from hwave.model.errors import ModelError

_ORIGIN = (0, 0, 0)


@dataclass(frozen=True)
class _Lattice:
    """``shells`` lists the first, second and third neighbours as bonds
    ``(R, i, j)`` from site ``i`` of the original cell to site ``j`` of the
    cell displaced by ``R``, each pair once."""
    vectors: tuple
    sites: tuple
    shells: tuple


def _same_site(*rvecs, sites=1):
    return tuple((r, i, i) for i in range(sites) for r in rvecs)


_SQUARE = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
_HEXAGONAL = ((1.0, 0.0, 0.0), (0.5, math.sqrt(3.0) / 2, 0.0), (0.0, 0.0, 1.0))

LATTICES = {
    "chain": _Lattice(_SQUARE, (_ORIGIN,), (
        _same_site((1, 0, 0)), _same_site((2, 0, 0)), _same_site((3, 0, 0)))),
    "square": _Lattice(_SQUARE, (_ORIGIN,), (
        _same_site((1, 0, 0), (0, 1, 0)),
        _same_site((1, 1, 0), (1, -1, 0)),
        _same_site((2, 0, 0), (0, 2, 0)))),
    "triangular": _Lattice(_HEXAGONAL, (_ORIGIN,), (
        _same_site((1, 0, 0), (0, 1, 0), (1, -1, 0)),
        _same_site((2, -1, 0), (1, 1, 0), (-1, 2, 0)),
        _same_site((2, 0, 0), (0, 2, 0), (2, -2, 0)))),
    "honeycomb": _Lattice(_HEXAGONAL, (_ORIGIN, (1 / 3, 1 / 3, 0)), (
        ((_ORIGIN, 0, 1), ((-1, 0, 0), 0, 1), ((0, -1, 0), 0, 1)),
        _same_site((1, 0, 0), (0, 1, 0), (1, -1, 0), sites=2),
        (((1, -1, 0), 0, 1), ((-1, -1, 0), 0, 1), ((-1, 1, 0), 0, 1)))),
    "cubic": _Lattice(_SQUARE, (_ORIGIN,), (
        _same_site((1, 0, 0), (0, 1, 0), (0, 0, 1)),
        _same_site((1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1)),
        _same_site((1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1)))),
}


def _amplitude(value, name, orbitals):
    """A scalar (the same amplitude within every orbital) or a matrix
    ``t[a][b]``, as an ``orbitals x orbitals`` complex array."""
    try:
        mat = np.array(value)
        if mat.dtype.kind not in "iufc":
            raise ValueError
        mat = mat.astype(complex)
    except (TypeError, ValueError):
        raise ModelError("{} must be a number or a matrix of numbers, got {!r}".format(
            name, value)) from None
    if not np.all(np.isfinite(mat)):
        raise ModelError("{} must be finite, got {!r}".format(name, value))
    if mat.ndim == 0:
        if mat.imag != 0:
            raise ModelError("{} must be real unless it is a matrix, got {!r}".format(
                name, value))
        mat = mat * np.eye(orbitals)
    if mat.shape != (orbitals, orbitals):
        raise ModelError("{} must be a number or a {n} x {n} matrix (orbitals = {n}), got "
                         "the shape {}".format(name, mat.shape, n=orbitals))
    return mat


def _local_terms(orbitals, nsite, U, Up, J, Jp):
    """The on-site interactions; a pair of orbitals is listed in both
    orders, which the files of UHFk and RPA sum with a factor 1/2."""
    tables = {k: {} for k in ("CoulombIntra", "CoulombInter", "Hund", "Exchange", "PairHop")}
    for i in range(nsite):
        for a in range(orbitals):
            p = i * orbitals + a
            tables["CoulombIntra"][(_ORIGIN, p, p)] = U
            for b in range(orbitals):
                if a != b:
                    key = (_ORIGIN, p, i * orbitals + b)
                    tables["CoulombInter"][key] = Up
                    tables["Hund"][key] = J
                    tables["Exchange"][key] = J
                    tables["PairHop"][key] = Jp
    return tables


def lattice(name, *, size, n, T=0.0, t=1.0, tp=0.0, tpp=0.0, orbitals=1, levels=None,
            U=0.0, Up=None, J=0.0, Jp=None, V=0.0, Vp=0.0, Vpp=0.0, h=0.0):
    """A :class:`hwave.model.Model` on a named lattice.

    The Hamiltonian is, with ``<ij>`` the bonds of a shell, each counted
    once, and ``n_i`` the number of electrons on site ``i``::

        H = - sum_shell t sum_<ij>,ab,s (c+_ias c_jbs + h.c.) + sum_ia levels[a] n_ia
            + U  sum_ia n_ia,up n_ia,dn
            + Up sum_i,a<b n_ia n_ib
            - J  sum_i,a<b,s n_ias n_ibs
            + J  sum_i,a<b (c+_ia,up c_ib,up c+_ib,dn c_ia,dn + h.c.)
            + Jp sum_i,a<b (c+_ia,up c_ib,up c+_ia,dn c_ib,dn + h.c.)
            + sum_shell V sum_<ij> n_i n_j

    Parameters
    ----------
    name : str
        ``"chain"``, ``"square"``, ``"triangular"``, ``"honeycomb"`` (two
        sites per cell) or ``"cubic"``. The chain runs along the first axis;
        the nearest neighbours of the honeycomb lattice are ``1/sqrt(3)``
        lattice constants apart.
    size : one to three integers
        Cells along each lattice vector, missing axes are 1. The chain also
        takes a single integer. A lattice too small for the bonds in use
        (3 cells for a bond to the next cell, 5 for one two cells away) is
        refused with :class:`hwave.model.WrapError`.
    n : float
        Electrons per **site**, both spins and all orbitals of the site
        together, 0 to ``2 * orbitals``; half filling is ``n = orbitals``.
        This is not H-wave's ``filling``.
    T : float
        Temperature.
    t, tp, tpp : float or matrix
        Hopping amplitude to the first, second and third neighbours. A
        positive value lowers the energy at k = 0. A number applies within
        every orbital, without hopping between different orbitals. A matrix
        ``t[a][b]`` gives ``-t[a][b] c+_ia c_jb`` for the bonds listed below
        and the hermitian conjugate for their reverse; it is the same for
        all bonds of the shell. Hopping that depends on the direction of the
        bond needs :func:`hwave.model.from_tables`.
    orbitals : int
        Orbitals per **site**.
    levels : sequence of float, optional
        On-site energies, one per orbital of a site.
    U, Up, J, Jp : float
        On-site repulsion within an orbital, between orbitals (default
        ``U - 2 J``), Hund's coupling, and pair hopping (default ``J``).
        With the defaults and equal orbitals the interaction is invariant
        under a rotation of the orbitals. ``Up``, ``J`` and ``Jp`` need
        ``orbitals > 1``.
    V, Vp, Vpp : float
        Repulsion per bond between the total charges of first, second and
        third neighbours.
    h : float
        Zeeman field; not available yet, only 0 is accepted.

    Bonds ``R`` (all from A to B for the honeycomb ``t`` and ``tpp``):

    ==========  =======================  ==========================  ======================
    lattice     first                    second                      third
    ==========  =======================  ==========================  ======================
    chain       (1)                      (2)                         (3)
    square      (1,0) (0,1)              (1,1) (1,-1)                (2,0) (0,2)
    triangular  (1,0) (0,1) (1,-1)       (2,-1) (1,1) (-1,2)         (2,0) (0,2) (2,-2)
    honeycomb   (0,0) (-1,0) (0,-1)      (1,0) (0,1) (1,-1)          (1,-1) (-1,-1) (-1,1)
    cubic       the three axes           (1,+-1,0) (1,0,+-1)         (1,+-1,+-1)
                                         (0,1,+-1)
    ==========  =======================  ==========================  ======================
    """
    if name not in LATTICES:
        raise ModelError("unknown lattice {!r}".format(name),
                         hint="the lattices are " + ", ".join(LATTICES))
    lat = LATTICES[name]
    if not hasattr(size, "__iter__"):
        if name != "chain":
            raise ModelError(
                "size of the {} lattice must list the cells along each axis, got {!r}".format(
                    name, size), hint="for example size = (8, 8)")
        size = (size,)
    try:
        orbitals = operator.index(orbitals)
    except TypeError:
        orbitals = 0
    if orbitals < 1:
        raise ModelError("orbitals must be a positive integer")

    U, J = real_number(U, "U"), real_number(J, "J")
    if orbitals == 1:
        for key, value, default in (("Up", Up, None), ("J", J, 0.0), ("Jp", Jp, None)):
            if value != default:
                raise ModelError("{} acts between two orbitals of a site, but orbitals = "
                                 "1".format(key))
    Up = U - 2 * J if Up is None else real_number(Up, "Up")
    Jp = J if Jp is None else real_number(Jp, "Jp")

    nsite = len(lat.sites)
    hopping = {}
    if levels is not None:
        try:
            energies = [real_number(e, "levels") for e in levels]
        except TypeError:
            energies = []
        if len(energies) != orbitals:
            raise ModelError("levels must give one energy for each of the {} orbitals of a "
                             "site, got {!r}".format(orbitals, levels))
        for i in range(nsite):
            for a, e in enumerate(energies):
                hopping[(_ORIGIN, i * orbitals + a, i * orbitals + a)] = e
    tables = _local_terms(orbitals, nsite, U, Up, J, Jp)

    for shell, (tname, tval), (vname, vval) in zip(
            lat.shells, (("t", t), ("tp", tp), ("tpp", tpp)),
            (("V", V), ("Vp", Vp), ("Vpp", Vpp))):
        amp = _amplitude(tval, tname, orbitals)
        vval = real_number(vval, vname)
        hop, rep = {}, {}
        for rvec, i, j in shell:
            for a in range(orbitals):
                for b in range(orbitals):
                    key = (rvec, i * orbitals + a, j * orbitals + b)
                    hop[key] = -complex(amp[a, b])
                    rep[key] = vval
        hopping.update(both_directions(hop))
        tables["CoulombInter"].update(both_directions(rep))

    return Model(vectors=lat.vectors,
                 positions=[s for s in lat.sites for _ in range(orbitals)],
                 site_of=[i for i in range(nsite) for _ in range(orbitals)],
                 size=size, n=n, T=T, hopping=hopping, interactions=tables, h=h)
