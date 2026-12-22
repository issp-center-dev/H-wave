"""Lattice point groups for the gap of a one-orbital hwave_sc run.

:func:`decompose` gives the weights of an in-memory gap in the irreducible
representations of a point group; :func:`gap_symmetry` reads the gap, the
lattice vectors and the k mesh of a hwave_sc run and decomposes it.

The supported groups, :data:`POINT_GROUPS`, are C4v (square lattices) and
C6v (triangular lattices), acting in the plane of the lattice vectors a1
and a2. :func:`lattice_point_groups` lists the groups that a run's lattice
and k mesh are compatible with; it is a suggestion only, since the
Hamiltonian itself is not checked.

**Frame.** The group elements are written in a right-handed orthonormal
frame anchored to a1: ``e1 = a1 / |a1|``, ``n = (a1 x a2) / |a1 x a2|``,
``e2 = n x e1``. The frame matrix ``F`` has the rows ``e1, e2, n``
(``det F = +1``), so a Cartesian vector ``v`` has frame coordinates
``F v``, and an element ``R`` given in frame coordinates acts on Cartesian
vectors as ``R_cart = F^T R F``. Rotations are counter-clockwise about
``n`` (from e1 toward e2); a mirror at angle ``phi`` contains ``n`` and
the in-plane direction at ``phi`` from e1 toward e2. Swapping a1 and a2
flips ``n``, and the frame follows: an element keeps its action on a1 and
a2, so labels such as B1 and B2 never swap. The labels are relative to
this frame.

**Actions.** With ``A`` the matrix whose columns are a1, a2, a3, the
direct-lattice action of ``g`` is ``D_g = A^-1 R_cart A``, which must be an
integer matrix within ``lattice_tol`` (dimensionless) with determinant
+-1. On a one-layer mesh (``Nz = 1``) only its in-plane 2 x 2 block is
checked and used (the third row and column are set to those of the
identity): a tilted a3 then does not matter, since the k mesh has no
component along b3. The action on fractional k coordinates is
``M_g = (D_g^-1)^T`` (an exact integer inverse), and the k mesh is
invariant when ``M_g[a, b] N_a / N_b`` is an integer for every a, b.
"""
from __future__ import annotations

import dataclasses
import math
from collections.abc import Mapping
from pathlib import Path
from types import MappingProxyType
from typing import Optional

import numpy as np

from hwave.results import pairing as _pairing
from hwave.results._frozen import _freeze, _read_only
from hwave.results._lattice import sc_lattice
from hwave.results.errors import UnsupportedLayoutError
from hwave.results.run import as_run

__all__ = ["POINT_GROUPS", "GapSymmetry", "decompose", "gap_symmetry",
           "lattice_point_groups"]

#: the point groups this module supports
POINT_GROUPS = ("C4v", "C6v")


# ------------------------------------------------------- typed failures


class _Failure(ValueError):
    """A refusal of the decomposition; ``element`` names the group element
    concerned, or is None."""

    def __init__(self, message, element=None):
        super().__init__(message)
        self.element = element


class _InvalidLattice(_Failure):
    """The lattice vectors are not finite, not a 3 x 3 real array, singular,
    or a1 and a2 are collinear."""


class _LatticeNotSymmetric(_Failure):
    """An element maps a lattice vector off the lattice (or its rounded
    action has a determinant other than +-1)."""


class _MeshNotInvariant(_Failure):
    """An element does not map the k mesh onto itself."""


class _InvalidGap(_Failure):
    """The gap array breaks the array contract."""


class _ZeroGap(_InvalidGap):
    """The gap is zero everywhere."""


# ------------------------------------------------------------ the groups


@dataclasses.dataclass(frozen=True)
class _Group:
    """A point group: its classes (in table order), its elements
    ``(class, label, R)`` with ``R`` the 3 x 3 matrix in frame coordinates
    (read-only), its irreducible representations with their characters per
    class, dimensions and labels, and ``odd``, the irreps with
    ``chi(C2) = -d`` (odd under the in-plane C2, which is k -> -k on a
    one-layer mesh only)."""
    name: str
    classes: tuple
    elements: tuple
    irreps: tuple
    characters: Mapping
    dims: Mapping
    labels: Mapping
    odd: frozenset


#: cos and sin of multiples of 30 degrees, exact where the value is
_HALF_ROOT3 = math.sqrt(3.0) / 2.0
_COS_SIN_30 = ((1.0, 0.0), (_HALF_ROOT3, 0.5), (0.5, _HALF_ROOT3), (0.0, 1.0),
               (-0.5, _HALF_ROOT3), (-_HALF_ROOT3, 0.5), (-1.0, 0.0),
               (-_HALF_ROOT3, -0.5), (-0.5, -_HALF_ROOT3), (0.0, -1.0),
               (0.5, -_HALF_ROOT3), (_HALF_ROOT3, -0.5))


def _cos_sin(degrees):
    if degrees % 30:
        raise ValueError("angle {} is not a multiple of 30 degrees".format(degrees))
    return _COS_SIN_30[(degrees // 30) % 12]


def _rotation(degrees):
    c, s = _cos_sin(degrees)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])


def _mirror(degrees):
    c, s = _cos_sin(2 * degrees)
    return np.array([[c, s, 0.0], [s, -c, 0.0], [0.0, 0.0, 1.0]])


def _build(name, classes, elements, table, labels):
    frozen = []
    for cls, label, R in elements:
        R = np.array(R, dtype=float)
        R.flags.writeable = False
        frozen.append((cls, label, R))
    irreps = tuple(irrep for irrep, _ in table)
    characters = {irrep: tuple(chars) for irrep, chars in table}
    dims = {irrep: chars[0] for irrep, chars in characters.items()}
    c2 = classes.index("C2")
    odd = frozenset(g for g in irreps if characters[g][c2] == -dims[g])
    return _Group(name=name, classes=tuple(classes), elements=tuple(frozen),
                  irreps=irreps, characters=MappingProxyType(characters),
                  dims=MappingProxyType(dims), labels=MappingProxyType(dict(labels)),
                  odd=odd)


def _c4v():
    elements = [("E", "E", _rotation(0)),
                ("2C4", "C4(90°)", _rotation(90)), ("2C4", "C4(270°)", _rotation(270)),
                ("C2", "C2(180°)", _rotation(180)),
                ("2σv", "σv(0°)", _mirror(0)), ("2σv", "σv(90°)", _mirror(90)),
                ("2σd", "σd(45°)", _mirror(45)), ("2σd", "σd(135°)", _mirror(135))]
    table = [("A1", (1, 1, 1, 1, 1)), ("A2", (1, 1, 1, -1, -1)),
             ("B1", (1, -1, 1, 1, -1)), ("B2", (1, -1, 1, -1, 1)),
             ("E", (2, 0, -2, 0, 0))]
    labels = {"A1": "s", "A2": "g", "B1": "d_{x²−y²}", "B2": "d_{xy}", "E": "p"}
    return _build("C4v", ("E", "2C4", "C2", "2σv", "2σd"), elements, table, labels)


def _c6v():
    elements = [("E", "E", _rotation(0)),
                ("2C6", "C6(60°)", _rotation(60)), ("2C6", "C6(300°)", _rotation(300)),
                ("2C3", "C3(120°)", _rotation(120)),
                ("2C3", "C3(240°)", _rotation(240)),
                ("C2", "C2(180°)", _rotation(180)),
                ("3σv", "σv(0°)", _mirror(0)), ("3σv", "σv(60°)", _mirror(60)),
                ("3σv", "σv(120°)", _mirror(120)),
                ("3σd", "σd(30°)", _mirror(30)), ("3σd", "σd(90°)", _mirror(90)),
                ("3σd", "σd(150°)", _mirror(150))]
    table = [("A1", (1, 1, 1, 1, 1, 1)), ("A2", (1, 1, 1, 1, -1, -1)),
             ("B1", (1, -1, 1, -1, 1, -1)), ("B2", (1, -1, 1, -1, -1, 1)),
             ("E1", (2, 1, -1, -2, 0, 0)), ("E2", (2, -1, -1, 2, 0, 0))]
    labels = {"A1": "s", "A2": "i", "B1": "f", "B2": "f′", "E1": "p", "E2": "d"}
    return _build("C6v", ("E", "2C6", "2C3", "C2", "3σv", "3σd"), elements, table,
                  labels)


_GROUPS = {"C4v": _c4v(), "C6v": _c6v()}


def _group(name):
    """The :class:`_Group` named ``name`` (exact case)."""
    if not isinstance(name, str) or name not in _GROUPS:
        raise ValueError("point_group must be one of {}, got {!r}".format(
            ", ".join(POINT_GROUPS), name))
    return _GROUPS[name]


# ------------------------------------------------- lattice, frame, actions


#: the default ``lattice_tol`` of the public functions
_DEFAULT_LATTICE_TOL = 1e-6
#: the largest accepted ``lattice_tol``: a larger tolerance would accept
#: lattices that visibly lack the symmetry (a 5 % rectangle as C4v)
_MAX_LATTICE_TOL = 1e-3


def _check_tol(lattice_tol):
    if (not isinstance(lattice_tol, (int, float, np.integer, np.floating))
            or isinstance(lattice_tol, (bool, np.bool_))
            or not math.isfinite(lattice_tol) or lattice_tol < 0):
        raise ValueError("lattice_tol must be a finite real number >= 0, got {!r}"
                         .format(lattice_tol))
    if lattice_tol > _MAX_LATTICE_TOL:
        raise ValueError("lattice_tol must be at most {:g}, got {!r}: a larger "
                         "tolerance accepts lattices without the symmetry".format(
                             _MAX_LATTICE_TOL, lattice_tol))
    return float(lattice_tol)


def _unit(vector):
    """``vector / |vector|`` computed without under- or overflow (the vector
    is first divided by its largest component), or None for a zero
    vector."""
    vector = np.asarray(vector, dtype=np.float64)
    largest = float(np.max(np.abs(vector)))
    if largest == 0.0:
        return None
    scaled = vector / largest
    return scaled / np.linalg.norm(scaled)


def _check_mesh(mesh_shape):
    try:
        values = tuple(mesh_shape)
    except TypeError:
        values = None
    if (values is None or len(values) != 3 or not all(
            isinstance(v, (int, np.integer)) and not isinstance(v, (bool, np.bool_))
            and v > 0 for v in values)):
        raise ValueError("mesh_shape must be three positive integers, got {!r}"
                         .format(mesh_shape))
    return tuple(int(v) for v in values)


def _validate_lattice(lattice_vectors, lattice_tol):
    """``(lattice, tol)``: the lattice vectors (rows a1, a2, a3) as a float64
    (3, 3) array, and ``lattice_tol`` as a float. A lattice that is not a
    finite real (3, 3) array, is singular, or has a1 and a2 collinear raises
    :class:`_InvalidLattice`; a ``lattice_tol`` that is not a finite real
    number in [0, 1e-3] (a bool included) raises ValueError. The
    collinearity and singularity tests use the unit vectors, so they do not
    depend on the magnitude of the lattice vectors."""
    tol = _check_tol(lattice_tol)
    try:
        raw = np.asarray(lattice_vectors)
    except (TypeError, ValueError) as exc:
        raise _InvalidLattice("lattice_vectors is not a 3 x 3 array of real "
                              "numbers: {}".format(exc)) from None
    if raw.dtype.kind not in "iuf":
        raise _InvalidLattice("lattice_vectors must hold real numbers, got dtype {}"
                              .format(raw.dtype))
    lattice = np.array(raw, dtype=np.float64)
    if lattice.shape != (3, 3):
        raise _InvalidLattice("lattice_vectors must have shape (3, 3), got {}"
                              .format(lattice.shape))
    if not np.all(np.isfinite(lattice)):
        raise _InvalidLattice("lattice_vectors must be finite, got {}"
                              .format(lattice.tolist()))
    # scale-free tests on the unit vectors: the magnitude of the lattice
    # (1e-200 or 1e+200 alike) does not matter
    units = [_unit(a) for a in lattice]
    for name, u in zip(("a1", "a2", "a3"), units):
        if u is None:
            raise _InvalidLattice("the lattice vectors are singular ({} is zero)"
                                  .format(name))
    u1, u2, u3 = units
    cross = float(np.linalg.norm(np.cross(u1, u2)))
    if not cross > 1e-12:
        raise _InvalidLattice("a1 and a2 are collinear (|a1 x a2| / (|a1| |a2|) "
                              "= {:.3g})".format(cross))
    det = float(np.linalg.det(np.array(units)))
    if not abs(det) > 1e-12:
        raise _InvalidLattice("the lattice vectors are singular (|det| / (|a1| |a2| "
                              "|a3|) = {:.3g})".format(abs(det)))
    return lattice, tol


def _frame(lattice_vectors):
    """The frame matrix ``F`` (rows ``e1 = a1/|a1|``, ``e2 = n x e1``,
    ``n = (a1 x a2)/|a1 x a2|``; right-handed, ``det F = +1``) of the
    lattice whose rows are a1, a2, a3. An element ``R`` in frame
    coordinates is ``F^T R F`` in Cartesian coordinates."""
    lattice = np.asarray(lattice_vectors, dtype=float)
    e1 = _unit(lattice[0])
    n = _unit(np.cross(e1, _unit(lattice[1])))
    e2 = np.cross(n, e1)
    return np.array([e1, e2, n])


def _det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def _inverse_transpose(m, det):
    """``(m^-1)^T`` of an integer 3 x 3 matrix with ``det = +-1``: the
    cofactor matrix times ``det`` (exact, Python integers)."""
    cof = [[0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            r = [x for x in range(3) if x != i]
            c = [y for y in range(3) if y != j]
            minor = m[r[0]][c[0]] * m[r[1]][c[1]] - m[r[0]][c[1]] * m[r[1]][c[0]]
            cof[i][j] = (-1) ** (i + j) * minor * det
    return cof


def _actions(lattice_vectors, group, mesh_shape, lattice_tol):
    """``(actions, deviation, action_basis)`` of ``group`` on the lattice
    whose rows are a1, a2, a3 and on the k mesh ``mesh_shape``: the int64
    direct-lattice action ``D_g`` of each element (in the order of
    ``group.elements``), the largest deviation ``max |D_g - round(D_g)|``
    over the checked entries, and ``"a1,a2"`` (``Nz = 1``: the in-plane
    2 x 2 block) or ``"a1,a2,a3"``. Raises :class:`_InvalidLattice`,
    :class:`_LatticeNotSymmetric` or :class:`_MeshNotInvariant` (naming the
    element), or ValueError for a bad ``mesh_shape`` or ``lattice_tol``."""
    lattice, tol = _validate_lattice(lattice_vectors, lattice_tol)
    return _checked_actions(lattice, group, _check_mesh(mesh_shape), tol)


def _checked_actions(lattice, group, mesh, tol):
    """:func:`_actions` on a lattice, mesh and tolerance already validated
    (by :func:`_validate_lattice` and :func:`_check_mesh`)."""
    A = lattice.T
    F = _frame(lattice)
    planar = mesh[2] == 1
    actions, worst = [], 0.0
    for _, label, R in group.elements:
        D = np.linalg.solve(A, F.T @ R @ F @ A)
        checked = D[:2, :2] if planar else D
        deviation = float(np.max(np.abs(checked - np.round(checked))))
        if not deviation <= tol:
            raise _LatticeNotSymmetric(
                "{}: maps a lattice vector to a vector that is not a lattice vector "
                "(deviation {:.3g})".format(label, deviation), element=label)
        rounded = [[int(v) for v in row] for row in np.round(D)]
        if planar:
            rounded = [rounded[0][:2] + [0], rounded[1][:2] + [0], [0, 0, 1]]
        det = _det3(rounded)
        if det not in (1, -1):
            raise _LatticeNotSymmetric(
                "{}: maps a lattice vector to a vector that is not a lattice vector "
                "(the rounded action has determinant {})".format(label, det),
                element=label)
        M = _inverse_transpose(rounded, det)
        for a in range(3):
            for b in range(3):
                if (M[a][b] * mesh[a]) % mesh[b]:
                    raise _MeshNotInvariant(
                        "{}: the k mesh {} is not invariant (axes {}, {})".format(
                            label, mesh, a, b), element=label)
        worst = max(worst, deviation)
        actions.append(np.array(rounded, dtype=np.int64))
    return actions, worst, "a1,a2" if planar else "a1,a2,a3"


def _compatible(lattice_vectors, mesh_shape, lattice_tol):
    """The names in :data:`POINT_GROUPS` whose elements all map the lattice
    and the k mesh onto themselves. The lattice is validated first and its
    errors propagate; only the symmetry and mesh refusals of a group are
    caught."""
    lattice, tol = _validate_lattice(lattice_vectors, lattice_tol)
    mesh = _check_mesh(mesh_shape)
    found = []
    for name in POINT_GROUPS:
        try:
            _checked_actions(lattice, _group(name), mesh, tol)
        except (_LatticeNotSymmetric, _MeshNotInvariant):
            continue
        found.append(name)
    return tuple(found)


def lattice_point_groups(run_or_toml, *, base_dir=None, lattice_tol=1e-6):
    """The supported point groups (:data:`POINT_GROUPS`) compatible with the
    lattice vectors of the Geometry file and the k mesh (CellShape) of the
    hwave_sc run of ``run_or_toml``, as a suggestion: the Hamiltonian is
    not checked. An empty tuple means no supported group fits.

    ``lattice_tol`` is the largest accepted deviation of an element's
    action on the lattice vectors from an integer matrix (dimensionless; a
    Geometry written with six digits deviates by about 5e-7). It must be
    at most 1e-3; the deviation found is reported, never bounded further.

    Raises UnsupportedLayoutError naming the Geometry file when its lattice
    vectors are not finite, singular, or have a1 and a2 collinear, and
    ValueError for a ``lattice_tol`` that is not a finite real number in
    [0, 1e-3]. The errors of reading the run propagate unchanged: a missing
    Geometry file is a MissingOutputError, and a ``[mode.param]``
    CellShape or SubShape that hwave_sc does not accept is an
    UnsupportedLayoutError naming the input file."""
    tol = _check_tol(lattice_tol)
    run = as_run(run_or_toml, base_dir=base_dir)
    lattice = sc_lattice(run)
    source = lattice.geometry.source
    try:
        return _compatible(lattice.geometry.lattice_vectors, lattice.mesh, tol)
    except _InvalidLattice as exc:
        raise UnsupportedLayoutError(
            "Geometry file {}: the lattice vectors (lines 1-3) cannot be used: {}"
            .format(source, exc), path=source,
            hint="write three finite, linearly independent lattice vectors") from None


# ------------------------------------------------------ the decomposition

#: two weights closer than this are a tie (the earlier irrep wins)
_TIE_TOL = 1e-12
#: the largest accepted ``|1 - sum of the weights|``
_COMPLETENESS_TOL = 1e-10
#: the distance on the circle accepted between ``k_fractional`` and ``i/N``
_K_TOL = 1e-12


def _dominant(weights, irreps):
    """``(dominant, tied)``: among the irreps of ``irreps`` present in
    ``weights``, those whose weight is within 1e-12 of the largest; the
    first of them in the order of ``irreps`` is ``dominant``, the others
    (in that order) are ``tied``."""
    present = [g for g in irreps if g in weights]
    top = max(weights[g] for g in present)
    tied = [g for g in present if weights[g] >= top - _TIE_TOL]
    return tied[0], tuple(tied[1:])


def _is_real(value):
    return (isinstance(value, (int, float, np.integer, np.floating))
            and not isinstance(value, (bool, np.bool_)))


@dataclasses.dataclass(frozen=True)
class GapSymmetry:
    """The weights of a gap in the irreducible representations of a lattice
    point group (from :func:`decompose`).

    Attributes
    ----------
    point_group : str
        One of :data:`POINT_GROUPS`.
    weights : Mapping[str, float]
        ``w_Γ = Σ |P_Γ Δ|² / Σ |Δ|²`` (sums over k and frequency) per irrep,
        in the table order of the group; read-only.
    dominant : str
        The irrep of largest weight; among weights within 1e-12 of the
        largest, the first in table order.
    labels : Mapping[str, str]
        The conventional name of each irrep (``"B1": "d_{x²−y²}"`` in C4v),
        relative to the frame anchored to a1; read-only.
    parity_consistent : bool or None
        Whether the weights agree with the spin parity of the gap; None
        when not checked.
    frequency : str
        ``"static"`` or ``"dynamic"`` (weights summed over frequencies).
    converged : bool or None
        Whether the gap is converged; None when not known.
    sources : tuple of pathlib.Path
        The files the gap was read from (empty for an in-memory gap).
    meta : Mapping
        ``lattice_deviation`` (the largest deviation of an element's action
        on the lattice vectors from an integer matrix), ``action_basis``
        (``"a1,a2"`` on a one-layer mesh, else ``"a1,a2,a3"``),
        ``hamiltonian_symmetry`` (``"not checked"``) and ``notes`` (a tuple
        of str); read-only.

    The properties :attr:`completeness_residual` and :attr:`tied_irreps`
    are computed from ``weights``. A directly built instance is validated
    as one built by :func:`decompose`: the weights must be keyed exactly by
    the irreps of ``point_group``, real, finite, in [-1e-12, 1 + 1e-10] and
    sum to 1 within 1e-10, and ``dominant`` must be the irrep chosen by
    the rule above; otherwise ValueError."""
    point_group: str
    weights: Mapping
    dominant: str
    labels: Mapping
    parity_consistent: Optional[bool]
    frequency: str
    converged: Optional[bool]
    sources: tuple
    meta: Mapping

    def __post_init__(self):
        if not isinstance(self.point_group, str) or self.point_group not in _GROUPS:
            raise ValueError("GapSymmetry.point_group must be one of {}, got {!r}"
                             .format(", ".join(POINT_GROUPS), self.point_group))
        irreps = _GROUPS[self.point_group].irreps
        weights = self._keyed("weights", irreps)
        for irrep in irreps:
            value = weights[irrep]
            if (not _is_real(value) or not math.isfinite(value)
                    or not -_TIE_TOL <= value <= 1.0 + _COMPLETENESS_TOL):
                raise ValueError("GapSymmetry.weights[{!r}] must be a finite real "
                                 "number in [-{:g}, 1 + {:g}], got {!r}".format(
                                     irrep, _TIE_TOL, _COMPLETENESS_TOL, value))
        weights = {irrep: float(weights[irrep]) for irrep in irreps}
        residual = abs(1.0 - math.fsum(weights.values()))
        if not residual <= _COMPLETENESS_TOL:
            raise ValueError("GapSymmetry.weights are inconsistent: they deviate "
                             "from 1 by {:.3g}, more than {:g}".format(
                                 residual, _COMPLETENESS_TOL))
        labels = self._keyed("labels", irreps)
        if not all(isinstance(labels[g], str) for g in irreps):
            raise ValueError("GapSymmetry.labels must map each irrep to a str")
        if not isinstance(self.dominant, str) or self.dominant not in weights:
            raise ValueError("GapSymmetry.dominant must be an irrep of {}, got {!r}"
                             .format(self.point_group, self.dominant))
        expected = _dominant(weights, irreps)[0]
        if self.dominant != expected:
            raise ValueError("GapSymmetry.dominant is {!r}, but the weights give {!r} "
                             "(the largest weight; ties within {:g} go to the first "
                             "irrep in table order)".format(self.dominant, expected,
                                                            _TIE_TOL))
        if self.frequency not in ("static", "dynamic"):
            raise ValueError("GapSymmetry.frequency must be \"static\" or \"dynamic\", "
                             "got {!r}".format(self.frequency))
        for name in ("parity_consistent", "converged"):
            if not (getattr(self, name) is None
                    or isinstance(getattr(self, name), (bool, np.bool_))):
                raise ValueError("GapSymmetry.{} must be True, False or None, got {!r}"
                                 .format(name, getattr(self, name)))
        if not isinstance(self.sources, tuple) or not all(
                isinstance(p, Path) for p in self.sources):
            raise ValueError("GapSymmetry.sources must be a tuple of pathlib.Path, "
                             "got {!r}".format(self.sources))
        if not isinstance(self.meta, Mapping):
            raise ValueError("GapSymmetry.meta must be a mapping, got {!r}"
                             .format(self.meta))
        set_ = object.__setattr__
        set_(self, "weights", MappingProxyType(weights))
        set_(self, "labels", MappingProxyType({g: labels[g] for g in irreps}))
        for name in ("parity_consistent", "converged"):
            if getattr(self, name) is not None:
                set_(self, name, bool(getattr(self, name)))
        set_(self, "meta", _read_only(_freeze(dict(self.meta))))

    def _keyed(self, name, irreps):
        value = getattr(self, name)
        if not isinstance(value, Mapping) or set(value) != set(irreps):
            raise ValueError("GapSymmetry.{} must be keyed exactly by the irreps of "
                             "{} ({}), got {!r}".format(
                                 name, self.point_group, ", ".join(irreps),
                                 list(value) if isinstance(value, Mapping) else value))
        return value

    @property
    def completeness_residual(self):
        """``|1 - Σ_Γ w_Γ|`` (at most 1e-10)."""
        return abs(1.0 - math.fsum(self.weights.values()))

    @property
    def tied_irreps(self):
        """The irreps other than :attr:`dominant` whose weight is within 1e-12
        of the largest, in table order (empty without a tie)."""
        return _dominant(self.weights, _GROUPS[self.point_group].irreps)[1]


def _gathers(actions, mesh_shape):
    """Per element (with its direct-lattice action ``D_g`` in ``actions``)
    the flat k index array ``idx_g`` with ``(O_g X)[k] = X[idx_g[k]]``, i.e.
    ``X(g^-1 k)``, k flattened in C order of ``(i_x, i_y, i_z)``. The index
    ``i' = (E_{g^-1} i) mod N`` uses ``E_{g^-1}[a, b] = D_g[b, a] N_a / N_b``
    (the action of ``g^-1`` on fractional k is ``D_g^T``). A non-integer
    ``E_{g^-1}`` or a map that is not a bijection is an internal error
    (RuntimeError): the mesh invariance was checked for every element."""
    mesh = np.asarray(mesh_shape, dtype=np.int64)
    size = int(np.prod(mesh))
    index = np.indices(tuple(int(n) for n in mesh)).reshape(3, -1)
    gathers = []
    for D in actions:
        D = np.asarray(D, dtype=np.int64)
        numer = D.T * mesh[:, None]
        if np.any(numer % mesh[None, :]):
            raise RuntimeError("the inverse action {} does not map the k mesh {} onto "
                               "itself".format(D.T.tolist(), tuple(mesh.tolist())))
        E = numer // mesh[None, :]
        moved = (E @ index) % mesh[:, None]
        flat = np.ravel_multi_index(tuple(moved), tuple(int(n) for n in mesh))
        if np.unique(flat).size != size:
            raise RuntimeError("the inverse action {} is not a bijection of the k "
                               "mesh {}".format(D.T.tolist(), tuple(mesh.tolist())))
        gathers.append(flat)
    return gathers


def _check_k_fractional(k_fractional, mesh):
    """Refuse (:class:`_InvalidGap`) a ``k_fractional`` that is not three
    finite real 1-d arrays equal to ``arange(N_a)/N_a`` modulo 1 within
    1e-12 (the distance on the circle) in this order."""
    if k_fractional is None or isinstance(k_fractional, (str, bytes)):
        axes = None
    else:
        try:
            axes = tuple(k_fractional)
        except TypeError:
            axes = None
    if axes is None or len(axes) != 3:
        raise _InvalidGap("k_fractional must be three 1-d arrays (the fractional k "
                          "coordinates of each mesh axis), got {!r}".format(
                              k_fractional))
    for axis, (values, n) in enumerate(zip(axes, mesh)):
        try:
            values = np.asarray(values)
        except (TypeError, ValueError):
            values = np.asarray(None)
        if values.dtype.kind not in "iuf" or values.ndim != 1 or len(values) != n:
            raise _InvalidGap("k_fractional axis {}: must be a 1-d array of {} real "
                              "numbers, got dtype {} and shape {}".format(
                                  axis, n, values.dtype, values.shape))
        values = values.astype(np.float64)
        if not np.all(np.isfinite(values)):
            raise _InvalidGap("k_fractional axis {}: not finite".format(axis))
        d = np.mod(values - np.arange(n) / n, 1.0)
        distance = np.minimum(d, 1.0 - d)
        worst = int(np.argmax(distance))
        if not distance[worst] <= _K_TOL:
            raise _InvalidGap(
                "k_fractional axis {}: entry {} is {!r}, not {}/{} modulo 1; the gap "
                "must be on the mesh in its canonical order i/N (it is never "
                "reordered)".format(axis, worst, float(values[worst]), worst, n))


def decompose(gap, *, mesh_shape, lattice_vectors, point_group, k_fractional,
              lattice_tol=1e-6):
    """The weights of a one-orbital gap in the irreducible representations
    of ``point_group`` (one of :data:`POINT_GROUPS`).

    Parameters
    ----------
    gap : array_like
        ``(1, 1, Nx, Ny, Nz)`` (static) or ``(1, 1, Nx, Ny, Nz, nω)``
        (dynamic, frequency last), as ``PairingGap.gap``; real or complex
        (converted to complex128). Mesh position ``i`` is the k point
        ``k = Σ_a (i_a / N_a) b_a``.
    mesh_shape : tuple of three int
        ``(Nx, Ny, Nz)``; the k axes of ``gap`` must have this shape.
    lattice_vectors : array_like
        The lattice vectors, rows a1, a2, a3.
    point_group : str
        ``"C4v"`` or ``"C6v"``, chosen by the caller; the Hamiltonian is not
        checked.
    k_fractional : sequence of three 1-d arrays
        The fractional k coordinates of each mesh axis (as
        ``PairingGap.k_fractional``); each must equal ``arange(N)/N``
        modulo 1 within 1e-12. It is evidence of the order only: a gap in
        another order (an ``fftshift``-ed one, say) is refused, never
        reordered.
    lattice_tol : float
        The largest accepted deviation of an element's action on the
        lattice vectors from an integer matrix (dimensionless), at most
        1e-3.

    Returns
    -------
    GapSymmetry
        With ``parity_consistent``, ``converged`` None and ``sources`` empty.

    Raises ValueError (a subclass of it for the array, the lattice and the
    mesh) for an unknown ``point_group``, a bad ``mesh_shape`` or
    ``lattice_tol``, a lattice that is not finite, singular or does not
    have the symmetry of the group, a k mesh the group does not map onto
    itself, and a gap of another shape, with a non-finite value, zero
    everywhere, or with a ``k_fractional`` not in the canonical order.

    The weights are ``w_Γ = Σ |P_Γ Δ|² / Σ |Δ|²`` (sums over k and
    frequency) with ``P_Γ = (d_Γ/|G|) Σ_g χ_Γ(g) O_g`` and
    ``(O_g Δ)(k) = Δ(g⁻¹k)`` on the mesh; they sum to 1 within 1e-10. The
    weights are computed on ``Δ / s``, ``s`` the largest real or imaginary
    component, so no square under- or overflows; a gap whose ``s`` is
    subnormal is refused.

    Memory: one gathered copy of the gap per symmetry operation (8 in C4v,
    12 in C6v) is kept, plus the normalised gap and one projection, each
    ``16 Nx Ny Nz nω`` bytes: a 64 x 64 dynamic gap with 2048 frequencies
    (128 MB) needs about 1.8 GB."""
    group = _group(point_group)
    mesh = _check_mesh(mesh_shape)
    lattice, tol = _validate_lattice(lattice_vectors, lattice_tol)
    try:
        raw = np.asarray(gap)
    except (TypeError, ValueError) as exc:
        raise _InvalidGap("gap is not an array of numbers: {}".format(exc)) from None
    if raw.dtype.kind not in "iufc":
        raise _InvalidGap("gap must hold real or complex numbers, got dtype {}"
                          .format(raw.dtype))
    values = np.asarray(raw, dtype=np.complex128)
    if values.ndim not in (5, 6):
        raise _InvalidGap("gap must have rank 5 (1, 1, Nx, Ny, Nz) or 6 (1, 1, Nx, "
                          "Ny, Nz, nω), got rank {} (shape {})".format(
                              values.ndim, values.shape))
    if values.shape[:2] != (1, 1):
        raise _InvalidGap("gap must have one orbital (axes 0 and 1 of size 1), got "
                          "shape {}; the decomposition needs orbital representation "
                          "matrices, not available yet".format(values.shape))
    if values.shape[2:5] != mesh:
        raise _InvalidGap("the k axes of the gap have shape {}, but mesh_shape is {}"
                          .format(values.shape[2:5], mesh))
    if values.ndim == 6 and values.shape[5] == 0:
        raise _InvalidGap("the frequency axis of the gap is empty (nω = 0); a dynamic "
                          "gap needs at least one frequency")
    finite = np.isfinite(values)
    if not finite.all():
        first = tuple(int(i) for i in np.argwhere(~finite)[0])
        raise _InvalidGap("gap is not finite at index {}: {!r}".format(
            first, complex(values[first])))
    # the largest real or imaginary component: finite, unlike |Δ| of a gap
    # whose components are near the largest float
    scale = max(float(np.max(np.abs(values.real))), float(np.max(np.abs(values.imag))))
    if scale == 0.0:
        raise _ZeroGap("the gap is zero everywhere")
    if scale < np.finfo(np.float64).tiny:
        raise _InvalidGap("the largest component of the gap, {:.3g}, is subnormal: it "
                          "has too few significant digits for the weights; rescale "
                          "the gap".format(scale))
    _check_k_fractional(k_fractional, mesh)
    actions, deviation, basis = _checked_actions(lattice, group, mesh, tol)

    nk = mesh[0] * mesh[1] * mesh[2]
    # each part divided by the scale: every component of X is at most 1 in
    # magnitude, and the largest is 1, so 1 <= norm <= 2 nk nω
    X = (values.real / scale + 1j * (values.imag / scale)).reshape(nk, -1)
    norm = float(np.sum(np.abs(X) ** 2))
    gathered = [X[idx] for idx in _gathers(actions, mesh)]
    order = len(group.elements)
    weights = {}
    for irrep in group.irreps:
        chars = group.characters[irrep]
        projected = np.zeros_like(X)
        for (cls, _, _), moved in zip(group.elements, gathered):
            chi = chars[group.classes.index(cls)]
            if chi:
                projected += chi * moved
        projected *= group.dims[irrep] / order
        weights[irrep] = float(np.sum(np.abs(projected) ** 2)) / norm
    residual = abs(1.0 - math.fsum(weights.values()))
    if not residual <= _COMPLETENESS_TOL:
        raise RuntimeError("the {} projectors are not complete on this gap: the "
                           "weights sum to 1 within {:.3g}".format(group.name,
                                                                   residual))
    dominant, tied = _dominant(weights, group.irreps)
    notes = ()
    if tied:
        notes = ("the weights of {} are equal within {:g}; {} is reported as "
                 "dominant (the first in table order)".format(
                     ", ".join((dominant,) + tied), _TIE_TOL, dominant),)
    return GapSymmetry(
        point_group=group.name, weights=weights, dominant=dominant,
        labels=dict(group.labels), parity_consistent=None,
        frequency="static" if values.ndim == 5 else "dynamic", converged=None,
        sources=(), meta={"lattice_deviation": float(deviation),
                          "action_basis": basis,
                          "hamiltonian_symmetry": "not checked", "notes": notes})


# ------------------------------------------------- the gap of a hwave_sc run

#: the hint of a run outside the scope (one orbital, not spin-orbital)
_ORBITAL_HINT = ("the decomposition needs orbital representation matrices, not "
                 "available yet")
_HAMILTONIAN_NOTE = ("the Hamiltonian's symmetry is not checked: the weights "
                     "describe the gap only")
#: the largest weight of the part of the other k parity (under k -> -k) in a
#: gap of a definite spin parity
_PARITY_TOL = 1e-8


def _group_hint(lattice_vectors, mesh, tol):
    groups = _compatible(lattice_vectors, mesh, tol)
    if groups:
        return "this lattice and mesh support {}".format(", ".join(groups))
    return ("the lattice and k mesh are not invariant under any supported group "
            "({})".format(", ".join(POINT_GROUPS)))


def _parity(result, gap):
    """``(parity_consistent, parity_note)`` of the weights of ``result`` for
    the gap ``gap`` (a :class:`~hwave.results.pairing.PairingGap`)."""
    if gap.pairing_type not in ("singlet", "triplet"):
        return None, ("no spin parity to check: the pairing type of the gap is {!r}"
                      .format(gap.pairing_type))
    selection = gap.meta.get("sector_selection")
    if gap.frequency != "static" and selection != "channel":
        return None, ("odd-frequency pairing reverses the spatial parity; not checked "
                      "for sector_selection = {!r}".format(selection))
    even, odd = _inversion_weights(gap.gap)
    other = odd if gap.pairing_type == "singlet" else even
    return other < _PARITY_TOL, None


def _inversion_weights(values):
    """``(even, odd)``: the weights ``Σ |Δ ± IΔ|² / (4 Σ |Δ|²)`` of the parts
    of the gap ``values`` (``(1, 1, Nx, Ny, Nz[, nω])``, on the canonical
    mesh) even and odd under ``k -> -k``, with ``(IΔ)(i) = Δ(-i mod N)`` on
    every k axis (frequency untouched). This is the inversion of the full
    3-d mesh, independent of the point group (on a mesh with ``Nz > 1`` it
    is not the in-plane C2). They sum to 1. The gap is divided by its
    largest real or imaginary component first (finite and non-zero, as
    checked by :func:`decompose`)."""
    values = np.asarray(values, dtype=np.complex128)[0, 0]
    scale = max(float(np.max(np.abs(values.real))),
                float(np.max(np.abs(values.imag))))
    X = values.real / scale + 1j * (values.imag / scale)
    inverse = np.ix_(*[(-np.arange(n)) % n for n in X.shape[:3]])
    inverted = X[inverse]
    norm = float(np.sum(np.abs(X) ** 2))
    even = float(np.sum(np.abs(X + inverted) ** 2)) / (4.0 * norm)
    odd = float(np.sum(np.abs(X - inverted) ** 2)) / (4.0 * norm)
    return even, odd


def gap_symmetry(run_or_toml, *, point_group, base_dir=None, legacy=False,
                 lattice_tol=1e-6):
    """The weights of the gap of the hwave_sc run of ``run_or_toml`` (a
    :class:`~hwave.results.Run` or its input TOML file) in the irreducible
    representations of ``point_group`` (:func:`decompose`).

    The run must have one orbital (Geometry norb 1) and not be
    spin-orbital; the gap is read with
    :func:`~hwave.results.read_pairing_gap` (``legacy`` is passed on), the
    lattice vectors and the k mesh as hwave_sc reads them, the Geometry
    file once. ``point_group`` is the caller's choice: the Hamiltonian is
    not checked (``meta["hamiltonian_symmetry"]`` and a note say so);
    :func:`lattice_point_groups` lists the groups the lattice and the mesh
    allow.

    ``parity_consistent`` compares the gap with its spin parity directly,
    ``Δ(k)`` with ``Δ(-k)`` on the mesh (``-k`` modulo the reciprocal
    lattice, every k axis, the point group not used): a singlet gap must
    have its part odd under ``k -> -k`` below 1e-8 of the total weight, a
    triplet gap its even part. On a one-layer mesh this is the in-plane C2,
    so the odd part is the weight of the irreps odd under C2 (C4v E; C6v
    B1, B2, E1); on a mesh with ``Nz > 1`` it is not. It is
    checked for static gaps and for dynamic gaps with ``sector_selection =
    "channel"`` (the even-frequency sector); otherwise it is None with
    ``meta["parity_note"]``. A dynamic gap is summed over the ``Nmat``
    frequencies of the stored uniform grid with equal weight; a gap
    computed with ``matsubara_basis = "ir"`` is stored by hwave_sc on that
    grid too (evaluated from its IR expansion), so the IR sampling
    frequencies are never the axis of the sum. ``converged`` is the gap's;
    a gap that is not converged carries its note in ``meta["notes"]``.
    ``sources`` are the gap's files, then the Geometry file.

    Raises ValueError for a ``point_group`` not in :data:`POINT_GROUPS` and
    a ``lattice_tol`` that is not a finite real number in [0, 1e-3], before any
    file is read. Then, in this order: the errors of reading the run's
    input; the Geometry file (missing: MissingOutputError) and the k mesh
    (CellShape, SubShape: UnsupportedLayoutError), as
    :func:`lattice_point_groups`; UnsupportedLayoutError naming the
    Geometry file for a spin-orbital run or one with more than one
    orbital; the errors of :func:`~hwave.results.read_pairing_gap`; and
    UnsupportedLayoutError for the decomposition: lattice vectors that are
    not finite, singular or collinear, or not symmetric under the group
    (the Geometry file), a k mesh the group does not map onto itself (the
    input file), a gap that is zero or breaks the array contract (the gap
    file)."""
    group = _group(point_group)
    tol = _check_tol(lattice_tol)
    run = as_run(run_or_toml, base_dir=base_dir)
    lattice = sc_lattice(run)
    geometry = lattice.geometry
    if run._sc_spin_orbital:
        raise UnsupportedLayoutError(
            "the run of {} is spin-orbital ([mode] enable_spin_orbital); the "
            "point-group decomposition reads one-orbital gaps that are not "
            "spin-orbital".format(run.input_path), path=geometry.source,
            hint=_ORBITAL_HINT)
    if geometry.norb != 1:
        raise UnsupportedLayoutError(
            "Geometry file {} declares {} orbitals; the point-group decomposition "
            "reads one-orbital gaps only".format(geometry.source, geometry.norb),
            path=geometry.source, hint=_ORBITAL_HINT)
    gap = _pairing._read_pairing_gap(run, legacy=legacy, with_vectors=False,
                                     lattice=lattice)
    try:
        result = decompose(gap.gap, mesh_shape=lattice.mesh,
                           lattice_vectors=geometry.lattice_vectors,
                           point_group=group.name, k_fractional=gap.k_fractional,
                           lattice_tol=tol)
    except _InvalidLattice as exc:
        raise UnsupportedLayoutError(
            "Geometry file {}: the lattice vectors (lines 1-3) cannot be used: {}"
            .format(geometry.source, exc), path=geometry.source,
            hint="fix the lattice vectors of the Geometry file") from None
    except _LatticeNotSymmetric as exc:
        raise UnsupportedLayoutError(
            "Geometry file {}: the lattice does not have the symmetry of {}: {}"
            .format(geometry.source, group.name, exc), path=geometry.source,
            hint=_group_hint(geometry.lattice_vectors, lattice.mesh, tol)) from None
    except _MeshNotInvariant as exc:
        raise UnsupportedLayoutError(
            "{}: the k mesh (CellShape) is not invariant under {}: {}".format(
                run.input_path, group.name, exc), path=run.input_path,
            hint=_group_hint(geometry.lattice_vectors, lattice.mesh, tol)) from None
    except _InvalidGap as exc:
        source = gap.sources[0]
        raise UnsupportedLayoutError(
            "{}: the gap cannot be decomposed: {}".format(source, exc), path=source,
            hint="regenerate the gap with hwave_sc") from None

    parity, parity_note = _parity(result, gap)
    notes = list(result.meta["notes"]) + [_HAMILTONIAN_NOTE]
    if gap.converged is False:
        notes.extend(n for n in gap.meta["notes"]
                     if n in (_pairing.LAST_ITERATE_NOTE, _pairing.ITERATION_GAP_NOTE,
                              _pairing.NOT_EIGENVECTOR_NOTE))
    notes.extend(n["text"] for n in gap.meta.get("legacy_notes", ()))
    meta = dict(result.meta)
    meta["notes"] = tuple(notes)
    if parity_note is not None:
        meta["parity_note"] = parity_note
    return dataclasses.replace(
        result, parity_consistent=parity, converged=gap.converged,
        sources=tuple(gap.sources) + (geometry.source,), meta=meta)
