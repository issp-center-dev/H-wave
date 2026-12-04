"""Lattice point groups for the gap of a one-orbital hwave_sc run.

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
from types import MappingProxyType

import numpy as np

from hwave.results._lattice import sc_lattice
from hwave.results.errors import UnsupportedLayoutError
from hwave.results.run import as_run

__all__ = ["POINT_GROUPS", "lattice_point_groups"]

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
    ``chi(C2) = -d`` (odd under k -> -k)."""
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


def _check_tol(lattice_tol):
    if (not isinstance(lattice_tol, (int, float, np.integer, np.floating))
            or isinstance(lattice_tol, (bool, np.bool_))
            or not math.isfinite(lattice_tol) or lattice_tol < 0):
        raise ValueError("lattice_tol must be a finite real number >= 0, got {!r}"
                         .format(lattice_tol))
    return float(lattice_tol)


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
    number >= 0 (a bool included) raises ValueError."""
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
    a1, a2, a3 = lattice
    n1, n2, n3 = (float(np.linalg.norm(a)) for a in (a1, a2, a3))
    cross = float(np.linalg.norm(np.cross(a1, a2)))
    if not cross > 1e-12 * n1 * n2:
        raise _InvalidLattice("a1 and a2 are collinear (|a1 x a2| = {:.3g})"
                              .format(cross))
    det = float(np.linalg.det(lattice))
    if not abs(det) > 1e-12 * n1 * n2 * n3:
        raise _InvalidLattice("the lattice vectors are singular (|det| = {:.3g})"
                              .format(abs(det)))
    return lattice, tol


def _frame(lattice_vectors):
    """The frame matrix ``F`` (rows ``e1 = a1/|a1|``, ``e2 = n x e1``,
    ``n = (a1 x a2)/|a1 x a2|``; right-handed, ``det F = +1``) of the
    lattice whose rows are a1, a2, a3. An element ``R`` in frame
    coordinates is ``F^T R F`` in Cartesian coordinates."""
    lattice = np.asarray(lattice_vectors, dtype=float)
    a1, a2 = lattice[0], lattice[1]
    e1 = a1 / np.linalg.norm(a1)
    n = np.cross(a1, a2)
    n = n / np.linalg.norm(n)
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
    mesh = _check_mesh(mesh_shape)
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
            _actions(lattice, _group(name), mesh, tol)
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
    Geometry written with six digits deviates by about 5e-7).

    Raises UnsupportedLayoutError naming the Geometry file when its lattice
    vectors are not finite, singular, or have a1 and a2 collinear, and
    ValueError for a ``lattice_tol`` that is not a finite real number
    >= 0."""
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
