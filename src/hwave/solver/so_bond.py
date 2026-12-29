"""Spin-orbital bond-resolved two-body objects: the slot convention and the
slot geometry, the bond topology of a compiled interaction, the exact S_z
layout selection (:func:`select_layout`), the canonical per-spin-sector band
eigen-decomposition and the borrowed-Green-function projection
(:func:`canonical_band_eigen`, :func:`project_borrowed_green`), the S_z
sector map and the packed sector blocks (:func:`sz_sector_map`,
:class:`PackedArrays`) with their archive members and checks
(:func:`sector_map_members`, :func:`check_sector_map_members`,
:func:`read_slot_member`), the admission plan (:func:`plan_so_bond`), the
spinful bond vertex (:func:`so_bond_vertex`)
and its exchange image (:func:`gamma_p`), the bond bubble
(:func:`so_bond_bubble`), its RPA dressing (:func:`so_bond_dress`), the
static pairing vertex (:func:`so_bond_pairing_vertex_parts`) and the
pairing kernel of the packed vertex on the pair-S_z sectors
(:class:`PackedBondPairKernel`).

These are array-level building blocks for bond-resolved spin-orbital
calculations (issue #270); no solver entry point calls them yet, and their
signatures may still change when the ``hwave_sc`` and FLEX paths are wired.

In spin-orbital mode (``[mode] enable_spin_orbital``) a bond-resolved
two-body object (the interaction ``Gamma_B``, the bubble ``chibar_B``) is an
``ND x ND`` matrix per momentum, ``ND = B * nd**2``, whose rows and columns
are CODE SLOTS ``(m; x, y)`` (bond channel ``m``, spin-orbital modes ``x``,
``y``; flat position ``m * nd**2 + x * nd + y``). This module fixes what a
code slot means and carries the mesh every phase-aware mapping needs.

Code slots (operator form)
--------------------------
With the bond bilinear ``rho^{(d)}_{XY}(q) = sum_j e^{+iq.j} c+_{X,j}
c_{Y,j+d}``, row slot ``(m; x, y)`` is ``O_{m,xy}(q) = rho^{(sr dr_m)}_{xy}(q)``
and column slot ``(m'; z, w)`` is ``rho^{(sc dr_m')}_{zw}(q)``, with the slot
signs ``(sr, sc) = (-1, -1)``: slot ``(a, b)`` of channel ``m`` has ``a`` in
the origin cell and ``b`` at ``-dr_m``, the geometry of
:class:`hwave.solver.eliashberg.bond_dynamic.BondPairKernel`. Then

* ``H_int = (1/4N) sum_q sum_rc Gamma_B(q)_rc O_r(q) O_c(q)^dagger`` up to
  one-body terms, for the antisymmetrized ``Gamma_B`` (direct plus crossed
  filing, :func:`so_bond_vertex`); either part filed alone gives ``H_int``
  with ``1/2N``;
* ``chibar_B(q, i nu)_rc = (1/N) int dtau e^{i nu tau}
  <T O_r(q, tau)^dagger O_c(q)>_0`` (the ROW operator is daggered).

Read against the label-form bubble
``chibar_{(d;X,Y),(d';Z,W)}(q, i nu)`` (the correlator of ``rho_{(d;X,Y)}(q)``
and ``rho_{(d';Z,W)}(-q)``), the bubble rule is

``chibar_B(q, i nu)[(m;x,y),(m';z,w)]
= e^{-iq.dr_m} chibar(-q, +i nu)[(+dr_m; y,x), (-dr_m'; z,w)]``,

i.e. the q flip, the row reversal and the row phase all come from
``rho^{(d)}_{XY}(q)^dagger = e^{+iq.d} rho^{(-d)}_{YX}(-q)``; the bosonic
frequency is not flipped. The production bond bubble
(:func:`hwave.solver.bubble.bond_bubble_static`,
``bubble._iter_bond_dynamic``) is pinned to this rule by
``tests/test_so_bond_conventions.py``, which scans every competing reading.

:data:`SLOT_CONVENTION` is the one runtime source of these choices; its
:meth:`SlotConvention.to_string` form is the archive string.
"""

import functools
import logging
import math
import numbers
import re
import types
import weakref
from dataclasses import dataclass
from typing import NamedTuple, Optional

import numpy as np

from . import backend as _bk, bond_channels, bubble, flex_bond, host_memory, matsubara as _ms
from . import staging
from .hartree_fock import NonFiniteError
from .so_records import CompiledInteraction, _displacements

__all__ = ["SlotConvention", "SLOT_CONVENTION", "BondSlotGeometry", "slot_geometry",
           "so_bond_topology", "parse_layout_key", "BandSzCheck", "band_conserves_sz",
           "records_conserve_sz", "InputSzCheck", "input_conserves_sz", "select_layout",
           "canonical_band_eigen", "green_leak",
           "project_green_sectors", "project_borrowed_green", "SECTOR_ORDER", "SectorCross",
           "PPGather",
           "SectorMap", "sz_sector_map", "PackedArrays", "SOBondCaps", "SOBondPlan",
           "CAP_RANGE_TEXT", "resolve_host_cap", "ShellRow", "shell_rows", "envelope_text",
           "plan_so_bond", "estimate_sector_solver_bytes",
           "estimate_packed_kernel_workspace_bytes", "PackedBondBlockStore", "open_store",
           "so_bond_vertex", "gamma_p", "so_bond_bubble", "so_bond_dress",
           "so_bond_pairing_vertex_parts", "so_bond_pairing_vertex_batch", "p_b",
           "so_bond_w_batch", "channel0_block", "inverse_per_sector",
           "PackedBondPairKernel", "sector_map_members", "packed_members",
           "check_sector_map_members", "read_slot_member"]

logger = logging.getLogger(__name__)

_GRAMMAR = ("sr<+|->:sc<+|->:q<+|->:nu<+|->:rowrev<0|1>:colrev<0|1>:"
            "phr<-|0|+>:phc<-|0|+>")
_PATTERN = re.compile(
    r"^sr([+-]):sc([+-]):q([+-]):nu([+-]):rowrev([01]):colrev([01]):phr([-0+]):phc([-0+])$",
    re.ASCII)
_SIGN = {1: "+", -1: "-"}
_PHASE = {1: "+", 0: "0", -1: "-"}


def _is_int(value):
    return isinstance(value, (int, np.integer)) and not isinstance(value, (bool, np.bool_))


@dataclass(frozen=True)
class SlotConvention:
    """The code-slot convention of the bond-resolved bubble and vertex.

    Fields
    ------
    q_sign, nu_sign : +1 or -1
        The code slice ``(q, nu)`` reads the label bubble at
        ``(q_sign q, nu_sign nu)``.
    row_rev, col_rev : 0 or 1
        Whether the row / column mode pair is reversed in the label.
    phase_row, phase_col : -1, 0 or +1
        The code entry carries ``e^{iq.(phase_row dr_m + phase_col dr_m')}``.
    slot_sign : (sr, sc), each +1 or -1
        The operator-form slot signs: row slot ``(m; x, y)`` is
        ``rho^{(sr dr_m)}_{xy}``, column slot ``rho^{(sc dr_m')}``.
    """

    q_sign: int
    nu_sign: int
    row_rev: int
    col_rev: int
    phase_row: int
    phase_col: int
    slot_sign: tuple

    def __post_init__(self):
        for name in ("q_sign", "nu_sign"):
            v = getattr(self, name)
            if not _is_int(v) or int(v) not in (1, -1):
                raise ValueError("SlotConvention: {} must be +1 or -1, got {!r}".format(name, v))
        for name in ("row_rev", "col_rev"):
            v = getattr(self, name)
            if not _is_int(v) or int(v) not in (0, 1):
                raise ValueError("SlotConvention: {} must be 0 or 1, got {!r}".format(name, v))
        for name in ("phase_row", "phase_col"):
            v = getattr(self, name)
            if not _is_int(v) or int(v) not in (-1, 0, 1):
                raise ValueError("SlotConvention: {} must be -1, 0 or +1, got {!r}"
                                 .format(name, v))
        ss = self.slot_sign
        try:
            ok = (len(ss) == 2 and all(_is_int(v) and int(v) in (1, -1) for v in ss))
        except TypeError:
            ok = False
        if not ok:
            raise ValueError("SlotConvention: slot_sign must be a pair of +1/-1, got {!r}"
                             .format(ss))
        for name in ("q_sign", "nu_sign", "row_rev", "col_rev", "phase_row", "phase_col"):
            object.__setattr__(self, name, int(getattr(self, name)))
        object.__setattr__(self, "slot_sign", (int(ss[0]), int(ss[1])))

    def to_string(self):
        """The ASCII archive form
        ``sr<+|->:sc<+|->:q<+|->:nu<+|->:rowrev<0|1>:colrev<0|1>:phr<-|0|+>:phc<-|0|+>``."""
        return "sr{}:sc{}:q{}:nu{}:rowrev{}:colrev{}:phr{}:phc{}".format(
            _SIGN[self.slot_sign[0]], _SIGN[self.slot_sign[1]], _SIGN[self.q_sign],
            _SIGN[self.nu_sign], self.row_rev, self.col_rev, _PHASE[self.phase_row],
            _PHASE[self.phase_col])

    @classmethod
    def from_string(cls, s):
        """Parse :meth:`to_string` output; anything else is a ``ValueError``."""
        match = _PATTERN.fullmatch(s) if isinstance(s, str) else None
        if match is None:
            raise ValueError("slot convention '{}' does not match {}".format(s, _GRAMMAR))
        sr, sc, q, nu, rr, cr, pr, pc = match.groups()
        sign = {"+": 1, "-": -1}
        phase = {"+": 1, "0": 0, "-": -1}
        return cls(q_sign=sign[q], nu_sign=sign[nu], row_rev=int(rr), col_rev=int(cr),
                   phase_row=phase[pr], phase_col=phase[pc], slot_sign=(sign[sr], sign[sc]))

    def label_view(self):
        """The label-index view ``(lambda_r, lambda_c, s_q, s_nu, rowrev,
        colrev, t, p_r, p_c)``: code entry ``[(m;x,y),(m';z,w)](q, nu)`` is
        ``e^{iq.(p_r dr_m + p_c dr_m')} chibar(s_q q, s_nu nu)[(lambda_r dr_m;
        x,y or y,x), (lambda_c dr_m'; z,w or w,z)]`` (``t = 0``: no
        row/column transposition)."""
        return (-self.slot_sign[0], self.slot_sign[1], self.q_sign, self.nu_sign,
                self.row_rev, self.col_rev, 0, self.phase_row, self.phase_col)

    def is_operator_reading(self):
        """Whether the convention is the operator form with a daggered row:
        ``q_sign = -1``, ``nu_sign = +1``, the row (only) reversed, the row
        phase equal to the row slot sign and no column phase."""
        return (self.q_sign == -1 and self.nu_sign == 1 and self.row_rev == 1
                and self.col_rev == 0 and self.phase_row == self.slot_sign[0]
                and self.phase_col == 0)


#: The convention of the production bond bubble and kernel.
SLOT_CONVENTION = SlotConvention(q_sign=-1, nu_sign=+1, row_rev=1, col_rev=0,
                                 phase_row=-1, phase_col=0, slot_sign=(-1, -1))


def _readonly(arr):
    arr.flags.writeable = False
    return arr


@dataclass(frozen=True, eq=False)
class BondSlotGeometry:
    """The bond channels and the mesh of a code-slot array.

    Fields (private, read-only arrays)
    ----------------------------------
    delta_r : (B, 3) int64
        Channel displacements.
    reverse : (B,) int64
        ``delta_r[reverse[m]] == -delta_r[m]``, an involution.
    spatial_shape : (Nx, Ny, Nz)
    q_frac : (nvol, 3) float64
        Momenta in C order as fractions of the reciprocal vectors (grid
        index / shape); ``q = 2 pi q_frac``.
    phase : (nvol, B) complex128
        ``e^{iq.dr_m}``.
    convention : SlotConvention

    Build it with :meth:`from_arrays` (or :func:`slot_geometry`); equality
    is identity.
    """

    delta_r: np.ndarray
    reverse: np.ndarray
    spatial_shape: tuple
    q_frac: np.ndarray
    phase: np.ndarray
    convention: SlotConvention

    @classmethod
    def from_arrays(cls, delta_r, reverse, spatial_shape, convention=SLOT_CONVENTION):
        """Validate and copy the channel arrays and build the q phases.

        Refuses (``ValueError``) a ``delta_r`` that is not an integer
        ``(B, 3)`` array, a ``reverse`` that is not an integer ``(B,)``
        array (ragged or non-numeric input included) or not an involution with
        ``delta_r[reverse[m]] == -delta_r[m]``, a ``spatial_shape`` that is
        not three positive integers, and channels that coincide modulo the
        mesh (the message names both channels and the mesh)."""
        if not isinstance(convention, SlotConvention):
            raise ValueError("BondSlotGeometry: convention must be a SlotConvention, got {!r}"
                             .format(convention))
        try:
            shape = tuple(spatial_shape)
            ok = len(shape) == 3 and all(_is_int(n) and int(n) > 0 for n in shape)
        except TypeError:
            ok = False
        if not ok:
            raise ValueError("BondSlotGeometry: spatial_shape must be three positive integers, "
                             "got {!r}".format(spatial_shape))
        shape = tuple(int(n) for n in shape)

        dr = np.array(delta_r, copy=True)
        if dr.ndim != 2 or dr.shape[1] != 3 or dr.shape[0] < 1 \
                or not np.issubdtype(dr.dtype, np.integer):
            raise ValueError("BondSlotGeometry: delta_r must be an integer (B, 3) array, "
                             "got shape {}".format(dr.shape))
        dr = dr.astype(np.int64)
        B = dr.shape[0]

        bad_reverse = ("BondSlotGeometry: reverse must have shape ({},) with entries in "
                       "[0, {}), got {}")
        try:
            rev = np.array(reverse, copy=True)
        except (TypeError, ValueError):                 # ragged or not array-like
            raise ValueError(bad_reverse.format(B, B, reverse)) from None
        if rev.shape != (B,) or not np.issubdtype(rev.dtype, np.integer) \
                or np.any(rev < 0) or np.any(rev >= B):
            raise ValueError(bad_reverse.format(B, B, rev.tolist()))
        rev = rev.astype(np.int64)
        for m in range(B):
            if rev[rev[m]] != m or np.any(dr[rev[m]] != -dr[m]):
                raise ValueError("BondSlotGeometry: reverse must be an involution with "
                                 "delta_r[reverse[m]] == -delta_r[m]; fails at channel {} "
                                 "(reverse[{}] = {})".format(m, m, int(rev[m])))

        wrapped = np.mod(dr, np.array(shape, dtype=np.int64))
        seen = {}
        for m in range(B):
            key = tuple(int(x) for x in wrapped[m])
            if key in seen:
                o = seen[key]
                raise ValueError("BondSlotGeometry: channels {} (delta_r={}) and {} "
                                 "(delta_r={}) coincide modulo the mesh {}".format(
                                     o, tuple(int(x) for x in dr[o]), m,
                                     tuple(int(x) for x in dr[m]), shape))
            seen[key] = m

        grid = np.indices(shape).reshape(3, -1).T          # C order
        q_frac = grid / np.array(shape, dtype=np.float64)
        phase = np.exp(1j * (2.0 * np.pi * q_frac) @ dr.T.astype(np.float64))
        return cls(delta_r=_readonly(dr), reverse=_readonly(rev), spatial_shape=shape,
                   q_frac=_readonly(np.ascontiguousarray(q_frac, dtype=np.float64)),
                   phase=_readonly(np.ascontiguousarray(phase, dtype=np.complex128)),
                   convention=convention)

    @property
    def nvol(self):
        return int(self.q_frac.shape[0])

    @property
    def B(self):
        return int(self.delta_r.shape[0])

    @property
    def n_channels(self):
        """The channel count ``B``: with :attr:`delta_r` the geometry is a
        bond view of ``eliashberg_bond.BondPairKernel`` and
        ``flex_bond.calc_self_energy_bond``."""
        return self.B


def slot_geometry(topo, spatial_shape, convention=SLOT_CONVENTION):
    """The :class:`BondSlotGeometry` of a bond set on a mesh.

    ``topo`` is any object with ``delta_r`` and ``reverse`` (a
    ``bond_channels.BondTopology``, a ``BondSetView``, or a plain
    namespace). Its channels are rebuilt as a coefficient-free
    ``BondTopology`` and checked by
    ``bond_channels.validate_topology_against_mesh`` (channel 0 on-site,
    the reversal, injectivity modulo the mesh) before the geometry is
    built."""
    rebuilt = bond_channels.BondTopology(topo.delta_r, topo.reverse, {})
    bond_channels.validate_topology_against_mesh(rebuilt, spatial_shape)
    return BondSlotGeometry.from_arrays(rebuilt.delta_r, rebuilt.reverse, spatial_shape,
                                        convention)


def _used_displacements(records):
    """Every particle-hole displacement (and its negative) of the records."""
    used = set()
    for r in records:
        for d in _displacements(tuple(tuple(int(x) for x in c) for c in r["cells"])):
            used.add(d)
            used.add(tuple(-x for x in d))
    return used


def _shell_numbers(resolve, wanted):
    """``{displacement: shell}`` for the off-site displacements ``wanted``.

    ``resolve(k)`` is the topology resolved with ``max_shells = k``; shell
    ``k`` is the set of displacements first kept at ``k`` (the shells
    ``max_shells`` counts), found for ``k = 1, 2, ...`` until every wanted
    displacement has its shell or no shell is left."""
    out = {}
    seen = {(0, 0, 0)}
    total = len(resolve(None).delta_r)
    k = 0
    while set(wanted) - set(out) and len(seen) < total:
        k += 1
        kept = {tuple(int(x) for x in row) for row in resolve(k).delta_r}
        for d in kept - seen:
            out[d] = k
        seen = kept
    return out


def _topology_resolver(compiled, cell):
    """``resolve(max_shells)``: the bond topology of the declared
    displacements of ``compiled`` with that cutoff."""
    disp = compiled.declared_topology

    def resolve(cutoff):
        return bond_channels.resolve_bond_topology(
            {}, cell, compiled.norb_phys, max_shells=cutoff, active_types=(),
            displacements=disp)

    return resolve


def so_bond_topology(compiled, cell, *, max_shells=None):
    """The bond channels of a compiled spin-orbital interaction.

    The channels are the displacements of ``compiled.declared_topology``
    (every particle-hole displacement of every declared monomial,
    zero-valued rows included), resolved by
    ``bond_channels.resolve_bond_topology(..., displacements=)``: channel 0
    on-site, then the off-site shells by length (``cell`` rows are the
    lattice vectors) and lexicographically, closed under reversal.

    ``max_shells`` keeps the first ``max_shells`` off-site shells. A cutoff
    that drops a displacement used by a record of ``compiled.records`` (a
    nonzero coefficient) is refused with a ``ValueError`` naming the shells,
    their displacements and the smallest admissible ``max_shells``; shells
    declared only with zero coupling may be dropped.

    Returns a ``bond_channels.BondTopology`` with ``coeffs == {}``. It
    carries no mesh: :func:`slot_geometry` checks it on one."""
    if not isinstance(compiled, CompiledInteraction):
        raise ValueError("so_bond_topology: compiled must be a CompiledInteraction "
                         "(so_records.compile_interaction), got {}".format(
                             type(compiled).__name__))
    resolve = _topology_resolver(compiled, cell)
    topo = resolve(max_shells)
    if max_shells is None:
        return topo
    kept = {tuple(int(x) for x in row) for row in topo.delta_r}
    dropped = _used_displacements(compiled.records) - kept
    if dropped:
        shell_of = _shell_numbers(resolve, dropped)
        by_shell = {}
        for d in dropped:
            by_shell.setdefault(shell_of[d], []).append(d)
        parts = ["shell {} with displacements {}".format(k, sorted(by_shell[k]))
                 for k in sorted(by_shell)]
        raise ValueError(
            "so_bond_topology: max_shells={} would drop bond shell(s) used by nonzero "
            "interaction records: {}. Use max_shells >= {}, or remove those "
            "declarations.".format(max_shells, "; ".join(parts), max(by_shell)))
    return topo


def bond_run(compiled, cell, max_shells):
    """``(topo, inputs, fp_resolved_topology)``: the bond topology of the
    compiled interaction ``compiled`` on the lattice ``cell`` (rows are the
    lattice vectors) with the shell cutoff ``max_shells`` (``None``: every
    declared shell; :func:`so_bond_topology`, which refuses a cutoff that
    drops a shell used by a nonzero interaction record), its
    :class:`hwave.solver.fingerprint.BondInputs` (``delta_r``, ``reverse``,
    :data:`SLOT_CONVENTION` and ``max_shells``, ``-1`` when no cutoff is set),
    as the bond archives record it, and the digest of the resolved topology
    (:func:`hwave.solver.fingerprint.resolved_topology_digest`)."""
    from . import fingerprint
    topo = so_bond_topology(compiled, cell, max_shells=max_shells)
    delta_r = np.asarray(topo.delta_r)
    reverse = np.asarray(topo.reverse)
    inputs = fingerprint.BondInputs(delta_r, reverse, SLOT_CONVENTION,
                                    -1 if max_shells is None else int(max_shells))
    return topo, inputs, fingerprint.resolved_topology_digest(delta_r, reverse,
                                                              SLOT_CONVENTION)


# ---------------------------------------------------------------------------
# Layout selection
# ---------------------------------------------------------------------------

#: the values of the ``so_bond_layout`` key
LAYOUT_KEY_VALUES = ("auto", "dense")
_PACKED_REASON = ("so bond layout: sz_packed (S_z conserved: no spin-flip transfer, "
                  "no S_z-changing interaction)")


def parse_layout_key(value, *, key):
    """The ``so_bond_layout`` value, lower case: ``"auto"`` (the default:
    the S_z-packed layout when the input conserves S_z, the dense one
    otherwise) or ``"dense"``. Values are read case-insensitively;
    ``"sz_packed"`` cannot be forced, and anything else (a non-string
    included) is refused (``ValueError``, ``key`` names the setting)."""
    low = value.lower() if isinstance(value, str) else None
    if low in LAYOUT_KEY_VALUES:
        return low
    if low == "sz_packed":
        raise ValueError(
            '{} = "sz_packed" cannot be forced: the S_z-packed layout is chosen automatically '
            'when the input conserves S_z (no spin-flip Transfer entry, no S_z-changing '
            'interaction). Use "auto" (the default) or "dense".'.format(key))
    raise ValueError('{} must be "auto" or "dense", got {!r}'.format(key, value))


class BandSzCheck(NamedTuple):
    """Whether a band conserves S_z; ``entry = (R, (i, j), v)`` is the first
    spin-flip Transfer entry (``None`` when it conserves)."""
    conserving: bool
    entry: Optional[tuple]


def _transfer_key(key, norb_phys):
    """``((Rx, Ry, Rz), (i, j))`` of a Transfer key, indices checked."""
    try:
        R, (i, j) = key
        R = tuple(int(x) for x in R)
        i, j = int(i), int(j)
    except (TypeError, ValueError):
        raise ValueError("band_conserves_sz: a Transfer key must be ((Rx, Ry, Rz), (i, j)), "
                         "got {!r}".format(key)) from None
    nd = 2 * norb_phys
    if len(R) != 3 or not (0 <= i < nd and 0 <= j < nd):
        raise ValueError("band_conserves_sz: Transfer key {!r} is not ((Rx, Ry, Rz), (i, j)) "
                         "with 0 <= i, j < 2·norb_phys = {}".format(key, nd))
    return R, i, j


def band_conserves_sz(transfer, extern, norb_phys):
    """Whether the band of a spin-orbital run conserves S_z.

    ``transfer`` is the Transfer table ``{((Rx, Ry, Rz), (i, j)): v}`` in
    the interleaved spin-orbital index ``i = 2 orb + spin`` (0-based); the
    band conserves S_z iff every spin-off-diagonal entry (``i % 2 != j % 2``)
    is exactly ``0``. ``extern`` (the Extern table in physical orbital
    indices, or ``None``) is accepted and never breaks S_z: its operator
    ``coeff_extern H1 (x) sigma_z`` is spin-diagonal.

    Returns ``BandSzCheck(conserving, entry)``; ``entry = (R, (i, j), v)``
    is the first offending entry in ascending signed key ``(Rx, Ry, Rz, i,
    j)`` (``v`` as a complex number).

    This predicate alone decides whether the Green function is built in the
    canonical per-spin-sector form; it does not read the interaction or the
    ``so_bond_layout`` key. :func:`select_layout` adds the interaction
    records and the override to choose the layout of the bond objects."""
    norb_phys = int(norb_phys)
    bad = []
    for key, v in transfer.items():
        R, i, j = _transfer_key(key, norb_phys)
        if i % 2 != j % 2 and complex(v) != 0:
            bad.append((R + (i, j), complex(v)))
    if not bad:
        return BandSzCheck(True, None)
    k, v = min(bad, key=lambda e: e[0])
    return BandSzCheck(False, (k[:3], (k[3], k[4]), v))


def records_conserve_sz(compiled):
    """The first record of ``compiled.records`` with ``S_z(1) - S_z(2) +
    S_z(3) - S_z(4) != 0`` (spin-block modes: ``S_z = +1/2`` for ``X <
    norb_phys``, ``-1/2`` otherwise), or ``None`` when every record
    conserves S_z."""
    if not isinstance(compiled, CompiledInteraction):
        raise ValueError("records_conserve_sz: compiled must be a CompiledInteraction "
                         "(so_records.compile_interaction), got {}".format(
                             type(compiled).__name__))
    norb = int(compiled.norb_phys)
    for r in compiled.records:
        s = [1 - 2 * (int(x) // norb) for x in r["modes"]]      # 2 S_z
        if s[0] - s[1] + s[2] - s[3] != 0:
            return r
    return None


class InputSzCheck(NamedTuple):
    """Whether the input of a spin-orbital run conserves S_z
    (:func:`input_conserves_sz`): ``band`` is the :class:`BandSzCheck` of its
    Transfer table, ``record`` the first S_z-changing interaction record
    (:func:`records_conserve_sz`; ``None`` when every record conserves S_z,
    and not looked up when the band already breaks it)."""
    conserving: bool
    band: BandSzCheck
    record: Optional[dict]


def input_conserves_sz(transfer, extern, compiled, norb_phys):
    """Whether the whole input of a spin-orbital run conserves S_z: its band
    (:func:`band_conserves_sz` of ``transfer``, ``extern``) and every record
    of its compiled interaction ``compiled`` (:func:`records_conserve_sz`).
    The records are read only when the band conserves S_z. Returns
    :class:`InputSzCheck`. The one S_z rule of the input: the layout
    selection (:func:`select_layout`), the sector Dyson of the bond FLEX and
    the projection of a borrowed Green function all take it from here."""
    band = band_conserves_sz(transfer, extern, norb_phys)
    if not band.conserving:
        return InputSzCheck(False, band, None)
    record = records_conserve_sz(compiled)
    return InputSzCheck(record is None, band, record)


def select_layout(compiled, transfer_table, *, override):
    """The layout of the spin-orbital bond objects and its reason line.

    ``override`` is the ``so_bond_layout`` value (:func:`parse_layout_key`).
    Precedence: ``"dense"`` forces the dense layout; otherwise the first
    spin-flip Transfer entry (:func:`band_conserves_sz`), then the first
    S_z-changing interaction record (:func:`records_conserve_sz`), selects
    it; with neither the S_z-packed layout ``"sz_packed"`` is selected. The
    selection is exact: an entry of ``1e-14`` selects the dense layout.

    Returns ``(layout, reason)``; the caller logs ``reason`` at INFO."""
    forced = parse_layout_key(override, key="so_bond_layout") == "dense"
    if not isinstance(compiled, CompiledInteraction):
        raise ValueError("select_layout: compiled must be a CompiledInteraction "
                         "(so_records.compile_interaction), got {}".format(
                             type(compiled).__name__))
    if forced:
        return "dense", 'so bond layout: dense (reason: forced by so_bond_layout = "dense")'
    check = input_conserves_sz(transfer_table, None, compiled, compiled.norb_phys)
    if not check.band.conserving:
        R, (i, j), v = check.band.entry
        return "dense", ("so bond layout: dense (reason: spin-flip transfer entry R=({}, {}, {}) "
                         "({}, {}) = {!r})".format(R[0], R[1], R[2], i + 1, j + 1, complex(v)))
    rec = check.record
    if rec is not None:
        typ = str(rec["type"])
        if typ == "PairLift":
            return "dense", "so bond layout: dense (reason: PairLift declared)"
        return "dense", ("so bond layout: dense (reason: S_z-changing interaction record of "
                         "type {})".format(typ))
    return "sz_packed", _PACKED_REASON


# ---------------------------------------------------------------------------
# The canonical band Green function and borrowed Green functions
# ---------------------------------------------------------------------------

def _spin_halves(norb_phys):
    """The spin-up and spin-down slices of the spin-block index."""
    return slice(0, norb_phys), slice(norb_phys, 2 * norb_phys)


def _check_norb_phys(helper, norb_phys):
    if not _is_int(norb_phys) or int(norb_phys) < 1:
        raise ValueError("{}: norb_phys must be a positive integer, got {!r}".format(
            helper, norb_phys))
    return int(norb_phys)


def canonical_band_eigen(epsilon_k, norb_phys, *, conserving):
    """Eigen-decomposition of the spin-orbital band, per spin sector when the
    band conserves S_z.

    ``epsilon_k`` is the band ``(nd, nd, Nx, Ny, Nz)`` in the SPIN-BLOCK
    index (``X = s norb_phys + a``, ``nd = 2 norb_phys``), as
    ``eliashberg.so_solve._so_epsilon_k`` returns it. ``conserving`` must be the bool
    ``band_conserves_sz(...).conserving`` of the run's Transfer table; it
    alone decides the construction (the ``so_bond_layout`` is never read).

    * ``conserving = True``: the spin-up and spin-down blocks are
      diagonalized separately and assembled with structural zeros between
      them, so a Green function built from the result has exactly zero
      S_z-off-sector entries. Per k the ``nd`` eigenvalues are put in
      ascending order by a stable sort (ties keep spin up before spin down)
      with the matching column permutation of the eigenvectors, the order
      of ``eliashberg.band._calc_eigenvalues``. A band with a nonzero S_z-off-sector
      entry is refused: the table conserves S_z, so the array is not in the
      spin-block order (an interleaved ``2 orb + spin`` array, for example);
      a non-finite band is refused as such first.
    * ``conserving = False``: the full diagonalization of
      ``eliashberg.band._calc_eigenvalues`` (the same arithmetic).

    Returns ``(eigenvalues (Nx, Ny, Nz, nd), eigenvectors (Nx, Ny, Nz, nd,
    nd))``; ``eigenvectors[..., :, i]`` belongs to ``eigenvalues[..., i]``."""
    norb_phys = _check_norb_phys("canonical_band_eigen", norb_phys)
    if not isinstance(conserving, (bool, np.bool_)):
        raise ValueError("canonical_band_eigen: conserving must be a bool (band_conserves_sz("
                         "...).conserving), got {}".format(type(conserving).__name__))
    eps = np.asarray(epsilon_k)
    if eps.ndim != 5 or eps.shape[0] != eps.shape[1]:
        raise ValueError("canonical_band_eigen: epsilon_k must have shape (nd, nd, Nx, Ny, Nz), "
                         "got {}".format(eps.shape))
    nd = 2 * norb_phys
    if eps.shape[0] != nd:
        raise ValueError("canonical_band_eigen: epsilon_k has nd = {}, expected 2 * norb_phys "
                         "= {}".format(eps.shape[0], nd))
    batch = eps.transpose(2, 3, 4, 0, 1)
    if not conserving:
        return np.linalg.eigh(batch)
    if not np.all(np.isfinite(batch)):
        raise ValueError("canonical_band_eigen: epsilon_k has non-finite entries")
    up, dn = _spin_halves(norb_phys)
    off = max(float(np.max(np.abs(batch[..., up, dn]))),
              float(np.max(np.abs(batch[..., dn, up]))))
    if off != 0.0:
        raise ValueError(
            "canonical_band_eigen: epsilon_k has S_z-off-sector entries (max %.3e) in the "
            "spin-block reading although the Transfer table conserves S_z (is it in the "
            "interleaved order?)" % off)
    w_up, v_up = np.linalg.eigh(batch[..., up, up])
    w_dn, v_dn = np.linalg.eigh(batch[..., dn, dn])
    values = np.concatenate([w_up, w_dn], axis=-1)
    vectors = np.zeros(batch.shape, dtype=np.result_type(v_up, v_dn))
    vectors[..., up, up] = v_up
    vectors[..., dn, dn] = v_dn
    order = np.argsort(values, axis=-1, kind="stable")
    values = np.take_along_axis(values, order, axis=-1)
    vectors = np.take_along_axis(vectors, order[..., None, :], axis=-1)
    return values, vectors


def _green_view(helper, G, norb_phys, axes):
    """``G`` with its two spin-orbital axes moved last (a view)."""
    norb_phys = _check_norb_phys(helper, norb_phys)
    G = np.asarray(G)
    try:
        a, b = axes
        if not (_is_int(a) and _is_int(b) and -G.ndim <= a < G.ndim and -G.ndim <= b < G.ndim):
            raise ValueError
    except (TypeError, ValueError):
        raise ValueError("{}: axes must be two axes of the {}-dimensional Green function, got "
                         "{!r}".format(helper, G.ndim, axes)) from None
    a, b = int(a) % G.ndim, int(b) % G.ndim
    if a == b:
        raise ValueError("{}: axes must be two different axes, got {!r}".format(helper, axes))
    view = np.moveaxis(G, (a, b), (-2, -1))
    nd = 2 * norb_phys
    if view.shape[-2:] != (nd, nd):
        raise ValueError("{}: the spin-orbital axes {!r} have lengths {}, expected 2 * norb_phys "
                         "= {}".format(helper, tuple(axes), view.shape[-2:], nd))
    return view, norb_phys


def green_leak(G, norb_phys, *, axes=(-2, -1)):
    """``max |G_off-sector| / max |G|`` of a spin-block Green function (``0``
    when ``G`` is zero; ``nan`` when ``G`` has a non-finite entry). ``axes``
    are its two spin-orbital axes; the off-sector entries are those between
    the spin-up and spin-down halves."""
    view, norb_phys = _green_view("green_leak", G, norb_phys, axes)
    up, dn = _spin_halves(norb_phys)
    scale = float(np.max(np.abs(view))) if view.size else 0.0
    if not np.isfinite(scale):
        return float("nan")
    if scale == 0.0:
        return 0.0
    off = max(float(np.max(np.abs(view[..., up, dn]))), float(np.max(np.abs(view[..., dn, up]))))
    return off / scale


def project_green_sectors(G, norb_phys, *, axes=(-2, -1)):
    """A copy of the spin-block Green function ``G`` with its S_z-off-sector
    entries set to exact zeros (``axes``: its two spin-orbital axes)."""
    out = np.array(G, copy=True)
    view, norb_phys = _green_view("project_green_sectors", out, norb_phys, axes)
    up, dn = _spin_halves(norb_phys)
    view[..., up, dn] = 0
    view[..., dn, up] = 0
    return out


def project_borrowed_green(G, *, norb_phys, source, axes=(-2, -1)):
    """The Green function a run that conserves S_z uses for a borrowed
    spin-block Green function ``G`` (read from ``source``), and its leak.

    With ``leak = green_leak(G)``:

    * ``leak = 0``: ``G`` itself is used;
    * ``0 < leak <= 1e-12``: numerical leakage from a non-canonical
      producer; ``project_green_sectors(G)`` is used and one WARNING gives
      the measured leak;
    * ``leak > 1e-12`` (or a non-finite ``G``): refused, the Green function
      was produced from a different Hamiltonian.

    Returns ``(green_used, leak)``. The helper checks and projects only:
    comparing the file's recorded digest and recording the digest of
    ``green_used`` stay with the caller."""
    leak = green_leak(G, norb_phys, axes=axes)
    if not np.isfinite(leak):
        raise ValueError("the Green function '%s' has non-finite entries" % (source,))
    if leak == 0.0:
        return G, leak
    if leak <= _LEAK_NUMERICAL:
        logger.warning(
            "the Green function '%s' has S_z-off-sector entries at the round-off level (leak = "
            "max off-sector |G| / max |G| = %.3e <= 1e-12: numerical leakage from a "
            "non-canonical producer); they are projected to exact zeros", source, leak)
        return project_green_sectors(G, norb_phys, axes=axes), leak
    raise ValueError(
        "the Green function '%s' breaks S_z (leak = max off-sector |G| / max |G| = %.3e > "
        "1e-12) although this run's input conserves S_z; it was produced from a different "
        "Hamiltonian. Regenerate it from this run's input." % (source, leak))


# ---------------------------------------------------------------------------
# S_z sectors: the sector map and packed arrays
# ---------------------------------------------------------------------------

#: the ph sectors in storage order, their sigma values and the pp sectors
SECTOR_ORDER = ("0", "+1", "-1")
_SIGMAS = (0, 1, -1)
_PP_ORDER = (1, 0, -1)
#: consumers of the sector map; each reads it only through :func:`_consumer_map`
_MAP_CONSUMERS = ("gamma_packer", "gamma_p", "store_scatter", "dress_sectors", "w_cross",
                  "kernel_gather")
_LEAK_NUMERICAL = 1e-12


class SectorCross(NamedTuple):
    """A cross-sector slot permutation onto one target sector: target local
    position ``i`` reads local position ``perm[i]`` of sector ``source``
    (a sigma value)."""
    source: int
    perm: np.ndarray


class PPGather(NamedTuple):
    """The gather table of one pp sector (``n_p`` gap pairs): for output
    pair ``i = (A, D)`` and input pair ``j = (B, C)``, ``sector[i, j]`` is
    the ph sector (sigma) of ``S_z(A) - S_z(B)`` (equal to that of
    ``S_z(C) - S_z(D)``), ``row_local[a, i, j]`` the local position of slot
    ``(a; A, B)`` and ``col_local[b, i, j]`` that of ``(b; C, D)`` in it."""
    sector: np.ndarray
    row_local: np.ndarray
    col_local: np.ndarray


@dataclass(frozen=True, eq=False)
class SectorMap:
    """Every index map of the S_z-sector packed layout of code-slot arrays.

    Built (and validated) by :func:`sz_sector_map`; the record itself does
    not validate. All arrays are read-only.

    The ph sector of a code slot ``(m; x, y)`` (spin-block modes, ``S_z =
    +1/2`` for ``x < norb_phys``) is ``sigma = S_z(x) - S_z(y)``; an
    S_z-conserving two-body object is block diagonal in it.

    Fields
    ------
    B, nd, norb_phys, ND : int
        Channels, modes ``nd = 2 norb_phys``, ``ND = B nd**2``.
    sector_order : ``("0", "+1", "-1")``; sigmas : ``(0, 1, -1)``
        The storage order of the sectors. A sigma value used as a Python
        index of a 3-sequence in this order addresses its sector.
    sizes : (3,) tuple of int
        ``(2 B norb_phys**2, B norb_phys**2, B norb_phys**2)``.
    offsets : int64 (4,)
        Sector ``s`` (a storage POSITION) occupies
        ``index[offsets[s]:offsets[s + 1]]``. Never index ``offsets`` with a
        sigma value; use ``s = sigmas.index(sigma)``.
    index : int64 (ND,)
        The dense slot ``I = m nd**2 + x nd + y`` of every packed position,
        sectors concatenated, ascending within a sector.
    sector_of : int8 (ND,); local : int64 (ND,)
        Per dense slot: its sigma and its position within its sector.
    pb_cross : 3 :class:`SectorCross`, per target sector
        ``P_B`` (``(m; x, y) -> (m; y, x)``, sigma -> -sigma):
        ``P_B(M)@t = M@source[perm][:, perm]``.
    gp_cross : 3 :class:`SectorCross`, per target sector
        The exchange-image slot map ``(m; x, y) -> (reverse[m]; y, x)``.
    pp_order : ``(1, 0, -1)``
        The pp sectors ``p = S_z(b) + S_z(c)`` of a gap pair ``(b, c)``.
    pp_pairs : 3 int64 arrays, per pp sector
        Ascending flat pairs ``b nd + c``; sizes ``norb_phys**2``,
        ``2 norb_phys**2``, ``norb_phys**2``.
    pp_gather : 3 :class:`PPGather`, per pp sector
        ``V^p_{ab}[i, j] = V@sector[i, j][row_local[a, i, j],
        col_local[b, i, j]]``.
    """

    B: int
    nd: int
    norb_phys: int
    ND: int
    sector_order: tuple
    sigmas: tuple
    sizes: tuple
    offsets: np.ndarray
    index: np.ndarray
    sector_of: np.ndarray
    local: np.ndarray
    pb_cross: tuple
    gp_cross: tuple
    pp_order: tuple
    pp_pairs: tuple
    pp_gather: tuple


def _consumer_map(name, sector_map):
    """The sector map as consumer ``name`` reads it (the identity). Every
    packed consumer obtains its map here, so one consumer's reading can be
    replaced in isolation."""
    if name not in _MAP_CONSUMERS:
        raise ValueError("_consumer_map: unknown consumer {!r}, expected one of {}".format(
            name, _MAP_CONSUMERS))
    return sector_map


def _sector_reverse(topo, nd):
    if not (_is_int(nd) and not isinstance(nd, bool) and int(nd) > 0 and int(nd) % 2 == 0):
        raise ValueError("sz_sector_map: nd must be a positive even integer "
                         "(nd = 2*norb_phys), got {!r}".format(nd))
    rev = np.asarray(topo.reverse)
    B = rev.shape[0] if rev.ndim == 1 else -1
    ok = (rev.ndim == 1 and B >= 1 and np.issubdtype(rev.dtype, np.integer)
          and bool(np.all((rev >= 0) & (rev < B))))
    if ok:
        rev = rev.astype(np.int64)
        ok = bool(np.all(rev[rev] == np.arange(B)))
    if not ok:
        raise ValueError("sz_sector_map: topo.reverse must be an integer (B,) involution with "
                         "entries in [0, B), got {}".format(rev.tolist()))
    return int(nd), rev


def sz_sector_map(topo, nd):
    """The :class:`SectorMap` of the code slots of a bond set.

    ``topo`` carries ``reverse`` (``(B,)``, an involution; a
    ``BondTopology``, a geometry or a namespace); ``nd = 2 norb_phys``.
    Cached by content ``(B, nd, reverse)``: equal inputs return the same
    object."""
    nd, rev = _sector_reverse(topo, nd)
    return _build_sector_map(int(rev.shape[0]), nd, rev.tobytes())


@functools.lru_cache(maxsize=64)
def _build_sector_map(B, nd, rev_bytes):
    rev = np.frombuffer(rev_bytes, dtype=np.int64)
    norb = nd // 2
    npair = nd * nd
    ND = B * npair
    two_sz = np.where(np.arange(nd) < norb, 1, -1)            # 2 S_z per mode
    pair_sigma = ((two_sz[:, None] - two_sz[None, :]) // 2).reshape(npair)
    slot_sigma = np.tile(pair_sigma, B)                         # per dense slot
    lists = [np.flatnonzero(slot_sigma == s).astype(np.int64) for s in _SIGMAS]
    sizes = tuple(int(len(l)) for l in lists)
    offsets = np.concatenate(([0], np.cumsum(sizes))).astype(np.int64)
    index = np.concatenate(lists).astype(np.int64)
    sector_of = slot_sigma.astype(np.int8)
    local = np.empty(ND, dtype=np.int64)
    for l in lists:
        local[l] = np.arange(len(l), dtype=np.int64)

    m = index // npair
    x, y = np.divmod(index % npair, nd)
    swapped = m * npair + y * nd + x                            # (m; y, x)
    crossed = rev[m] * npair + y * nd + x                       # (rev m; y, x)

    def cross(target_slots):
        out = []
        for s, sigma in enumerate(_SIGMAS):
            seg = target_slots[offsets[s]:offsets[s + 1]]
            out.append(SectorCross(-sigma, _readonly(local[seg].copy())))
        return tuple(out)

    pp_pairs, pp_gather = [], []
    pair_p = ((two_sz[:, None] + two_sz[None, :]) // 2).reshape(npair)
    chan = np.arange(B, dtype=np.int64)[:, None, None] * npair
    for p in _PP_ORDER:
        pairs = np.flatnonzero(pair_p == p).astype(np.int64)
        A, D = np.divmod(pairs, nd)                             # output pair i = (A, D)
        Bm, C = np.divmod(pairs, nd)                            # input pair j = (B, C)
        row = A[:, None] * nd + Bm[None, :]                     # pair (A, B) per (i, j)
        col = C[None, :] * nd + D[:, None]                      # pair (C, D) per (i, j)
        pp_pairs.append(_readonly(pairs))
        pp_gather.append(PPGather(_readonly(pair_sigma[row].astype(np.int8)),
                                  _readonly(local[chan + row[None]]),
                                  _readonly(local[chan + col[None]])))

    return SectorMap(B=B, nd=nd, norb_phys=norb, ND=ND, sector_order=SECTOR_ORDER,
                     sigmas=_SIGMAS, sizes=sizes, offsets=_readonly(offsets),
                     index=_readonly(index), sector_of=_readonly(sector_of),
                     local=_readonly(local), pb_cross=cross(swapped), gp_cross=cross(crossed),
                     pp_order=_PP_ORDER, pp_pairs=tuple(pp_pairs), pp_gather=tuple(pp_gather))


def _sector_blocks(dense, sector_map):
    """The diagonal sector blocks of a dense ``(..., ND, ND)`` code-slot
    array (fresh, C-contiguous complex128) and ``max|off-sector|`` (``0.0``
    when every off-sector entry is exactly 0; ``nan`` when one is not
    finite)."""
    sector_of = sector_map.sector_of
    blocks, off_max = [], 0.0
    for s, sigma in enumerate(sector_map.sigmas):
        idx = sector_map.index[sector_map.offsets[s]:sector_map.offsets[s + 1]]
        rows = np.take(dense, idx, axis=-2)
        if off_max == off_max:                          # not yet nan
            off = np.take(rows, np.flatnonzero(sector_of != sigma), axis=-1)
            if off.size and np.any(off != 0):
                v = float(np.max(np.abs(off)))
                off_max = max(off_max, v) if np.isfinite(v) else float("nan")
        blocks.append(np.ascontiguousarray(np.take(rows, idx, axis=-1), dtype=np.complex128))
    return blocks, off_max


def _leak_refusal(source, off_max, scale):
    """The refusal of a dense array with nonzero S_z-off-sector entries:
    ``leak = off_max / scale`` (``max|off-sector| / max|X|``; ``nan`` when
    either is not finite), classified "numerical leakage from a
    non-canonical producer" for ``leak <= 1e-12`` and "incompatible
    Hamiltonian" above (and for ``nan``)."""
    leak = off_max / scale if np.isfinite(scale) else float("nan")
    cls_text = ("numerical leakage from a non-canonical producer"
                if leak <= _LEAK_NUMERICAL else
                "incompatible Hamiltonian (produced from a different, S_z-breaking input)")
    return ValueError(
        "'%s' is dense with nonzero S_z-off-sector entries (measured leak = %.3e; "
        "packing requires exactly 0) although this run conserves S_z: %s. "
        "Regenerate it with this version." % (source, leak, cls_text))


def _block_name(s):
    return SECTOR_ORDER[s] if 0 <= s < len(SECTOR_ORDER) else str(s)


@dataclass(frozen=True, eq=False)
class PackedArrays:
    """A code-slot array in the S_z-sector packed layout.

    ``blocks`` holds the three diagonal sector blocks in the order
    ``sector_map.sector_order``; block ``s`` has shape ``lead_shape +
    (sizes[s], sizes[s])`` and is complex128. The constructor checks these
    invariants (``ValueError`` naming the first violation) and keeps the
    given arrays as they are.

    Ownership: the blocks are fresh allocations only when the object comes
    from :meth:`zeros` or :meth:`from_dense`. Packed arrays handed out by a
    block store hold VIEWS of the store's slots: writes through them reach
    the store, and they must not be used once the slot is released (not
    enforced: the views keep the memory alive but no longer belong to the
    store).
    :meth:`to_dense` always returns a new array (unless ``out`` is given).
    """

    sector_map: SectorMap
    blocks: tuple

    def __post_init__(self):
        sm = self.sector_map
        if not isinstance(sm, SectorMap):
            raise ValueError("PackedArrays: sector_map must be a SectorMap, got {}".format(
                type(sm).__name__))
        if tuple(sm.sector_order) != SECTOR_ORDER:
            raise ValueError("PackedArrays: sector_map.sector_order must be {!r}, got {!r}"
                             .format(SECTOR_ORDER, sm.sector_order))
        if tuple(sm.sigmas) != _SIGMAS:
            raise ValueError("PackedArrays: sector_map.sigmas must be {!r}, got {!r}"
                             .format(_SIGMAS, sm.sigmas))
        if len(sm.sizes) != 3:
            raise ValueError("PackedArrays: sector_map.sizes must have 3 entries, got {!r}"
                             .format(sm.sizes))
        blocks = self.blocks
        if not isinstance(blocks, tuple) or len(blocks) != 3:
            got = ("{} blocks".format(len(blocks)) if isinstance(blocks, tuple)
                   else type(blocks).__name__)
            raise ValueError("PackedArrays: blocks must be a tuple of exactly 3 arrays "
                             "(sectors '0', '+1', '-1'), got {}".format(got))
        lead0 = xp0 = None
        for s, b in enumerate(blocks):
            name = _block_name(s)
            if not _is_array(b) or b.dtype != np.complex128:
                got = str(b.dtype) if _is_array(b) else type(b).__name__
                raise ValueError("PackedArrays: block {} (sector '{}') must be a complex128 "
                                 "ndarray, got {}".format(s, name, got))
            xp = _bk.array_module_of(b)
            if xp0 is None:
                xp0 = xp
            elif xp is not xp0:
                raise ValueError("PackedArrays: blocks on different array modules ({}, {})"
                                 .format(_module_name(xp0), _module_name(xp)))
            n = int(sm.sizes[s])
            if b.ndim < 2 or b.shape[-2:] != (n, n):
                raise ValueError("PackedArrays: block {} (sector '{}') must end in shape "
                                 "({}, {}), got shape {}".format(s, name, n, n, b.shape))
            if lead0 is None:
                lead0 = b.shape[:-2]
            elif b.shape[:-2] != lead0:
                raise ValueError("PackedArrays: block {} (sector '{}') has leading shape {}, "
                                 "block 0 has {}".format(s, name, b.shape[:-2], lead0))

    @classmethod
    def zeros(cls, sector_map, lead_shape, xp=np):
        """Fresh zero blocks of leading shape ``lead_shape`` on the array
        module ``xp`` (numpy or CuPy)."""
        lead = tuple(int(n) for n in lead_shape)
        return cls(sector_map, tuple(xp.zeros(lead + (n, n), dtype=np.complex128)
                                     for n in sector_map.sizes))

    @classmethod
    def from_dense(cls, dense, sector_map, *, source):
        """Pack a dense ``(..., ND, ND)`` code-slot array (fresh blocks).

        The off-sector entries must be exactly zero; otherwise the array is
        refused with the measured leak ``max|off-sector| / max|dense|`` and
        its classification (``<= 1e-12``: numerical leakage from a
        non-canonical producer; above: an incompatible Hamiltonian).
        ``source`` names the array in the message."""
        if not isinstance(sector_map, SectorMap):
            raise ValueError("PackedArrays.from_dense: sector_map must be a SectorMap, got "
                             "{}".format(type(sector_map).__name__))
        dense = np.asarray(dense)
        ND = sector_map.ND
        if dense.ndim < 2 or dense.shape[-2:] != (ND, ND):
            raise ValueError("PackedArrays.from_dense: '{}' must end in shape (ND, ND) = "
                             "({}, {}), got shape {}".format(source, ND, ND, dense.shape))
        blocks, off_max = _sector_blocks(dense, sector_map)
        if off_max != 0.0:
            raise _leak_refusal(source, off_max, float(np.max(np.abs(dense))))
        return cls(sector_map, tuple(blocks))

    def __getitem__(self, sigma):
        """The block of sector ``sigma``: ``0``, ``+1``, ``-1`` or ``"0"``,
        ``"+1"``, ``"-1"``."""
        sm = self.sector_map
        if isinstance(sigma, str) and sigma in sm.sector_order:
            return self.blocks[sm.sector_order.index(sigma)]
        if type(sigma) is int and sigma in sm.sigmas:
            return self.blocks[sm.sigmas.index(sigma)]
        raise KeyError("PackedArrays: sector must be 0, +1, -1 or '0', '+1', '-1', got "
                       "{!r}".format(sigma))

    @property
    def xp(self):
        """The array module of the blocks (numpy or CuPy; one for all three)."""
        return _bk.array_module_of(self.blocks[0])

    @property
    def lead_shape(self):
        return tuple(self.blocks[0].shape[:-2])

    @property
    def nbytes(self):
        return int(sum(b.nbytes for b in self.blocks))

    def to_dense(self, out=None):
        """The dense ``lead_shape + (ND, ND)`` array (off-sector zeros) on the
        module of the blocks; a new array, or ``out`` (complex128, that
        shape, that module) overwritten and returned."""
        sm = self.sector_map
        xp = self.xp
        shape = self.lead_shape + (sm.ND, sm.ND)
        if out is None:
            out = xp.zeros(shape, dtype=np.complex128)
        else:
            if not _is_array(out) or _bk.array_module_of(out) is not xp \
                    or out.dtype != np.complex128 or out.shape != shape:
                raise ValueError("PackedArrays.to_dense: out must be a complex128 array of "
                                 "shape {}, got {} {}".format(
                                     shape, getattr(out, "dtype", type(out).__name__),
                                     getattr(out, "shape", None)))
            out[...] = 0
        for s, b in enumerate(self.blocks):
            if xp is np:
                idx = sm.index[sm.offsets[s]:sm.offsets[s + 1]]
            else:
                idx = _device_index(xp, sm, ("sector_index", s),
                                    lambda: sm.index[sm.offsets[s]:sm.offsets[s + 1]])
            out[..., idx[:, None], idx] = b
        return out


def _is_device(a):
    """Whether ``a`` is a CuPy array (its type lives in a ``cupy`` module)."""
    return type(a).__module__.split(".")[0] == "cupy"


def _is_array(a):
    """Whether ``a`` is a numpy or a CuPy array."""
    return isinstance(a, np.ndarray) or _is_device(a)


def _shape_of(a):
    """The shape of a host or device array as a tuple (``np.shape`` on the
    host: it also takes nested sequences; ``a.shape`` on the device, where
    numpy functions must not be called)."""
    return tuple(a.shape) if _is_device(a) else tuple(np.shape(a))


def _is_cupy(xp):
    """Whether ``xp`` is the CuPy module of the backend
    (``backend._import_cupy``; a test fake when one is patched in).

    This is the one caller of the private ``backend._import_cupy`` outside
    ``backend.py`` (``backend.array_module_of`` goes through it too, and it
    is the hook the test fakes patch): a refactor of the backend must keep
    it, or this check would refuse the real CuPy module."""
    if xp is np:
        return False
    try:
        return _bk._import_cupy() is xp
    except Exception:                    # noqa: BLE001 - no CuPy: not CuPy
        return False


#: device copies of host index arrays, per sector map:
#: ``{sector_map: {key: (xp, device id, device array)}}``. An entry is
#: dropped by :func:`release_device_indices` (the spin-orbital bond FLEX
#: device context calls it when the solve releases its device arrays), or
#: with its (lru-cached) sector map
_DEVICE_INDEX = weakref.WeakKeyDictionary()


def _device_id(xp):
    """The current device of the array module ``xp`` (``None`` when the
    module does not say, e.g. a test double)."""
    try:
        return int(xp.cuda.runtime.getDevice())
    except Exception:                    # noqa: BLE001 - no device notion
        return None


def _device_index(xp, sector_map, key, make, dtype=np.int64):
    """The device copy on ``xp`` of the host index array ``make()`` (as
    ``dtype``: int64, or bool for a mask) of ``sector_map`` named ``key``;
    transferred once per (map, module, current device, key)."""
    per_map = _DEVICE_INDEX.setdefault(sector_map, {})
    dev = _device_id(xp)
    hit = per_map.get(key)
    if hit is not None and hit[0] is xp and hit[1] == dev:
        return hit[2]
    arr = xp.asarray(np.ascontiguousarray(make(), dtype=dtype))
    per_map[key] = (xp, dev, arr)
    return arr


def release_device_indices(xp):
    """Drop every cached device index array of the array module ``xp`` (all
    sector maps); the next use transfers it again. Returns the bytes
    dropped. The cache is process-wide: a second solve running in the same
    process at the same time would transfer its index arrays again, outside
    its own ``device_bookkeeping`` row (correct, the arrays are rebuilt
    lazily, but not accounted for)."""
    dropped = 0
    for per_map in list(_DEVICE_INDEX.values()):
        for key in [k for k, hit in per_map.items() if hit[0] is xp]:
            dropped += int(per_map.pop(key)[2].nbytes)
    return dropped


def on_module(arr, xp):
    """``arr`` (a dense array or :class:`PackedArrays`) on the array module
    ``xp``: unchanged when it is already there, else a copy through
    ``backend.to_device`` (block by block for a packed array)."""
    if isinstance(arr, PackedArrays):
        if arr.xp is xp:
            return arr
        return PackedArrays(arr.sector_map, tuple(_bk.to_device(b, xp) for b in arr.blocks))
    return _bk.to_device(arr, xp)


# ---------------------------------------------------------------------------
# Archive members of the packed layout
# ---------------------------------------------------------------------------

_LAYOUT_SET = "'dense' or 'sz_packed'"
_MAP_MEMBERS = ("sz_sector_order", "sz_sector_offsets", "sz_sector_index")


def sector_map_members(sector_map):
    """The archive members that declare the slot layout.

    ``None`` (dense layout): ``{"block_layout": "dense"}``. A
    :class:`SectorMap` (packed layout): ``block_layout = "sz_packed"``
    (``<U16``), ``sz_sector_order`` (``<U2 (3,)``, ``["0", "+1", "-1"]``),
    ``sz_sector_offsets`` (int64 ``(4,)``, cumulative sector sizes) and
    ``sz_sector_index`` (int64 ``(ND,)``, the dense slot ``I = m nd**2 + A nd
    + C`` of every packed position). The arrays are fresh copies."""
    if sector_map is None:
        return {"block_layout": np.array("dense", dtype="<U16")}
    if not isinstance(sector_map, SectorMap):
        raise ValueError("sector_map_members: sector_map must be a SectorMap or None, got "
                         "{}".format(type(sector_map).__name__))
    return {"block_layout": np.array("sz_packed", dtype="<U16"),
            "sz_sector_order": np.array(sector_map.sector_order, dtype="<U2"),
            "sz_sector_offsets": np.array(sector_map.offsets, dtype=np.int64),
            "sz_sector_index": np.array(sector_map.index, dtype=np.int64)}


def _packed_key(name, sector):
    return "{}@{}".format(name, sector)


def packed_members(name, packed):
    """The members ``<name>@0``, ``<name>@+1``, ``<name>@-1`` of a
    :class:`PackedArrays` (its blocks, in sector order, not copied)."""
    if not isinstance(name, str) or not name or "@" in name:
        raise ValueError("packed_members: name must be a non-empty string without '@', got "
                         "{!r}".format(name))
    if not isinstance(packed, PackedArrays):
        raise ValueError("packed_members: packed must be a PackedArrays, got {}".format(
            type(packed).__name__))
    return {_packed_key(name, s): b for s, b in zip(packed.sector_map.sector_order,
                                                    packed.blocks)}


def _render(value):
    """A stored or expected entry as printed in a refusal: strings quoted,
    numbers as they are."""
    if isinstance(value, (str, np.str_)):
        return repr(str(value))
    if isinstance(value, np.generic):
        return str(value.item())
    return str(value)


def _member_values(arr, expected_dtype):
    """``arr`` comparable by value with a map member of ``expected_dtype``,
    or ``None`` when its dtype cannot hold such values: an integer member
    accepts any signed or unsigned integer dtype (cast to int64; an
    unsigned value above the int64 range is refused), a unicode member any
    width and byte order (compared as stored, never truncated). Float,
    complex, bool, object and bytes members are refused."""
    want = np.dtype(expected_dtype).kind
    kind = arr.dtype.kind
    if want == "i" and kind in "iu":
        if kind == "u" and arr.size and int(arr.max()) > np.iinfo(np.int64).max:
            return None
        return arr.astype(np.int64, copy=False)
    if want == "U" and kind == "U":
        return arr
    return arr if arr.dtype == expected_dtype else None


def _first_difference(stored, expected):
    """``(position, stored, expected)`` (rendered) of the first difference
    between a stored member (``None`` when absent) and the expected 1-D
    array, or ``None`` when they are equal (by value: see
    :func:`_member_values`). Sentinels: an absent member is ``missing`` at
    position 0; a dtype that cannot hold the values or a wrong shape is
    ``dtype <dt>`` or ``shape <shape>`` on both sides at position 0; a
    stored member shorter
    than the map (with an equal common part) is ``end of member`` at the
    first missing position, a longer one is ``end of map`` on the expected
    side at the first extra position."""
    if stored is None:
        return 0, "missing", _render(expected[0])
    arr = _member_values(np.asarray(stored), expected.dtype)
    if arr is None:
        arr = np.asarray(stored)
        return 0, "dtype {}".format(arr.dtype), "dtype {}".format(expected.dtype)
    if arr.ndim != 1:
        return 0, "shape {}".format(arr.shape), "shape {}".format(expected.shape)
    n = min(arr.shape[0], expected.shape[0])
    differ = np.flatnonzero(arr[:n] != expected[:n])
    if differ.size:
        i = int(differ[0])
        return i, _render(arr[i]), _render(expected[i])
    if arr.shape[0] < expected.shape[0]:
        return n, "end of member", _render(expected[n])
    if arr.shape[0] > expected.shape[0]:
        return n, _render(arr[n]), "end of map"
    return None


def _stored_layout(data):
    """``block_layout`` of an archive as a ``str``, or ``None`` when it is
    absent or not a unicode scalar."""
    if "block_layout" not in data:
        return None
    v = np.asarray(data["block_layout"])
    return str(v[()]) if v.ndim == 0 and v.dtype.kind == "U" else None


def _layout_text(data):
    """The stored ``block_layout`` as printed in a refusal: ``missing``, the
    value (strings quoted) or ``shape <shape>`` for a non-scalar."""
    if "block_layout" not in data:
        return "missing"
    v = np.asarray(data["block_layout"])
    return _render(v[()]) if v.ndim == 0 else "shape {}".format(v.shape)


def check_sector_map_members(data, B, nd, *, file, producer_label):
    """Validate the layout members of an archive ``data`` (a mapping, e.g.
    an ``np.load`` result) against ``B`` channels (``len(delta_r)``) and
    ``nd = 2 norb_phys`` modes; return the layout, ``"dense"`` or
    ``"sz_packed"``.

    For ``"sz_packed"`` the members ``sz_sector_order``,
    ``sz_sector_offsets`` and ``sz_sector_index`` must equal, in shape and
    every entry, the map recomputed from ``(B, nd)`` (it does not depend on
    ``reverse``); the comparison is by value -- any integer dtype for the
    integer members, any unicode width or byte order for
    ``sz_sector_order``, while a float, complex, bool, object or bytes
    member is refused as a dtype. The first difference is refused as

        '<file>' is malformed or truncated: <member> differs from the map
        of (B = <B>, nd = <nd>) at position <i> (<stored> vs <expected>).
        Regenerate it with <producer_label>.

    with these positions and values: an entry that differs is reported at
    its position, strings quoted; an absent member is ``missing`` at
    position 0; a wrong dtype or shape is ``dtype <dt>`` / ``shape
    <shape>`` on both sides at position 0; a truncated member is ``end of
    member`` at its first missing position and a longer one ``end of map``
    (expected side) at its first extra position. ``block_layout`` absent or
    outside the set is reported at position 0 against ``'dense' or
    'sz_packed'`` (``missing``, or the stored value)."""
    if not (_is_int(B) and not isinstance(B, bool) and int(B) > 0):
        raise ValueError("check_sector_map_members: B must be a positive integer, got "
                         "{!r}".format(B))
    B = int(B)
    sm = sz_sector_map(types.SimpleNamespace(reverse=np.arange(B, dtype=np.int64)), nd)

    def malformed(member, i, stored, expected):
        return ValueError(
            "'{}' is malformed or truncated: {} differs from the map of (B = {}, nd = {}) at "
            "position {} ({} vs {}). Regenerate it with {}.".format(
                file, member, B, sm.nd, i, stored, expected, producer_label))

    layout = _stored_layout(data)
    if layout not in LAYOUTS:
        raise malformed("block_layout", 0, _layout_text(data), _LAYOUT_SET)
    if layout == "dense":
        return layout
    expected = sector_map_members(sm)
    for member in _MAP_MEMBERS:
        diff = _first_difference(data[member] if member in data else None, expected[member])
        if diff is not None:
            raise malformed(member, *diff)
    return layout


def _member(data, key, file):
    if key not in data:
        raise ValueError("read_slot_member: '{}' has no member '{}'".format(file, key))
    return np.asarray(data[key])


def _dense_member(data, name, file, ND):
    """The dense code-slot member ``name`` of ``data``: a complex128 array (either
    byte order; returned native) ending in a square ``(ND, ND)`` pair, ``ND``
    taken from the run's sector map when one is given."""
    dense = _member(data, name, file)
    if not (isinstance(dense, np.ndarray) and dense.dtype.kind == "c"
            and dense.dtype.itemsize == 16):
        raise ValueError("read_slot_member: '{}' of '{}' must be a complex128 array, got "
                         "{}".format(name, file, getattr(dense, "dtype", type(dense).__name__)))
    if ND is None:
        if dense.ndim < 2 or dense.shape[-1] != dense.shape[-2]:
            raise ValueError("read_slot_member: '{}' of '{}' must end in a square (ND, ND) "
                             "pair, got shape {}".format(name, file, dense.shape))
    elif dense.ndim < 2 or dense.shape[-2:] != (ND, ND):
        raise ValueError("read_slot_member: '{}' of '{}' must end in shape (ND, ND) = ({}, {}), "
                         "got shape {}".format(name, file, ND, ND, dense.shape))
    return dense.astype(np.complex128, copy=False)      # native byte order


def read_slot_member(data, name, *, want, sector_map, file):
    """The code-slot member ``name`` of an archive ``data`` in the layout
    ``want`` (``"dense"``: an ndarray ``(..., ND, ND)``; ``"sz_packed"``: a
    :class:`PackedArrays` on ``sector_map``).

    The archive's layout members must have passed
    :func:`check_sector_map_members`; a packed file must in addition carry
    exactly the index map of ``sector_map``.

    * Same layout: the stored arrays (a dense member checked to be complex128,
      ending in (ND, ND), and returned in native byte order).
    * Packed file, dense consumer: expanded slice by slice along the first
      axis; off-sector entries are exactly 0.
    * Dense file, packed consumer: packed slice by slice; every off-sector
      entry must be exactly 0. Otherwise the file is refused with the leak
      of the whole member, ``max|off-sector| / max|member|``, and its
      classification (``<= 1e-12``: numerical leakage from a non-canonical
      producer; above, or not finite: an incompatible Hamiltonian)."""
    if want not in LAYOUTS:
        raise ValueError("read_slot_member: want must be {}, got {!r}".format(_LAYOUT_SET, want))
    layout = _stored_layout(data)
    if layout not in LAYOUTS:
        raise ValueError("read_slot_member: '{}' has block_layout {}, expected {}; check it "
                         "with check_sector_map_members first".format(
                             file, _layout_text(data), _LAYOUT_SET))
    if layout == want == "dense":
        return _dense_member(data, name, file,
                             sector_map.ND if isinstance(sector_map, SectorMap) else None)
    if not isinstance(sector_map, SectorMap):
        raise ValueError("read_slot_member: converting '{}' of '{}' needs the run's sector map, "
                         "got {}".format(name, file, type(sector_map).__name__
                                         if sector_map is not None else None))
    if layout == "sz_packed":
        stored = np.asarray(data["sz_sector_index"]) if "sz_sector_index" in data else None
        if stored is None or not np.array_equal(stored, sector_map.index):
            raise ValueError("read_slot_member: the sector map stored in '{}' differs from this "
                             "run's map (B = {}, nd = {}); check it with "
                             "check_sector_map_members first".format(file, sector_map.B,
                                                                     sector_map.nd))
        blocks = []
        for s in sector_map.sector_order:
            # each block passes the dense member's dtype rule: complex128 in
            # either byte order, returned native
            key = _packed_key(name, s)
            b = _member(data, key, file)
            if not (b.dtype.kind == "c" and b.dtype.itemsize == 16):
                raise ValueError("read_slot_member: '{}' of '{}' must be a complex128 array, "
                                 "got {}".format(key, file, b.dtype))
            blocks.append(b.astype(np.complex128, copy=False))
        packed = PackedArrays(sector_map, tuple(blocks))
        if want == "sz_packed":
            return packed
        out = np.zeros(packed.lead_shape + (sector_map.ND, sector_map.ND), dtype=np.complex128)
        if not packed.lead_shape:
            return packed.to_dense(out=out)
        for l in range(packed.lead_shape[0]):
            PackedArrays(sector_map, tuple(b[l] for b in packed.blocks)).to_dense(out=out[l])
        return out
    dense = _dense_member(data, name, file, sector_map.ND)
    if dense.ndim == 2:
        blocks, off_max = _sector_blocks(dense, sector_map)
        if off_max != 0.0:
            raise _leak_refusal(file, off_max, float(np.max(np.abs(dense))))
        return PackedArrays(sector_map, tuple(blocks))
    out = PackedArrays.zeros(sector_map, dense.shape[:-2])
    off_max, scale = 0.0, 0.0
    for l in range(dense.shape[0]):
        piece = dense[l]
        blocks, off = _sector_blocks(piece, sector_map)
        if off != 0.0:
            off_max = float("nan") if (off != off or off_max != off_max) else max(off_max, off)
        if off_max == 0.0:
            for b, src in zip(out.blocks, blocks):
                b[l] = src
        scale = float(np.max([scale, np.max(np.abs(piece))]))     # nan and inf propagate
    if off_max != 0.0:
        raise _leak_refusal(file, off_max, scale)
    return out


# ---------------------------------------------------------------------------
# The admission plan
# ---------------------------------------------------------------------------

_GIB = float(2 ** 30)
_ENTRY = 16                     # bytes per complex128 entry
#: the consumers of a plan, in canonical order
CONSUMERS = ("vertex", "chi_static", "chi_dynamic", "pairing_static", "flex_scf")
#: what each consumer needs besides itself (closed transitively)
_IMPLIES = {"vertex": (), "chi_static": ("vertex",), "chi_dynamic": ("vertex",),
            "pairing_static": ("chi_static",), "flex_scf": ("vertex",)}
#: the solver word of the over-cap refusal per consumer, in precedence order
#: (the first closed consumer of the map names the solver; "FLEX" otherwise)
_SOLVER_WORD = {"pairing_static": "Eliashberg", "flex_scf": "FLEX"}
#: the layouts of a plan and the reason line of a dense plan whose caller made no selection
LAYOUTS = ("dense", "sz_packed")
_DEFAULT_LAYOUT_REASON = "so bond layout: dense (reason: not selected by the caller)"


class SOBondCaps(NamedTuple):
    """The memory caps of a plan: ``host_bytes`` (``None`` = unlimited), the
    raw user value ``host_raw`` (diagnostics only) and ``device_bytes``."""
    host_bytes: Optional[float]
    host_raw: Optional[float]
    device_bytes: Optional[float]


#: the refusal of a spin-orbital memory cap value out of range
CAP_RANGE_TEXT = ("{key} must be a finite number >= 0 in spin-orbital mode (0 disables the "
                  "check), got {raw!r}")
#: the share of the available host memory the default cap admits
_AVAILABLE_SHARE = 0.8


def resolve_host_cap(raw_gb, *, key, log, info_out=None):
    """The host cap of a spin-orbital bond plan from the user value
    ``raw_gb`` of the setting ``key`` (in GiB).

    * ``None`` (unset): ``0.8 x`` the available host memory
      (:func:`hwave.solver.host_memory.available_host_bytes`, the source
      named at INFO level); when no limit can be determined the cap is
      unlimited, with a WARNING;
    * ``> 0``: an absolute cap of ``raw_gb`` GiB;
    * ``0``: no cap (the admission check is disabled), with a WARNING;
    * a bool, a negative or non-finite value, or anything that is not a
      real number: ``ValueError`` (:data:`CAP_RANGE_TEXT`).

    Returns ``SOBondCaps(host_bytes, host_raw, None)``: ``host_bytes =
    None`` is unlimited; ``host_raw`` is the user value as a float (``None``
    when unset). ``info_out``, a dict, receives ``"summary"``: the one-line
    description of the cap for the run's output."""
    if raw_gb is None:
        avail = host_memory.available_host_bytes()
        if avail.nbytes is None:
            log.warning("no memory limit could be determined; the admission check is "
                        "disabled; set %s to enable it", key)
            caps = SOBondCaps(None, None, None)
            summary = "unlimited (no memory limit could be determined)"
        else:
            host = _AVAILABLE_SHARE * avail.nbytes
            log.info("spin-orbital bond memory cap: %.2f GiB = 0.8 x available %.2f GiB "
                     "(source: %s)", host / _GIB, avail.nbytes / _GIB, avail.source)
            caps = SOBondCaps(host, None, None)
            summary = "%.3f GiB (0.8 x available %.3f GiB, source: %s)" % (
                host / _GIB, avail.nbytes / _GIB, avail.source)
    else:
        try:
            raw = (float(raw_gb) if isinstance(raw_gb, numbers.Real)
                   and not isinstance(raw_gb, (bool, np.bool_)) else None)
        except OverflowError:                       # an integer beyond the float range
            raw = None
        if raw is None or not math.isfinite(raw) or raw < 0.0:
            raise ValueError(CAP_RANGE_TEXT.format(key=key, raw=raw_gb))
        if raw == 0.0:
            log.warning("%s = 0: the memory admission check of the spin-orbital bond path is "
                        "disabled", key)
            caps = SOBondCaps(None, 0.0, None)
            summary = "unlimited (%s = 0)" % (key,)
        else:
            host = raw * _GIB
            log.info("spin-orbital bond memory cap: %.2f GiB (%s)", host / _GIB, key)
            caps = SOBondCaps(host, raw, None)
            summary = "%.3f GiB (%s = %r)" % (host / _GIB, key, raw)
    if info_out is not None:
        info_out["summary"] = summary
    return caps


class ShellRow(NamedTuple):
    """One off-site bond shell of a topology: its number ``shell`` (the
    count ``max_shells`` uses), its ``length`` ``|dr|`` (cell rows are the
    lattice vectors), its ``displacements`` (the channels' ``dr`` in
    topology order) and ``max_abs_v``, the largest ``|v|`` of the nonzero
    interaction records with a particle-hole displacement in the shell
    (``0.0`` when the shell is declared only with zero coupling)."""
    shell: int
    length: float
    displacements: tuple
    max_abs_v: float


def shell_rows(compiled, topo, cell):
    """The :class:`ShellRow` of every off-site shell of ``topo`` (a topology
    of ``compiled``, e.g. :func:`so_bond_topology`), in shell order."""
    if not isinstance(compiled, CompiledInteraction):
        raise ValueError("shell_rows: compiled must be a CompiledInteraction "
                         "(so_records.compile_interaction), got {}".format(
                             type(compiled).__name__))
    off = [tuple(int(x) for x in row) for row in np.asarray(topo.delta_r)[1:]]
    declared = {tuple(int(x) for x in row) for row in compiled.declared_topology}
    foreign = [d for d in off if d not in declared]
    if foreign:
        raise ValueError("shell_rows: the topology has displacement(s) {} that the compiled "
                         "interaction does not declare; topo must be a topology of compiled "
                         "(so_bond_topology)".format(foreign))
    shell_of = _shell_numbers(_topology_resolver(compiled, cell), off)
    largest = {}
    for r in compiled.records:
        mag = abs(complex(r["v"]))
        for d in _displacements(tuple(tuple(int(x) for x in c) for c in r["cells"])):
            for e in (d, tuple(-x for x in d)):
                if e in shell_of:
                    largest[shell_of[e]] = max(largest.get(shell_of[e], 0.0), mag)
    members = {}
    for d in off:
        members.setdefault(shell_of[d], []).append(d)
    return tuple(ShellRow(k, bond_channels._shell_length(members[k][0], cell),
                          tuple(members[k]), float(largest.get(k, 0.0)))
                 for k in sorted(members))


#: the admitted cases of the static spin-orbital bond path on the CPU, per
#: layout: (layout, title, rows of (host memory in GiB, cases)), a case
#: (norb_phys, B, L, Nmat, estimated peak in GiB) on an L x L grid: the
#: largest power-of-two Nmat whose estimated peak (static_so_bond_rows and
#: plan_so_bond with static_svd_only, solver_mode "eigenvalue",
#: num_eigenvalues 10, max_iter 1000, spectral_shift unset) fits the default
#: cap, 0.8 x the host memory
_ENVELOPE = (
    ("sz_packed", "S_z-packed layout (S_z-conserving input: Zeeman, no SOC, no PairLift)", (
        (64, ((1, 9, 64, 32768, 40.1), (2, 9, 32, 32768, 40.3), (2, 5, 64, 8192, 40.4))),
        (256, ((1, 9, 64, 131072, 160.1), (2, 9, 32, 131072, 160.3), (2, 5, 64, 32768, 160.4))))),
    ("dense", "dense layout (S_z broken by SOC or PairLift)", (
        (64, ((1, 9, 64, 32768, 40.2), (2, 9, 32, 32768, 40.8), (2, 5, 64, 8192, 41.0))),
        (256, ((1, 9, 64, 131072, 160.2), (2, 9, 32, 131072, 160.8), (2, 5, 64, 32768, 161.0))))),
)
_ENVELOPE_PATH = "hwave_sc static, CPU"
_ENVELOPE_NOTE = ("  (the largest power-of-two Nmat whose estimated peak fits the default cap, "
                  "0.8 x the host memory, with the default solver settings)")


def _envelope_case(case):
    norb_phys, B, L, nmat, gib = case
    return "norb_phys = {}: B = {}, {}², Nmat = {} ({:.1f} GiB)".format(norb_phys, B, L, nmat,
                                                                       gib)


def envelope_text(layout):
    """The admitted cases of the static spin-orbital bond path on the CPU
    (one table per layout, ``machine | path | admitted``; per host the
    largest power-of-two ``Nmat`` admitted at the default cap for a few
    model sizes), the table of ``layout`` marked ``<- this run``."""
    if not (isinstance(layout, str) and layout in LAYOUTS):
        raise ValueError("envelope_text: layout must be 'dense' or 'sz_packed', got {!r}"
                         .format(layout))
    lines = ["admitted cases (machine | path | admitted):"]
    for lay, title, rows in _ENVELOPE:
        lines.append("  {}{}".format(title, "  <- this run" if lay == layout else ""))
        lines += ["    {} GiB host | {} | {}".format(host, _ENVELOPE_PATH,
                                                      "; ".join(map(_envelope_case, cases)))
                  for host, cases in rows]
    lines.append(_ENVELOPE_NOTE)
    return "\n".join(lines)


def _shell_table(rows, max_shells_key):
    """The per-shell table and, when the outer shells carry only
    zero-coupling records, the clause naming the cutoff that removes them:
    the number of the last shell with a nonzero coupling, ``0`` when no
    off-site shell has one (``max_shells = 0`` keeps the on-site channel
    only). The clause names ``max_shells_key``, or ``max_shells`` when the
    caller gives no key."""
    lines = ["shells (shell  |dr|  max|v|):"]
    lines += ["  {}  {:.6g}  {:.6g}".format(r.shell, r.length, r.max_abs_v) for r in rows]
    if not rows:
        lines.append("  (no off-site shell)")
    n = 0
    for r in reversed(rows):
        if r.max_abs_v != 0.0:
            break
        n += 1
    if n:
        keep = rows[len(rows) - n - 1].shell if n < len(rows) else 0
        lines.append("{} outer shell(s) declared only with zero coupling; {} = {} removes "
                     "them".format(n, max_shells_key or "max_shells", keep))
    return "\n".join(lines)


#: per helper (and bubble frequency mode): the observed fields compared with
#: the plan, in check order, and the rows the plan must list
_REQUIRE = {
    "so_bond_vertex": (("nvol", "B", "nd", "ND", "layout"), ("gamma_b",)),
    ("so_bond_bubble", "static"): (("nvol", "B", "nd", "ND", "layout", "nmat"),
                                   ("chibar_static", "bubble_static_temp", "bubble_pair_block")),
    ("so_bond_bubble", "all"): (("nvol", "B", "nd", "ND", "layout", "nmat", "placement", "slots"),
                                ("chibar", "bubble_pair_block")),
    "so_bond_dress": (("nvol", "ND", "batch"), ("dress_batch",)),
    "so_bond_w_batch": (("nvol", "ND", "layout", "batch"), ("w_batch_workspace",)),
    "so_bond_pairing_vertex_parts": (("nvol", "ND", "B"),
                                     ("v_bare", "v_fluct", "pairing_q_workspace")),
    "so_bond_pairing_vertex_batch": (("nvol", "ND", "B", "layout", "batch"),
                                     ("vertex_batch_workspace",)),
    "so_bond_static_kernel": (("nvol", "B", "nd", "ND", "layout", "n_gap"),
                              ("v_static", "g2", "kernel_workspace", "eigensolver")),
    "so_bond_dynamic_kernel": (("nvol", "B", "nd", "ND", "layout", "nmat", "n_gap"),
                               ("chibar", "g2", "kernel_workspace", "eigensolver")),
}
#: optional observed fields (checked after the required ones) and their
#: value when the call does not pass them
_OPTIONAL = {"so_bond_dress": (("layout", "dense"),),
             "so_bond_pairing_vertex_parts": (("layout", "dense"),)}


@dataclass(frozen=True)
class SOBondPlan:
    """The admission plan of the spin-orbital bond helpers.

    Built once by :func:`plan_so_bond` before any large allocation; every
    helper that allocates a large array checks its own boundary against it
    (:meth:`require`) first.

    Fields
    ------
    nmat, nslices, nvol, B, nd, ND : int
        The Green function's Matsubara count (kept also by static plans),
        the bosonic slice count (``nmat``: no half grid), the k points, the
        bond channels, ``nd = 2 * norb_phys`` and ``ND = B * nd**2``.
    nb : int
        The frequency batch size.
    dress_capacity : int
        The largest batch the dressing (and the W conversion) may take: 1
        when the closed consumer set has neither ``chi_dynamic`` nor
        ``flex_scf``, ``nb`` otherwise.
    static_svd_only : bool
        Whether dressing is restricted to the static NumPy SVD path.
    consumers : tuple of str
        The transitively closed consumer set, canonical order.
    placement, layout, layout_reason, kernel_residency : str
        The store placement (``"host"``, or ``"device"`` under device
        compute), ``"dense"`` or ``"sz_packed"`` (with the reason line of
        the selection) and the module the kernels run on (``compute``).
    slots : tuple of str
        The store slots (``("chibar",)`` for ``chi_dynamic``, plus ``"chi"``
        with ``keep_chi``; ``("chibar",)`` for ``flex_scf`` with ``W`` in
        place, ``("chibar", "W")`` without).
    aliases : tuple of (str, str)
        In-place slot overwrites: ``(("W", "chibar"),)`` for ``flex_scf``
        with ``W`` written over ``chibar`` (the default), none otherwise.
    keep_chi, write_chibar : bool
    small_array_allowed, small_array_bytes : bool, float
        The small-array bound ``min(2**30, cap_host / 8)`` (``2**30`` when
        unlimited); no consumer of this plan uses the small-array helper,
        so it is not allowed.
    rows : tuple of (phase, name, bytes)
        One entry per logical allocation in host memory; phase
        ``"resident"`` lives through every phase.
    peak_host, peak_device : float, None
        ``max over phases P of 1.25 * phase_total(P)`` (the phases: the
        closed consumers and every other phase of the rows); the device
        peak is the same over :attr:`device_rows` (``None`` under host
        compute).
    cap_host, cap_host_raw, cap_device : float or None
    reason : str
        The admission summary (logged).
    peak_phase : str
        The phase of ``peak_host`` (the first maximum: the consumers in
        canonical order, then the other row phases in row order).
    compute : str
        ``"host"`` or ``"device"``: the module the solve computes on.
    device_rows : tuple of (phase, name, bytes)
        The rows in device memory (empty under host compute).
    peak_device_phase : str
        The phase of ``peak_device`` (the first maximum over the consumers,
        then the phases of :attr:`rows`, then those of
        :attr:`device_rows`); empty under host compute.
    """

    nmat: int
    nslices: int
    nvol: int
    B: int
    nd: int
    ND: int
    nb: int
    dress_capacity: int
    consumers: tuple
    placement: str
    layout: str
    layout_reason: str
    kernel_residency: str
    slots: tuple
    aliases: tuple
    keep_chi: bool
    write_chibar: bool
    small_array_allowed: bool
    small_array_bytes: float
    rows: tuple
    peak_host: float
    peak_device: Optional[float]
    cap_host: Optional[float]
    cap_host_raw: Optional[float]
    cap_device: Optional[float]
    reason: str
    peak_phase: str = ""
    compute: str = "host"
    device_rows: tuple = ()
    peak_device_phase: str = ""
    static_svd_only: bool = False

    def phase_total(self, phase):
        """The bytes alive in ``phase`` without the 1.25 margin: the resident
        rows plus every row of ``phase`` (``resident`` alone for a closed
        consumer without rows, or for a phase whose rows are all device
        rows). ``phase`` must be a closed consumer or the phase of a host or
        device row other than ``"resident"`` (``ValueError`` otherwise)."""
        phases = {ph for ph, _, _ in self.rows + self.device_rows if ph != "resident"}
        if not (isinstance(phase, str) and (phase in phases or phase in self.consumers)):
            raise ValueError("SOBondPlan.phase_total: the plan has no phase {!r}".format(phase))
        return _phase_total(self.rows, phase)

    def phase_total_device(self, phase):
        """The device bytes alive in ``phase`` without the 1.25 margin: the
        resident device rows plus every device row of ``phase``. ``phase``
        must be a closed consumer or the phase of a host or device row
        other than ``"resident"``; a plan that computes on the host has no
        device rows (``ValueError`` in both cases)."""
        if self.compute != "device":
            raise ValueError("SOBondPlan.phase_total_device: the plan computes on the host "
                             "(no device rows)")
        phases = {ph for ph, _, _ in self.rows + self.device_rows if ph != "resident"}
        if not (isinstance(phase, str) and (phase in phases or phase in self.consumers)):
            raise ValueError("SOBondPlan.phase_total_device: the plan has no phase {!r}"
                             .format(phase))
        return _phase_total(self.device_rows, phase)

    def require(self, helper, **observed):
        """Check a helper's boundary against the plan before it allocates.

        ``helper`` is ``"so_bond_vertex"``, ``"so_bond_bubble"`` (with the
        observed ``freq``, ``"static"`` or ``"all"``), ``"so_bond_dress"``,
        ``"so_bond_w_batch"``,
        ``"so_bond_pairing_vertex_parts"`` or
        ``"so_bond_pairing_vertex_batch"``. The observed fields are the
        dimensions visible at that boundary:

        * vertex: ``nvol``, ``B``, ``nd``, ``ND``, ``layout``;
        * static bubble: those and ``nmat``; every-slice bubble: those,
          ``nmat``, ``placement`` and the store ``slots`` (which must hold
          ``"chibar"``);
        * dressing: ``nvol``, ``ND`` and the ``batch`` length
          (``1 <= batch <= dress_capacity``);
        * W conversion (``"so_bond_w_batch"``): ``nvol``, ``ND``, ``layout``
          and the ``batch`` length (``1 <= batch <= dress_capacity``; the
          plan needs the consumer ``flex_scf``);
        * pairing parts: ``nvol``, ``ND`` and the geometry's ``B`` (with
          ``ND == plan.ND = plan.B * plan.nd**2`` this is
          ``ND == B * plan.nd**2``);
        * the dressing and the pairing parts also observe ``layout``, which
          a call may omit: an omitted ``layout`` is ``"dense"``;
        * pairing vertex batch: ``nvol``, ``ND``, ``B``, ``layout`` and the
          ``batch`` length (the plan needs ``vertex_batch=True``);
        * static pairing kernel (``"so_bond_static_kernel"``): ``nvol``,
          ``B``, ``nd``, ``ND``, ``layout`` and the gap length ``n_gap``,
          which must be ``nd**2 * nvol`` (the plan needs the rows of
          :func:`static_so_bond_rows`);
        * dynamic pairing kernel (``"so_bond_dynamic_kernel"``): those and
          ``nmat``, with ``n_gap = nd**2 * nvol * nmat`` (the plan needs the
          rows of :func:`dynamic_so_bond_rows`).

        A needed row may be a host row or, under device compute, a device
        row (:attr:`device_rows`).

        Raises ``ValueError`` naming the first mismatching field (or the
        first missing row) and :attr:`reason`."""
        key = helper
        if helper == "so_bond_bubble":
            freq = observed.pop("freq", None)
            key = (helper, freq)
            if key not in _REQUIRE:
                raise ValueError("SOBondPlan.require: so_bond_bubble needs freq='static' or "
                                 "'all', got {!r}".format(freq))
        if key not in _REQUIRE:
            raise ValueError("SOBondPlan.require: unknown helper {!r}".format(helper))
        fields, needed = _REQUIRE[key]
        given = sorted(observed)
        optional = _OPTIONAL.get(key, ())
        for f, default in optional:
            observed.setdefault(f, default)
        shown = fields + tuple("{} (optional)".format(f) for f, _ in optional)
        fields = fields + tuple(f for f, _ in optional)
        if set(observed) != set(fields):
            raise ValueError("SOBondPlan.require: {} observes the fields {}, got {}".format(
                helper, ", ".join(shown), ", ".join(given)))
        for f in fields:
            got = observed[f]
            if f == "batch":
                if not _is_int(got) or int(got) <= 0:
                    raise ValueError("{}: the batch length must be a positive integer, got {!r}"
                                     .format(helper, got))
                if int(got) > self.dress_capacity:
                    if helper == "so_bond_pairing_vertex_batch":
                        raise ValueError("{}: a batch of {} slices exceeds the plan's batch "
                                         "capacity (dress_capacity = {}) ({})".format(
                                             helper, int(got), self.dress_capacity,
                                             self.reason))
                    raise ValueError("{}: a batch of {} slices exceeds the plan's "
                                     "dress_capacity = {} ({})".format(
                                         helper, int(got), self.dress_capacity, self.reason))
            elif f == "slots":
                if "chibar" not in tuple(got):
                    raise ValueError("{}: the store slots {} do not include 'chibar' ({})"
                                     .format(helper, tuple(got), self.reason))
            elif f == "n_gap":
                want, text = self.nd ** 2 * self.nvol, "nd^2 nvol"
                if helper == "so_bond_dynamic_kernel":
                    want, text = want * self.nmat, "nd^2 nvol nmat"
                if got != want:
                    raise ValueError("{}: the admission plan has n_gap = {} = {} but the "
                                     "call has n_gap = {} ({})".format(helper, text, want, got,
                                                                       self.reason))
            elif got != getattr(self, f):
                raise ValueError("{}: the admission plan has {} = {} but the call has {} = {} "
                                 "({})".format(helper, f, getattr(self, f), f, got, self.reason))
        # under device compute the rows a device run allocates on the device
        # (the bubble's pair block, the dressing batch, the device slot) are
        # device rows; host plans have none
        names = {name for _, name, _ in self.rows + self.device_rows}
        for name in needed:
            if name not in names:
                raise ValueError("{}: the admission plan has no row '{}' (closed consumers: {}; "
                                 "{})".format(helper, name, ", ".join(self.consumers),
                                              self.reason))


def _phase_total(rows, phase):
    """The resident rows plus the rows of ``phase`` (bytes, no margin): the
    one sum behind :meth:`SOBondPlan.phase_total` and the peak of
    :func:`plan_so_bond`."""
    return int(sum(b for ph, _, b in rows if ph == "resident")
               + sum(b for ph, _, b in rows if ph == phase))


def _positive_int(name, value, *, even=False, what=""):
    if not _is_int(value) or int(value) <= 0 or (even and int(value) % 2):
        raise ValueError("plan_so_bond: {} must be a positive {}integer{}, got {!r}".format(
            name, "even " if even else "", what, value))
    return int(value)


def _close_consumers(consumers):
    if isinstance(consumers, str):
        consumers = (consumers,)
    given = tuple(consumers)
    if not given:
        raise ValueError("plan_so_bond: consumers must name at least one of {}"
                         .format(", ".join(CONSUMERS)))
    closed = set()
    stack = []
    for c in given:
        if c not in _IMPLIES:
            raise ValueError("plan_so_bond: unknown consumer {!r}; the consumers are {}"
                             .format(c, ", ".join(CONSUMERS)))
        stack.append(c)
    while stack:
        c = stack.pop()
        if c not in closed:
            closed.add(c)
            stack.extend(_IMPLIES[c])
    return tuple(c for c in CONSUMERS if c in closed)


def _layout_entries(layout, B, nd):
    """The complex entries of one ``ND x ND`` code-slot matrix in ``layout``:
    ``ND**2`` dense, ``sum_sigma n_sigma**2 = (6/16) ND**2`` S_z-packed
    (``n_0 = 2 B norb**2``, ``n_{+1} = n_{-1} = B norb**2``)."""
    if layout == "dense":
        return (B * nd * nd) ** 2
    norb = nd // 2
    n0, n1 = 2 * B * norb * norb, B * norb * norb
    return n0 * n0 + 2 * n1 * n1


def small_array_bound(caps):
    """The largest member (bytes) a plan lets an output hold as one inline
    array: 1 GiB, or one eighth of ``caps.host_bytes`` when that is
    smaller (``caps.host_bytes = None`` is unlimited)."""
    cap = caps.host_bytes
    return _GIB if cap is None else min(_GIB, float(cap) / 8.0)


def _pair_block_bytes(nmat, nvol, P):
    """The all-frequency bond bubble's per-shift workspace (bytes): per k point its
    P^2-sized and P-sized frequency-grid buffers
    (bubble.BOND_BUBBLE_N4_BUFFERS and BOND_BUBBLE_N2_BUFFERS) plus 8 P per-k
    temporaries; the same on the host and on the device."""
    return _ENTRY * nvol * (bubble.BOND_BUBBLE_N4_BUFFERS * nmat * P * P
                            + bubble.BOND_BUBBLE_N2_BUFFERS * nmat * P + 8 * P)


def _static_svd_bytes(nvol, ND, S):
    """Host dressing of a single frequency, with the SVD guard (#315).

    Charge four batches: denominator, result, a solve temporary (packed
    solves copy into the result sector by sector) and a spare for copies.
    Allow four individual dense matrices for the per-block linear algebra,
    the singular values and score vectors (complex entry sizes), and
    256 KiB for NumPy iterator buffers and Python overhead. Retain the
    original seven batches where that estimate is smaller. The caller's
    1.25 margin still applies. The interval guard forms an inverse and
    residual and cannot use this estimate.
    """
    full = _ENTRY * nvol * S
    work = _ENTRY * (4 * ND**2 + nvol * (ND + 8)) + 256 * 1024
    return min(7 * full, 4 * full + work)


def _plan_rows(consumers, *, nmat, nvol, nd, ND, dress_capacity, keep_chi, layout="dense",
               vertex_batch=False, w_in_place=True, static_svd_only=False):
    """The row table: ``(phase, name, bytes)``, one entry per logical
    allocation, ``"resident"`` first, then each closed consumer's phase.

    Every row of whole code-slot matrices holds ``S`` entries per matrix
    (:func:`_layout_entries`); the bubble's pair block and the static
    bubble temporary (always a dense ``(nvol, ND, ND)`` array) do not
    depend on the layout."""
    S = _layout_entries(layout, ND // (nd * nd), nd)
    full = _ENTRY * nvol * S                                # one (nvol, ND, ND) object
    dense_full = _ENTRY * nvol * ND * ND                    # one dense (nvol, ND, ND) array
    P = nd * nd
    pair_block = _pair_block_bytes(nmat, nvol, P)
    static_pair_block = bubble.static_bond_workspace_bytes(nmat, nvol, P)
    dress = 7 * _ENTRY * dress_capacity * nvol * S
    if static_svd_only:
        dress = _static_svd_bytes(nvol, ND, S)
    rows = [("resident", "gamma_b", full)]
    if "chi_static" in consumers:
        rows += [("chi_static", "chibar_static", full),
                 ("chi_static", "bubble_static_temp", dense_full),
                 ("chi_static", "bubble_pair_block", static_pair_block),
                 ("chi_static", "dress_batch", dress), ("chi_static", "chi_static", full)]
    if "chi_dynamic" in consumers:
        rows += [("chi_dynamic", "chibar", _ENTRY * nmat * nvol * S)]
        if keep_chi:
            rows += [("chi_dynamic", "chi", _ENTRY * nmat * nvol * S)]
        rows += [("chi_dynamic", "bubble_pair_block", pair_block),
                 ("chi_dynamic", "dress_batch", dress)]
        if vertex_batch:
            rows += [("chi_dynamic", "vertex_batch_workspace", 2 * _ENTRY * S)]
    if "pairing_static" in consumers:
        rows += [("pairing_static", "chibar_static", full),
                 ("pairing_static", "bubble_static_temp", dense_full),
                 ("pairing_static", "bubble_pair_block", static_pair_block),
                 ("pairing_static", "chi_static", full),
                 ("pairing_static", "dress_batch", dress), ("pairing_static", "v_bare", full),
                 ("pairing_static", "v_fluct", full),
                 ("pairing_static", "pairing_q_workspace", 2 * _ENTRY * S)]
    if "flex_scf" in consumers:
        # the FLEX map's store slot (W written over it in place, or a second
        # slot) lives through the whole solve; per map: the bubble, the
        # dressing batch with the static slice copy and its eigen workspace
        # (the pole indicator), and the W-conversion workspace of a batch
        slot = _ENTRY * nmat * nvol * S
        rows += [("resident", "chibar", slot)]
        if not w_in_place:
            rows += [("resident", "w_slot", slot)]
        rows += [("bubble", "bubble_pair_block", pair_block),
                 ("dressing", "dress_batch", dress),
                 ("dressing", "pole_slice", 2 * _ENTRY * nvol * S),
                 ("w_conversion", "w_batch_workspace", 4 * _ENTRY * dress_capacity * nvol * S)]
        if keep_chi:
            # the archive's final susceptibility pass: one more bubble and
            # one more dressing, after the SCF (the live final-state rows
            # come from flex_so_bond_rows(archive=...))
            rows += [("archive_bubble", "bubble_pair_block", pair_block),
                     ("archive_dressing", "dress_batch", dress),
                     ("archive_dressing", "pole_slice", 2 * _ENTRY * nvol * S)]
    return tuple((ph, name, int(b)) for ph, name, b in rows)


#: the store placements and compute modules of a plan
PLACEMENTS = ("host", "device")
COMPUTES = ("host", "device")
#: the refusal of a plan whose device peak exceeds the device cap
DEVICE_OVER_TEXT = (
    "spin-orbital bond {solver} needs an estimated device peak of {peak:.2f} GiB in phase "
    "{phase} (B = {B} channels, ND = B·(2·norb_phys)² = {ND}, nvol = {nvol}, Nmat = {nmat}, "
    "frequency batch {nb}, bond store in {placement} memory) but 0.9 × the available device "
    "memory is {cap:.2f} GiB.{note} {remedy}\n{rows}")
#: the remedy sentence of DEVICE_OVER_TEXT per store placement
DEVICE_OVER_REMEDY = {
    "device": "Reduce Nmat or the k grid, set [mode.param] longitudinal_bond_store = \"host\" "
              "when the store is the excess, or run with gpu = false.",
    "host": "Reduce [mode.param] longitudinal_bond_freq_batch, Nmat or the k grid, or run with "
            "gpu = false."}
#: the host rows of the plan's own that a device run allocates on the
#: device instead (phase, name)
_MOVED_TO_DEVICE = frozenset((("bubble", "bubble_pair_block"), ("dressing", "dress_batch"),
                              ("w_conversion", "w_batch_workspace"),
                              ("archive_bubble", "bubble_pair_block"),
                              ("archive_dressing", "dress_batch")))


def _device_host_rows(rows, *, nmat, nvol, S, dress_capacity, keep_chi, placement):
    """The host rows of a plan that computes on the device: exactly the host
    residency of a device run in this placement. ``rows`` (the host plan's)
    lose the arrays the device run allocates on the device (the bubble's
    pair block, the dressing batch and the W-conversion workspace, also in
    the archive phases) and, for a device store, the resident store slots
    ``chibar`` / ``w_slot``; the pole slice stays (the pole indicator runs
    on the host). Added: the pinned stager (resident), the blocks the exact
    guard gathers for the host SVD (``guard_exact_gather``, at most one
    batch, in ``dressing`` and, with ``keep_chi``, ``archive_dressing``)
    and, for a device store with ``keep_chi``, the host copy of the archive
    slot in ``archive_transfer`` and ``archive_write``."""
    rows = tuple(r for r in rows if r[:2] not in _MOVED_TO_DEVICE)
    if placement == "device":
        rows = tuple(r for r in rows if not (r[0] == "resident" and r[1] in ("chibar",
                                                                               "w_slot")))
    slot = _ENTRY * nmat * nvol * S
    gather = _ENTRY * dress_capacity * nvol * S
    added = [("resident", "pinned_stager", staging.PINNED_STAGING_BYTES),
             ("dressing", "guard_exact_gather", gather)]
    if keep_chi:
        added += [("archive_dressing", "guard_exact_gather", gather)]
    if placement == "device" and keep_chi:
        added += [("archive_transfer", "archive_slot_host", slot),
                  ("archive_write", "archive_slot_host", slot)]
    return tuple(rows) + tuple((ph, name, int(b)) for ph, name, b in added)


def _device_plan_rows(consumers, *, nmat, nvol, nd, ND, dress_capacity, keep_chi, layout,
                      placement, w_in_place, guard):
    """The device rows of the bond plan (``(phase, name, bytes)``) for a
    solve that computes on the device; the SCF rows of the FLEX solve
    (:func:`hwave.solver.flex_so_bond.flex_so_bond_device_rows`) come from
    the caller.

    With ``S`` the entries of one code-slot matrix (:func:`_layout_entries`),
    ``P = nd**2``, ``nb = dress_capacity`` and ``C = 16 nmat nvol P**2``:

    * resident: ``gamma_b = 16 nvol S``; a device store: ``chibar = 16 nmat
      nvol S`` (and ``w_slot``, the same, without ``W`` in place);
      ``fft_plan_cache = 2 C`` (the cuFFT plan work areas the plan cache
      keeps across phases: the bubble's and the transport's);
    * ``bubble``: ``bubble_pair_block`` (the host row) and
      ``bubble_fft_copy = C``: on CuPy a 1-D FFT along an axis other than
      the last one copies its (swapped, non-contiguous) input before the
      cuFFT plan runs (``cupy.fft._fft._exec_fft``), while the caller
      still holds the input and the previous result. The bond bubble's
      spatial ``fftn`` over the axes ``(1, 2, 3)`` of a 6-D array cannot use
      an N-D plan and runs axis by axis, and its ``tau_to_boson`` transforms
      axis 0: both peak at four ``C``-sized arrays
      (``bubble._bond_pair_full_block``, reached through
      ``flex_bond.assemble_bubble``), one more than the three
      ``bubble.BOND_BUBBLE_N4_BUFFERS`` of the host row;
    * ``dressing``: ``dress_batch = 7 * 16 nb nvol S``, ``guard_workspace =
      4 * 16 nb nvol S`` (with the exact-gather indices and the gathered
      copy; 0 with ``guard = False``, where the guard runs on the host),
      ``channel0_copy = 2 * 16 nb
      nvol P**2``; a host store: ``x_batch_staged = 16 nb nvol S``;
    * ``w_conversion``: ``w_batch_workspace = 4 * 16 nb nvol S``, ``y_batch
      = w_batch_out = 16 nb nvol S``; a host store: ``x_batch_staged``;
    * ``transport``: a host store: ``transport_pair_staged = C`` (the
      transport's own rows come from the caller);
    * with ``keep_chi``: ``bubble_pair_block`` and ``bubble_fft_copy`` in
      ``archive_bubble``; ``dress_batch``, ``guard_workspace`` (and ``x_batch_staged`` for a
      host store) in ``archive_dressing``; nothing on the device in
      ``archive_transfer``.

    Only the consumer ``flex_scf`` computes on the device; the other
    consumers add no device row beyond ``gamma_b``."""
    S = _layout_entries(layout, ND // (nd * nd), nd)
    P = nd * nd
    nb = dress_capacity
    batch = _ENTRY * nb * nvol * S
    pair_block = _pair_block_bytes(nmat, nvol, P)
    C = _ENTRY * nmat * nvol * P * P
    host_store = placement == "host"
    rows = [("resident", "gamma_b", _ENTRY * nvol * S)]
    if "flex_scf" in consumers:
        slot = _ENTRY * nmat * nvol * S
        if not host_store:
            rows += [("resident", "chibar", slot)]
            if not w_in_place:
                rows += [("resident", "w_slot", slot)]
        rows += [("resident", "fft_plan_cache", 2 * C)]
        guard_ws = 4 * batch if guard else 0
        staged = [("x_batch_staged", batch)] if host_store else []
        rows += [("bubble", "bubble_pair_block", pair_block),
                 ("bubble", "bubble_fft_copy", C),
                 ("dressing", "dress_batch", 7 * batch),
                 ("dressing", "guard_workspace", guard_ws),
                 ("dressing", "channel0_copy", 2 * _ENTRY * nb * nvol * P * P)]
        rows += [("dressing",) + r for r in staged]
        rows += [("w_conversion", "w_batch_workspace", 4 * batch),
                 ("w_conversion", "y_batch", batch),
                 ("w_conversion", "w_batch_out", batch)]
        rows += [("w_conversion",) + r for r in staged]
        if host_store:
            rows += [("transport", "transport_pair_staged", C)]
        if keep_chi:
            rows += [("archive_bubble", "bubble_pair_block", pair_block),
                     ("archive_bubble", "bubble_fft_copy", C),
                     ("archive_dressing", "dress_batch", 7 * batch),
                     ("archive_dressing", "guard_workspace", guard_ws)]
            rows += [("archive_dressing",) + r for r in staged]
    return tuple((ph, name, int(b)) for ph, name, b in rows)


def _row_table(rows):
    return "rows (phase  name  bytes):\n" + "\n".join(
        "  {}  {}  {}".format(ph, name, b) for ph, name, b in rows)


#: the phases of static_so_bond_rows beside the consumer pairing_static
_STATIC_PHASES = frozenset(("green_static", "g2_static", "kernel_static"))
#: the scaling sentence of the static path's over-cap refusal (the rows of
#: _plan_rows for pairing_static and of static_so_bond_rows)
_STATIC_SCALING = (
    "Memory grows as Nmat · nvol · norb_phys² for the Green function and the pair propagator. "
    "The vertex arrays and the kernel workspace scale as nvol · B² · norb_phys⁴, independent "
    "of Nmat; the bubble workspace grows with Nmat only up to one frequency chunk. The "
    "eigensolver rows grow "
    "with the reduced gap dimension dim (about nvol · (2·norb_phys)² / 2): linearly times "
    "num_eigenvalues for Arnoldi, as dim² for the dense fallback (dim <= 2000), with "
    "max_iter for the power iteration, and they depend on the layout and spectral_shift.")

#: the phases of dynamic_so_bond_rows (chi_dynamic is also a consumer's phase)
_DYNAMIC_PHASES = frozenset(("green_dynamic", "g2_dynamic", "kernel_dynamic"))
#: the scaling sentence of the dynamic path's over-cap refusal
_DYNAMIC_SCALING = (
    "Every large array grows linearly with Nmat · nvol: the pairing vertex and the kernel "
    "blocks as B² · norb_phys⁴, the pair propagator as norb_phys⁴, and the eigensolver with "
    "the reduced gap dimension dim (about Nmat · nvol · (2·norb_phys)² / 2): linearly times "
    "num_eigenvalues for Arnoldi, as dim² for the dense fallback (dim <= 2000).")


def _solver_word(closed, rows):
    """The solver named by an over-cap refusal: :data:`_SOLVER_WORD`, or
    ``"Eliashberg"`` for a plan with the rows of :func:`dynamic_so_bond_rows`."""
    if _DYNAMIC_PHASES <= {ph for ph, _, _ in rows}:
        return "Eliashberg"
    return next((w for c, w in _SOLVER_WORD.items() if c in closed), "FLEX")


def plan_so_bond(*, nmat, nvol, B, nd, half_grid=False, consumers, caps,
                 placement_request="host", nb=None, keep_chi=False, write_chibar=False,
                 layout="dense", layout_reason=None, vertex_batch=False, cap_key=None,
                 shell_rows=(), max_shells_key=None, envelope="", extra_rows=(),
                 w_in_place=None, resident_rows=(), remedy_note=None, archive_remedy=None,
                 log_summary=True, compute="host", device_resident_rows=(),
                 device_extra_rows=(), device_guard=True, static_svd_only=False):
    """The admission plan of the spin-orbital bond helpers.

    Parameters
    ----------
    nmat : int
        The Green function's Matsubara count, a positive even integer
        (static plans keep it for the Green function and the pair propagator).
    nvol, B, nd : int
        k points, bond channels and ``nd = 2 * norb_phys``.
    consumers : iterable of str
        A subset of ``("vertex", "chi_static", "chi_dynamic",
        "pairing_static", "flex_scf")``, closed transitively
        (``pairing_static => chi_static => vertex``, ``chi_dynamic =>
        vertex``, ``flex_scf => vertex``).
    caps : SOBondCaps
        ``host_bytes = None`` means unlimited: the peak is only logged; a
        negative or non-finite ``host_bytes`` is refused.
    nb : int, optional
        The frequency batch, default ``min(nmat, 16)``; a larger value is
        reduced to ``nmat`` (a batch is never longer than the frequency
        axis).
    layout : str
        ``"dense"`` (default) or ``"sz_packed"`` (the S_z-sector packed
        layout of the code-slot objects).
    layout_reason : str, optional
        The reason line of the layout selection (``select_layout``); it
        must start with ``"so bond layout: <layout> ("``. ``None`` is
        accepted for the dense layout only and stands for ``"so bond
        layout: dense (reason: not selected by the caller)"``.
    vertex_batch : bool
        Add the row of the per-frequency pairing vertex batch
        (``vertex_batch_workspace = 2 * 16 S`` in the ``chi_dynamic``
        phase); needs the consumer ``chi_dynamic``.
    cap_key : str, optional
        The setting of the cap (e.g. ``"[eliashberg] bond_memory_cap_gb"``).
        With it, a refusal names the setting, its remedies, and appends the
        ``envelope`` text (:func:`envelope_text`), the per-shell table of
        ``shell_rows`` (:class:`ShellRow`, :func:`shell_rows`) and, when the
        outer shells carry only zero-coupling records, the
        ``max_shells_key`` value that removes them (the clause says
        ``max_shells`` when ``max_shells_key`` is None; an empty
        ``envelope`` is left out). Without it the refusal names
        ``caps.host_bytes`` and these three are not used.
    extra_rows : iterable of (phase, name, bytes)
        Rows appended to the consumers' rows (e.g.
        :func:`static_so_bond_rows`); a phase other than the consumers'
        becomes a phase of the plan, and its total enters the peak like a
        consumer's. Each row is a tuple; ``phase`` and ``name`` are
        non-empty strings, ``phase`` other than ``"resident"``, ``bytes`` an
        integer >= 0.
    w_in_place : bool, optional
        Applies to ``flex_scf`` only (which is refused together with
        ``chi_dynamic`` or ``write_chibar``; ``keep_chi`` adds the archive
        phases). ``None`` or
        ``True`` writes ``W`` over the store slot ``chibar``
        (``slots = ("chibar",)``, ``aliases = (("W", "chibar"),)``); ``False`` keeps a second slot (``slots = ("chibar",
        "W")``, a resident row ``w_slot``). Without ``flex_scf``, ``None``
        is ignored and ``True`` / ``False`` are refused.
    resident_rows : iterable of (name, bytes)
        Rows alive in every phase (e.g. the SCF rows of
        :func:`hwave.solver.flex_so_bond.flex_so_bond_rows`), appended as
        ``("resident", name, bytes)`` after the consumers' rows: ``name`` a
        non-empty string that names no other row of the plan, ``bytes`` an
        integer >= 0.
    remedy_note : str, optional
        A sentence inserted after the head sentence of the over-cap refusal
        (e.g. how the frequency batch was chosen); ``None`` leaves every
        text unchanged.
    archive_remedy : str, optional
        A sentence inserted after ``remedy_note`` in the over-cap refusal,
        only when the peak phase is an archive phase (its name starts with
        ``archive_``); ``None`` leaves every text unchanged.
    log_summary : bool
        Log the plan's summary line (INFO) on success (default); ``False``
        leaves it out for this call only (e.g. the trial plans of a batch
        selection), without touching the module logger.
    compute : str
        ``"host"`` (default: the plan of a host solve, every row, peak and
        text as without this argument) or ``"device"`` (the solve computes
        on the device; needs the consumer ``flex_scf``).
    placement_request : str
        Where the store lives: ``"host"`` (default) or ``"device"`` (needs
        ``compute = "device"``).
    device_resident_rows, device_extra_rows : iterable
        The device rows of the caller (e.g. :func:`hwave.solver.
        flex_so_bond.flex_so_bond_device_rows`), in the forms of
        ``resident_rows`` and ``extra_rows``; they need ``compute =
        "device"``.
    device_guard : bool
        ``True`` (default): the dressing's conditioning guard runs on the
        device, its workspace, exact-gather indices and gathered copy in
        the device rows ``guard_workspace``; the exact blocks it selects
        are gathered to the host for the SVD (host row
        ``guard_exact_gather``). ``False``: the guard's exact gather runs
        on the host; the host keeps ``guard_exact_gather`` and the device
        ``guard_workspace`` rows are 0.
    static_svd_only : bool
        Restrict :func:`so_bond_dress` to the NumPy SVD path for a static
        plan, allowing the smaller dressing row of :func:`_static_svd_bytes`.
        The default admits the interval guard as well.

    Device compute charges the host exactly for the host residency of the
    run in its placement: the host plan's rows without the arrays the run
    allocates on the device (``bubble_pair_block``, ``dress_batch``,
    ``w_batch_workspace``, also in the archive phases) and, for a device
    store, without ``chibar`` (and ``w_slot``); plus ``pinned_stager =
    staging.PINNED_STAGING_BYTES`` (resident), ``guard_exact_gather = 16
    nb nvol S`` in ``dressing`` (and ``archive_dressing`` with
    ``keep_chi``) and, for a device store with ``keep_chi``,
    ``archive_slot_host = 16 nmat nvol S`` in ``archive_transfer`` and
    ``archive_write``. The caller's ``resident_rows`` / ``extra_rows`` are
    taken as given. The device rows are those of :func:`_device_plan_rows`
    and the caller's; the device peak is ``1.25`` times the largest device
    phase total over the closed consumers, then the phases of the host
    rows, then those of the device rows (the first maximum names the
    phase). Over the host cap the refusal is the host text (for a device
    store it names the largest host row of the peak phase instead of a
    store slot); otherwise over ``caps.device_bytes`` (``None``: unchecked)
    it is :data:`DEVICE_OVER_TEXT` with the remedy of the placement
    (:data:`DEVICE_OVER_REMEDY`).

    Rows (16 bytes per complex entry): ``gamma_b = 16 nvol ND^2``
    (resident). With ``P = nd^2``, the per-shift ``bubble_pair_block`` is
    ``16 nvol (5 n P + 4 P^2 + 8 P)`` for ``chi_static`` and
    ``pairing_static``, with ``n = bubble.static_bubble_chunk(nmat, nvol,
    P)`` the number of frequencies summed at a time (at most ``nmat``), and
    ``16 nvol (3 nmat P^2 + 3 nmat P + 8 P)`` for the all-frequency
    bubble, including FLEX and its archive. ``chi_static``: the static bubble
    output and its temporary, ``chi_static``; ``chi_dynamic``: the store
    slot ``chibar = 16 nmat nvol ND^2`` (and ``chi`` with ``keep_chi``);
    ``dress_batch = 7 * 16 dress_capacity nvol ND^2`` in every phase that
    dresses (with ``static_svd_only``, at most this much);
    ``pairing_static``: the static bubble output and its temporary,
    the pair block, ``chi_static``, the dressing, ``v_bare``, ``v_fluct``
    (``16 nvol ND^2`` each) and ``pairing_q_workspace = 2 * 16 ND^2``;
    ``flex_scf``: the resident store slot ``chibar = 16 nmat nvol ND^2``
    (and ``w_slot``, the same, with ``w_in_place=False``), the pair block
    in phase ``bubble``, ``dress_batch = 7 * 16 nb nvol ND^2`` and
    ``pole_slice = 2 * 16 nvol ND^2`` (the static slice copy and its eigen
    workspace) in phase ``dressing``, ``w_batch_workspace = 4 * 16 nb nvol
    ND^2`` in phase ``w_conversion``; with ``keep_chi``, the archive's
    final susceptibility pass adds the pair block in phase
    ``archive_bubble`` and ``dress_batch`` and ``pole_slice`` in phase
    ``archive_dressing`` (the live final-state rows come from the caller's
    ``extra_rows``). The peak is the maximum over the
    phases of ``1.25 (resident + the phase's rows)``
    (:meth:`SOBondPlan.phase_total`): the closed consumers in
    canonical order, then the other phases of the rows in row order, the
    first maximum naming the phase; a peak above ``caps.host_bytes`` is
    refused with the row table.
    The refusal names the solver as ``Eliashberg`` when the consumers
    include ``pairing_static`` and ``FLEX`` otherwise (``flex_scf`` among
    them).

    The ``ND^2`` above is the entry count ``S`` of one ``ND x ND`` code-slot
    matrix: ``S = ND^2`` dense and ``S = sum_sigma n_sigma^2 = (6/16) ND^2``
    S_z-packed, in every row except ``bubble_pair_block`` and
    ``bubble_static_temp`` (dense in both layouts).
    """
    if half_grid:
        raise ValueError("plan_so_bond: the half bosonic grid is not available on the "
                         "spin-orbital bond path")
    if not (isinstance(placement_request, str) and placement_request in PLACEMENTS):
        raise ValueError("plan_so_bond: placement_request must be 'host' or 'device', got {!r}"
                         .format(placement_request))
    if not (isinstance(compute, str) and compute in COMPUTES):
        raise ValueError("plan_so_bond: compute must be 'host' or 'device', got {!r}"
                         .format(compute))
    if compute == "host" and placement_request == "device":
        raise ValueError("plan_so_bond: a device store needs compute = 'device'")
    device_resident_rows = tuple(device_resident_rows)
    device_extra_rows = tuple(device_extra_rows)
    on_device = compute == "device"
    if not on_device and (device_resident_rows or device_extra_rows):
        raise ValueError("plan_so_bond: device rows need compute = 'device'")
    if not isinstance(caps, SOBondCaps):
        raise ValueError("plan_so_bond: caps must be a SOBondCaps, got {!r}".format(caps))
    if not (isinstance(layout, str) and layout in LAYOUTS):
        raise ValueError("plan_so_bond: layout must be 'dense' or 'sz_packed', got {!r}"
                         .format(layout))
    if layout_reason is None:
        if layout != "dense":
            raise ValueError("plan_so_bond: layout = {} needs its layout_reason (the reason line "
                             "of the layout selection)".format(layout))
        layout_reason = _DEFAULT_LAYOUT_REASON
    head = "so bond layout: {} (".format(layout)
    if not (isinstance(layout_reason, str) and layout_reason.startswith(head)):
        raise ValueError("plan_so_bond: layout_reason must be a string starting with {!r}, "
                         "got {!r}".format(head, layout_reason))
    if cap_key is not None and not (isinstance(cap_key, str) and cap_key):
        raise ValueError("plan_so_bond: cap_key must be None or the name of the cap setting, "
                         "got {!r}".format(cap_key))
    if not isinstance(envelope, str):
        raise ValueError("plan_so_bond: envelope must be a string, got {!r}".format(envelope))
    shell_rows = tuple(shell_rows)
    if not all(isinstance(r, ShellRow) for r in shell_rows):
        raise ValueError("plan_so_bond: shell_rows must hold ShellRow entries (so_bond."
                         "shell_rows)")
    if caps.host_bytes is not None:
        try:
            cap_ok = float(caps.host_bytes) >= 0.0 and np.isfinite(float(caps.host_bytes))
        except (TypeError, ValueError):
            cap_ok = False
        if not cap_ok:
            raise ValueError("plan_so_bond: caps.host_bytes must be None (unlimited) or a "
                             "finite number of bytes >= 0, got {!r}".format(caps.host_bytes))
    if on_device and caps.device_bytes is not None:
        try:
            cap_ok = float(caps.device_bytes) >= 0.0 and np.isfinite(float(caps.device_bytes))
        except (TypeError, ValueError):
            cap_ok = False
        if not cap_ok:
            raise ValueError("plan_so_bond: caps.device_bytes must be None (unchecked) or a "
                             "finite number of bytes >= 0, got {!r}".format(caps.device_bytes))
    nmat = _positive_int("nmat", nmat, even=True)
    nvol = _positive_int("nvol", nvol)
    B = _positive_int("B", B)
    nd = _positive_int("nd", nd, even=True, what=" (2·norb_phys)")
    nb = min(nmat, 16) if nb is None else _positive_int("nb", nb)
    nb = min(nb, nmat)
    closed = _close_consumers(consumers)
    if on_device and closed != ("vertex", "flex_scf"):
        raise ValueError("plan_so_bond: compute = 'device' needs the consumer flex_scf alone "
                         "(vertex is implied), got the consumers {}".format(", ".join(closed)))
    if w_in_place is not None and not isinstance(w_in_place, (bool, np.bool_)):
        raise ValueError("plan_so_bond: w_in_place must be None, True or False, got {!r}"
                         .format(w_in_place))
    flex = "flex_scf" in closed
    if not isinstance(static_svd_only, (bool, np.bool_)):
        raise ValueError("plan_so_bond: static_svd_only must be a bool")
    if static_svd_only and (flex or "chi_dynamic" in closed or "chi_static" not in closed):
        raise ValueError("plan_so_bond: static_svd_only requires a static dressing plan")
    if flex and "chi_dynamic" in closed:
        raise ValueError("plan_so_bond: the consumer flex_scf cannot be combined with "
                         "chi_dynamic (both own the store slot chibar)")
    if flex and bool(write_chibar):
        raise ValueError("plan_so_bond: the consumer flex_scf takes no write_chibar (its store "
                         "writes no chibar archive), got write_chibar = {!r}".format(
                             write_chibar))
    if w_in_place is not None and not flex:
        raise ValueError("plan_so_bond: w_in_place applies to the consumer flex_scf only, "
                         "got {!r}".format(w_in_place))
    w_in_place = True if w_in_place is None else bool(w_in_place)
    if remedy_note is not None and not (isinstance(remedy_note, str) and remedy_note):
        raise ValueError("plan_so_bond: remedy_note must be None or a non-empty string, got "
                         "{!r}".format(remedy_note))
    if archive_remedy is not None and not (isinstance(archive_remedy, str) and archive_remedy):
        raise ValueError("plan_so_bond: archive_remedy must be None or a non-empty string, got "
                         "{!r}".format(archive_remedy))
    vertex_batch = bool(vertex_batch)
    if vertex_batch and "chi_dynamic" not in closed:
        raise ValueError("plan_so_bond: vertex_batch needs the consumer chi_dynamic (the vertex "
                         "batch reads dressed frequency batches)")
    ND = B * nd * nd
    dress_capacity = nb if ("chi_dynamic" in closed or flex) else 1
    keep_chi, write_chibar = bool(keep_chi), bool(write_chibar)
    rows = _plan_rows(closed, nmat=nmat, nvol=nvol, nd=nd, ND=ND,
                      dress_capacity=dress_capacity, keep_chi=keep_chi, layout=layout,
                      vertex_batch=vertex_batch, w_in_place=w_in_place,
                      static_svd_only=static_svd_only)
    S = _layout_entries(layout, B, nd)
    if on_device:
        rows = _device_host_rows(rows, nmat=nmat, nvol=nvol, S=S,
                                 dress_capacity=dress_capacity, keep_chi=keep_chi,
                                 placement=placement_request)
    extra = _extra_rows(extra_rows)
    rows = rows + _resident_rows(resident_rows, rows + extra) + extra
    phases = list(closed)
    for ph, _, _ in rows:
        if ph != "resident" and ph not in phases:
            phases.append(ph)
    peaks = [(1.25 * _phase_total(rows, c), c) for c in phases]
    peak, phase = max(peaks, key=lambda p: p[0])
    device_rows, peak_device, device_phase = (), None, ""
    if on_device:
        device_rows = _device_plan_rows(
            closed, nmat=nmat, nvol=nvol, nd=nd, ND=ND, dress_capacity=dress_capacity,
            keep_chi=keep_chi, layout=layout, placement=placement_request,
            w_in_place=w_in_place, guard=bool(device_guard))
        dextra = _extra_rows(device_extra_rows, arg="device_extra_rows")
        device_rows = (device_rows + _resident_rows(device_resident_rows, device_rows + dextra,
                                                    device=True) + dextra)
        dphases = list(phases)
        for ph, _, _ in device_rows:
            if ph != "resident" and ph not in dphases:
                dphases.append(ph)
        peak_device, device_phase = max(
            ((1.25 * _phase_total(device_rows, c), c) for c in dphases), key=lambda p: p[0])
    slots = (("chibar",) + (("chi",) if keep_chi else ())) if "chi_dynamic" in closed else ()
    aliases = ()
    if flex:
        slots = ("chibar",) if w_in_place else ("chibar", "W")
        aliases = (("W", "chibar"),) if w_in_place else ()
    cap = caps.host_bytes
    small = small_array_bound(caps)
    reason = ("spin-orbital bond plan: consumers {}; {} layout, {} placement; nmat = {}, "
              "nvol = {}, B = {}, nd = {}, ND = {}, nb = {}, dress_capacity = {}; estimated "
              "peak {:.3f} GiB in phase {}; host cap {}".format(
                  ", ".join(closed), layout, placement_request, nmat, nvol, B, nd, ND, nb,
                  dress_capacity, peak / _GIB,
                  phase, "unlimited" if cap is None else "{:.3f} GiB".format(cap / _GIB)))
    dcap = caps.device_bytes
    if on_device:
        reason += ("; compute on the device, bond store in {} memory; estimated device peak "
                   "{:.3f} GiB in phase {}; device cap {}".format(
                       placement_request, peak_device / _GIB, device_phase,
                       "unchecked" if dcap is None else "{:.3f} GiB".format(dcap / _GIB)))
    if cap is not None and peak > cap:
        solver = _solver_word(closed, rows)
        note = "" if remedy_note is None else " " + remedy_note
        if archive_remedy is not None and phase.startswith("archive_"):
            note += " " + archive_remedy
        # the static path's plan (the consumer pairing_static with the rows
        # of static_so_bond_rows, as _admit_so_bond_static builds it) keeps
        # no store slot: its refusal names the largest row of the peak phase
        # and the static scaling; every other plan keeps the store-slot text
        row_phases = {ph for ph, _, _ in rows}
        if "pairing_static" in closed and _STATIC_PHASES <= row_phases:
            name, nbytes = max(((nm, b) for ph, nm, b in rows if ph in ("resident", phase)),
                               key=lambda r: r[1])
            detail = "largest row in that phase: {} = {:.2f} GiB".format(name, nbytes / _GIB)
            scaling = _STATIC_SCALING
        elif _DYNAMIC_PHASES <= row_phases:
            name, nbytes = max(((nm, b) for ph, nm, b in rows if ph in ("resident", phase)),
                               key=lambda r: r[1])
            detail = "largest row in that phase: {} = {:.2f} GiB".format(name, nbytes / _GIB)
            scaling = _DYNAMIC_SCALING
        elif on_device and placement_request == "device":
            # the store slot is not a host row of a device store
            name, nbytes = max(((nm, b) for ph, nm, b in rows if ph in ("resident", phase)),
                               key=lambda r: r[1])
            detail = ("the bond store is in device memory; largest host row in that phase: "
                      "{} = {:.2f} GiB".format(name, nbytes / _GIB))
            scaling = "Memory grows as Nmat · nvol · B² · norb_phys⁴."
        else:
            slot = ("16·Nmat·nvol·ND² bytes" if layout == "dense" else
                    "16·Nmat·nvol·Σn_σ² bytes (Σn_σ² = (6/16)·ND²)")
            detail = "one store slot = {} = {:.2f} GiB".format(
                slot, _ENTRY * nmat * nvol * _layout_entries(layout, B, nd) / _GIB)
            scaling = "Memory grows as Nmat · nvol · B² · norb_phys⁴."
        if cap_key is not None:
            raise ValueError(
                "spin-orbital bond {} needs an estimated peak of {:.2f} GiB in phase {} (B = {} "
                "channels, ND = B·(2·norb_phys)² = {}, nvol = {}, Nmat = {}; {}) but the cap "
                "is {:.2f} GiB ({}).{} {} Reduce Nmat or the k grid, or raise {} (0 disables "
                "the check); pruning bond shells helps only for shells the per-shell table "
                "below shows with negligible coupling.\n{}".format(
                    solver, peak / _GIB, phase, B, ND, nvol, nmat, detail, cap / _GIB,
                    cap_key, note, scaling, cap_key, "\n".join(
                        part for part in (_row_table(rows), envelope,
                                          _shell_table(shell_rows, max_shells_key)) if part)))
        raise ValueError(
            "spin-orbital bond {} needs an estimated peak of {:.2f} GiB in phase {} (B = {} "
            "channels, ND = B·(2·norb_phys)² = {}, nvol = {}, Nmat = {}; {}) but the cap is "
            "{:.2f} GiB (caps.host_bytes).{} {} Reduce Nmat or the k grid, or prune bond "
            "shells.\n{}".format(
                solver, peak / _GIB, phase, B, ND, nvol, nmat, detail, cap / _GIB, note,
                scaling, _row_table(rows)))
    if on_device and dcap is not None and peak_device > dcap:
        solver = _solver_word(closed, rows)
        note = "" if remedy_note is None else " " + remedy_note
        if archive_remedy is not None and device_phase.startswith("archive_"):
            note += " " + archive_remedy
        raise ValueError(DEVICE_OVER_TEXT.format(
            solver=solver, peak=peak_device / _GIB, phase=device_phase, B=B, ND=ND, nvol=nvol,
            nmat=nmat, nb=nb, placement=placement_request, cap=float(dcap) / _GIB, note=note,
            remedy=DEVICE_OVER_REMEDY[placement_request], rows=_row_table(device_rows)))
    if log_summary:
        logger.info(reason)
    return SOBondPlan(
        nmat=nmat, nslices=nmat, nvol=nvol, B=B, nd=nd, ND=ND, nb=nb,
        dress_capacity=dress_capacity, consumers=closed, placement=placement_request,
        layout=layout, layout_reason=layout_reason, kernel_residency=compute, slots=slots,
        aliases=aliases, keep_chi=keep_chi, write_chibar=write_chibar,
        small_array_allowed=False, small_array_bytes=small, rows=rows, peak_host=peak,
        peak_device=peak_device, cap_host=None if cap is None else float(cap),
        cap_host_raw=caps.host_raw, cap_device=caps.device_bytes, reason=reason,
        peak_phase=phase, compute=compute, device_rows=device_rows,
        peak_device_phase=device_phase, static_svd_only=bool(static_svd_only))


def _resident_rows(resident_rows, others, *, device=False):
    """``resident_rows`` as a tuple of ``("resident", name, int bytes)``;
    a name that repeats one of ``others`` (the plan's other rows) or another
    resident row is refused (``device``: the texts name the device rows)."""
    arg, row_word, plan_row = (
        ("device_resident_rows", "device resident row", "a device row") if device
        else ("resident_rows", "resident row", "a row"))
    names = {name for _, name, _ in others}
    out = []
    for row in tuple(resident_rows):
        ok = isinstance(row, tuple) and len(row) == 2
        if ok:
            name, b = row
            ok = isinstance(name, str) and name and _is_int(b) and int(b) >= 0
        if not ok:
            raise ValueError("plan_so_bond: {} must hold (name, bytes) tuples with a "
                             "non-empty string name and bytes an integer >= 0, got {!r}"
                             .format(arg, row))
        if name in names:
            raise ValueError("plan_so_bond: {} {!r} duplicates {} of the plan"
                             .format(row_word, name, plan_row))
        names.add(name)
        out.append(("resident", name, int(b)))
    return tuple(out)


def _extra_rows(extra_rows, *, arg="extra_rows"):
    """``extra_rows`` (the argument ``arg``) as a tuple of ``(phase, name,
    int bytes)``."""
    out = []
    for row in tuple(extra_rows):
        ok = isinstance(row, tuple) and len(row) == 3
        if ok:
            ph, name, b = row
            ok = (isinstance(ph, str) and ph and ph != "resident" and isinstance(name, str)
                  and name and _is_int(b) and int(b) >= 0)
        if not ok:
            raise ValueError("plan_so_bond: {} must hold (phase, name, bytes) tuples "
                             "with non-empty string phase and name, a phase other than "
                             "'resident' and bytes an integer >= 0, got {!r}".format(arg, row))
        out.append((ph, name, int(b)))
    return tuple(out)


# ---------------------------------------------------------------------------
# Memory estimators of the S_z-sector eigen solve
# ---------------------------------------------------------------------------

def _int_at_least(helper, name, value, low):
    if not _is_int(value) or int(value) < low:
        raise ValueError("{}: {} must be an integer >= {}, got {!r}".format(
            helper, name, low, value))
    return int(value)


def _int_list(value):
    """``value`` as a list of Python integers, or ``None`` when it is not a
    one-dimensional sequence of integers."""
    if isinstance(value, np.ndarray):
        if value.ndim != 1:
            return None
        value = value.tolist() if np.issubdtype(value.dtype, np.integer) else list(value)
    if not isinstance(value, (list, tuple)) or not all(_is_int(v) for v in value):
        return None
    return [int(v) for v in value]


#: the Python-level bookkeeping of one call (array headers, index tuples,
#: result records): a fixed allowance that does not scale with the data
_CALL_OVERHEAD = 16 * 1024
#: the entries of one iterator buffer numpy < 2 allocates per operand of a
#: broadcast ``einsum`` contraction (``numpy.BUFSIZE``)
_EINSUM_BUFFER = 8192


#: the largest operator dimension the failure-only dense fallback of the
#: ARPACK solve diagonalizes (``hwave.solver.eliashberg.eigen._DENSE_FALLBACK_MAX``, pinned equal
#: by a test)
DENSE_FALLBACK_MAX = 2000


#: complex entries per dimension of the ``zgeev`` workspace ``work`` that
#: ``np.linalg.eig`` allocates: the largest optimal ``lwork / dim`` seen
#: across LAPACK builds (a library-independent bound), with a floor of
#: ``_ZGEEV_WORK_FLOOR`` entries (the fixed minimum some builds, e.g.
#: Accelerate, request at small dimensions)
_ZGEEV_WORK_PER_DIM = 130
_ZGEEV_WORK_FLOOR = 4352


#: the eigenpairs of the which='LM' solve that sizes ``spectral_shift = "auto"``
#: (``hwave.solver.eliashberg.eigen._solve_leading``: ``min(6, dim - 2)``)
_SHIFT_ESTIMATE_PAIRS = 6


def _arpack_retained_bytes(dim, k, shift_kind):
    """The outputs an ARPACK solve keeps alive into its largest-real solve
    (and into the dense fallback after it), by the kind of ``[eliashberg]
    spectral_shift`` (:func:`_shift_kind`), with ``p = min(6, dim - 2)``:

    * ``"numeric"``: ``0`` (one largest-real solve, nothing kept);
    * ``"auto"``: ``16 p (dim + 1)``, the eigenvectors and eigenvalues of the
      which='LM' spectral-radius solve that sizes the shift;
    * ``"none"`` (unshifted): ``16 (p (dim + 1) + k)``: the eigenvalues of
      the first which='LM' solve, whose eigenvectors are one of the ``3 k``
      reduced columns of the ARPACK branch, plus the allowance of
      ``"auto"``. The largest-real re-solve sizes its shift from the first
      set and runs no spectral-radius solve, so that allowance is a margin."""
    if shift_kind == "numeric":
        return 0
    radius_set = max(0, min(_SHIFT_ESTIMATE_PAIRS, dim - 2)) * (dim + 1)
    return _ENTRY * (radius_set + (k if shift_kind == "none" else 0))


def _arpack_working_set_bytes(dim, k):
    """One ARPACK solve's Krylov working set, ``16 (ncv dim + 3 ncv^2 + 14
    ncv + 3 dim)`` with ``ncv = min(max(2k + 1, 20), dim)``: the Krylov
    basis, ``workl = 3 ncv^2 + 5 ncv``, ``workev``, ``rwork``, the Ritz
    values, ``workd`` and ``resid``."""
    ncv = min(max(2 * k + 1, 20), dim)
    return _ENTRY * (ncv * dim + 3 * ncv * ncv + 14 * ncv + 3 * dim)


def _shift_kind(name, spectral_shift):
    """The kind of the run's ``[eliashberg] spectral_shift``: ``"none"``
    (``None`` or ``"none"`` in any case: the unshifted solve), ``"auto"``,
    or ``"numeric"`` (a value that is not a bool and converts by ``float()``
    to a positive finite number, as the solver accepts it). Anything else is
    refused (``ValueError`` naming ``name``)."""
    if spectral_shift is None:
        return "none"
    if isinstance(spectral_shift, str):
        if spectral_shift.strip().lower() == "none":
            return "none"
        if spectral_shift == "auto":
            return "auto"
    elif not isinstance(spectral_shift, (bool, np.bool_)):
        try:
            value = float(spectral_shift)
        except (TypeError, ValueError, OverflowError):
            value = float("nan")
        if np.isfinite(value) and value > 0.0:
            return "numeric"
    raise ValueError('{}: spectral_shift must be None, "none", "auto" or a positive finite '
                     "number, got {!r}".format(name, spectral_shift))


def _arpack_retry_bytes(dim, k):
    """The second Krylov working set of an ARPACK branch above
    :data:`DENSE_FALLBACK_MAX`, whatever the shift: there no dense fallback
    runs, and after a late failure of the largest-real solve (its arrays
    kept alive by the exception's frames) the failed-solve contract runs a
    which='LM' solve for finite placeholder vectors. At ``dim <=``
    :data:`DENSE_FALLBACK_MAX` no second ARPACK solve starts while a failed
    one is alive (the failure goes to the dense fallback, whose row is at
    least one working set), so the term is ``0`` there."""
    if dim > DENSE_FALLBACK_MAX:
        return _arpack_working_set_bytes(dim, k)
    return 0


def _dense_fallback_bytes(dim):
    """The bytes of the dense fallback after a failed ARPACK solve of a
    ``dim``-dimensional operator, while ``np.linalg.eig`` runs: ``16 (4
    dim^2 + 2 dim) + 16 max(130 dim, 4352) + 8 * 2 dim`` when ``dim <=``
    :data:`DENSE_FALLBACK_MAX`, else ``0`` (no fallback runs).

    The bound covers the two moments of the fallback. While
    ``np.linalg.eig`` runs, the Python allocations (seen by ``tracemalloc``)
    are ``16 (2 dim^2 + dim)``: the matrix built column by column and the
    eigenvector and eigenvalue outputs of ``np.linalg.eig`` (the one basis
    column of the build is left to the call allowance); the native ones are
    ``16 (2 dim^2 + dim) + 16 max(130 dim, 4352) + 8 * 2 dim`` (inside
    ``np.linalg.eig``; not seen by ``tracemalloc`` on numpy 1.x, partly
    seen on some numpy 2 builds): its copy of the input,
    LAPACK's right eigenvectors and eigenvalues, the ``zgeev`` workspace
    ``work`` (``max(130 dim, 4352)`` complex entries,
    :data:`_ZGEEV_WORK_PER_DIM`, :data:`_ZGEEV_WORK_FLOOR`) and ``rwork``
    (``2 dim`` reals). After ``np.linalg.eig`` returns, its native buffers
    are freed and the Python allocations are ``16 (3 dim^2 + dim)``: the
    matrix, the eigenvectors and their copy reordered by largest real part,
    with no native share; both moments stay within the bound. The ARPACK
    work arrays of the failed solve stay alive during the fallback (the
    exception keeps the solver's frame), so a row adds this to the ARPACK
    branch, never in place of it. Above :data:`DENSE_FALLBACK_MAX` no
    fallback runs: after a late failure the failed-solve contract runs a
    second ``which='LM'`` solve for finite placeholder vectors while the
    first one's work arrays are alive, for every shift, and the ARPACK
    branch reserves that second working set there
    (:func:`_arpack_retry_bytes`)."""
    if dim > DENSE_FALLBACK_MAX:
        return 0
    return (_ENTRY * (4 * dim * dim + 2 * dim)
            + _ENTRY * max(_ZGEEV_WORK_PER_DIM * dim, _ZGEEV_WORK_FLOOR) + 8 * 2 * dim)


def _check_sector_dims(name, dims, n_sector_vec):
    d = _int_list(dims)
    if not d or any(v < 0 for v in d):
        raise ValueError("{}: dims must be a non-empty sequence of integers >= 0, got {!r}"
                         .format(name, dims))
    n = _int_list(n_sector_vec)
    if n is None or len(n) != len(d) or any(v < 0 for v in n):
        raise ValueError("{}: n_sector_vec must be a sequence of {} integers >= 0 (one per "
                         "dims entry), got {!r}".format(name, len(d), n_sector_vec))
    for p, (dim, n_p) in enumerate(zip(d, n)):
        if 2 * dim > n_p:
            raise ValueError("{}: dims[{}] = {} exceeds n_sector_vec[{}] / 2 = {} / 2".format(
                name, p, dim, p, n_p))
    return d, n


def _check_full_gap(name, n_full_gap, n):
    total_n = sum(n)
    if not _is_int(n_full_gap) or int(n_full_gap) < total_n:
        raise ValueError("{}: n_full_gap must be an integer >= sum(n_sector_vec) = {}, got {!r}"
                         .format(name, total_n, n_full_gap))
    return int(n_full_gap)


def estimate_sector_solver_bytes(dims, k, n_full_gap, *, n_sector_vec, dense_fallback=False,
                                 spectral_shift=None):
    """The host bytes of the per-sector eigen solve of the S_z-packed pairing
    kernel, for ``k`` kept eigenpairs.

    ``dims[p]`` is the reduced dimension of sector ``p`` and
    ``n_sector_vec[p]`` the length of its sector vector (``0 <= dims[p] <=
    n_sector_vec[p] / 2``); ``n_full_gap >= sum(n_sector_vec)`` is the
    length of one dense gap. Per sector (16 bytes per complex entry,
    ``n_p = n_sector_vec[p]``):

    * dense branch, ``dim <= max(2k + 1, 20)``: ``16 (7 dim^2 + 3 n_p dim +
      4 dim)`` (the identity input, the copy ``np.linalg.eig`` makes, its
      eigenvectors, the reduced matrix and the 2-norm's copy of it; the
      lifted input, the operator's column-by-column image and its stacked
      form, ``n_p x dim`` each);
    * ARPACK branch: ``16 (ncv dim + 3 ncv^2 + 14 ncv + 3 dim) + 24 n_p +
      6 * 16 n_p + 16 * 3 k (dim + n_p)`` with ``ncv = min(max(2k + 1, 20),
      dim)`` (the Krylov basis, ``workl = 3 ncv^2 + 5 ncv``, ``workev``,
      ``rwork``, the Ritz values, ``workd``, ``resid``; the index arrays and
      the sector-vector temporaries; the returned eigenvectors, those the
      largest-real re-solve keeps from the first solve and the residual
      images of the ``k`` pairs: three reduced and three sector-vector
      columns per pair), plus the outputs kept alive into the largest-real
      solve by ``spectral_shift`` (the run's ``[eliashberg]
      spectral_shift``; default ``None``, unshifted;
      :func:`_arpack_retained_bytes`: ``0`` for a number, ``16 p (dim + 1)``
      for ``"auto"``, ``16 (p (dim + 1) + k)`` unshifted, ``p = min(6, dim -
      2)``), plus, above :data:`DENSE_FALLBACK_MAX` only and for every shift,
      a second Krylov working set ``16 (ncv dim + 3 ncv^2 + 14 ncv + 3
      dim)`` (the placeholder which='LM' solve that runs after a late failure
      while the failed solve's arrays are alive; :func:`_arpack_retry_bytes`);
    * null operator: ``16 (min(k, dim) (dim + n_p) + n_full_gap)`` (unit
      vectors, their lifts and one scattered gap).

    With ``dense_fallback = True`` an ARPACK-branch sector also counts the
    failure-only dense fallback of the solve (:func:`_dense_fallback_bytes`,
    nonzero for ``dim <=`` :data:`DENSE_FALLBACK_MAX`) on its branch; the
    default leaves it out. A sector counts the larger of its branch and the null-operator row
    (whether an operator vanishes is known only at run time). The result is
    the maximum over sectors plus ``16 (k + sum_p min(k, dim_p))
    n_full_gap`` (the candidate gaps of every sector, alive until the merge,
    and the stacked kept gaps), ``16 sum_p min(k, dim_p) dim_p`` (the reduced
    eigenvectors) and :data:`_CALL_OVERHEAD`. Arguments outside these ranges
    are refused (``ValueError`` naming the argument)."""
    name = "estimate_sector_solver_bytes"
    d, n = _check_sector_dims(name, dims, n_sector_vec)
    k = _int_at_least(name, "k", k, 1)
    n_full_gap = _check_full_gap(name, n_full_gap, n)
    if not isinstance(dense_fallback, (bool, np.bool_)):
        raise ValueError("{}: dense_fallback must be a bool, got {!r}".format(
            name, dense_fallback))
    shift = _shift_kind(name, spectral_shift)
    cut = max(2 * k + 1, 20)
    worst = 0
    for dim, n_p in zip(d, n):
        if dim <= cut:
            branch = _ENTRY * (7 * dim * dim + 3 * n_p * dim + 4 * dim)
        else:
            branch = (_arpack_working_set_bytes(dim, k) + _arpack_retry_bytes(dim, k)
                      + 24 * n_p + 6 * _ENTRY * n_p + _ENTRY * 3 * k * (dim + n_p)
                      + _arpack_retained_bytes(dim, k, shift))
            if dense_fallback:
                branch += _dense_fallback_bytes(dim)
        null = _ENTRY * (min(k, dim) * (dim + n_p) + n_full_gap)
        worst = max(worst, branch, null)
    kept = sum(min(k, dim) for dim in d)
    return int(worst + _ENTRY * (k + kept) * n_full_gap
               + _ENTRY * sum(min(k, dim) * dim for dim in d) + _CALL_OVERHEAD)


def estimate_packed_kernel_workspace_bytes(B, pp_pair_counts, nvol, nfreq):
    """The host bytes of the S_z-packed pairing kernel's workspace.

    ``pp_pair_counts`` are the gap pairs ``n_p`` of the three pp sectors,
    ``B`` the bond channels, ``nvol`` the k points and ``nfreq`` the
    fermionic frequencies (all positive integers; ``ValueError`` naming the
    argument otherwise). With ``grid = nvol nfreq`` and ``n = max_p n_p``,
    returns a dict (16 bytes per complex entry):

    * ``hoisted_blocks = 16 B^2 sum_p n_p^2 grid`` (the vertex blocks of
      every pp sector, hoisted once);
    * ``g2_sectors = 16 sum_p n_p^2 grid`` (the pair propagator per pp
      sector);
    * ``hoist_workspace = 16 * 6 n^2 grid`` (the hoisting of one channel
      pair: the raw block, its boson-to-tau image, the inverse spatial FFT's
      output and per-axis intermediate, the FFT's internal buffers and, on
      numpy < 2, the contiguous copy its FFT makes of a swapped axis);
    * ``g2_gather = 16 n^2 grid`` (the pair propagator of one sector as
      gathered, before its contiguous copy);
    * ``matvec_workspace = 16 (max(3 + B, 6) n grid + 3 * 8192)`` (one
      matrix-vector product: the ``B`` output accumulators, the transformed
      input, its rolled copy and one leg product; or the transform stage --
      the input, the fermion-to-tau image and its phased copy, the spatial
      FFT's output and intermediate and an axis-swap copy; plus the iterator
      buffers of an ``einsum`` contraction on numpy < 2, one per operand);
    * ``call_overhead`` (:data:`_CALL_OVERHEAD`).

    The constructor needs ``hoisted_blocks + g2_sectors + hoist_workspace +
    g2_gather + call_overhead``; a product on the built kernel needs
    ``matvec_workspace + call_overhead`` on top of the kept blocks.
    """
    name = "estimate_packed_kernel_workspace_bytes"
    B = _int_at_least(name, "B", B, 1)
    counts = _int_list(pp_pair_counts)
    if counts is None or len(counts) != 3 or any(c < 1 for c in counts):
        raise ValueError("{}: pp_pair_counts must be three positive integers, got {!r}".format(
            name, pp_pair_counts))
    nvol = _int_at_least(name, "nvol", nvol, 1)
    nfreq = _int_at_least(name, "nfreq", nfreq, 1)
    sq = sum(c * c for c in counts)
    grid = nvol * nfreq
    n = max(counts)
    return {"hoisted_blocks": _ENTRY * B * B * sq * grid,
            "g2_sectors": _ENTRY * sq * grid,
            "hoist_workspace": _ENTRY * 6 * n * n * grid,
            "g2_gather": _ENTRY * n * n * grid,
            "matvec_workspace": _ENTRY * (max(3 + B, 6) * n * grid + 3 * _EINSUM_BUFFER),
            "call_overhead": _CALL_OVERHEAD}


# ---------------------------------------------------------------------------
# Admission rows of the static spin-orbital bond path
# ---------------------------------------------------------------------------

_SOLVER_MODES = ("eigenvalue", "iteration", "both")


def _shape3(helper, spatial_shape):
    if (not isinstance(spatial_shape, (tuple, list, np.ndarray)) or len(spatial_shape) != 3
            or not all(_is_int(x) and int(x) >= 1 for x in spatial_shape)):
        raise ValueError("{}: spatial_shape must be three integers >= 1, got {!r}".format(
            helper, spatial_shape))
    return tuple(int(x) for x in spatial_shape)


def _even_at_least_2(helper, name, value):
    value = _int_at_least(helper, name, value, 2)
    if value % 2:
        raise ValueError("{}: {} must be an even integer >= 2, got {!r}".format(
            helper, name, value))
    return value


def _solver_mode(helper, solver_mode):
    if not (isinstance(solver_mode, str) and solver_mode in _SOLVER_MODES):
        raise ValueError("{}: solver_mode must be 'eigenvalue', 'iteration' or 'both', got {!r}"
                         .format(helper, solver_mode))
    return solver_mode


def n_trim(spatial_shape):
    """The number of momenta fixed by ``k -> -k`` on the mesh
    ``spatial_shape``: ``prod_i (2 if N_i is even else 1)`` (a singleton axis
    gives 1)."""
    out = 1
    for x in _shape3("n_trim", spatial_shape):
        out *= 2 if x % 2 == 0 else 1
    return out


class PPSectorDims(NamedTuple):
    """The pair-S_z sectors ``(+1, 0, -1)`` of a static spin-orbital gap
    ``(nd, nd) + spatial_shape``: the orbital pairs per momentum, the sector
    vector lengths (``pair_counts * nvol``) and the antisymmetric
    dimensions."""
    pair_counts: tuple
    n_sector_vec: tuple
    dims: tuple


def pp_sector_dims(nd, spatial_shape):
    """The pair-S_z sector sizes of a static gap, with ``norb = nd / 2``,
    ``nvol = prod(spatial_shape)`` and ``N_TRIM =`` :func:`n_trim`: pair
    counts ``(norb^2, 2 norb^2, norb^2)``, dimensions ``((norb^2 nvol - norb
    N_TRIM) / 2, norb^2 nvol, (norb^2 nvol - norb N_TRIM) / 2)`` (the two
    equal-spin sectors carry the fixed points of the antisymmetry; their sum
    is ``(nd^2 nvol - nd N_TRIM) / 2``). ``nd`` must be an even integer >= 2
    (``ValueError`` naming the argument)."""
    name = "pp_sector_dims"
    nd = _even_at_least_2(name, "nd", nd)
    shape = _shape3(name, spatial_shape)
    nvol = int(np.prod(shape))
    norb = nd // 2
    trim = n_trim(shape)
    pair_counts = (norb * norb, 2 * norb * norb, norb * norb)
    equal = (norb * norb * nvol - norb * trim) // 2
    return PPSectorDims(pair_counts, tuple(c * nvol for c in pair_counts),
                        (equal, norb * norb * nvol, equal))


def estimate_dense_layout_solver_bytes(dim, k, n, solver_mode, *, max_iter, spectral_shift=None):
    """The host bytes of the dense layout's eigensolver on the antisymmetric
    coordinates (``dim``) of a gap of length ``n``, for ``k`` eigenpairs and
    at most ``max_iter`` power steps (16 bytes per complex entry):

    * eigenvalue, the solver's own cut: the direct dense branch when ``k >=
      dim - 1``, ``D = 16 (7 dim^2 + 3 n dim + 4 dim)`` (the identity input,
      the lifted input, the operator's image column by column and stacked,
      the reduced matrix, ``np.linalg.eig``'s copy and eigenvectors); else
      ARPACK, ``A = 16 (ncv dim + 3 ncv^2 + 14 ncv + 3 dim) + 24 n + 6 * 16 n
      + 16 * 3 k (dim + n) + R`` with ``ncv = min(max(2k + 1, 20), dim)`` and
      ``R`` the outputs kept alive into the largest-real solve by
      ``spectral_shift`` (default ``None``, unshifted;
      :func:`_arpack_retained_bytes`: ``0`` for a number, ``16 p (dim + 1)``
      for ``"auto"``, ``16 (p (dim + 1) + k)`` unshifted, ``p = min(6, dim -
      2)``), plus, above :data:`DENSE_FALLBACK_MAX` only and for every shift,
      a second Krylov working set ``16 (ncv dim + 3 ncv^2 + 14 ncv + 3 dim)``
      (the placeholder which='LM' solve after a late failure;
      :func:`_arpack_retry_bytes`), plus the
      failure-only dense fallback (:func:`_dense_fallback_bytes`, for
      ``dim <=`` :data:`DENSE_FALLBACK_MAX`); either branch adds ``16 k n +
      16 k dim + 24 n`` (the mapped-back gaps, the reduced eigenvectors, the
      basis index arrays) and :data:`_CALL_OVERHEAD`;
    * iteration: ``16 (6 dim + 4 n) + 24 n + 80 max_iter`` (the iterates and
      their lifts, the index arrays and the per-step bookkeeping of the
      power loop) plus :data:`_CALL_OVERHEAD`;
    * both: their sum.

    Of these, the ARPACK work arrays and the iterates are Python allocations
    (seen by ``tracemalloc``); ``np.linalg.eig``'s copy of its input, its
    LAPACK eigenvectors and the ``zgeev`` workspace are native allocations,
    sized from the LAPACK interface (:func:`_dense_fallback_bytes`): not
    traced on numpy 1.x, partly traced on some numpy 2 builds. The row
    budgets both shares.
    In the fallback the native share exists only while
    ``np.linalg.eig`` runs; after it the Python allocations grow to three
    ``dim x dim`` arrays (the matrix, the eigenvectors and their reordered
    copy), still within ``F``.
    Arguments: ``dim, k, max_iter >= 1``, ``n >= 2 dim`` integers,
    ``solver_mode`` one of ``"eigenvalue"``, ``"iteration"``, ``"both"``
    (``ValueError`` naming the argument)."""
    name = "estimate_dense_layout_solver_bytes"
    dim = _int_at_least(name, "dim", dim, 1)
    k = _int_at_least(name, "k", k, 1)
    n = _int_at_least(name, "n", n, 2 * dim)
    solver_mode = _solver_mode(name, solver_mode)
    max_iter = _int_at_least(name, "max_iter", max_iter, 1)
    shift = _shift_kind(name, spectral_shift)
    total = 0
    if solver_mode in ("eigenvalue", "both"):
        if k >= dim - 1:
            branch = _ENTRY * (7 * dim * dim + 3 * n * dim + 4 * dim)
        else:
            branch = (_arpack_working_set_bytes(dim, k) + _arpack_retry_bytes(dim, k)
                      + 24 * n + 6 * _ENTRY * n + _ENTRY * 3 * k * (dim + n)
                      + _arpack_retained_bytes(dim, k, shift) + _dense_fallback_bytes(dim))
        total += branch + _ENTRY * k * n + _ENTRY * k * dim + 24 * n + _CALL_OVERHEAD
    if solver_mode in ("iteration", "both"):
        total += _ENTRY * (6 * dim + 4 * n) + 24 * n + 80 * max_iter + _CALL_OVERHEAD
    return int(total)


def estimate_sector_iteration_bytes(dims, n_full_gap, *, n_sector_vec, max_iter):
    """The host bytes of the per-sector power iteration of the S_z-packed
    pairing kernel: ``max_p 16 (6 dim_p + 3 n_p) + 16 * 4 n_full_gap + 80
    max_iter`` plus :data:`_CALL_OVERHEAD` (one sector's run on its reduced
    coordinates and sector vector, the three lifted sector gaps, the initial
    gap and the per-step bookkeeping of the power loop). ``dims``,
    ``n_sector_vec`` and ``n_full_gap`` follow
    :func:`estimate_sector_solver_bytes`; ``max_iter >= 1`` (``ValueError``
    naming the argument)."""
    name = "estimate_sector_iteration_bytes"
    d, n = _check_sector_dims(name, dims, n_sector_vec)
    n_full_gap = _check_full_gap(name, n_full_gap, n)
    max_iter = _int_at_least(name, "max_iter", max_iter, 1)
    worst = max(_ENTRY * (6 * dim + 3 * n_p) for dim, n_p in zip(d, n))
    return int(worst + _ENTRY * 4 * n_full_gap + 80 * max_iter + _CALL_OVERHEAD)


#: numpy reuses a temporary operand in place only from this size on
_NUMPY_ELIDE_BYTES = 256 * 1024


def _green_static_transient(nmat, nvol, nd):
    """The ``transient`` row of ``green_static`` (:func:`static_so_bond_rows`)."""
    from hwave.solver import fingerprint
    G = _ENTRY * nmat * nvol * nd * nd
    slice_bytes = _ENTRY * nvol * nd * nd
    chunk = fingerprint.CHUNK_BYTES
    if slice_bytes <= chunk:
        block = slice_bytes * min(fingerprint._MAX_FREQ_GATHER, nmat,
                                  max(1, chunk // slice_bytes))
    else:
        row = _ENTRY * nd * nd
        block = row * max(1, chunk // row)
    build = 2 * slice_bytes + min(G, _NUMPY_ELIDE_BYTES)
    digest = 3 * block + block // 8 - G
    return max(build, digest)


#: the fixed part of the resident row of a Green function read from a file
#: (:func:`static_so_bond_resident_rows`): the zip and validator overhead of
#: the read step that does not scale with the file, over its ``3G`` peak
#: (inside ``carrier_build``); resident, because part of it is
#: reference-cycle garbage that stays alive until the next cyclic collection
_FILE_READ_BYTES = 262144
#: the factor of the part of that row that scales with the file: the bytes of
#: the members other than ``green`` (each is materialised once by the checks,
#: and a check forms at most a few temporaries of a member's size; measured at
#: most 2.3 times the member bytes, on ``wavevector_index``)
_FILE_READ_MEMBER_FACTOR = 4


def static_so_bond_rows(*, nmat, nvol, B, nd, layout, solver_mode, num_eigenvalues, max_iter,
                        spatial_shape, spectral_shift=None):
    """The admission rows ``(phase, name, bytes)`` of the static
    spin-orbital bond path beyond the consumers' rows (pass them to
    :func:`plan_so_bond` as ``extra_rows``).

    With ``G = 16 nmat nvol nd^2`` (one Green function), ``T4 = 16 nvol
    nd^4``, ``S`` the entries of one ``ND x ND`` code-slot matrix in
    ``layout`` (``ND^2`` dense, ``sum_sigma n_sigma^2`` packed), ``n = nd^2
    nvol`` (one gap), ``ND = B nd^2`` and ``OV =`` :data:`_CALL_OVERHEAD`:

    * ``green_static``: ``carrier_build = 4G`` (the carrier and its build
      temporaries), ``call_overhead = OV``, ``eigendecomposition = E = 16
      nvol nd^2 + 8 nvol nd`` (the band's eigenvectors and eigenvalues, held
      during the build) and ``transient = max(2 E_k + min(G, 256 KiB), 3 C +
      C/8 - G)``. ``E_k = 16 nvol nd^2`` (the build's ``V^dagger`` and ``V
      V^dagger``); ``min(G, 256 KiB)`` is the one Green-sized temporary of
      the tail assembly that numpy reuses in place only from 256 KiB on; the
      second term is the ``fp_green`` digest, which holds up to three
      gathered blocks of ``C`` bytes and the finiteness mask (``C/8``) beside
      the resident ``3G`` carrier, with ``C = E_k min(16, nmat, max(1,
      CHUNK_BYTES / E_k))`` when one frequency slice ``E_k`` fits in
      ``CHUNK_BYTES`` (the digest gathers at most 16 frequencies per block),
      else ``C = 16 nd^2 max(1, CHUNK_BYTES / (16 nd^2))``;
    * ``pairing_static``: ``carrier = 3G`` (the carrier stays resident from
      here to the end of the solve);
    * ``g2_static``: ``carrier = 3G``, ``v_static = 16 nvol S`` (``V_bare +
      V_fluct`` formed in place in ``V_bare``), ``g2_roll = G``, ``g2_out = 2
      T4``, ``call_overhead = OV``;
    * ``kernel_static``: ``carrier``, ``v_static``, ``g2 = T4``,
      ``kernel_workspace`` and ``eigensolver``. Dense: ``kernel_workspace =
      16 nvol ND^2 + 3 T4 + (3 + B) 16 n + 16 nvol nd^2`` (the hoisted
      blocks, one block's hoisting temporaries, the gap work and the
      transformed bare block) and ``eigensolver =``
      :func:`estimate_dense_layout_solver_bytes` on the antisymmetric
      dimension ``(nd^2 nvol - nd N_TRIM) / 2``. Packed: ``kernel_workspace``
      = the sum of :func:`estimate_packed_kernel_workspace_bytes` ``(B,
      pair_counts, nvol, 1)`` and ``eigensolver`` =
      :func:`estimate_sector_solver_bytes` (with the dense fallback) for the
      eigenvalue, :func:`estimate_sector_iteration_bytes` for the iteration,
      their sum for both, on :func:`pp_sector_dims`.

    ``Gamma_B`` stays the plan's resident row. Arguments: ``nmat`` a
    positive even integer, ``nvol == prod(spatial_shape)``, ``B >= 1``,
    ``nd`` an even integer >= 2, ``layout`` ``"dense"`` or ``"sz_packed"``,
    ``solver_mode`` as :func:`estimate_dense_layout_solver_bytes`,
    ``num_eigenvalues >= 1``, ``max_iter >= 1``, ``spectral_shift`` the run's
    ``[eliashberg] spectral_shift`` (``None``, ``"none"``, ``"auto"`` or a
    positive finite number; it sets the outputs the ARPACK branch keeps
    alive, see :func:`estimate_dense_layout_solver_bytes`) (``ValueError``
    naming the
    argument).

    A Green function read from ``[eliashberg] bond_green`` adds the resident
    row of :func:`static_so_bond_resident_rows`; the rows above are unchanged."""
    name = "static_so_bond_rows"
    _shift_kind(name, spectral_shift)
    nmat = _even_at_least_2(name, "nmat", nmat)
    nvol = _int_at_least(name, "nvol", nvol, 1)
    B = _int_at_least(name, "B", B, 1)
    nd = _even_at_least_2(name, "nd", nd)
    if not (isinstance(layout, str) and layout in LAYOUTS):
        raise ValueError("{}: layout must be 'dense' or 'sz_packed', got {!r}".format(
            name, layout))
    solver_mode = _solver_mode(name, solver_mode)
    k = _int_at_least(name, "num_eigenvalues", num_eigenvalues, 1)
    max_iter = _int_at_least(name, "max_iter", max_iter, 1)
    shape = _shape3(name, spatial_shape)
    if nvol != int(np.prod(shape)):
        raise ValueError("{}: nvol must equal prod(spatial_shape) = {}, got {!r}".format(
            name, int(np.prod(shape)), nvol))
    G = _ENTRY * nmat * nvol * nd * nd
    T4 = _ENTRY * nvol * nd ** 4
    S = _layout_entries(layout, B, nd)
    green_transient = _green_static_transient(nmat, nvol, nd)
    eigen = _ENTRY * nvol * nd * nd + 8 * nvol * nd
    n = nd * nd * nvol
    ND = B * nd * nd
    v_static = _ENTRY * nvol * S
    sectors = pp_sector_dims(nd, shape)
    if layout == "dense":
        workspace = (_ENTRY * nvol * ND * ND + 3 * T4 + (3 + B) * _ENTRY * n
                     + _ENTRY * nvol * nd * nd)
        eigensolver = estimate_dense_layout_solver_bytes(sum(sectors.dims), k, n, solver_mode,
                                                         max_iter=max_iter,
                                                         spectral_shift=spectral_shift)
    else:
        workspace = sum(estimate_packed_kernel_workspace_bytes(
            B, sectors.pair_counts, nvol, 1).values())
        eigensolver = 0
        if solver_mode in ("eigenvalue", "both"):
            eigensolver += estimate_sector_solver_bytes(
                sectors.dims, k, n, n_sector_vec=sectors.n_sector_vec, dense_fallback=True,
                spectral_shift=spectral_shift)
        if solver_mode in ("iteration", "both"):
            eigensolver += estimate_sector_iteration_bytes(
                sectors.dims, n, n_sector_vec=sectors.n_sector_vec, max_iter=max_iter)
    rows = (("green_static", "carrier_build", 4 * G),
            ("green_static", "call_overhead", _CALL_OVERHEAD),
            ("green_static", "eigendecomposition", eigen),
            ("green_static", "transient", green_transient),
            ("pairing_static", "carrier", 3 * G),
            ("g2_static", "carrier", 3 * G),
            ("g2_static", "v_static", v_static),
            ("g2_static", "g2_roll", G),
            ("g2_static", "g2_out", 2 * T4),
            ("g2_static", "call_overhead", _CALL_OVERHEAD),
            ("kernel_static", "carrier", 3 * G),
            ("kernel_static", "v_static", v_static),
            ("kernel_static", "g2", T4),
            ("kernel_static", "kernel_workspace", workspace),
            ("kernel_static", "eigensolver", eigensolver))
    return tuple((ph, nm, int(b)) for ph, nm, b in rows)


def dynamic_so_bond_rows(*, nmat, nvol, B, nd, layout, solver_mode, num_eigenvalues, max_iter,
                         spatial_shape, spectral_shift=None):
    """The admission rows ``(phase, name, bytes)`` of the dynamic
    spin-orbital bond path beyond the consumers' rows (pass them to
    :func:`plan_so_bond` as ``extra_rows`` with ``consumers =
    ("chi_dynamic",)`` and ``vertex_batch=True``).

    With ``G = 16 nmat nvol nd^2``, ``T4 = 16 nmat nvol nd^4``, ``S`` the
    entries of one ``ND x ND`` code-slot matrix in ``layout``, ``n = nd^2
    nvol nmat`` (one gap), ``ND = B nd^2`` and ``OV =``
    :data:`_CALL_OVERHEAD`:

    * ``green_dynamic``: the rows of ``green_static`` in
      :func:`static_so_bond_rows` (the same Green function is built);
    * ``chi_dynamic``: ``carrier = 3G`` beside the plan's own rows (the store
      slot, the bubble, the dressing batch and the vertex batch, which
      overwrites the slot in place);
    * ``g2_dynamic``: ``carrier``, ``vertex_store = 16 nmat nvol S``,
      ``g2_roll = G``, ``g2_out = 2 T4``, ``call_overhead = OV``;
    * ``kernel_dynamic``: ``carrier``, ``vertex_store``, ``g2 = T4``,
      ``kernel_workspace`` and ``eigensolver``. The workspace is the static
      one with ``nmat`` fermionic frequencies: dense ``16 nmat nvol ND^2 + 3
      T4 + (3 + B) 16 n + 16 nmat nvol nd^2``, packed the sum of
      :func:`estimate_packed_kernel_workspace_bytes` ``(B, pair_counts,
      nvol, nmat)``. ``eigensolver =``
      :func:`estimate_dense_layout_solver_bytes` on the antisymmetric
      dimension ``n / 2`` in both layouts: the dynamic path solves on one
      full-gap basis, and the frequency reversal leaves no gap element its
      own partner.

    The arguments are those of :func:`static_so_bond_rows` (``ValueError``
    naming the argument). The resident row of a Green function read from a
    file is :func:`static_so_bond_resident_rows`."""
    name = "dynamic_so_bond_rows"
    _shift_kind(name, spectral_shift)
    nmat = _even_at_least_2(name, "nmat", nmat)
    nvol = _int_at_least(name, "nvol", nvol, 1)
    B = _int_at_least(name, "B", B, 1)
    nd = _even_at_least_2(name, "nd", nd)
    if not (isinstance(layout, str) and layout in LAYOUTS):
        raise ValueError("{}: layout must be 'dense' or 'sz_packed', got {!r}".format(
            name, layout))
    solver_mode = _solver_mode(name, solver_mode)
    k = _int_at_least(name, "num_eigenvalues", num_eigenvalues, 1)
    max_iter = _int_at_least(name, "max_iter", max_iter, 1)
    shape = _shape3(name, spatial_shape)
    if nvol != int(np.prod(shape)):
        raise ValueError("{}: nvol must equal prod(spatial_shape) = {}, got {!r}".format(
            name, int(np.prod(shape)), nvol))
    grid = _ENTRY * nmat * nvol
    G = grid * nd * nd
    T4 = grid * nd ** 4
    n = nd * nd * nvol * nmat
    ND = B * nd * nd
    store = grid * _layout_entries(layout, B, nd)
    if layout == "dense":
        workspace = grid * ND * ND + 3 * T4 + (3 + B) * _ENTRY * n + G
    else:
        workspace = sum(estimate_packed_kernel_workspace_bytes(
            B, pp_sector_dims(nd, shape).pair_counts, nvol, nmat).values())
    eigensolver = estimate_dense_layout_solver_bytes(
        n // 2, k, n, solver_mode, max_iter=max_iter, spectral_shift=spectral_shift)
    rows = (("green_dynamic", "carrier_build", 4 * G),
            ("green_dynamic", "call_overhead", _CALL_OVERHEAD),
            ("green_dynamic", "eigendecomposition", _ENTRY * nvol * nd * nd + 8 * nvol * nd),
            ("green_dynamic", "transient", _green_static_transient(nmat, nvol, nd)),
            ("chi_dynamic", "carrier", 3 * G),
            ("g2_dynamic", "carrier", 3 * G),
            ("g2_dynamic", "vertex_store", store),
            ("g2_dynamic", "g2_roll", G),
            ("g2_dynamic", "g2_out", 2 * T4),
            ("g2_dynamic", "call_overhead", _CALL_OVERHEAD),
            ("kernel_dynamic", "carrier", 3 * G),
            ("kernel_dynamic", "vertex_store", store),
            ("kernel_dynamic", "g2", T4),
            ("kernel_dynamic", "kernel_workspace", workspace),
            ("kernel_dynamic", "eigensolver", eigensolver))
    return tuple((ph, nm, int(b)) for ph, nm, b in rows)


def static_so_bond_resident_rows(*, green_source="band", member_bytes=None):
    """The resident rows ``(name, bytes)`` (``plan_so_bond(...,
    resident_rows=)``) the Green function source adds to the static
    spin-orbital bond plan. ``green_source`` is ``"band"`` (the default: the
    Green function is built from the run's band; no row, and
    ``member_bytes`` must be ``None``) or ``"file"`` (it is read from
    ``[eliashberg] bond_green``; ``member_bytes`` is then required).

    ``file_read = 262144 + 4 * member_bytes``. The fixed 262144 bytes (256
    KiB) are the zip and validator overhead of the read step that does not
    scale with the file, measured at most 145 KB on top of its ``3G`` peak
    (which ``carrier_build`` covers). ``member_bytes`` is the size of the
    file's members other than ``green``, which the checks materialise (the
    provenance tables among them, whose size scales with the input). The
    caller takes it from the members' npy headers and zip records without
    reading any member (``eliashberg.io._so_bond_green_member_bytes``). The factor 4
    bounds the member read plus the temporaries a check forms from it,
    measured at most 2.3 times the member bytes. The row is resident, alive
    in every phase from ``green_static`` on: part of that overhead (numpy's
    npy-header parse of each member the validator reads) is reference-cycle
    garbage that stays alive until the next cyclic collection, which may
    come after the read's phase. ``ValueError`` for another
    ``green_source``, or for ``member_bytes`` that is not a non-negative
    integer with ``"file"`` or not ``None`` with ``"band"``."""
    name = "static_so_bond_resident_rows"
    if not (isinstance(green_source, str) and green_source in ("band", "file")):
        raise ValueError("{}: green_source must be 'band' or 'file', got {!r}"
                         .format(name, green_source))
    if green_source == "band":
        if member_bytes is not None:
            raise ValueError("{}: member_bytes is read only with green_source = 'file', "
                             "got {!r}".format(name, member_bytes))
        return ()
    if (isinstance(member_bytes, (bool, np.bool_))
            or not isinstance(member_bytes, (int, np.integer)) or member_bytes < 0):
        raise ValueError("{}: member_bytes must be a non-negative integer with green_source "
                         "= 'file', got {!r}".format(name, member_bytes))
    return (("file_read", _FILE_READ_BYTES + _FILE_READ_MEMBER_FACTOR * int(member_bytes)),)


# ---------------------------------------------------------------------------
# Gamma_B assembly and its exchange image
# ---------------------------------------------------------------------------

def _check_convention(helper, geom):
    conv = getattr(geom, "convention", None)
    if conv != SLOT_CONVENTION:
        shown = conv.to_string() if isinstance(conv, SlotConvention) else repr(conv)
        raise ValueError("{}: slot convention {} is not the pinned {}".format(
            helper, shown, SLOT_CONVENTION.to_string()))


def _nd_of(shape, geom, where, name):
    """``nd`` of a ``(nvol, B nd^2, B nd^2)`` array on ``geom``."""
    nvol, B = geom.nvol, geom.B
    nd = 0
    if len(shape) == 3 and shape[0] == nvol and shape[1] == shape[2] and shape[1] % B == 0:
        nd = int(round(np.sqrt(shape[1] // B)))
        if nd * nd * B != shape[1] or nd % 2 or nd == 0:
            nd = 0
    if nd == 0:
        raise ValueError("{}: {} has shape {}; the geometry needs ({}, B*nd**2, B*nd**2) with "
                         "B = {} and nvol = {}".format(where, name, tuple(shape), nvol, B, nvol))
    return nd


def _sector_name(sigma):
    return SECTOR_ORDER[_SIGMAS.index(int(sigma))]


def _coupling_message(where, typ, s_row, s_col):
    return ("{}: a {} record couples the S_z sectors {} and {} in the code slots; the packed "
            "layout needs an S_z-conserving interaction (select_layout)".format(
                where, typ, _sector_name(s_row), _sector_name(s_col)))


def _first_sector_coupling(records, norb_phys):
    """``(type, sigma_row, sigma_col)`` of the first record whose direct
    filing ``[(.; 1, 2), (.; 4, 3)]`` joins two ph sectors (``S_z(1) -
    S_z(2) != S_z(4) - S_z(3)``; its crossed filing then joins two as
    well), or ``None``."""
    norb = int(norb_phys)
    for r in records:
        s1, s2, s3, s4 = (1 - 2 * (int(x) // norb) for x in r["modes"])   # 2 S_z
        if s1 - s2 != s4 - s3:
            return str(r["type"]), (s1 - s2) // 2, (s4 - s3) // 2
    return None


def _file_records(out, records, geom, *, parts=("direct", "crossed")):
    """Add the records into the code-slot array ``out`` ``(nvol, ND, ND)``.

    A record ``v c+_1(0) c_2(d1) c+_3(t) c_4(t+d2)`` is filed in label form
    (each part alone gives ``H_int = (1/2N) sum_q Gamma_IJ(q) rho_I(q)
    rho_J(-q)``, so direct plus crossed gives it with ``1/4N`` up to one-body
    terms; labels
    ``(d; X, Y)`` of ``rho^{(d)}_{XY}(q) = sum_j e^{+iq.j} c+_{X,j}
    c_{Y,j+d}``)::

        direct:   Gamma[(d1;1,2),(d2;3,4)](q) += v e^{+iq.t},
                  Gamma[(d2;3,4),(d1;1,2)](q) += v e^{-iq.t}
        crossed:  Gamma[(t+d2;1,4),(d1-t;3,2)](q) += -v e^{+iq.t},
                  Gamma[(d1-t;3,2),(t+d2;1,4)](q) += -v e^{-iq.t}

    (the crossed part from ``c+_1 c_2 c+_3 c_4 = -c+_1 c_4 c+_3 c_2 +
    one-body``; the one-body remainders are not part of the vertex). Each
    label entry ``Gamma[(dA; a,b),(dB; c,e)]`` goes to the code slot
    ``[(m; a,b),(m'; e,c)]`` with ``dr_m = -dA``, ``dr_m' = dB`` and the
    phase ``e^{+iq.dr_m'}`` (``geom.phase[:, m']``), i.e.
    ``Gamma_B(q)[(m;x,y),(m';z,w)] = e^{+iq.dr_m'} Gamma(q)[(-dr_m; x,y),
    (+dr_m'; w,z)]``. ``parts`` selects the direct and/or crossed filing. A
    label displacement that is not a channel of ``geom`` (no wrapping) is
    refused.

    ``out`` may also be :class:`PackedArrays` (leading shape ``(nvol,)``):
    each entry is then added at its local positions in the block of its ph
    sector, the map read as the consumer ``"gamma_packer"``; an entry whose
    row and column lie in different sectors is refused (the record does not
    conserve S_z)."""
    _check_convention("_file_records", geom)
    parts = tuple(parts)
    if not parts or set(parts) - {"direct", "crossed"}:
        raise ValueError("_file_records: parts must be a non-empty subset of ('direct', "
                         "'crossed'), got {!r}".format(parts))
    packed = isinstance(out, PackedArrays)
    if packed:
        sm = _consumer_map("gamma_packer", out.sector_map)
        if out.lead_shape != (geom.nvol,) or sm.B != geom.B:
            raise ValueError("_file_records: the packed out has leading shape {} and B = {}; "
                             "the geometry needs ({},) and B = {}".format(
                                 out.lead_shape, sm.B, geom.nvol, geom.B))
        nd = int(sm.nd)
        sector_of, local = sm.sector_of, sm.local
        block_of = {int(sigma): out.blocks[s] for s, sigma in enumerate(sm.sigmas)}
    else:
        if not isinstance(out, np.ndarray) or out.dtype != np.complex128:
            raise ValueError("_file_records: out must be a complex128 ndarray")
        nd = _nd_of(out.shape, geom, "_file_records", "out")
    npair = nd * nd
    chan = {tuple(int(x) for x in d): m for m, d in enumerate(geom.delta_r)}
    rev = geom.reverse
    two_pi_q = 2.0 * np.pi * geom.q_frac
    direct, crossed = "direct" in parts, "crossed" in parts

    def channel(d, typ):
        m = chan.get(tuple(int(x) for x in d))
        if m is None:
            raise ValueError("_file_records: label displacement {} of a {} record is not a "
                             "channel of the bond geometry".format(
                                 tuple(int(x) for x in d), typ))
        return m

    for r in records:
        typ = str(r["type"])
        v = complex(r["v"])
        x1, x2, x3, x4 = (int(x) for x in r["modes"])
        if min(x1, x2, x3, x4) < 0 or max(x1, x2, x3, x4) >= nd:
            raise ValueError("_file_records: a {} record has modes {} outside [0, {})"
                             .format(typ, (x1, x2, x3, x4), nd))
        cells = np.asarray(r["cells"], dtype=np.int64)
        if cells[0].any():
            raise ValueError("_file_records: operator 1 of a {} record must sit in cell 0, "
                             "got {}".format(typ, tuple(int(x) for x in cells[0])))
        d1, t, d2 = cells[1], cells[2], cells[3] - cells[2]
        et = np.exp(1j * (two_pi_q @ t.astype(np.float64)))          # e^{+iq.t}
        entries = []
        if direct:
            entries += [(d1, x1, x2, d2, x3, x4, v * et), (d2, x3, x4, d1, x1, x2, v * et.conj())]
        if crossed:
            entries += [(t + d2, x1, x4, d1 - t, x3, x2, -v * et),
                        (d1 - t, x3, x2, t + d2, x1, x4, -v * et.conj())]
        for dA, a, b, dB, c, e, val in entries:
            m_row = int(rev[channel(dA, typ)])                         # dr_m = -dA
            m_col = channel(dB, typ)                                   # dr_m' = +dB
            if packed:
                row, col = m_row * npair + a * nd + b, m_col * npair + e * nd + c
                s_row, s_col = int(sector_of[row]), int(sector_of[col])
                if s_row != s_col:
                    raise ValueError(_coupling_message("_file_records", typ, s_row, s_col))
                block_of[s_row][:, local[row], local[col]] += val * geom.phase[:, m_col]
                continue
            out[:, m_row * npair + a * nd + b, m_col * npair + e * nd + c] += \
                val * geom.phase[:, m_col]


def so_bond_vertex(compiled, topo, spatial_shape, *, plan):
    """The spinful bond vertex ``Gamma_B`` ``(nvol, ND, ND)`` complex128.

    ``ND = B * nd**2`` (``nd = 2 * norb_phys``), slot ``(m; x, y)`` at
    ``m * nd**2 + x * nd + y`` in the spin-block mode index. Every record of
    ``compiled.records`` is filed by :func:`_file_records`: direct plus
    crossed (the antisymmetrized particle-hole vertex), in the code slots of
    :data:`SLOT_CONVENTION`, with ``H_int = (1/4N) sum_q sum_rc
    Gamma_B(q)_rc O_r(q) O_c(q)^dagger`` up to one-body terms (the
    antisymmetrized vertex counts each pair twice).

    The geometry is built by :func:`slot_geometry` (which refuses channels
    that coincide modulo the mesh), and the boundary is checked against
    ``plan`` (:meth:`SOBondPlan.require`) before ``Gamma_B`` is allocated.

    With ``plan.layout == "sz_packed"`` the result is :class:`PackedArrays`
    ``(nvol, n_sigma, n_sigma)`` on :func:`sz_sector_map`: the diagonal ph
    sector blocks of the same ``Gamma_B`` (an S_z-conserving interaction
    has no entry between two sectors). A record that couples two sectors
    is refused before the blocks are allocated.
    """
    # checked before the geometry is built; the adapter checks again for its
    # own callers (two isinstance tests)
    _check_vertex_args(compiled, plan)
    return _vertex_on_geom(compiled, slot_geometry(topo, spatial_shape), plan=plan)


def _check_vertex_args(compiled, plan):
    if not isinstance(compiled, CompiledInteraction):
        raise ValueError("so_bond_vertex: compiled must be a CompiledInteraction "
                         "(so_records.compile_interaction), got {}".format(
                             type(compiled).__name__))
    if not isinstance(plan, SOBondPlan):
        raise ValueError("so_bond_vertex: plan must be a SOBondPlan (plan_so_bond), got {}"
                         .format(type(plan).__name__))


def _vertex_on_geom(compiled, geom, *, plan):
    """:func:`so_bond_vertex` on a built geometry (same checks and result)."""
    _check_vertex_args(compiled, plan)
    _check_convention("so_bond_vertex", geom)
    nd = 2 * int(compiled.norb_phys)
    ND = geom.B * nd * nd
    # the vertex layout is the plan's own (the require call checks the
    # other observed fields); the guard against an interaction that couples
    # the S_z sectors is _first_sector_coupling below
    layout = plan.layout
    plan.require("so_bond_vertex", nvol=geom.nvol, B=geom.B, nd=nd, ND=ND, layout=layout)
    if layout == "sz_packed":
        bad = _first_sector_coupling(compiled.records, compiled.norb_phys)
        if bad is not None:
            raise ValueError(_coupling_message("so_bond_vertex", *bad))
        out = PackedArrays.zeros(sz_sector_map(geom, nd), (geom.nvol,))
    else:
        out = np.zeros((geom.nvol, ND, ND), dtype=np.complex128)
    _file_records(out, compiled.records, geom)
    return out


def _negate_index(shape):
    """``neg[q]``: the C-order index of ``-q`` on the mesh."""
    grid = np.indices(shape).reshape(3, -1)
    return np.ravel_multi_index(tuple(np.mod(-grid, np.array(shape)[:, None])), shape)


def gamma_p(gamma_b, geom, *, out):
    """The exchange image of a code-slot vertex, written into ``out``:

    ``Gamma^P(q)[(m;x,y),(m';z,w)] = e^{+iq.(dr_m' - dr_m)}
    Gamma_B(-q)[(rev m'; w,z), (rev m; y,x)]``

    (particle exchange ``Gamma_IJ(q) = Gamma_JI(-q)`` of the label form,
    written in the code slots). A vertex filed by :func:`so_bond_vertex`
    equals its exchange image. ``out`` is a caller-owned complex128 array of
    the shape of ``gamma_b`` that must not share memory with it; the work
    is done per q in two ``ND x ND`` matrices. Returns ``out``.

    ``gamma_b`` and ``out`` may both be :class:`PackedArrays` on the sector
    map of ``geom`` (leading shape ``(nvol,)``): the slot map sends sector
    ``sigma`` onto ``-sigma``, so block ``sigma`` of the image is read from
    block ``-sigma`` of ``gamma_b`` through the exchange-image permutation
    of the map (consumer ``"gamma_p"``), transposed and phased; the work is
    done per q in two ``n_sigma x n_sigma`` matrices."""
    if isinstance(gamma_b, PackedArrays) or isinstance(out, PackedArrays):
        return _gamma_p_packed(gamma_b, geom, out=out)
    if np.shares_memory(out, gamma_b):
        raise ValueError("gamma_p: out shares memory with gamma_b")
    _check_convention("gamma_p", geom)
    if not isinstance(gamma_b, np.ndarray) or gamma_b.dtype != np.complex128:
        raise ValueError("gamma_p: gamma_b must be a complex128 ndarray")
    nd = _nd_of(gamma_b.shape, geom, "gamma_p", "gamma_b")
    if not isinstance(out, np.ndarray) or out.dtype != np.complex128 \
            or out.shape != gamma_b.shape:
        raise ValueError("gamma_p: out must be a complex128 array of shape {}, got {} {}".format(
            gamma_b.shape, getattr(out, "dtype", type(out).__name__),
            tuple(getattr(out, "shape", ()))))
    nvol, ND = gamma_b.shape[0], gamma_b.shape[1]
    npair = nd * nd
    idx = np.arange(ND)
    m = idx // npair
    f = np.asarray(geom.reverse)[m] * npair + (idx % nd) * nd + (idx // nd) % nd
    neg = _negate_index(geom.spatial_shape)
    w1 = np.empty((ND, ND), dtype=np.complex128)
    w2 = np.empty((ND, ND), dtype=np.complex128)
    for q in range(nvol):
        np.take(gamma_b[neg[q]], f, axis=0, out=w1, mode="clip")
        np.take(w1, f, axis=1, out=w2, mode="clip")        # w2[i, j] = Gamma_B(-q)[f(i), f(j)]
        oq = out[q]
        oq[...] = w2.T
        ph = geom.phase[q, m]                                # e^{+iq.dr} per slot
        np.multiply(oq, ph[None, :], out=oq)
        np.multiply(oq, ph.conj()[:, None], out=oq)
    return out


def _same_sector_map(a, b):
    """Whether two sector maps have the same content: ``B``, ``nd``, the
    packed index (it fixes the sizes, offsets and slot lists) and the
    exchange-image permutations (sources and permutations, which carry
    ``reverse``). The other tables are derived from these."""
    if a is b:
        return True
    return (a.B == b.B and a.nd == b.nd and np.array_equal(a.index, b.index)
            and all(x.source == y.source and np.array_equal(x.perm, y.perm)
                    for x, y in zip(a.gp_cross, b.gp_cross)))


def _gamma_p_packed(gamma_b, geom, *, out):
    """:func:`gamma_p` of packed arrays (see there)."""
    if not (isinstance(gamma_b, PackedArrays) and isinstance(out, PackedArrays)):
        raise ValueError("gamma_p: gamma_b and out must both be PackedArrays or both dense "
                         "arrays")
    _check_convention("gamma_p", geom)
    sm = gamma_b.sector_map
    if not _same_sector_map(sm, sz_sector_map(geom, sm.nd)):
        raise ValueError("gamma_p: the sector map of gamma_b (B = {}, nd = {}) is not the map "
                         "of the geometry (B = {})".format(sm.B, sm.nd, geom.B))
    if not _same_sector_map(out.sector_map, sm):
        raise ValueError("gamma_p: the sector map of out is not the sector map of gamma_b")
    for name, arr in (("gamma_b", gamma_b), ("out", out)):
        if arr.lead_shape != (geom.nvol,):
            raise ValueError("gamma_p: the packed {} has leading shape {}; the geometry needs "
                             "({},)".format(name, arr.lead_shape, geom.nvol))
    if any(np.shares_memory(o, g) for o in out.blocks for g in gamma_b.blocks):
        raise ValueError("gamma_p: out shares memory with gamma_b")
    cm = _consumer_map("gamma_p", sm)
    npair = cm.nd * cm.nd
    neg = _negate_index(geom.spatial_shape)
    for s, cross in enumerate(cm.gp_cross):
        src = gamma_b.blocks[cm.sigmas.index(cross.source)]
        dst = out.blocks[s]
        perm = cross.perm
        n = len(perm)
        m = cm.index[cm.offsets[s]:cm.offsets[s + 1]] // npair       # channel per target slot
        w1 = np.empty((n, n), dtype=np.complex128)
        w2 = np.empty((n, n), dtype=np.complex128)
        # mode="clip" lets np.take write into out directly (the default
        # "raise" buffers a copy when out is given); perm is a permutation
        # of the map, always in range, so nothing is clipped
        for q in range(geom.nvol):
            np.take(src[neg[q]], perm, axis=0, out=w1, mode="clip")
            np.take(w1, perm, axis=1, out=w2, mode="clip")  # w2[i, j] = src(-q)[perm i, perm j]
            oq = dst[q]
            oq[...] = w2.T
            ph = geom.phase[q, m]                            # e^{+iq.dr} per target slot
            np.multiply(oq, ph[None, :], out=oq)
            np.multiply(oq, ph.conj()[:, None], out=oq)
    return out


# ---------------------------------------------------------------------------
# The bond map of the effective interaction
# ---------------------------------------------------------------------------

def _describe(arr):
    if _is_array(arr):
        return "{} {}".format(arr.dtype, tuple(arr.shape))
    return type(arr).__name__


def _module_refusal(name, arg, arr, ref, xp):
    """``ValueError`` when ``arr`` (argument ``arg``) is not on ``xp``, the
    module of the reference argument ``ref``; ``None`` otherwise."""
    other = _bk.array_module_of(arr)
    if other is xp:
        return None
    return ValueError("{}: {} is on the array module {}, {} on {}".format(
        name, arg, _module_name(other), ref, _module_name(xp)))


def p_b(M, nd, *, out=None):
    """The bond map of the FLEX effective interaction:

    ``P_B[M](q)[(m; x, y), (m'; z, w)] = M(q)[(m; y, x), (m'; w, z)]``,

    the orbital swap of both pair indices within each channel (no channel
    reversal, no phase), applied to every leading index (``q``, bosonic
    frequency). ``W = P_B[1/2 Gamma_B chibar_B Gamma_B]`` is the
    second-order effective interaction read by
    ``flex_bond.calc_self_energy_bond``: its self-energy is ``beta
    dPhi_2/dG`` of ``Phi_2 = -(T/8) sum_{l,q} Tr[(chibar Gamma)**2]``.

    ``M`` is either a dense complex128 ``(..., ND, ND)`` array of code slots
    (``ND`` a positive multiple of ``nd**2``, ``nd = 2 norb_phys`` modes) or
    :class:`PackedArrays` on a sector map with ``nd`` modes. The swap sends
    the ph sector ``sigma`` onto ``-sigma``, so in the packed layout block
    ``sigma`` of the result is read from block ``-sigma`` of ``M`` through
    the swap permutation of the map (consumer ``"w_cross"``).

    ``out`` (optional) receives the result: an array of the layout, shape
    and dtype of ``M`` (packed: the same sector map and leading shape) that
    shares no memory with ``M``; ``None`` allocates it. Every argument is
    checked (``ValueError``) before anything is written. Returns ``out``.

    Workspace beyond ``out``: dense, none for a C-contiguous ``out`` (a
    strided copy) and one copy of ``M`` otherwise; packed, one
    leading slice of one sector block at a time, at most ``16 prod(lead[1:])
    max_sigma n_sigma**2`` bytes (``lead`` the leading shape, ``n_0 =
    ND / 2`` the largest block)."""
    if not (_is_int(nd) and int(nd) > 0 and int(nd) % 2 == 0):
        raise ValueError("p_b: nd must be a positive even integer (nd = 2*norb_phys), got "
                         "{!r}".format(nd))
    nd = int(nd)
    if isinstance(M, PackedArrays):
        return _p_b_packed(M, nd, out)
    if isinstance(out, PackedArrays):
        raise ValueError("p_b: M and out must both be PackedArrays or both dense arrays")
    npair = nd * nd
    if not (_is_array(M) and M.dtype == np.complex128 and M.ndim >= 2
            and M.shape[-1] == M.shape[-2] and M.shape[-1] > 0 and M.shape[-1] % npair == 0):
        raise ValueError("p_b: M must be a complex128 (..., ND, ND) array with ND a positive "
                         "multiple of nd**2 = {}, got {}".format(npair, _describe(M)))
    xp = _bk.array_module_of(M)
    if out is None:
        out = xp.empty(M.shape, dtype=np.complex128)
    else:
        if not (_is_array(out) and out.dtype == np.complex128
                and tuple(out.shape) == tuple(M.shape)):
            raise ValueError("p_b: out must be a complex128 array of shape {}, got {}".format(
                tuple(M.shape), _describe(out)))
        err = _module_refusal("p_b", "out", out, "M", xp)
        if err is not None:
            raise err
        if _may_share(out, M):
            raise ValueError("p_b: out shares memory with M")
    lead = M.shape[:-2]
    split = lead + (M.shape[-1] // npair, nd, nd) * 2
    src = M.reshape(split).swapaxes(-5, -4).swapaxes(-2, -1)    # [(m; y, x), (m'; w, z)]
    if out.flags.c_contiguous:
        xp.copyto(out.reshape(split), src)                      # a view: no temporary
    else:
        out[...] = src.reshape(M.shape)
    return out


def _p_b_packed(M, nd, out):
    """:func:`p_b` of packed arrays (see there)."""
    sm = M.sector_map
    if sm.nd != nd:
        raise ValueError("p_b: the sector map of M has nd = {}, the call has nd = {}".format(
            sm.nd, nd))
    lead = M.lead_shape
    xp = M.xp
    if out is None:
        out = PackedArrays(sm, tuple(xp.empty(lead + (n, n), dtype=np.complex128)
                                     for n in sm.sizes))
    else:
        if not isinstance(out, PackedArrays):
            raise ValueError("p_b: M and out must both be PackedArrays or both dense arrays")
        if not _same_sector_map(out.sector_map, sm):
            raise ValueError("p_b: the sector map of out is not the sector map of M")
        if out.lead_shape != lead:
            raise ValueError("p_b: the packed out has leading shape {}, M has {}".format(
                out.lead_shape, lead))
        err = _module_refusal("p_b", "out", out.blocks[0], "M", xp)
        if err is not None:
            raise err
        if _shares(out, M):
            raise ValueError("p_b: out shares memory with M")
    cm = _consumer_map("w_cross", sm)
    if xp is not np:
        return _p_b_packed_device(M, out, cm, xp)
    for s, cross in enumerate(cm.pb_cross):
        src = M.blocks[cm.sigmas.index(cross.source)]
        dst = out.blocks[s]
        perm = cross.perm
        # one leading slice at a time through a workspace of one slice;
        # mode="clip" writes into out directly (the in-range permutation of
        # the map is never clipped), also into a non-contiguous dst[i] (a
        # view of the caller's block)
        slices = range(src.shape[0]) if src.ndim > 2 else (Ellipsis,)
        work = np.empty(src.shape[1:] if src.ndim > 2 else src.shape, dtype=np.complex128)
        for i in slices:
            np.take(src[i], perm, axis=-2, out=work, mode="clip")
            np.take(work, perm, axis=-1, out=dst[i], mode="clip")
        del work                    # one sector's workspace alive at a time
    return out


def _p_b_packed_device(M, out, cm, xp):
    """The packed :func:`p_b` on a device module (``cupy.take`` has no
    ``mode``): one leading slice at a time by a fancy-index copy through
    the device copy of the swap permutation (transferred once per sector
    map and module); the same one-slice workspace bound."""
    for s, cross in enumerate(cm.pb_cross):
        src = M.blocks[cm.sigmas.index(cross.source)]
        dst = out.blocks[s]
        pd = _device_index(xp, cm, ("pb_cross", s), lambda: cross.perm)
        slices = range(src.shape[0]) if src.ndim > 2 else (Ellipsis,)
        for i in slices:
            dst[i] = src[i][..., pd[:, None], pd]
    return out


# ---------------------------------------------------------------------------
# The FLEX effective interaction of a dressed batch, channel 0, per-sector inverse
# ---------------------------------------------------------------------------

def _w_kernel(X, Y, gamma_b, half):
    """``M = Gamma_B (Y - half X) Gamma_B`` per slice and momentum, by two
    staged ``matmul`` calls (dense arrays, or :class:`PackedArrays` block
    by block). A new array (packed: new blocks); the inputs are not
    written. :func:`so_bond_w_batch` calls it with ``half = 0.5``."""
    if isinstance(X, PackedArrays):
        return PackedArrays(X.sector_map, tuple(
            _w_kernel_dense(x, y, g, half)
            for x, y, g in zip(X.blocks, Y.blocks, gamma_b.blocks)))
    return _w_kernel_dense(X, Y, gamma_b, half)


def _w_kernel_dense(X, Y, gamma_b, half):
    """:func:`_w_kernel` of dense arrays (one sector block of a packed one),
    on the array module of ``X``."""
    xp = _bk.array_module_of(X)
    t = xp.multiply(X, -half)
    xp.add(t, Y, out=t)                                  # Y - half X
    m = xp.matmul(gamma_b[None], t)
    xp.matmul(m, gamma_b[None], out=t)
    return t


def so_bond_w_batch(X, Y, gamma_b, *, plan, out=None):
    """The FLEX effective interaction of one dressed frequency batch:

    ``W[l](q) = P_B[Gamma_B(q) (Y[l](q) - 1/2 X[l](q)) Gamma_B(q)]``,

    ``X`` the bare bubble batch ``chibar_B``, ``Y`` its dressing ``chi_B``
    (:func:`so_bond_dress`) and :func:`p_b` the bond map read by
    ``flex_bond.calc_self_energy_bond``. Beyond second order this is the
    ring sum ``Gamma (chi - chibar/2) Gamma``; at second order (``Y =
    X``) it is ``P_B[1/2 Gamma X Gamma]``.

    Dense layout: ``X`` and ``Y`` are complex128 ``(nb, nvol, ND, ND)``,
    ``gamma_b`` ``(nvol, ND, ND)``. S_z-packed layout (a plan of layout
    ``"sz_packed"``): all three are :class:`PackedArrays` on one sector
    map (``X``, ``Y`` of leading shape ``(nb, nvol)``, ``gamma_b`` of
    ``(nvol,)``); ``M@s = Gamma@s (Y@s - X@s / 2) Gamma@s`` per sector,
    then ``p_b``, which reads block ``s`` of ``W`` from block ``-s`` of
    ``M``.

    The boundary is checked against ``plan`` first
    (:meth:`SOBondPlan.require`: ``nvol``, ``ND``, the layout and the batch
    length ``nb <= plan.dress_capacity``; the plan needs the consumer
    ``flex_scf``), then the arguments, then that every input is finite
    (``hartree_fock.NonFiniteError`` naming it). ``X``, ``Y`` and
    ``gamma_b`` are never written. ``out`` (optional) receives ``W``: an
    array of the layout and shape of ``X`` (packed: the same sector map
    and leading shape) sharing no memory with ``X``, ``Y`` or ``gamma_b``;
    ``None`` allocates it. Workspace beyond ``out``: two arrays of the
    size of ``X``. ``M`` is formed by the module attribute ``_w_kernel``
    and ``W`` by the module attribute ``p_b``, both looked up at call
    time. Returns ``W``."""
    name = "so_bond_w_batch"
    if not isinstance(plan, SOBondPlan):
        raise ValueError("{}: plan must be a SOBondPlan (plan_so_bond), got {}".format(
            name, type(plan).__name__))
    packed = isinstance(X, PackedArrays)
    if packed:
        layout, lead, ND = "sz_packed", X.lead_shape, X.sector_map.ND
        shape = lead + (ND, ND)
    else:
        layout = "dense"
        shape = _shape_of(X)
    if len(shape) != 4 or shape[2] != shape[3]:
        raise ValueError("{}: X must be a batch (nb, nvol, ND, ND), got shape {}".format(
            name, shape))
    plan.require(name, nvol=shape[1], ND=shape[2], layout=layout, batch=shape[0])
    if any(isinstance(a, PackedArrays) != packed for a in (Y, gamma_b)) or (
            out is not None and isinstance(out, PackedArrays) != packed):
        raise ValueError("{}: X, Y and gamma_b must all be PackedArrays or all dense arrays "
                         "(and out too)".format(name))
    if packed:
        sm = X.sector_map
        for arg, arr in (("Y", Y), ("gamma_b", gamma_b)):
            if not _same_sector_map(arr.sector_map, sm):
                raise ValueError("{}: the sector map of {} is not the sector map of X".format(
                    name, arg))
        if Y.lead_shape != lead:
            raise ValueError("{}: X and Y must both be packed batches of leading shape {}, got "
                             "Y {}".format(name, lead, Y.lead_shape))
        if gamma_b.lead_shape != lead[1:]:
            raise ValueError("{}: the packed gamma_b has leading shape {}; X needs {}".format(
                name, gamma_b.lead_shape, lead[1:]))
        if out is not None:
            if not (_same_sector_map(out.sector_map, sm) and out.lead_shape == lead):
                raise ValueError("{}: out must be PackedArrays on the sector map of X with "
                                 "leading shape {}".format(name, lead))
    else:
        for arg, arr in (("X", X), ("Y", Y)):
            if not (_is_array(arr) and arr.dtype == np.complex128
                    and tuple(arr.shape) == shape):
                raise ValueError("{}: X and Y must both be complex128 (nb, nvol, ND, ND) arrays "
                                 "of shape {}, got {} {}".format(name, shape, arg,
                                                                 _describe(arr)))
        if not (_is_array(gamma_b) and gamma_b.dtype == np.complex128
                and tuple(gamma_b.shape) == shape[1:]):
            raise ValueError("{}: gamma_b must be a complex128 array of shape {}, got {}".format(
                name, shape[1:], _describe(gamma_b)))
        if out is not None and not (_is_array(out) and out.dtype == np.complex128
                                    and tuple(out.shape) == shape):
            raise ValueError("{}: out must be a complex128 array of shape {}, got {}".format(
                name, shape, _describe(out)))
    xp = _bk.array_module_of(_blocks(X)[0])
    for arg, arr in (("Y", Y), ("gamma_b", gamma_b), ("out", out)):
        if arr is not None:
            err = _module_refusal(name, arg, _blocks(arr)[0], "X", xp)
            if err is not None:
                raise err
    if out is not None:
        for arg, arr in (("X", X), ("Y", Y), ("gamma_b", gamma_b)):
            if _shares(out, arr):
                raise ValueError("{}: out shares memory with {}".format(name, arg))
    for arg, arr in (("X", X), ("Y", Y), ("gamma_b", gamma_b)):
        # an explicit device -> host copy of one flag per block (identity on numpy)
        if not all(_bk.to_host(xp.isfinite(b).all()) for b in _blocks(arr)):
            raise NonFiniteError("{}: {} has non-finite entries".format(name, arg))
    M = _w_kernel(X, Y, gamma_b, 0.5)
    return p_b(M, plan.nd, out=out)


def channel0_block(X, *, nd=None):
    """A new dense copy of the pair block of channel 0, ``X[..., :nd**2,
    :nd**2]`` (the code slots ``(0; x, y)``), of shape ``lead + (nd**2,
    nd**2)``, complex128, C-contiguous.

    ``X`` is a dense complex128 ``(..., ND, ND)`` code-slot array, which
    needs ``nd`` (``ND = B nd**2`` does not fix it), or a
    :class:`PackedArrays`, whose channel-0 entries are scattered from the
    sector blocks (the off-sector entries are exact zeros); ``nd``, when
    given, must be the sector map's."""
    if isinstance(X, PackedArrays):
        sm = _consumer_map("store_scatter", X.sector_map)
        if nd is not None and nd != sm.nd:
            raise ValueError("channel0_block: the sector map of X has nd = {}, the call has nd "
                             "= {}".format(sm.nd, nd))
        P = sm.nd * sm.nd
        xp = X.xp
        out = xp.zeros(X.lead_shape + (P, P), dtype=np.complex128)
        for s, b in enumerate(X.blocks):
            idx = sm.index[sm.offsets[s]:sm.offsets[s + 1]]
            k = int(np.count_nonzero(idx < P))          # ascending: channel 0 is a prefix
            c0 = idx[:k]
            if xp is not np:
                if not k:
                    continue
                c0 = _device_index(xp, sm, ("channel0", s), lambda: c0)
            out[..., c0[:, None], c0] = b[..., :k, :k]
        return out
    if nd is None:
        raise ValueError("channel0_block: a dense X needs nd (= 2*norb_phys); ND = B*nd**2 does "
                         "not determine it")
    if not (_is_int(nd) and int(nd) > 0 and int(nd) % 2 == 0):
        raise ValueError("channel0_block: nd must be a positive even integer (nd = 2*norb_phys), "
                         "got {!r}".format(nd))
    P = int(nd) ** 2
    if not (_is_array(X) and X.dtype == np.complex128 and X.ndim >= 2
            and X.shape[-1] == X.shape[-2] and X.shape[-1] > 0 and X.shape[-1] % P == 0):
        raise ValueError("channel0_block: X must be a complex128 (..., ND, ND) array with ND a "
                         "positive multiple of nd**2 = {}, got {}".format(P, _describe(X)))
    return X[..., :P, :P].copy()


def inverse_per_sector(A, norb_phys):
    """The inverse of an S_z block-diagonal stack ``A`` ``(..., 2n, 2n)``
    (spin-block modes, ``n = norb_phys``): ``A[..., :n, :n]`` and
    ``A[..., n:, n:]`` are inverted separately and the result has exact
    zeros between them. Every off-sector entry of ``A`` must be exactly
    zero (``ValueError`` with the leak ``max|A_off| / max|A|`` otherwise).
    A new complex128 array on the array module of ``A``; ``A`` is not
    written."""
    n = _check_norb_phys("inverse_per_sector", norb_phys)
    xp = _bk.array_module_of(A)
    if xp is np:
        A = np.asarray(A)
    if A.ndim < 2 or A.shape[-2:] != (2 * n, 2 * n):
        raise ValueError("inverse_per_sector: A must end in shape (2*norb_phys, 2*norb_phys) = "
                         "({0}, {0}), got shape {1}".format(2 * n, tuple(A.shape)))
    up, dn = _spin_halves(n)
    # explicit device -> host scalar copies (one sync each; identity on numpy)
    off = max(float(_bk.to_host(xp.max(xp.abs(A[..., up, dn])))),
              float(_bk.to_host(xp.max(xp.abs(A[..., dn, up])))))
    if off != 0.0:
        raise ValueError("inverse_per_sector: off-sector leak max|A_off| / max|A| = %.3e"
                         % (off / float(_bk.to_host(xp.max(xp.abs(A))))))
    out = xp.zeros(A.shape, dtype=np.complex128)
    out[..., up, up] = xp.linalg.inv(A[..., up, up])
    out[..., dn, dn] = xp.linalg.inv(A[..., dn, dn])
    return out


def static_pole_indicator(X, gamma_b, shape):
    """``(entry, per_sector, worst)``: the static RPA pole indicator ``max_q
    eig[-chibar_B Gamma_B](q, 0)`` of the spinful channel, computed and not
    logged (the caller reports it, e.g. through
    :func:`hwave.solver.bond_channels.check_rpa_pole`).

    ``X`` is one bosonic-frequency slice of the bond bubble, a dense
    ``(nvol, ND, ND)`` array or a :class:`PackedArrays` of leading shape
    ``(nvol,)``, and ``gamma_b`` the vertex in the same layout. Dense:
    ``(bond_channels.static_pole_indicator(X, gamma_b, "spinful", shape),
    None, None)``. S_z-packed: the indicator of every nonempty sector
    (``per_sector``, ``{sector name: entry}``; the spectra of the sectors
    are together the dense block's); ``entry`` is that of the sector with
    the largest finite indicator, whose name is ``worst``. A sector whose
    indicator could not be computed makes the entry
    :data:`hwave.solver.bond_channels.POLE_UNAVAILABLE` (``worst`` None)
    unless another sector is already past the pole; with no real eigenvalue
    in any sector the entry is ``(nan, None, max max_re)`` (``worst`` None),
    as on the dense path."""
    if not isinstance(X, PackedArrays):
        return bond_channels.static_pole_indicator(X, gamma_b, "spinful", shape), None, None
    per = {}
    for name, xb, gb in zip(X.sector_map.sector_order, X.blocks, gamma_b.blocks):
        if xb.shape[-1]:
            per[name] = bond_channels.static_pole_indicator(xb, gb, "spinful", shape)
    finite = {k: v for k, v in per.items() if np.isfinite(v[0])}
    unavailable = [k for k, v in per.items() if v[1] is None and not np.isfinite(v[2])]
    if unavailable and not any(v[0] >= bond_channels.RPA_POLE_THRESHOLD
                               for v in finite.values()):
        # a sector without an indicator: the run cannot be certified
        # below the pole (check_rpa_pole says so)
        finite = {}
    if finite:
        worst = max(finite, key=lambda k: finite[k][0])
        entry = finite[worst]
    elif unavailable or not per:
        worst, entry = None, bond_channels.POLE_UNAVAILABLE
    else:
        # no sector has a real eigenvalue: no indicator, as on the dense path
        worst = None
        entry = (float("nan"), None, max(float(v[2]) for v in per.values()))
    return entry, per, worst


# ---------------------------------------------------------------------------
# The S_z-packed block store
# ---------------------------------------------------------------------------

def _module_name(xp):
    return getattr(xp, "__name__", type(xp).__name__)


#: the refusal of a pair block with an entry between two S_z sectors (the
#: host and the device check)
_PAIR_OFF_SECTOR = (
    "PackedBondBlockStore: the pair block (%d, %d) of '%s' has S_z-off-sector entries (max "
    "|entry| = %.3e): the Green function it was built from is not block-diagonal in spin; "
    "build it per spin sector (canonical_band_eigen) or project a borrowed one "
    "(project_borrowed_green)")


class PackedBondBlockStore:
    """Owner of the S_z-packed ``(nmat, nvol, ND, ND)`` bond arrays.

    Every named slot holds the three diagonal sector blocks ``(nslices,
    nvol, n_sigma, n_sigma)`` of :class:`SectorMap` ``sector_map`` (full
    bosonic grid) on the array module ``xp``: numpy (the HOST store, the
    default) or the CuPy module (the DEVICE store). The store implements an
    explicit subset of the ``flex_bond.BondBlockStore`` protocol -- the
    part read by ``flex_bond.assemble_bubble``, ``flex_bond.freq_batch_on``,
    ``flex_bond.calc_self_energy_bond``, ``eliashberg_bond.BondPairKernel``
    and this module:

    * attributes ``nmat``, ``nslices`` (``= nmat``), ``nvol``, ``ND``,
      ``nd``, ``B``, ``half_grid`` (``False``), ``xp``, ``resident``
      (``"host"`` or ``"device"``), ``layout`` (``"sz_packed"``),
      ``sector_map``, ``slot_names``, ``nbytes``, ``released``,
      ``copy_workers``. As in ``BondBlockStore``, ``nd`` is the PAIR size
      ``(2 norb_phys)**2`` of one channel block, while ``sector_map.nd`` is
      the mode count ``2 norb_phys``;
    * pair access: :meth:`put_pair` scatters a dense pair block into the
      sector blocks and refuses one with a nonzero entry between two
      sectors; :meth:`get_pair` (on the store's module) and
      :meth:`get_pair_full` (on the module asked for) return a NEW dense
      pair block (off-sector zeros; writes do not reach the store);
    * frequency-batch access in :class:`PackedArrays`
      (:meth:`put_freq_batch`, :meth:`get_freq_batch`,
      :meth:`get_freq_batch_on`) and the whole slot (:meth:`packed`); the
      returned objects of the store's module hold VIEWS of the slot
      (writes reach the store; they must not be used once the slot is
      released -- not enforced, as in ``BondBlockStore``);
    * ``grid_index``, ``detach`` (the slot as an owned
      :class:`PackedArrays` on the store's module; the store then treats
      the name as released), ``release_slot``, ``release``, ``to_host``,
      ``stager`` and the context manager (``release`` on exit).

    Across modules (device compute) the store moves sector pieces, never a
    dense pair block (whose off-sector entries are zeros):

    * a DEVICE store scatters a device pair block on the device; its
      off-sector check is one device reduction per block and one host
      synchronisation. A host argument is copied to the device first;
    * a HOST store fed by a device pair block gathers the ``p_sigma x
      p_sigma`` piece of every sector on the device (``p_sigma`` the pairs
      of sector ``sigma`` in one channel), moves the three pieces through
      the store's pinned stager and scatters them on the host;
      :meth:`get_pair_full` to the device moves the host sector pieces of
      the pair and expands them on the device; device frequency batches
      arrive and leave sector block by sector block through the stager.
      The pinned buffer holds at most ``staging_bytes`` (default
      ``staging.PINNED_STAGING_BYTES``); ``copy_workers`` threads split its
      host copies (``staging.PinnedStager``);
    * :meth:`to_host` moves every slot of a device store to the host
      through the stager (the store's module becomes numpy).

    The device index arrays (sector-local positions, per-sector pair
    positions, the off-sector mask) are cached once per sector map and
    device (``so_bond._device_index``; released with the solve's device
    context). A failed slot allocation (``MemoryError`` or the device
    out-of-memory error) drops every slot allocated so far before it
    propagates.

    Deliberately absent, so that a half-grid consumer fails with
    ``AttributeError`` instead of mis-reading packed slots:
    ``put_pair_fullgrid`` and ``expand_full``. ``flex_bond.
    dress_and_build_w``, ``flex_bond.HalfGridDressing`` and
    ``flex_bond.BondDeviceContext`` are not supported on this store.

    ``aliases`` maps extra names onto allocated slots (as in
    ``BondBlockStore``); an alias cannot be detached or released on its
    own. ``half_grid=True`` and a module other than numpy and CuPy are
    refused.
    """

    def __init__(self, nmat, nvol, sector_map, names, aliases=None, *, half_grid=False, xp=np,
                 staging_bytes=None, copy_workers=1):
        if half_grid:
            raise ValueError("PackedBondBlockStore: the half bosonic grid is not available on "
                             "the S_z-packed store")
        if not (xp is np or _is_cupy(xp)):
            raise ValueError("PackedBondBlockStore: xp must be numpy or cupy, got {}".format(
                _module_name(xp)))
        if not isinstance(sector_map, SectorMap):
            raise ValueError("PackedBondBlockStore: sector_map must be a SectorMap, got {}"
                             .format(type(sector_map).__name__))
        names = tuple(names)
        if len(set(names)) != len(names):
            raise ValueError("PackedBondBlockStore: duplicate array names {}".format(names))
        aliases = dict(aliases or {})
        for alias, target in aliases.items():
            if alias in names or target not in names:
                raise ValueError("PackedBondBlockStore: alias {!r} -> {!r} must name a new name "
                                 "for an allocated array {}".format(alias, target, names))
        self._aliases = aliases
        self.sector_map = sector_map
        self.nmat = self.nslices = int(nmat)
        self.nvol = int(nvol)
        self.ND = int(sector_map.ND)
        self.nd = int(sector_map.nd) ** 2
        self.B = int(sector_map.B)
        self.half_grid = False
        self.layout = "sz_packed"
        self.xp = xp
        self._staging_bytes = staging_bytes
        self.copy_workers = copy_workers
        self._stager = None
        self._arrays = {}
        self._released_slots = set()
        try:
            for name in names:
                self._arrays[name] = tuple(
                    xp.zeros((self.nslices, self.nvol, n, n), dtype=np.complex128)
                    for n in sector_map.sizes)
        except (MemoryError,) + tuple(_bk.oom_error_types()):
            # a partial allocation is rolled back (a device store hands its
            # blocks back to the pool) before the error propagates
            self._arrays.clear()
            raise
        self._released = False

    # -- bookkeeping -------------------------------------------------------
    @property
    def resident(self):
        """``"host"`` (numpy slots) or ``"device"``."""
        return "host" if self.xp is np else "device"

    @property
    def slot_names(self):
        """The allocated slots (released or detached ones excluded) in
        allocation order, then the aliases whose target is still allocated."""
        return tuple(self._arrays) + tuple(a for a, t in self._aliases.items()
                                           if t in self._arrays)

    @property
    def nbytes(self):
        """Bytes of the slots currently allocated (aliases counted once)."""
        return int(sum(b.nbytes for blocks in self._arrays.values() for b in blocks))

    @property
    def released(self):
        return self._released

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.release()
        return False

    def stager(self, xp_dev):
        """The store's pinned stager for the device module ``xp_dev``
        (created on first use, dropped by :meth:`release`)."""
        if self._stager is None or self._stager.xp is not xp_dev:
            if self._stager is not None:
                self._stager.release()
            self._stager = staging.PinnedStager(xp_dev, self._staging_bytes, self.copy_workers)
        return self._stager

    def _arr(self, name):
        if self._released:
            raise RuntimeError("PackedBondBlockStore: released")
        name = self._aliases.get(name, name)
        if name in self._released_slots:
            raise KeyError("PackedBondBlockStore: slot {!r} was released".format(name))
        if name not in self._arrays:
            raise KeyError("PackedBondBlockStore: no slot {!r}".format(name))
        return self._arrays[name]

    def _refuse_alias(self, name, what):
        if name in self._aliases:
            raise ValueError("PackedBondBlockStore: cannot {} {!r}, an alias of {!r}".format(
                what, name, self._aliases[name]))

    def _range(self, l0, l1):
        if not (_is_int(l0) and _is_int(l1) and 0 <= int(l0) < int(l1) <= self.nslices):
            raise ValueError("PackedBondBlockStore: the slice range [{}, {}) must lie in "
                             "[0, {}) and be non-empty".format(l0, l1, self.nslices))
        return int(l0), int(l1)

    @staticmethod
    def _check_module(method, xp):
        if not (xp is None or xp is np or _is_cupy(xp)):
            raise ValueError("PackedBondBlockStore.{}: xp must be None, numpy or cupy, got {}"
                             .format(method, _module_name(xp)))

    # -- pair access -------------------------------------------------------
    def _pair_maps(self, alpha, beta, xp=np):
        """Per sector: the pair positions ``rp`` (ascending) of that sector
        and the local rows / columns of channel ``alpha`` / ``beta``.

        ``xp`` numpy: ``(psig, [(rp, rows, cols)] * 3)``, host arrays,
        ``psig`` the sigma of every pair. A device module: ``(off_mask,
        [(rp, rows, cols)] * 3)`` on the device, ``off_mask`` the bool
        ``(nd, nd)`` mask of the pairs between two sectors; ``rp``,
        ``off_mask`` and the sector-local positions are the cached device
        index arrays, ``rows`` / ``cols`` are gathered from them per call.
        The cross-module paths (a device block into a host store,
        ``get_pair_full`` across modules) read only ``rp`` and ``off_mask``;
        they still get ``rows`` / ``cols`` (six small device gathers per
        call) so that one ``_pair_maps(xp)`` serves both placements."""
        B = self.B
        if not (_is_int(alpha) and _is_int(beta) and 0 <= int(alpha) < B
                and 0 <= int(beta) < B):
            raise ValueError("PackedBondBlockStore: channel indices must be integers in [0, {}), "
                             "got ({}, {})".format(B, alpha, beta))
        sm = _consumer_map("store_scatter", self.sector_map)
        P = self.nd
        psig = sm.sector_of[:P]                       # sigma of each pair (channel independent)
        out = []
        if xp is np:
            for sigma in sm.sigmas:
                rp = np.flatnonzero(psig == sigma)
                out.append((rp, sm.local[int(alpha) * P + rp], sm.local[int(beta) * P + rp]))
            return psig, out
        local = _device_index(xp, sm, ("store_local",), lambda: sm.local)
        for s, sigma in enumerate(sm.sigmas):
            rp = _device_index(xp, sm, ("store_rp", s),
                               lambda sigma=sigma: np.flatnonzero(psig == sigma))
            out.append((rp, local[int(alpha) * P + rp], local[int(beta) * P + rp]))
        off = _device_index(xp, sm, ("store_off_mask",),
                            lambda: psig[:, None] != psig[None, :], dtype=np.bool_)
        return off, out

    def _pair_shape(self, name, block):
        want = (self.nslices, self.nvol, self.nd, self.nd)
        if _shape_of(block) != want:
            raise ValueError("PackedBondBlockStore.put_pair: the block of '{}' must have shape "
                             "{}, got {}".format(name, want, _shape_of(block)))

    def put_pair(self, name, alpha, beta, block):
        """Scatter the dense pair block ``(alpha, beta)`` ``(nslices, nvol,
        nd, nd)`` into the sector blocks of slot ``name``. A block with a
        nonzero entry between two sectors is refused before anything is
        written. A device block is checked and cut into its sector pieces on
        its own module (for a host store the pieces then cross through the
        stager); a host block of a device store is copied to the device
        first."""
        arrs = self._arr(name)
        xb = _bk.array_module_of(block) if _is_device(block) else np
        if self.xp is np and xb is np:
            psig, maps = self._pair_maps(alpha, beta)
            block = np.asarray(block)
            self._pair_shape(name, block)
            off_mask = psig[:, None] != psig[None, :]
            off_max = 0.0
            for l in range(self.nslices):             # one slice at a time: small temporaries
                off = block[l][..., off_mask]
                if off.size and np.any(off != 0):
                    v = float(np.max(np.abs(off)))
                    if not np.isfinite(v):            # NaN or inf: refused as such
                        off_max = v
                        break
                    off_max = max(off_max, v)
            if off_max != 0.0:
                raise ValueError(_PAIR_OFF_SECTOR % (int(alpha), int(beta), name, off_max))
            for arr, (rp, rows, cols) in zip(arrs, maps):
                arr[:, :, rows[:, None], cols] = block[:, :, rp[:, None], rp]
            return
        if xb is np:
            xb = self.xp
        off_mask, dmaps = self._pair_maps(alpha, beta, xb)
        self._pair_shape(name, block)
        block = _bk.to_device(block, xb)
        # the off-sector check: ONE device reduction, ONE host synchronisation
        # (an off-sector NaN makes the maximum NaN, an inf without NaN inf).
        # A masked select, not boolean indexing (which synchronises to size
        # its result); its two float64 temporaries (|block| and the select,
        # half the bytes of the pair block each) sit inside the bubble's
        # pair-block row
        off = xb.where(off_mask, xb.abs(block), 0.0)
        off_max = float(_bk.to_host(xb.max(off)))
        del off
        if off_max != 0.0:
            raise ValueError(_PAIR_OFF_SECTOR % (int(alpha), int(beta), name, off_max))
        if self.xp is not np:
            for arr, (rp, rows, cols) in zip(arrs, dmaps):
                arr[:, :, rows[:, None], cols] = block[:, :, rp[:, None], rp]
            return
        _, hmaps = self._pair_maps(alpha, beta)
        st = self.stager(xb)
        for arr, (rp, _r, _c), (_p, rows, cols) in zip(arrs, dmaps, hmaps):
            arr[:, :, rows[:, None], cols] = st.to_host(block[:, :, rp[:, None], rp])

    def get_pair(self, name, alpha, beta):
        """The dense pair block ``(alpha, beta)`` ``(nslices, nvol, nd, nd)``
        of slot ``name`` on the store's module: a NEW array with exact zeros
        between sectors."""
        arrs = self._arr(name)
        _, maps = self._pair_maps(alpha, beta, self.xp)
        P = self.nd
        out = self.xp.zeros((self.nslices, self.nvol, P, P), dtype=np.complex128)
        for arr, (rp, rows, cols) in zip(arrs, maps):
            out[:, :, rp[:, None], rp] = arr[:, :, rows[:, None], cols]
        return out

    def get_pair_full(self, name, alpha, beta, xp=None):
        """:meth:`get_pair` (the full grid is stored) on the module ``xp``
        (None: the store's). Across modules the sector pieces of the pair
        cross through the stager and are expanded on ``xp``."""
        self._check_module("get_pair_full", xp)
        if xp is None or xp is self.xp:
            return self.get_pair(name, alpha, beta)
        arrs = self._arr(name)
        src, dst = self.xp, xp
        _, smaps = self._pair_maps(alpha, beta, src)
        _, dmaps = self._pair_maps(alpha, beta, dst)
        P = self.nd
        if src is np:
            move = self.stager(dst).to_device
        else:
            move = self.stager(src).to_host
        out = dst.zeros((self.nslices, self.nvol, P, P), dtype=np.complex128)
        for arr, (_p, rows, cols), (rp, _r, _c) in zip(arrs, smaps, dmaps):
            out[:, :, rp[:, None], rp] = move(arr[:, :, rows[:, None], cols])
        return out

    # -- frequency batches -------------------------------------------------
    def packed(self, name):
        """The whole slot ``name`` as :class:`PackedArrays` of VIEWS,
        leading shape ``(nslices, nvol)``."""
        return PackedArrays(self.sector_map, tuple(self._arr(name)))

    def get_freq_batch(self, name, l0, l1):
        """The slices ``l0 ... l1 - 1`` of slot ``name`` as
        :class:`PackedArrays` of VIEWS (on the store's module)."""
        l0, l1 = self._range(l0, l1)
        return PackedArrays(self.sector_map, tuple(b[l0:l1] for b in self._arr(name)))

    def get_freq_batch_on(self, name, l0, l1, xp):
        """:meth:`get_freq_batch` on the module ``xp``: the views themselves
        on the store's module (or ``xp`` None), otherwise new arrays moved
        sector block by sector block through the stager."""
        self._check_module("get_freq_batch_on", xp)
        batch = self.get_freq_batch(name, l0, l1)
        if xp is None or xp is self.xp:
            return batch
        if self.xp is np:
            move = self.stager(xp).to_device
        else:
            move = self.stager(self.xp).to_host
        return PackedArrays(self.sector_map, tuple(move(b) for b in batch.blocks))

    def put_freq_batch(self, name, l0, l1, batch):
        """Copy :class:`PackedArrays` ``batch`` (the store's sector map,
        leading shape ``(l1 - l0, nvol)``, either module) into the slices
        ``l0 ... l1 - 1`` of slot ``name``: a device batch into a host
        store through the stager, sector block by sector block; a host
        batch into a device store by one copy per block."""
        arrs = self._arr(name)
        l0, l1 = self._range(l0, l1)
        if not (isinstance(batch, PackedArrays)
                and _same_sector_map(batch.sector_map, self.sector_map)
                and batch.lead_shape == (l1 - l0, self.nvol)):
            raise ValueError("PackedBondBlockStore.put_freq_batch: the batch of '{}' must be "
                             "PackedArrays of the store's sector map with leading shape {}"
                             .format(name, (l1 - l0, self.nvol)))
        xb = batch.xp
        if xb is self.xp:
            for dst, src in zip(arrs, batch.blocks):
                dst[l0:l1] = src
        elif self.xp is np:
            st = self.stager(xb)
            for dst, src in zip(arrs, batch.blocks):
                st.copy_to_host(src, dst[l0:l1])
        else:
            for dst, src in zip(arrs, batch.blocks):
                dst[l0:l1] = _bk.to_device(src, self.xp)

    def grid_index(self, s0, s1):
        """The grid index ``l`` of the stored slices ``s0 ... s1 - 1`` (the
        full grid: the slice index itself)."""
        return np.arange(int(s0), int(s1), dtype=np.int64)

    def to_host(self):
        """Move every slot of a device store to host memory, slot by slot
        through the pinned stager (at most one slot is held twice); the
        store's module becomes numpy. The identity for a host store."""
        if self.xp is np:
            return None
        st = self.stager(self.xp)
        for name in list(self._arrays):
            self._arrays[name] = tuple(st.to_host(b) for b in self._arrays[name])
        self.xp = np
        return None

    # -- ownership ---------------------------------------------------------
    def detach(self, name):
        """Remove slot ``name`` and return it as an owned
        :class:`PackedArrays` (on the store's module)."""
        self._refuse_alias(name, "detach")
        arrs = self._arr(name)
        del self._arrays[name]
        self._released_slots.add(name)              # later access: "was released"
        return PackedArrays(self.sector_map, arrs)

    def release_slot(self, name):
        """Free one slot; later access raises ``KeyError``; releasing it
        again is tolerated."""
        if self._released:
            raise RuntimeError("PackedBondBlockStore: released")
        self._refuse_alias(name, "release")
        if name not in self._arrays:
            if name in self._released_slots:
                return
            raise KeyError("PackedBondBlockStore: no slot {!r}".format(name))
        del self._arrays[name]
        self._released_slots.add(name)

    def release(self):
        self._arrays.clear()
        self._released = True
        if self._stager is not None:
            self._stager.release()
            self._stager = None


def open_store(plan, sector_map=None, *, xp=np, copy_workers=1):
    """The block store of an admission plan: ``flex_bond.BondBlockStore(
    plan.nslices, plan.nvol, plan.ND, plan.nd**2, plan.slots,
    dict(plan.aliases))`` for a dense plan (no sector map), a
    :class:`PackedBondBlockStore` on ``sector_map`` (required; its ``B`` and
    ``nd`` must be the plan's) for an ``sz_packed`` plan. The plan carries no
    channel ``reverse``; the bubble checks the store's map against the bond
    channels it is called with.

    ``xp`` is the compute module: a plan of placement ``"device"`` puts the
    store on it (it must be the CuPy module); otherwise the store is host
    memory (its stager serves a device ``xp`` on first use).
    ``copy_workers`` is passed to the store (the threads of its staged host
    copies)."""
    if not isinstance(plan, SOBondPlan):
        raise ValueError("open_store: plan must be a SOBondPlan (plan_so_bond), got {}"
                         .format(type(plan).__name__))
    if plan.placement == "device":
        if not _is_cupy(xp):
            raise ValueError("open_store: a device plan needs the CuPy module")
        module = xp
    else:
        module = np
    if plan.layout == "dense":
        if sector_map is not None:
            raise ValueError("open_store: a dense plan takes no sector map")
        return flex_bond.BondBlockStore(plan.nslices, plan.nvol, plan.ND, plan.nd ** 2,
                                        plan.slots, dict(plan.aliases), xp=module,
                                        copy_workers=copy_workers)
    if sector_map is None:
        raise ValueError("open_store: an sz_packed plan needs the sector map (sz_sector_map)")
    if not isinstance(sector_map, SectorMap):
        raise ValueError("open_store: sector_map must be a SectorMap, got {}".format(
            type(sector_map).__name__))
    if (sector_map.B, sector_map.nd) != (plan.B, plan.nd):
        raise ValueError("open_store: the sector map (B = {}, nd = {}) is not the plan's (B = {}, "
                         "nd = {})".format(sector_map.B, sector_map.nd, plan.B, plan.nd))
    return PackedBondBlockStore(plan.nslices, plan.nvol, sector_map, plan.slots,
                                dict(plan.aliases), xp=module, copy_workers=copy_workers)


# ---------------------------------------------------------------------------
# Bubble and dressing
# ---------------------------------------------------------------------------

def so_bond_bubble(green_kw, green0_tail, beta, view, spatial_shape, *, plan, freq, sink):
    """The spinful bond bubble ``chibar_B`` in the code slots.

    ``chibar_B(q, i nu)[(m;x,y),(m';z,w)] = e^{-iq.dr_m}
    chibar(-q, +i nu)[(+dr_m; y,x), (-dr_m'; z,w)]`` in terms of the label
    bubble ``chibar_{(d;X,Y),(d';Z,W)}(q, i nu) = -(T/N) sum_{k,n}
    e^{+ik.d} e^{+i(k+q).d'} G_YZ(k, i w_n) G_WX(k+q, i w_n - i nu)``,
    computed by the production bond bubble (``bubble.bond_bubble_static``,
    ``flex_bond.assemble_bubble``) with the general orbital product on the
    spin-orbital modes (``nd = 2 * norb_phys``, spin-block index).

    Parameters
    ----------
    green_kw : ndarray (1, nmat, nvol, nd, nd)
        The Green function with its single block axis (tail-subtracted when
        ``green0_tail`` is given).
    green0_tail : ndarray or None
        Its paired tail (``None`` disables the tail correction).
    beta : float
    view : object with ``delta_r`` and ``reverse``
        The bond channels (a ``BondTopology``, ``BondSetView`` or plain
        namespace).
    spatial_shape : (Nx, Ny, Nz)
    plan : SOBondPlan
    freq : ``"static"`` or ``"all"``
        ``"static"``: the ``nu = 0`` bubble is written into ``sink``, a
        caller-owned complex128 ``(nvol, ND, ND)`` array, which is returned.
        ``"all"``: every bosonic slice is written into the store slot
        ``"chibar"`` of ``sink`` (a ``flex_bond.BondBlockStore`` of the
        full grid, pair size ``nd**2``); returns ``None``.
    sink (S_z-packed layout)
        ``"static"``: a :class:`PackedArrays` of leading shape ``(nvol,)``;
        the bubble is computed dense and packed only if its entries between
        two S_z sectors are exactly zero (otherwise refused, with the leak
        ``max|off-sector| / max|bubble|``, before the sink is written).
        ``"all"``: a :class:`PackedBondBlockStore` (:func:`open_store`); its
        ``put_pair`` scatters each dense pair block and refuses one with an
        off-sector entry. The observed ``layout`` is the sink's
        (``PackedArrays`` / the store's ``layout`` attribute, ``"dense"``
        otherwise) and must be the plan's; a packed sink's sector map must
        be the map of the bond channels (``sz_sector_map(view, nd)`` by
        content, so a map of another ``reverse`` is refused). A Green function that is not
        block-diagonal in spin fails both paths.

    The mesh is validated first (:func:`slot_geometry`: channels that
    coincide modulo the mesh are refused), then the boundary is checked
    against ``plan`` (:meth:`SOBondPlan.require`); both happen before any
    bubble work. This function never allocates the sink. A non-finite
    bubble raises ``hartree_fock.NonFiniteError`` (the static bubble is
    checked before it is written into ``sink``, which is then untouched; the
    every-slice path refuses a non-finite block before storing it). If it
    raises after the bubble has started, the content of a store is
    undefined.
    """
    return _bubble_on_geom(green_kw, green0_tail, beta, slot_geometry(view, spatial_shape),
                           plan=plan, freq=freq, sink=sink)


def _off_sector_max(dense, sector_map):
    """``max |entry|`` of a dense ``(nvol, ND, ND)`` code-slot array outside
    its diagonal sector blocks (one momentum at a time)."""
    so = sector_map.sector_of
    mask = so[:, None] != so[None, :]
    return max((float(np.max(np.abs(dense[q][mask]))) for q in range(dense.shape[0])),
               default=0.0)


def _bubble_on_geom(green_kw, green0_tail, beta, geom, *, plan, freq, sink):
    """:func:`so_bond_bubble` on a built geometry (same checks and result)."""
    _check_convention("so_bond_bubble", geom)
    if not isinstance(plan, SOBondPlan):
        raise ValueError("so_bond_bubble: plan must be a SOBondPlan (plan_so_bond), got {}"
                         .format(type(plan).__name__))
    if freq not in ("static", "all"):
        raise ValueError("so_bond_bubble: freq must be 'static' or 'all', got {!r}".format(freq))
    shape = _shape_of(green_kw)
    if len(shape) != 5 or shape[0] != 1 or shape[2] != geom.nvol or shape[3] != shape[4]:
        raise ValueError("so_bond_bubble: green_kw must have shape (1, nmat, {}, nd, nd), got {}"
                         .format(geom.nvol, shape))
    nmat, nvol, nd = int(shape[1]), int(shape[2]), int(shape[3])
    ND = geom.B * nd * nd
    if freq == "static":
        layout = "sz_packed" if isinstance(sink, PackedArrays) else "dense"
    else:
        layout = getattr(sink, "layout", "dense")
    observed = dict(nvol=nvol, B=geom.B, nd=nd, ND=ND, layout=layout, nmat=nmat)
    if freq == "all":
        observed.update(placement=getattr(sink, "resident", None),
                        slots=tuple(getattr(sink, "slot_names", ())))
    plan.require("so_bond_bubble", freq=freq, **observed)
    if layout == "sz_packed":
        sm = sink.sector_map
        what = "static sink" if freq == "static" else "store"
        if freq == "static" and sink.lead_shape != (nvol,):
            raise ValueError("so_bond_bubble: the packed static sink must have leading shape "
                             "({},), got {}".format(nvol, sink.lead_shape))
        if not (isinstance(sm, SectorMap) and sm.nd == nd
                and _same_sector_map(sm, sz_sector_map(geom, nd))):
            raise ValueError("so_bond_bubble: the sector map of the packed {} is not the map of "
                             "the bond channels (B = {}, nd = {}, reverse = {})".format(
                                 what, geom.B, nd, geom.reverse.tolist()))
    bond_set = bond_channels.BondSetView(
        bond_channels.BondTopology(geom.delta_r, geom.reverse, {}))
    if freq == "static" and layout == "sz_packed":
        chibar = bubble.bond_bubble_static(green_kw, green0_tail, beta, bond_set,
                                           spatial_shape=geom.spatial_shape)
        if not np.isfinite(chibar).all():
            raise NonFiniteError("so_bond_bubble: non-finite static bond bubble")
        off_max = _off_sector_max(chibar, sm)
        if off_max != 0.0:
            raise ValueError(
                "so_bond_bubble: the static bond bubble has S_z-off-sector entries (leak = "
                "%.3e): the Green function is not block-diagonal in spin; build it per spin "
                "sector (canonical_band_eigen) or project a borrowed one "
                "(project_borrowed_green)" % (off_max / float(np.max(np.abs(chibar)))))
        # gathered straight into the sink, one momentum at a time (no
        # temporary larger than one sector block of one momentum)
        for s, dst in enumerate(sink.blocks):
            idx = sm.index[sm.offsets[s]:sm.offsets[s + 1]]
            for q in range(nvol):
                dst[q] = chibar[q][idx[:, None], idx]
        return sink
    if freq == "static":
        if not isinstance(sink, np.ndarray) or sink.dtype != np.complex128 \
                or sink.shape != (nvol, ND, ND):
            raise ValueError("so_bond_bubble: the static sink must be a complex128 array of "
                             "shape {}, got {} {}".format(
                                 (nvol, ND, ND), getattr(sink, "dtype", type(sink).__name__),
                                 tuple(getattr(sink, "shape", ()))))
        chibar = bubble.bond_bubble_static(green_kw, green0_tail, beta, bond_set,
                                           spatial_shape=geom.spatial_shape)
        if not np.isfinite(chibar).all():
            raise NonFiniteError("so_bond_bubble: non-finite static bond bubble")
        sink[...] = chibar
        del chibar
        return sink
    want = (nmat, nvol, ND, nd * nd)
    got = tuple(getattr(sink, name, None) for name in ("nmat", "nvol", "ND", "nd"))
    if got != want or getattr(sink, "half_grid", None) is not False:
        raise ValueError("so_bond_bubble: the store must hold the full grid with (nmat, nvol, "
                         "ND, pair size) = {}, got {} (half_grid = {})".format(
                             want, got, getattr(sink, "half_grid", None)))
    flex_bond.assemble_bubble(sink, green_kw, green0_tail, beta, bond_set, geom.spatial_shape,
                              None)
    return None


def so_bond_dress(X, gamma_b, *, plan, l0, spatial_shape, cond_tol=bond_channels._BOND_COND_FLOOR,
                  diagnostics=None, guard_method="auto", guard_exact="always", stats=None):
    """The RPA dressing of a batch of spinful code bubbles:

    ``chi_B(q, i nu) = [1 + chibar_B(q, i nu) Gamma_B(q)]^{-1} chibar_B(q, i nu)``

    per slice and momentum (``bond_channels.dress_batch`` with the channel
    ``"spinful"``: the full antisymmetrized vertex, one plus sign). In the
    code slots this is the bubble-rule image of the label ring
    ``[1 + chibar(q) Gamma(-q)]^{-1} chibar(q)``; no further momentum flip
    enters.

    ``X`` is a batch ``(nb, nvol, ND, ND)`` and so is the result; a static
    caller passes ``X[None]`` with ``l0 = nmat // 2`` and takes ``[0]``.
    ``gamma_b`` is ``(nvol, ND, ND)``. ``l0`` (the grid index of the
    first slice) and ``plan.nmat`` only name the frequency in a refusal. The
    batch length is checked against ``plan.dress_capacity``
    (:meth:`SOBondPlan.require`) before any work, then ``X`` and
    ``gamma_b`` must be finite (``hartree_fock.NonFiniteError`` naming the
    argument otherwise). ``cond_tol`` is the
    conditioning guard of ``dress_batch`` (``None`` disables it).

    S_z-packed layout (a plan of layout ``"sz_packed"``): ``X`` is a
    :class:`PackedArrays` of leading shape ``(nb, nvol)`` and ``gamma_b`` a
    :class:`PackedArrays` of leading shape ``(nvol,)`` with the same sector
    map; the result is a new :class:`PackedArrays` ``(nb, nvol)`` on that
    map. Each ph sector is dressed on its own, ``chi_s = [1 + X_s
    Gamma_s]^{-1} X_s``. The conditioning guard is the dense one: per
    ``(l, q)`` the singular values of the three sector blocks together are
    those of the dense block, so ``sigma_min`` (``sigma_max``) is the
    minimum (maximum) over the sectors and the two criteria of
    ``bond_channels.bond_conditioning_score`` are formed from them. A
    refusal is the ``bond_channels.BondConditioningError`` of
    ``dress_batch`` for the same block, its message followed by ``" (S_z
    sector of sigma_min: <s>; of sigma_max: <s'>)"`` (the second clause
    omitted when the two sectors are the same).

    Array modules. ``X`` and ``gamma_b`` are on one module (numpy or CuPy;
    a mix is refused) and the result is on it. ``guard_method`` is that of
    ``dress_batch``: ``"auto"`` resolves through
    ``bond_channels._resolve_guard_method`` (numpy: ``"svd"``, CuPy:
    ``"interval"``). ``"svd"`` decomposes every guarded block on the host
    (on a device batch: every block is gathered to the host -- the run
    without device guard rows). ``"interval"`` bounds the singular values
    on the batch's module and decomposes on the host only the blocks that
    can hold the minimum; it reproduces the ``"svd"`` outputs. Packed,
    under ``"interval"``, the per-sector intervals are combined by
    :func:`combine_sector_intervals` (:func:`_dress_packed_interval`).
    ``guard_exact`` (``"always"`` or ``"decide"``) matters only under
    ``"interval"``: under ``"decide"`` a batch whose interval alone proves
    that no block can fail is not decomposed and its ``cond_min`` is a
    ``bond_channels.GuardBracket``; dense, its ``index`` is ``l * nvol +
    q`` on the full grid (``dress_batch``), packed ``(l - l0) * nvol + q``
    within the batch. ``stats`` (a dict, optional) accumulates
    ``guard_exact_blocks`` and ``guard_blocks`` as ``dress_batch`` does.
    A ``static_svd_only`` plan requires NumPy and the SVD method (including
    ``"auto"`` resolving to ``"svd"``). As usual, ``cond_tol=None`` skips
    the conditioning check. With the defaults on numpy the host
    computation is unchanged.

    ``diagnostics`` (a dict, optional) receives ``cond_min``, the guard
    score (``None`` without a guard; a ``GuardBracket`` when the interval
    decided); packed, also ``sigma_min_sector`` and ``sigma_max_sector``,
    the sectors (``"0"``, ``"+1"``, ``"-1"``) of the two singular values at
    the worst ``(l, q)`` (``None`` without a guard or with a bracket).
    """
    return _dress_impl(X, gamma_b, plan=plan, l0=l0, spatial_shape=spatial_shape,
                       cond_tol=cond_tol, diagnostics=diagnostics, guard_method=guard_method,
                       guard_exact=guard_exact, stats=stats)


def _dress_impl(X, gamma_b, *, plan, l0, spatial_shape, cond_tol, diagnostics,
                guard_method="auto", guard_exact="always", stats=None):
    """:func:`so_bond_dress` (same checks and result, ``diagnostics`` as
    there). The dressing needs no geometry: only ``ND`` (dense) or the
    sector map of ``X`` (packed) and the mesh shape."""
    if not isinstance(plan, SOBondPlan):
        raise ValueError("so_bond_dress: plan must be a SOBondPlan (plan_so_bond), got {}"
                         .format(type(plan).__name__))
    if guard_method not in bond_channels._GUARD_METHODS:
        raise ValueError("so_bond_dress: guard_method must be one of {}, got {!r}"
                         .format(list(bond_channels._GUARD_METHODS), guard_method))
    if guard_exact not in bond_channels._GUARD_EXACT_MODES:
        raise ValueError("so_bond_dress: guard_exact must be one of {}, got {!r}"
                         .format(list(bond_channels._GUARD_EXACT_MODES), guard_exact))
    if isinstance(X, PackedArrays):
        layout = "sz_packed"
        shape = X.lead_shape + (X.sector_map.ND, X.sector_map.ND)
    else:
        layout = "dense"
        shape = _shape_of(X)
    if len(shape) != 4 or shape[2] != shape[3]:
        raise ValueError("so_bond_dress: X must be a batch (nb, nvol, ND, ND), got shape {}"
                         .format(shape))
    plan.require("so_bond_dress", nvol=shape[1], ND=shape[2], batch=shape[0], layout=layout)
    if isinstance(X, PackedArrays) != isinstance(gamma_b, PackedArrays):
        raise ValueError("so_bond_dress: X and gamma_b must both be PackedArrays or both dense "
                         "arrays")
    xp = X.xp if layout == "sz_packed" else _bk.array_module_of(X)
    xp_g = gamma_b.xp if layout == "sz_packed" else _bk.array_module_of(gamma_b)
    if plan.static_svd_only and (
            xp is not np or xp_g is not np or
            bond_channels._resolve_guard_method(guard_method, xp, np.complex128) != "svd"):
        raise ValueError("so_bond_dress: static_svd_only requires the NumPy SVD guard")
    if xp_g is not xp:
        raise ValueError("so_bond_dress: gamma_b is on the array module {}, X on {}".format(
            _module_name(xp_g), _module_name(xp)))
    if layout == "sz_packed":
        method = bond_channels._resolve_guard_method(guard_method, xp, np.complex128)
        if xp is np and method == "svd":
            # the host path, unchanged
            out = _dress_packed(X, gamma_b, nmat=plan.nmat, l0=l0, spatial_shape=spatial_shape,
                                cond_tol=cond_tol, diagnostics=diagnostics)
            if stats is not None and cond_tol is not None:
                n = X.lead_shape[0] * X.lead_shape[1]
                stats["guard_exact_blocks"] = stats.get("guard_exact_blocks", 0) + n
                stats["guard_blocks"] = stats.get("guard_blocks", 0) + n
            return out
        return _dress_packed_interval(X, gamma_b, nmat=plan.nmat, l0=l0,
                                      spatial_shape=spatial_shape, cond_tol=cond_tol,
                                      diagnostics=diagnostics,
                                      guard_exact=guard_exact if method == "interval" else None,
                                      stats=stats, xp=xp)
    if xp is np:
        for arg, arr in (("X", X), ("gamma_b", gamma_b)):
            if not np.isfinite(arr).all():
                raise NonFiniteError("so_bond_dress: {} has non-finite entries".format(arg))
    else:
        for arg, arr in (("X", X), ("gamma_b", gamma_b)):
            if not bool(_bk.to_host(xp.all(xp.isfinite(arr)))):
                raise NonFiniteError("so_bond_dress: {} has non-finite entries".format(arg))
    kw = {}
    if (guard_method, guard_exact, stats) != ("auto", "always", None):
        kw = dict(guard_method=guard_method, guard_exact=guard_exact, stats=stats)
    chi, cond_min = bond_channels.dress_batch(X, gamma_b, "spinful", l0=l0, nmat=plan.nmat,
                                              spatial_shape=spatial_shape, cond_tol=cond_tol,
                                              **kw)
    if diagnostics is not None:
        diagnostics["cond_min"] = cond_min
    return chi


def combine_sector_intervals(intervals):
    """The :class:`bond_channels.GuardInterval` of the dense block from those
    of its S_z sector blocks (one interval per sector, each over the same
    ``n`` blocks ``(l, q)``). The singular values of the dense block are the
    union of the sectors', so its ``sigma_min`` (``sigma_max``) is the
    minimum (maximum) over the sectors and lies in ``[min_s low_s, min_s
    up_s]`` (``[max_s low_s, max_s up_s]``); a block is valid only where
    every sector's interval is valid. ``rho`` is the largest sector
    residual (``nan`` where any is ``nan``)."""
    intervals = tuple(intervals)
    if not intervals:
        raise ValueError("combine_sector_intervals: no sector interval")
    n = intervals[0].valid.shape[0]
    if any(iv.valid.shape[0] != n for iv in intervals):
        raise ValueError("combine_sector_intervals: the sector intervals cover different "
                         "numbers of blocks ({})".format([iv.valid.shape[0] for iv in intervals]))

    def stack(field):
        return np.stack([np.asarray(getattr(iv, field)) for iv in intervals])

    return bond_channels.GuardInterval(
        sigma_max_low=stack("sigma_max_low").max(axis=0),
        sigma_max_up=stack("sigma_max_up").max(axis=0),
        sigma_min_low=stack("sigma_min_low").min(axis=0),
        sigma_min_up=stack("sigma_min_up").min(axis=0),
        rho=stack("rho").max(axis=0),
        valid=stack("valid").all(axis=0))


def _global_extremes(smin, smax):
    """``(sigma_min, sigma_max)`` per block of the dense block from the
    per-sector singular values ``smin`` / ``smax`` ``(n_sectors, n)``: the
    minimum and the maximum over the sectors (an absent sector holds
    ``+inf`` / ``-inf``)."""
    return smin.min(axis=0), smax.max(axis=0)


def _packed_scores(smin, smax):
    """``(gmin, gmax, ratio, pole, score)`` per block from the per-sector
    singular values (the two criteria of
    ``bond_channels.bond_conditioning_score`` on the dense block)."""
    gmin, gmax = _global_extremes(smin, smax)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = gmin / gmax
    ratio = np.where(np.isfinite(ratio), ratio, 0.0)
    pole = gmin / np.maximum(1.0, gmax)
    pole = np.where(np.isfinite(pole), pole, 0.0)
    return gmin, gmax, ratio, pole, np.minimum(ratio, pole)


def _packed_refusal(*, cond_min, i, ratio, pole, smin, smax, s_min, s_max, l0, nvol, Ny, Nz,
                    nmat, cond_tol):
    """Raise the refusal of the packed guard at the batch-flattened block
    ``i`` (see :func:`so_bond_dress`)."""
    l, q = l0 + i // nvol, i % nvol
    qx, rem = divmod(q, Ny * Nz)
    qy, qz = divmod(rem, Nz)
    worst = (cond_min, i, float(ratio), float(pole), float(smin), float(smax))
    cause = bond_channels._conditioning_refusal("spinful", worst, cond_tol, 1, 1)
    where = ("sigma_min: {}".format(s_min) if s_min == s_max else
             "sigma_min: {}; of sigma_max: {}".format(s_min, s_max))
    raise bond_channels.BondConditioningError(
        bond_channels._dress_refusal_text("spinful", l, nmat, (qx, qy, qz))
        + " (S_z sector of {})".format(where),
        channel="spinful", iq=q, q=(qx, qy, qz), l=l, worst=cond_min,
        ratio=worst[2], pole=worst[3], smin=worst[4], smax=worst[5],
        cond_tol=cond_tol) from cause


def _check_packed_dress(X, gamma_b, spatial_shape):
    """``(sm, nb, nvol, Ny, Nz)`` after the argument checks of the packed
    dressing."""
    sm = X.sector_map
    nb, nvol = X.lead_shape
    if not _same_sector_map(gamma_b.sector_map, sm):
        raise ValueError("so_bond_dress: the sector map of gamma_b is not the sector map of X")
    if gamma_b.lead_shape != (nvol,):
        raise ValueError("so_bond_dress: the packed gamma_b has leading shape {}; X needs ({},)"
                         .format(gamma_b.lead_shape, nvol))
    Nx, Ny, Nz = (int(x) for x in spatial_shape)
    if Nx * Ny * Nz != nvol:
        raise ValueError("so_bond_dress: prod(spatial_shape) != nvol")
    return sm, nb, nvol, Ny, Nz


def _dress_packed(X, gamma_b, *, nmat, l0, spatial_shape, cond_tol, diagnostics):
    """The packed branch of :func:`_dress_impl` on the host with every block
    decomposed (see :func:`so_bond_dress`)."""
    sm, nb, nvol, Ny, Nz = _check_packed_dress(X, gamma_b, spatial_shape)
    for arg, arr in (("X", X), ("gamma_b", gamma_b)):
        if not all(np.isfinite(b).all() for b in arr.blocks):
            raise NonFiniteError("so_bond_dress: {} has non-finite entries".format(arg))
    # the sectors to dress, by storage position; the result keeps the map of X
    cm = _consumer_map("dress_sectors", sm)
    sectors = [SECTOR_ORDER.index(name) for name in cm.sector_order]
    mats = {}
    for s in sectors:
        mat = np.matmul(X.blocks[s], gamma_b.blocks[s][None])
        idx = np.arange(mat.shape[-1])
        mat[..., idx, idx] += 1.0
        mats[s] = mat
    cond_min = s_min = s_max = None
    if cond_tol is not None:
        # per (l, q): the extreme singular values over the sectors are those
        # of the dense block (its singular values are the union)
        smin = np.full((len(SECTOR_ORDER), nb * nvol), np.inf)
        smax = np.full((len(SECTOR_ORDER), nb * nvol), -np.inf)
        for s, mat in mats.items():
            n = mat.shape[-1]
            sv = np.linalg.svd(mat.reshape(nb * nvol, n, n), compute_uv=False)
            smin[s], smax[s] = sv[:, -1], sv[:, 0]
        gmin, gmax, ratio, pole, score = _packed_scores(smin, smax)
        i = int(np.argmin(score))
        cond_min = float(score[i])
        s_min = SECTOR_ORDER[int(np.argmin(smin[:, i]))]
        s_max = SECTOR_ORDER[int(np.argmax(smax[:, i]))]
        if cond_min <= cond_tol:
            _packed_refusal(cond_min=cond_min, i=i, ratio=ratio[i], pole=pole[i], smin=gmin[i],
                            smax=gmax[i], s_min=s_min, s_max=s_max, l0=l0, nvol=nvol, Ny=Ny,
                            Nz=Nz, nmat=nmat, cond_tol=cond_tol)
    out = PackedArrays.zeros(sm, (nb, nvol))
    for s, mat in mats.items():
        out.blocks[s][...] = np.linalg.solve(mat, X.blocks[s])
    if diagnostics is not None:
        diagnostics["cond_min"] = cond_min
        diagnostics["sigma_min_sector"] = s_min
        diagnostics["sigma_max_sector"] = s_max
    return out


def _dress_packed_interval(X, gamma_b, *, nmat, l0, spatial_shape, cond_tol, diagnostics,
                           guard_exact, stats, xp):
    """The packed dressing on the array module ``xp`` of ``X`` (numpy or
    CuPy) with the conditioning guard of :func:`so_bond_dress`:

    * per sector ``mat_s = X_s Gamma_s + 1`` on ``xp``;
    * ``guard_exact`` ``"always"`` / ``"decide"`` (the interval guard): per
      sector :func:`bond_channels.bond_conditioning_interval`, combined by
      :func:`combine_sector_intervals`; under ``"decide"``
      :func:`bond_channels.interval_decides_pass` with the LARGEST sector
      dimension may pass the batch without any decomposition
      (``cond_min`` is then a ``GuardBracket`` with the batch-flattened
      index ``(l - l0) * nvol + q``); otherwise the blocks of
      :func:`bond_channels.select_exact_blocks` are gathered per sector
      with a DEVICE index (``mat_s[xp.asarray(idx)]``), copied to the host
      and decomposed there; the global ``sigma_min`` / ``sigma_max`` of a
      block are the minimum / maximum over its sectors
      (:func:`_global_extremes`) and the score and the refusal are those
      of :func:`_dress_packed`;
    * ``guard_exact = None``: every block is copied to the host and
      decomposed (the ``"svd"`` guard, no device guard workspace);
    * ``xp.linalg.solve`` per sector.

    On numpy under ``"always"`` the result, ``cond_min`` and the sectors
    are bitwise those of :func:`_dress_packed`."""
    sm, nb, nvol, Ny, Nz = _check_packed_dress(X, gamma_b, spatial_shape)
    for arg, arr in (("X", X), ("gamma_b", gamma_b)):
        for b in arr.blocks:
            if not bool(_bk.to_host(xp.all(xp.isfinite(b)))):
                raise NonFiniteError("so_bond_dress: {} has non-finite entries".format(arg))
    cm = _consumer_map("dress_sectors", sm)
    sectors = [SECTOR_ORDER.index(name) for name in cm.sector_order]
    mats = {}
    for s in sectors:
        mat = xp.matmul(X.blocks[s], gamma_b.blocks[s][None])
        idx = xp.arange(mat.shape[-1])
        mat[..., idx, idx] += 1.0
        mats[s] = mat
    n_blk = nb * nvol
    cond_min = s_min = s_max = None
    if cond_tol is not None:
        flat = {s: mat.reshape(n_blk, mat.shape[-1], mat.shape[-1]) for s, mat in mats.items()
                if mat.shape[-1] > 0}
        bracket = None
        if guard_exact is None:
            idx = np.arange(n_blk, dtype=np.int64)
        else:
            combined = combine_sector_intervals(
                [bond_channels.bond_conditioning_interval(m, xp) for m in flat.values()])
            if guard_exact == "decide":
                bracket = bond_channels.interval_decides_pass(
                    combined, cond_tol, max(m.shape[-1] for m in flat.values()))
            if bracket is None:
                idx = bond_channels.select_exact_blocks(combined)
        if bracket is not None:
            cond_min = bracket
            if stats is not None:
                stats["guard_exact_blocks"] = stats.get("guard_exact_blocks", 0)
                stats["guard_blocks"] = stats.get("guard_blocks", 0) + n_blk
        else:
            n_e = int(idx.shape[0])
            smin = np.full((len(SECTOR_ORDER), n_e), np.inf)
            smax = np.full((len(SECTOR_ORDER), n_e), -np.inf)
            idx_d = None if guard_exact is None else xp.asarray(idx)
            for s, m in flat.items():
                g = _bk.to_host(m if idx_d is None else m[idx_d])
                sv = np.linalg.svd(g, compute_uv=False)
                smin[s], smax[s] = sv[:, -1], sv[:, 0]
            del idx_d
            gmin, gmax, ratio, pole, score = _packed_scores(smin, smax)
            j = int(np.argmin(score))
            i = int(idx[j])
            cond_min = float(score[j])
            s_min = SECTOR_ORDER[int(np.argmin(smin[:, j]))]
            s_max = SECTOR_ORDER[int(np.argmax(smax[:, j]))]
            if stats is not None:
                stats["guard_exact_blocks"] = stats.get("guard_exact_blocks", 0) + n_e
                stats["guard_blocks"] = stats.get("guard_blocks", 0) + n_blk
            if cond_min <= cond_tol:
                _packed_refusal(cond_min=cond_min, i=i, ratio=ratio[j], pole=pole[j],
                                smin=gmin[j], smax=gmax[j], s_min=s_min, s_max=s_max, l0=l0,
                                nvol=nvol, Ny=Ny, Nz=Nz, nmat=nmat, cond_tol=cond_tol)
    out = PackedArrays.zeros(sm, (nb, nvol), xp=xp)
    for s, mat in mats.items():
        out.blocks[s][...] = xp.linalg.solve(mat, X.blocks[s])
    if diagnostics is not None:
        diagnostics["cond_min"] = cond_min
        diagnostics["sigma_min_sector"] = s_min
        diagnostics["sigma_max_sector"] = s_max
    return out


# ---------------------------------------------------------------------------
# Static pairing vertex
# ---------------------------------------------------------------------------

#: relative bound of ``|Gamma^P - Gamma|`` (Frobenius norms over all q)
_EXCHANGE_RTOL = 1e-13


def so_bond_pairing_vertex_parts(gamma_b, chi_b, geom, *, plan):
    """The static pairing vertex of the spinful bond vertex, in two parts:

    ``V_bare = 0.25 (Gamma_B + Gamma_B^P)``,
    ``V_fluct(q) = -Gamma_B(q) chi_B(q) Gamma_B(q)``,

    each ``(nvol, ND, ND)`` complex128 in the code slots of
    :data:`SLOT_CONVENTION`, which are the block layout of
    :class:`hwave.solver.eliashberg.bond_dynamic.BondPairKernel` with ``norb = nd``
    spin-orbital modes (no instantaneous vertex: the bare part lives on all
    channel blocks). ``Gamma_B^P`` is the exchange image (:func:`gamma_p`).

    ``chi_b`` is the DRESSED static susceptibility ``chi_B = [1 + chibar_B
    Gamma_B]^{-1} chibar_B`` (the output of :func:`so_bond_dress`), never the
    bare bubble ``chibar_B``. ``V_fluct`` is the direct particle-hole image
    of the screened vertex with weight one; the bare part already holds both
    exchange images, hence its 1/2 (``0.25 (Gamma + Gamma^P) = 1/2 Gamma``).

    The boundary is checked against ``plan`` (:meth:`SOBondPlan.require`:
    ``nvol``, ``ND`` and the geometry's ``B``) before anything is allocated;
    a ``chi_b`` that shares memory with ``gamma_b`` is refused. The helper
    allocates the two outputs and one per-q workspace of two ``ND x ND``
    matrices, and never writes to ``gamma_b`` or ``chi_b``. A non-finite
    entry in ``gamma_b`` or ``chi_b`` is refused (``ValueError`` naming the
    argument) before the outputs are allocated. ``Gamma_B`` must equal its
    exchange image: ``|Gamma^P - Gamma| > 1e-13 |Gamma|`` (Frobenius norms
    over all q), or a non-finite residual, is a ``ValueError``; the
    symmetrization is checked, not silently applied.

    S_z-packed layout: ``gamma_b`` and ``chi_b`` may both be
    :class:`PackedArrays` of leading shape ``(nvol,)`` on the sector map of
    ``geom`` (a plan of layout ``"sz_packed"``). Both parts are then
    :class:`PackedArrays` on that map, computed sector by sector,
    ``V_bare@s = 0.25 (Gamma@s + Gamma^P@s)`` and ``V_fluct@s(q) =
    -Gamma@s(q) chi@s(q) Gamma@s(q)``, with a per-q workspace of two
    ``n_s x n_s`` matrices; the exchange-symmetry check runs over all
    sectors with the same rule (the Frobenius norms summed over the
    sectors and q).

    Returns ``(V_bare, V_fluct)``.
    """
    name = "so_bond_pairing_vertex_parts"
    if not isinstance(plan, SOBondPlan):
        raise ValueError("{}: plan must be a SOBondPlan (plan_so_bond), got {}".format(
            name, type(plan).__name__))
    if isinstance(gamma_b, PackedArrays) or isinstance(chi_b, PackedArrays):
        return _parts_packed(gamma_b, chi_b, geom, plan=plan)
    if not isinstance(gamma_b, np.ndarray) or gamma_b.dtype != np.complex128 \
            or gamma_b.ndim != 3:
        raise ValueError("{}: gamma_b must be a complex128 (nvol, ND, ND) array".format(name))
    nvol, ND = int(gamma_b.shape[0]), int(gamma_b.shape[1])
    _check_convention(name, geom)
    plan.require(name, nvol=nvol, ND=ND, B=getattr(geom, "B", None))
    _nd_of(gamma_b.shape, geom, name, "gamma_b")
    if not isinstance(chi_b, np.ndarray) or chi_b.dtype != np.complex128 \
            or chi_b.shape != gamma_b.shape:
        raise ValueError("{}: chi_b must be a complex128 array of shape {}, got {} {}".format(
            name, gamma_b.shape, getattr(chi_b, "dtype", type(chi_b).__name__),
            tuple(getattr(chi_b, "shape", ()))))
    if np.shares_memory(chi_b, gamma_b):
        raise ValueError("{}: chi_b shares memory with gamma_b".format(name))
    for arg, arr in (("gamma_b", gamma_b), ("chi_b", chi_b)):
        if not np.isfinite(arr).all():
            raise ValueError("{}: {} has non-finite entries".format(name, arg))

    v_bare = np.empty((nvol, ND, ND), dtype=np.complex128)
    gamma_p(gamma_b, geom, out=v_bare)                       # Gamma^P, in place
    ws1 = np.empty((ND, ND), dtype=np.complex128)
    ws2 = np.empty((ND, ND), dtype=np.complex128)
    asym = 0.0
    norm = 0.0
    for q in range(nvol):
        np.subtract(v_bare[q], gamma_b[q], out=ws1)
        asym += float(np.vdot(ws1, ws1).real)
        norm += float(np.vdot(gamma_b[q], gamma_b[q]).real)
    asym, norm = np.sqrt(asym), np.sqrt(norm)
    # written so that a NaN residual (a non-finite Gamma_B) is refused too
    if not asym <= _EXCHANGE_RTOL * norm:
        raise ValueError("so_bond_pairing_vertex_parts: Gamma_B violates the particle-exchange "
                         "symmetry (|Gamma^P - Gamma| = {:.3e} > {:g} |Gamma|)".format(
                             asym, _EXCHANGE_RTOL))
    v_fluct = np.empty((nvol, ND, ND), dtype=np.complex128)
    for q in range(nvol):
        vb = v_bare[q]
        np.add(vb, gamma_b[q], out=vb)
        vb *= 0.25
        np.matmul(gamma_b[q], chi_b[q], out=ws2)
        vf = v_fluct[q]
        np.matmul(ws2, gamma_b[q], out=vf)
        vf *= -1.0
    return v_bare, v_fluct


def _exchange_residual(pairs):
    """``(|Gamma^P - Gamma|, |Gamma|)``, Frobenius norms over every
    ``(image, vertex)`` pair of ``(.., n, n)`` arrays in ``pairs``, formed
    one ``n x n`` matrix at a time."""
    asym = norm = 0.0
    for img, g in pairs:
        ws = np.empty(g.shape[-2:], dtype=np.complex128)
        for q in range(g.shape[0]):
            np.subtract(img[q], g[q], out=ws)
            asym += float(np.vdot(ws, ws).real)
            norm += float(np.vdot(g[q], g[q]).real)
    return np.sqrt(asym), np.sqrt(norm)


def _refuse_exchange(name, asym, norm):
    # written so that a NaN residual (a non-finite Gamma_B) is refused too
    if not asym <= _EXCHANGE_RTOL * norm:
        raise ValueError("{}: Gamma_B violates the particle-exchange symmetry (|Gamma^P - "
                         "Gamma| = {:.3e} > {:g} |Gamma|)".format(name, asym, _EXCHANGE_RTOL))


def _packed_nvol(name, gamma_b):
    """``nvol`` of a packed ``gamma_b``, whose leading shape must be ``(nvol,)``."""
    lead = gamma_b.lead_shape
    if len(lead) != 1:
        raise ValueError("{}: the packed gamma_b must have leading shape (nvol,), got {}"
                         .format(name, lead))
    return int(lead[0])


def _check_packed_map(name, gamma_b, geom):
    sm = gamma_b.sector_map
    if not _same_sector_map(sm, sz_sector_map(geom, sm.nd)):
        raise ValueError("{}: the sector map of gamma_b (B = {}, nd = {}) is not the map of the "
                         "geometry (B = {})".format(name, sm.B, sm.nd, geom.B))


def _blocks(a):
    """The sector blocks of a packed array; a dense array as one block."""
    return a.blocks if isinstance(a, PackedArrays) else (a,)


def _shares(a, b):
    """Whether any block of ``a`` shares memory with any block of ``b``."""
    return any(_may_share(x, y) for x in _blocks(a) for y in _blocks(b))


def _may_share(a, b):
    """Whether arrays ``a`` and ``b`` share memory: ``np.shares_memory`` on
    numpy; on CuPy ``xp.shares_memory`` when the module has it and answers,
    else the overlap of the address ranges the two arrays span (a
    conservative test). Arrays on different modules never share."""
    xp = _bk.array_module_of(a)
    if _bk.array_module_of(b) is not xp:
        return False
    if xp is np:
        return np.shares_memory(a, b)
    fn = getattr(xp, "shares_memory", None)
    if fn is not None:
        try:
            return bool(fn(a, b))
        except NotImplementedError:
            pass
    # fails closed: interleaved strided views of one buffer (d[:, ::2] and
    # d[:, 1::2]) overlap in their address ranges and are reported as
    # sharing, so a legal ``out`` may be refused but an aliasing one never
    # passes
    ra, rb = _address_range(a), _address_range(b)
    return ra is not None and rb is not None and ra[0] < rb[1] and rb[0] < ra[1]


def _address_range(a):
    """``[low, high)`` of the bytes a device array spans (``None`` when
    empty), from ``data.ptr``, the shape and the strides."""
    low = high = int(a.data.ptr)
    for n, st in zip(a.shape, a.strides):
        if n == 0:
            return None
        if st >= 0:
            high += (n - 1) * st
        else:
            low += (n - 1) * st
    return low, high + a.itemsize


def _parts_packed(gamma_b, chi_b, geom, *, plan):
    """The packed branch of :func:`so_bond_pairing_vertex_parts`."""
    name = "so_bond_pairing_vertex_parts"
    if not (isinstance(gamma_b, PackedArrays) and isinstance(chi_b, PackedArrays)):
        raise ValueError("{}: gamma_b and chi_b must both be PackedArrays or both dense arrays"
                         .format(name))
    _check_convention(name, geom)
    nvol = _packed_nvol(name, gamma_b)
    sm = gamma_b.sector_map
    plan.require(name, nvol=nvol, ND=sm.ND, B=getattr(geom, "B", None), layout="sz_packed")
    _check_packed_map(name, gamma_b, geom)
    if not _same_sector_map(chi_b.sector_map, sm):
        raise ValueError("{}: the sector map of chi_b is not the sector map of gamma_b"
                         .format(name))
    if chi_b.lead_shape != gamma_b.lead_shape:
        raise ValueError("{}: the packed chi_b has leading shape {}; gamma_b has {}".format(
            name, chi_b.lead_shape, gamma_b.lead_shape))
    if _shares(chi_b, gamma_b):
        raise ValueError("{}: chi_b shares memory with gamma_b".format(name))
    for arg, arr in (("gamma_b", gamma_b), ("chi_b", chi_b)):
        if not all(np.isfinite(b).all() for b in arr.blocks):
            raise ValueError("{}: {} has non-finite entries".format(name, arg))

    v_bare = PackedArrays.zeros(sm, (nvol,))
    gamma_p(gamma_b, geom, out=v_bare)                       # Gamma^P, in place
    _refuse_exchange(name, *_exchange_residual(zip(v_bare.blocks, gamma_b.blocks)))
    v_fluct = PackedArrays.zeros(sm, (nvol,))
    for vbs, vfs, g, c in zip(v_bare.blocks, v_fluct.blocks, gamma_b.blocks, chi_b.blocks):
        ws = np.empty(g.shape[-2:], dtype=np.complex128)
        for q in range(nvol):
            vb = vbs[q]
            np.add(vb, g[q], out=vb)
            vb *= 0.25
            np.matmul(g[q], c[q], out=ws)
            np.matmul(ws, g[q], out=vfs[q])
            vfs[q] *= -1.0
    return v_bare, v_fluct


def so_bond_pairing_vertex_batch(gamma_b, Y, geom, *, plan, out):
    """The pairing vertex of one dressed frequency batch, written into
    ``out``:

    ``V[l](q) = 1/2 Gamma_B^sym(q) - Gamma_B(q) Y[l](q) Gamma_B(q)``,
    ``1/2 Gamma_B^sym = 0.25 (Gamma_B + Gamma_B^P)``,

    the per-slice sum of the two parts of
    :func:`so_bond_pairing_vertex_parts` with ``chi_b = Y[l]``. ``Y`` is a
    DRESSED batch (the output of :func:`so_bond_dress`), never the bare
    bubble.

    Dense layout: ``gamma_b`` is ``(nvol, ND, ND)``, ``Y`` and ``out`` are
    ``(nb, nvol, ND, ND)`` complex128. S_z-packed layout (a plan of layout
    ``"sz_packed"``): all three are :class:`PackedArrays` on the sector map
    of ``geom``, ``gamma_b`` of leading shape ``(nvol,)``, ``Y`` and
    ``out`` of leading shape ``(nb, nvol)``; the vertex is formed sector by
    sector.

    The boundary is checked against ``plan`` (:meth:`SOBondPlan.require`:
    ``nvol``, ``ND``, the geometry's ``B``, the layout and the batch length
    ``nb <= plan.dress_capacity``; the plan needs ``vertex_batch=True``)
    before anything is written. ``out`` is caller owned (for example a
    store slot's batch view) and is overwritten completely; it must share
    no memory with ``gamma_b`` or ``Y``, which are never written. The
    exchange image ``Gamma^P`` is assembled in ``out[0]`` and the work is
    done per ``(l, q)`` in a workspace of two ``ND x ND`` (packed: ``n_s x
    n_s``) matrices. A non-finite entry of ``gamma_b`` or ``Y`` is refused
    (``ValueError`` naming the argument), and ``Gamma_B`` must equal its
    exchange image as in :func:`so_bond_pairing_vertex_parts`; that check
    runs on the assembled image, so on its refusal ``out[0]`` holds
    ``Gamma^P`` and the other slices of ``out`` are untouched.

    Returns ``out``.
    """
    name = "so_bond_pairing_vertex_batch"
    if not isinstance(plan, SOBondPlan):
        raise ValueError("{}: plan must be a SOBondPlan (plan_so_bond), got {}".format(
            name, type(plan).__name__))
    packed = [isinstance(a, PackedArrays) for a in (gamma_b, Y, out)]
    if any(packed) and not all(packed):
        raise ValueError("{}: gamma_b, Y and out must all be PackedArrays or all dense arrays"
                         .format(name))
    _check_convention(name, geom)
    B = getattr(geom, "B", None)
    if all(packed):
        nvol = _packed_nvol(name, gamma_b)
        sm = gamma_b.sector_map
        nb = Y.lead_shape[0] if len(Y.lead_shape) == 2 else None
        if nb is None or Y.lead_shape[1] != nvol:
            raise ValueError("{}: the packed Y has leading shape {}; gamma_b needs (nb, {})"
                             .format(name, Y.lead_shape, nvol))
        plan.require(name, nvol=nvol, ND=sm.ND, B=B, layout="sz_packed", batch=nb)
        _check_packed_map(name, gamma_b, geom)
        for arg, arr in (("Y", Y), ("out", out)):
            if not _same_sector_map(arr.sector_map, sm):
                raise ValueError("{}: the sector map of {} is not the sector map of gamma_b"
                                 .format(name, arg))
        if out.lead_shape != Y.lead_shape:
            raise ValueError("{}: the packed out has leading shape {}; Y has {}".format(
                name, out.lead_shape, Y.lead_shape))
    else:
        if not isinstance(gamma_b, np.ndarray) or gamma_b.dtype != np.complex128 \
                or gamma_b.ndim != 3:
            raise ValueError("{}: gamma_b must be a complex128 (nvol, ND, ND) array".format(
                name))
        if not (isinstance(Y, np.ndarray) and Y.dtype == np.complex128 and Y.ndim == 4
                and Y.shape[1:] == gamma_b.shape):
            raise ValueError("{}: Y must be a complex128 (nb, nvol, ND, ND) array matching "
                             "gamma_b {}, got {}".format(name, gamma_b.shape, _describe(Y)))
        nvol, ND, nb = int(gamma_b.shape[0]), int(gamma_b.shape[1]), int(Y.shape[0])
        plan.require(name, nvol=nvol, ND=ND, B=B, layout="dense", batch=nb)
        _nd_of(gamma_b.shape, geom, name, "gamma_b")
        if not (isinstance(out, np.ndarray) and out.dtype == np.complex128
                and out.shape == Y.shape):
            raise ValueError("{}: out must be a complex128 array of shape {}, got {}".format(
                name, Y.shape, _describe(out)))
    for arg, arr in (("Y", Y), ("gamma_b", gamma_b)):
        if _shares(out, arr):
            raise ValueError("{}: out shares memory with {}".format(name, arg))
    for arg, arr in (("gamma_b", gamma_b), ("Y", Y)):
        if not all(np.isfinite(b).all() for b in _blocks(arr)):
            raise ValueError("{}: {} has non-finite entries".format(name, arg))

    # Gamma^P into out[0] (a view of the caller's out), checked, then
    # 1/4 (Gamma + Gamma^P) there; the slices l >= 1 read it before slice 0
    # is completed in place
    if all(packed):
        bare = PackedArrays(sm, tuple(b[0] for b in out.blocks))
    else:
        bare = out[0]
    gamma_p(gamma_b, geom, out=bare)
    _refuse_exchange(name, *_exchange_residual(zip(_blocks(bare), _blocks(gamma_b))))
    for bs, g in zip(_blocks(bare), _blocks(gamma_b)):
        for q in range(nvol):
            np.add(bs[q], g[q], out=bs[q])
            bs[q] *= 0.25
    for os_, ys, g in zip(_blocks(out), _blocks(Y), _blocks(gamma_b)):
        ws1 = np.empty(g.shape[-2:], dtype=np.complex128)
        ws2 = np.empty(g.shape[-2:], dtype=np.complex128)
        for l in range(nb - 1, -1, -1):              # slice 0 holds the bare part: last
            for q in range(nvol):
                np.matmul(g[q], ys[l, q], out=ws1)
                np.matmul(ws1, g[q], out=ws2)
                np.subtract(os_[0, q], ws2, out=os_[l, q])
    return out


# ---------------------------------------------------------------------------
# The pairing kernel on the pair-S_z sectors
# ---------------------------------------------------------------------------

_KERNEL = "PackedBondPairKernel"
_ROLL_AXES = (0, 1, 2)


def _rolled(arr, shift):
    """``arr`` rolled by ``shift`` on the three spatial axes (the array
    itself for a zero shift)."""
    return arr if shift == (0, 0, 0) else np.roll(arr, shift, axis=_ROLL_AXES)


class PackedBondPairKernel:
    r"""The bond-resolved pairing kernel of an S_z-packed vertex, applied one
    pair-S_z sector at a time.

    The operator is that of :class:`hwave.solver.eliashberg.bond_dynamic.BondPairKernel`
    on the uniform grid (no instantaneous vertex):

    .. code-block:: text

        out_AD(k) = -(1/N) sum_{alpha, beta} e^{-ik.R_beta}
            sum_{k'} V_{alpha beta; ABCD}(k - k') e^{-ik'.R_alpha} F_BC(k'),
        F_BC(k) = sum_{EF} G2[B, E, C, F](k) phi_EF(k),

    with the same transforms (boson -> tau and ``ifftn`` for the vertex,
    fermion -> tau and ``ifftn`` for ``F``) and roll conventions. With S_z
    conserved, the pair sector ``p = S_z(B) + S_z(C)`` (pp order ``(+1, 0,
    -1)``) of the gap is mapped onto itself: ``V_{alpha beta; ABCD}`` is
    nonzero only for ``S_z(A) - S_z(B) = S_z(C) - S_z(D)``, i.e. ``S_z(A) +
    S_z(D) = S_z(B) + S_z(C)``, and ``G2`` must not couple two pair sectors
    (refused otherwise, exact zero test).

    Parameters
    ----------
    store : PackedBondBlockStore or PackedArrays
        The vertex: slot ``slot`` of the store, or packed arrays, of leading
        shape ``(nfreq, nvol)`` on ``sector_map`` (the uniform bosonic
        grid; ``nfreq = 1`` for the static kernel).
    G2 : ndarray
        The pair propagator ``(nd, nd, nd, nd, Nx, Ny, Nz, nfreq)``, indexed
        ``G2[B, E, C, F]`` as above (``1/beta`` included, as for
        ``BondPairKernel``).
    view : bond view
        ``n_channels`` (must be the sector map's ``B``) and ``delta_r``.
    sector_map : SectorMap
    plan : SOBondPlan
        Layout ``"sz_packed"``, the mesh's ``nvol`` and the map's ``ND``.
    spatial_shape, beta, nfreq, workers
        As for ``BondPairKernel`` (``beta`` is not applied: ``1/beta`` lives
        in ``G2``).
    xp, residency
        ``numpy`` and ``"host"`` only.
    host_cap : float, optional
        Refuse a kernel whose :meth:`memory_table` total (the build rows
        and the apply rows together) exceeds it; ``None`` (the default) is
        the only unlimited value -- NaN, an infinity or a negative cap is
        refused.

    The vertex is hoisted once: per pp sector ``p`` (``n_p`` gap pairs) the
    entries ``V^p[alpha, beta][i, j] = V_{alpha beta; A B C D}`` (output pair
    ``i = (A, D)``, input pair ``j = (B, C)``) are gathered from the packed
    ph-sector blocks through the map's pp gather tables and transformed to
    ``(r, tau)``, one ``(alpha, beta)`` pair at a time. Every packed entry
    lies in exactly one pp sector, so the hoisted blocks hold the packed
    vertex once (``hoisted_blocks`` of :meth:`memory_table`).

    The gap is flat in the order of ``gap_shape`` (``(nd, nd, Nx, Ny, Nz)``
    for ``nfreq = 1``, else ``(nd, nd, Nx, Ny, Nz, nfreq)``; the same flat
    order as ``BondPairKernel``'s gap). :meth:`sector_op` is the sector
    API.
    """

    def __init__(self, store, G2, view, sector_map, *, plan, spatial_shape, beta, nfreq=1,
                 slot="V", xp=np, residency="host", host_cap=None, workers=1):
        if xp is not np:
            raise ValueError("{}: the S_z-packed kernel runs on the host (xp must be numpy), "
                             "got {}".format(_KERNEL, _module_name(xp)))
        if residency != "host":
            raise ValueError("{}: residency must be 'host', got {!r}".format(_KERNEL, residency))
        if host_cap is not None:
            try:
                cap_ok = float(host_cap) >= 0.0 and np.isfinite(float(host_cap))
            except (TypeError, ValueError):
                cap_ok = False
            if not cap_ok:
                raise ValueError("{}: host_cap must be None (unlimited) or a finite number of "
                                 "bytes >= 0, got {!r}".format(_KERNEL, host_cap))
        if not isinstance(sector_map, SectorMap):
            raise ValueError("{}: sector_map must be a SectorMap, got {}".format(
                _KERNEL, type(sector_map).__name__))
        if not isinstance(plan, SOBondPlan):
            raise ValueError("{}: plan must be a SOBondPlan (plan_so_bond), got {}".format(
                _KERNEL, type(plan).__name__))
        if plan.layout != "sz_packed":
            raise ValueError("{}: the admission plan has layout = {!r}; the packed kernel needs "
                             "'sz_packed'".format(_KERNEL, plan.layout))
        shape = tuple(int(x) for x in spatial_shape)
        if len(shape) != 3 or min(shape) < 1:
            raise ValueError("{}: spatial_shape must be three positive integers, got {!r}"
                             .format(_KERNEL, spatial_shape))
        nvol = int(np.prod(shape))
        nfreq = _int_at_least(_KERNEL, "nfreq", nfreq, 1)
        if plan.nvol != nvol:
            raise ValueError("{}: the admission plan has nvol = {} but spatial_shape {} has {} "
                             "k points".format(_KERNEL, plan.nvol, shape, nvol))
        if plan.ND != sector_map.ND:
            raise ValueError("{}: the admission plan has ND = {} but the sector map has ND = {}"
                             .format(_KERNEL, plan.ND, sector_map.ND))
        B = int(view.n_channels)
        if B != sector_map.B:
            raise ValueError("{}: view.n_channels = {} but the sector map has B = {}".format(
                _KERNEL, B, sector_map.B))
        delta_r = [tuple(int(x) for x in r) for r in view.delta_r]
        if len(delta_r) != B:
            raise ValueError("{}: view.delta_r has {} entries but view.n_channels is {}".format(
                _KERNEL, len(delta_r), B))
        packed = self._vertex(store, slot, sector_map, nfreq, nvol)
        nd = sector_map.nd
        G2 = np.asarray(G2)
        want = (nd,) * 4 + shape + (nfreq,)
        if G2.shape != want:
            raise ValueError("{}: G2 must have shape {}, got {}".format(_KERNEL, want, G2.shape))

        gm = _consumer_map("kernel_gather", sector_map)
        pp_of = np.empty(nd * nd, dtype=np.int64)
        for p, pairs in zip(gm.pp_order, gm.pp_pairs):
            pp_of[pairs] = p
        pp_of = pp_of.reshape(nd, nd)
        off = pp_of[:, None, :, None] != pp_of[None, :, None, :]       # G2[i, l, j, m]
        worst = 0.0
        for i in range(nd):                     # one output mode at a time: small temporaries
            vals = G2[i][off[i]]
            if vals.size and np.any(vals != 0):
                v = float(np.max(np.abs(vals)))
                if not np.isfinite(v):
                    worst = v
                    break
                worst = max(worst, v)
        if worst != 0.0:
            raise ValueError(
                "PackedBondPairKernel: G2 couples pair S_z sectors (max |entry| = %.3e); the "
                "packed kernel needs a Green function built per spin sector" % worst)

        self.sector_map = sector_map
        self.shape = shape
        self.nvol, self.nfreq, self.B, self.nd = nvol, nfreq, B, nd
        self.beta, self.workers = float(beta), workers
        self.delta_r = delta_r
        self.gap_shape = (nd, nd) + shape + ((nfreq,) if nfreq > 1 else ())
        self.pp_sectors = tuple(int(p) for p in gm.pp_order)
        self._pairs = tuple(np.asarray(pairs) for pairs in gm.pp_pairs)
        self._table = estimate_packed_kernel_workspace_bytes(
            B, [len(pairs) for pairs in self._pairs], nvol, nfreq)
        if host_cap is not None:
            need = int(sum(self._table.values()))
            if need > float(host_cap):
                raise ValueError("{}: the kernel needs {} bytes ({}) but host_cap is {} bytes"
                                 .format(_KERNEL, need, ", ".join(
                                     "{} = {}".format(k, v) for k, v in self._table.items()),
                                     host_cap))

        # -- hoisting: per pp sector, the pair-pair blocks in (r, tau) --------
        self._G2, self._V = [], []
        for s, pairs in enumerate(self._pairs):
            o1, o2 = np.divmod(pairs, nd)                               # pair (o1, o2)
            g2 = G2[o1[:, None], o1[None, :], o2[:, None], o2[None, :]]
            self._G2.append(np.ascontiguousarray(np.moveaxis(g2, (0, 1), (-2, -1))))
            self._V.append(self._hoist(packed, gm.pp_gather[s], len(pairs)))
        self._ops = {}

    @staticmethod
    def _vertex(store, slot, sector_map, nfreq, nvol):
        if isinstance(store, PackedBondBlockStore):
            if not _same_sector_map(store.sector_map, sector_map):
                raise ValueError("{}: the store's sector map is not the kernel's".format(_KERNEL))
            packed = store.packed(slot)
        elif isinstance(store, PackedArrays):
            if not _same_sector_map(store.sector_map, sector_map):
                raise ValueError("{}: the vertex's sector map is not the kernel's".format(
                    _KERNEL))
            packed = store
        else:
            raise ValueError("{}: the vertex must be a PackedBondBlockStore or PackedArrays, "
                             "got {}".format(_KERNEL, type(store).__name__))
        if packed.lead_shape != (nfreq, nvol):
            raise ValueError("{}: the vertex must have leading shape (nfreq, nvol) = {}, got {}"
                             .format(_KERNEL, (nfreq, nvol), packed.lead_shape))
        return packed

    def _hoist(self, packed, gather, n_p):
        """``V^p`` ``(B, B, Nx, Ny, Nz, nfreq, n_p, n_p)`` in ``(r, tau)``."""
        nx, ny, nz = self.shape
        B, nfreq = self.B, self.nfreq
        sel = []
        for sigma in self.sector_map.sigmas:
            ii, jj = np.nonzero(gather.sector == sigma)
            if ii.size:
                sel.append((packed[int(sigma)], ii, jj))
        out = np.empty((B, B, nx, ny, nz, nfreq, n_p, n_p), dtype=np.complex128)
        raw = np.empty((nfreq, self.nvol, n_p, n_p), dtype=np.complex128)
        for a in range(B):
            for b in range(B):
                for blk, ii, jj in sel:
                    raw[:, :, ii, jj] = blk[:, :, gather.row_local[a, ii, jj],
                                            gather.col_local[b, ii, jj]]
                bt = _ms.boson_to_tau(raw, axis=0).reshape(nfreq, nx, ny, nz, n_p, n_p)
                br = _bk.spatial_ifftn(bt, axes=(1, 2, 3), workers=self.workers)
                del bt
                out[a, b] = np.moveaxis(br, 0, 3)
                del br
        return out

    # -- sectors -----------------------------------------------------------
    def _pos(self, p):
        if not _is_int(p) or int(p) not in self.pp_sectors:
            raise ValueError("{}: pp_sector must be +1, 0 or -1, got {!r}".format(_KERNEL, p))
        return self.pp_sectors.index(int(p))

    def pp_index(self, p):
        """The ascending flat indices into :attr:`gap_shape` of the
        components ``Delta_BC`` with ``S_z(B) + S_z(C) = p`` (pair-major,
        then the momentum and frequency grid)."""
        pairs = self._pairs[self._pos(p)]
        grid = self.nvol * self.nfreq
        return (pairs[:, None] * grid + np.arange(grid)[None, :]).ravel()

    def sector_shape(self, p):
        """``(n_p, Nx, Ny, Nz)`` (static) or ``(n_p, Nx, Ny, Nz, nfreq)``."""
        n_p = len(self._pairs[self._pos(p)])
        return (n_p,) + self.shape + ((self.nfreq,) if self.nfreq > 1 else ())

    def sector_op(self, p):
        """The :class:`hwave.solver.eliashberg.so_solve.SectorOp` of pp sector ``p``: the kernel on
        the sector vector (``g[pp_index(p)]``) with ``matvec`` and
        ``rmatvec``, and the fermion-antisymmetric basis of the sector
        (``_SOAntisymmetricBasis.from_subset`` on :attr:`gap_shape`, with
        ``(A, B, k) -> (B, A, -k)`` for ``nfreq = 1`` and ``(A, B, k, n) ->
        (B, A, -k, nfreq - 1 - n)`` otherwise). Built on the first call and
        cached: later calls return the same object."""
        s = self._pos(p)
        op = self._ops.get(s)
        if op is not None:
            return op
        from hwave.solver.eliashberg.so_solve import SectorOp
        from hwave.solver.eliashberg.eigen import (
            _SOAntisymmetricBasis, _reverse_k_and_orbital)
        if self.nfreq == 1:
            reverse = _reverse_k_and_orbital
        else:
            from hwave.solver.eliashberg import dynamic as eliashberg_dynamic
            reverse = eliashberg_dynamic._reverse_kw_and_orbital
        basis = _SOAntisymmetricBasis.from_subset(self.gap_shape, self.pp_index(p),
                                                   reverse=reverse)
        from scipy.sparse.linalg import LinearOperator
        n = basis.n
        operator = LinearOperator((n, n), matvec=lambda x: self._apply(s, x),
                                  rmatvec=lambda y: self._apply(s, y, adjoint=True),
                                  dtype=complex)
        op = SectorOp(self.pp_sectors[s], operator, basis, True)
        self._ops[s] = op
        return op

    def drop_sector_ops(self):
        """Forget the cached sector operators of :meth:`sector_op`. Each one
        refers back to this kernel (its matvec calls the kernel), so the cache
        is a reference cycle that keeps the kernel's arrays alive until the
        next garbage collection; after this call dropping the last reference
        to the kernel frees them at once. A later :meth:`sector_op` builds the
        operator again."""
        self._ops.clear()

    def _apply(self, s, x, adjoint=False):
        """The kernel (or its adjoint) of sector position ``s`` on a sector
        vector ``(n_p * nvol * nfreq,)``.

        The adjoint reverses every step: the conjugate-transposed pair
        blocks, the opposite rolls, and the transforms' adjoints (``ifftn``
        and ``fftn``, fermion -> tau and tau -> fermion trade places; their
        scale factors cancel in the product)."""
        n_p = len(self._pairs[s])
        grid = self.shape + (self.nfreq,)
        x = np.asarray(x)
        if x.size != n_p * self.nvol * self.nfreq:
            raise ValueError("{}: the sector vector of pp sector {} must have {} entries, got {}"
                             .format(_KERNEL, self.pp_sectors[s], n_p * self.nvol * self.nfreq,
                                     x.size))
        xg = np.moveaxis(x.reshape((n_p,) + grid), 0, -1)      # (Nx, Ny, Nz, nfreq, n_p)
        G2, V = self._G2[s], self._V[s]
        if adjoint:
            F = xg
        else:
            F = np.einsum("...ij,...j->...i", G2, xg)
        F_rt = _bk.spatial_ifftn(_ms.fermion_to_tau(F, axis=3), axes=_ROLL_AXES,
                                 workers=self.workers)
        del F
        # the adjoint accumulates the complex conjugate of each leg,
        # conj(-V^H f) = -V^T conj(f), and conjugates the sums once
        acc = [None] * self.B
        for u in range(self.B):                 # the input leg: alpha, or beta (adjoint)
            R = self.delta_r[u]
            if adjoint:
                F_u = np.conj(_rolled(F_rt, tuple(-r for r in R)))
            else:
                F_u = _rolled(F_rt, R)
            for w in range(self.B):
                if adjoint:
                    P = np.einsum("...ji,...j->...i", V[w, u], F_u)
                else:
                    P = np.einsum("...ij,...j->...i", V[u, w], F_u)
                if acc[w] is None:
                    acc[w] = np.negative(P, out=P)
                else:
                    acc[w] -= P
                del P
            del F_u
        del F_rt
        out_rt = None
        for w in range(self.B):                 # the output leg
            R = self.delta_r[w]
            if adjoint:
                np.conj(acc[w], out=acc[w])
            t = _rolled(acc[w], tuple(-r for r in R) if adjoint else R)
            acc[w] = None
            if out_rt is None:
                out_rt = t
            else:
                out_rt += t
            del t
        out = _ms.tau_to_fermion(_bk.spatial_fftn(out_rt, axes=_ROLL_AXES,
                                                  workers=self.workers), axis=3)
        del out_rt
        if adjoint:
            out = np.conj(np.einsum("...ji,...j->...i", G2, np.conj(out)))
        return np.moveaxis(out, -1, 0).ravel()

    # -- the full gap -----------------------------------------------------
    def _full(self, phi, adjoint, where):
        n = int(np.prod(self.gap_shape))
        phi = np.asarray(phi).ravel()
        if phi.size != n:
            raise ValueError("{}.{}: the gap must have {} entries, got {}".format(
                _KERNEL, where, n, phi.size))
        grid = self.nvol * self.nfreq
        src = phi.reshape(self.nd * self.nd, grid)
        out = np.zeros((self.nd * self.nd, grid), dtype=np.complex128)
        for s, pairs in enumerate(self._pairs):
            out[pairs] = self._apply(s, src[pairs].ravel(), adjoint).reshape(len(pairs), grid)
        return out.ravel()

    def matvec(self, phi_full):
        """The kernel on a flat full gap (the flat order of ``gap_shape``,
        as ``BondPairKernel.matvec``)."""
        return self._full(phi_full, False, "matvec")

    def rmatvec(self, y_full):
        """The adjoint kernel on a flat full gap."""
        return self._full(y_full, True, "rmatvec")

    @property
    def hoisted_nbytes(self):
        """Bytes of the hoisted vertex blocks of all pp sectors."""
        return int(sum(v.nbytes for v in self._V))

    def memory_table(self):
        """The workspace rows of the kernel
        (:func:`estimate_packed_kernel_workspace_bytes`)."""
        return dict(self._table)
