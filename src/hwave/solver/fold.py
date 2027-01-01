"""Sublattice folding of geometry and R-space interaction/transfer tables.

Single definition shared by UHFk and RPA/FLEX: the two solvers previously
carried near-verbatim copies of these folds, and bug fixes (physical-orbital
stride, wrap-around canonicalization/accumulation) had to be mirrored
between them by hand.

``fold_layout`` / ``unfold_layout`` are the matching layout change of a
dense R-space array (a Green function or a Hamiltonian), in either slot
convention; ``UHFk._reshape_green`` / ``UHFk._deflate_green`` call them.
"""
import itertools
import json
import logging

import numpy as np

from . import spin_orbital

logger = logging.getLogger("qlms").getChild("fold")


def reshape_geometry(geom, subshape):
    """Fold a geometry definition onto the sublattice (supercell) basis.

    Parameters
    ----------
    geom : dict
        Original geometry with 'norb', 'rvec' and 'center'.
    subshape : tuple of int
        Supercell shape (Bx, By, Bz).

    Returns
    -------
    dict
        The folded geometry (norb multiplied by the supercell volume,
        rvec scaled, orbital centers replicated per supercell cell).
    """
    Bx, By, Bz = subshape
    bvol = Bx * By * Bz

    norb = geom['norb']

    geom_new = {}
    geom_new['norb'] = geom['norb'] * bvol
    geom_new['rvec'] = np.matmul(np.diag([Bx, By, Bz]), geom['rvec'])

    sc = np.array([1.0/Bx, 1.0/By, 1.0/Bz])
    cw = [ sc * geom['center'][k] for k in range(norb) ]

    centerv = np.zeros((norb * bvol, 3), dtype=np.float64)
    k = 0
    for bz, by, bx in itertools.product(range(Bz), range(By), range(Bx)):
        for i in range(norb):
            centerv[k] = cw[i] + np.array([bx, by, bz]) * sc
            k += 1
    geom_new['center'] = centerv

    return geom_new


def reshape_interaction(ham, subshape, shape, norb_so_orig, norb_phys_orig,
                        enable_spin_orbital, *, drop_spin_block=False):
    """Fold an R-space table onto the sublattice (supercell) basis.

    Parameters
    ----------
    ham : dict
        {((rx,ry,rz), (alpha,beta)): value} in the original cell basis.
    subshape : tuple of int
        Supercell shape (Bx, By, Bz).
    shape : tuple of int
        Folded lattice shape in units of the supercell (Nx, Ny, Nz).
    norb_so_orig : int
        Geometry norb of the original cell (the spin-orbital count in
        enable_spin_orbital mode).
    norb_phys_orig : int
        Physical orbital count of the original cell (equals norb_so_orig
        when spin-orbital mode is off).
    drop_spin_block : bool, keyword-only
        True for ONE-BODY tables (Transfer, Extern) read in normal mode from
        a spin-orbital-format file: entries with an orbital index >=
        norb_phys_orig are the spin block, which the solvers ignore with a
        warning, so the fold drops them (once, with the same warning).
        False (default) for two-body tables, whose indices are physical in
        every mode: such an entry there is invalid input and raises
        ValueError instead of being dropped.
    enable_spin_orbital : bool
        True when THIS table uses spin-orbital indices (the Transfer in SO
        mode).  Two-body interaction tables always use physical orbital
        indices and pass False.

    Returns
    -------
    dict
        The folded table, with R canonicalized to [0, n) and wrap-around
        collisions accumulated.
    """
    Bx, By, Bz = subshape
    nx, ny, nz = shape

    def _reshape_orbit_(a, x):
        # Two-body interaction files use PHYSICAL orbital indices even in
        # spin-orbital mode, and the interaction tables are laid out as
        # a + norb_phys_orig * cellidx -- so fold with the physical stride.
        return a + norb_phys_orig * (x[0] + Bx * (x[1] + By * (x[2])))

    def _reshape_orbit_spin(a, x):
        a_, s_ = a % norb_so_orig, a // norb_so_orig
        return a_ + norb_so_orig * (x[0] + Bx * (x[1] + By * (x[2] + Bz * s_)))

    if enable_spin_orbital:
        _reshape_orbit = _reshape_orbit_spin
    else:
        _reshape_orbit = _reshape_orbit_

    def _round(x, n):
        # canonicalize the folded supercell index to [0, n): the consumers
        # scatter with tab_r[ir] += v, where a negative index wraps onto
        # the same slot as its positive counterpart
        return x % n

    ham_new = {}
    has_spin_dep = False
    for (irvec, orbvec), v in ham.items():
        rx, ry, rz = irvec
        alpha, beta = orbvec

        if not enable_spin_orbital and (alpha >= norb_phys_orig
                                        or beta >= norb_phys_orig):
            if not drop_spin_block:
                # two-body tables are physical-indexed in every mode, so
                # this is invalid input, not an ignorable spin term; fail
                # closed rather than fold it (the unfolded consumers
                # raise on it too)
                raise ValueError(
                    "interaction table has orbital index {} >= norb ({}) "
                    "at irvec={}: two-body interaction tables use physical "
                    "orbital indices in every mode, so this entry is "
                    "invalid input (it is not a spin-dependent term that "
                    "could be ignored).".format(
                        tuple(orbvec), norb_phys_orig, tuple(irvec)))
            # Spin-block entries of a spin-orbital-format one-body table
            # read with enable_spin_orbital=False: the solvers drop such
            # terms from H(k), and folding them with the physical stride
            # would relabel them onto genuine sublattice orbitals.
            has_spin_dep = True
            continue

        for bz, by, bx in itertools.product(range(Bz), range(By), range(Bx)):

            # original cell index of both ends
            #   x0 -> x1=x0+r
            x0, y0, z0 = bx, by, bz
            x1, y1, z1 = x0 + rx, y0 + ry, z0 + rz

            # decompose into supercell-index and cell-index within supercell
            #   x0 = 0 + x0
            #   x1 = X + xr
            xx1, xr1 = x1 // Bx, x1 % Bx
            yy1, yr1 = y1 // By, y1 % By
            zz1, zr1 = z1 // Bz, z1 % Bz

            # find orbital index within supercell
            aa = _reshape_orbit(alpha, (x0, y0, z0))
            bb = _reshape_orbit(beta, (xr1, yr1, zr1))

            # Wrap-around can map distinct original R-vectors onto the same
            # folded (ir, ov) key (e.g. when the hopping range reaches the
            # folded supercell size); accumulate so such contributions are
            # summed rather than overwritten.
            ir = (_round(xx1, nx), _round(yy1, ny), _round(zz1, nz))
            ov = (aa, bb)

            ham_new[(ir, ov)] = ham_new.get((ir, ov), 0.0) + v

    if has_spin_dep:
        # the dropped entries no longer reach the solvers' own spin-block
        # warning, so report the ignore here instead
        logger.warning(
            "table has orbital indices >= norb (spin-dependent terms) "
            "but enable_spin_orbital is False. "
            "These terms are ignored. Set enable_spin_orbital = true to use them."
        )

    return ham_new


def symmetric_vectors(table, shape, self_bonds=False):
    """Replace the vectors ``[0, n)`` of a folded table by those nearest zero.

    :func:`reshape_interaction` leaves the partner of an entry at
    ``(-R) % n``; here it is at the literal ``-R``, as the input files of the
    two-body terms require. A component ``n/2`` is its own partner modulo
    ``n``, so its value is shared equally between ``n/2`` and ``-n/2``;
    folding the result again gives ``table``. With ``self_bonds`` an entry
    ``R = 0`` of an orbital with itself, a bond that closes on itself around
    the cell, is shared between ``n`` and ``-n`` along the first axis: at
    ``R = 0`` the reader refuses it for ``CoulombInter``.
    """
    out = {}
    for (irvec, orbvec), v in table.items():
        if self_bonds and not any(irvec) and orbvec[0] == orbvec[1]:
            for r in (shape[0], -shape[0]):
                out[((r, 0, 0), orbvec)] = v / 2
            continue
        images = [(r, -r) if r > 0 and 2 * r == n else (r - n if 2 * r > n else r,)
                  for r, n in zip(irvec, shape)]
        images = list(itertools.product(*images))
        for ir in images:
            out[(ir, orbvec)] = v / len(images)
    return out


def _layout_dims(cellshape, subshape):
    """Validate the cell/sub shapes; return (cellshape, subshape, shape)."""
    cellshape = tuple(int(n) for n in cellshape)
    subshape = tuple(int(n) for n in subshape)
    if len(cellshape) != 3 or len(subshape) != 3:
        raise ValueError(
            "cellshape and subshape must have three entries, got {} and {}"
            .format(cellshape, subshape))
    if any(b < 1 for b in subshape) or any(
            L % b != 0 for L, b in zip(cellshape, subshape)):
        raise ValueError(
            "subshape {} must divide cellshape {} on every axis".format(
                subshape, cellshape))
    shape = tuple(L // b for L, b in zip(cellshape, subshape))
    return cellshape, subshape, shape


def _within_cell_offsets(subshape, norb_orig):
    """Per folded orbital ``aa = a + norb_orig*ir``: ``a`` and the in-cell
    coordinates of ``ir = ix + Bx*(iy + By*iz)`` (x fastest)."""
    Bx, By, Bz = subshape
    orb = np.arange(norb_orig * Bx * By * Bz)
    a = orb % norb_orig
    ir = orb // norb_orig
    return a, ir % Bx, (ir // Bx) % By, (ir // (Bx * By)) % Bz


def fold_layout(green, *, cellshape, subshape, norb_orig, ns,
                hamiltonian=False):
    """Fold an R-space array from the original lattice onto the sublattice.

    ``(Lvol, ns, norb_orig, ns, norb_orig)`` -> ``(Nvol, ns, norb, ns, norb)``
    with ``norb = norb_orig * Bvol``. Site indices are C order (z fastest):
    ``r = rz + Nz*(ry + Ny*rx)``, on the original lattice ``(Lx, Ly, Lz)``
    and on the supercell lattice ``(Nx, Ny, Nz) = cellshape // subshape``
    alike. A folded orbital is ``aa = a + norb_orig*ir`` with the in-cell
    index ``ir = ix + Bx*(iy + By*iz)`` (x fastest).

    ``green_sub[R, s, aa, t, bb] = green[r, s, a, t, b]`` with
    ``r = R*B + dr`` (per axis, modulo the cell shape) and

    * ``hamiltonian=False`` (Green convention): ``dr = ri - rj``, the inverse
      of :func:`unfold_layout` with the offset on the first slot; this is
      ``UHFk._reshape_green``;
    * ``hamiltonian=True`` (Hamiltonian / transfer convention):
      ``dr = rj - ri``, the inverse of ``unfold_layout(hamiltonian=True)``
      and the same layout ``reshape_interaction`` gives a transfer table.

    The two conventions differ because a folded Green function is the
    orbital transpose of the Hamiltonian-convention object (see
    ``UHFk._deflate_green``). The result is a new C-contiguous complex128
    array; the copy is exact.

    Raises
    ------
    ValueError
        If ``green`` does not have the shape above (e.g. an already folded
        array), or ``subshape`` does not divide ``cellshape``.
    """
    cellshape, subshape, shape = _layout_dims(cellshape, subshape)
    Lx, Ly, Lz = cellshape
    Bx, By, Bz = subshape
    Nx, Ny, Nz = shape
    norb_orig, ns = int(norb_orig), int(ns)
    Lvol, Nvol = Lx * Ly * Lz, Nx * Ny * Nz

    green = np.asarray(green)
    expected = (Lvol, ns, norb_orig, ns, norb_orig)
    if green.shape != expected:
        raise ValueError(
            "fold_layout expects the original-lattice shape (Lvol, ns, "
            "norb_orig, ns, norb_orig) = {} for cellshape {}, ns = {}, "
            "norb_orig = {}; got {}".format(expected, cellshape, ns,
                                            norb_orig, green.shape))

    isite = np.arange(Nvol)
    ix0 = ((isite // (Nz * Ny)) % Nx) * Bx
    iy0 = ((isite // Nz) % Ny) * By
    iz0 = (isite % Nz) * Bz

    a, rx, ry, rz = _within_cell_offsets(subshape, norb_orig)
    if hamiltonian:
        dx = rx[np.newaxis, :] - rx[:, np.newaxis]
        dy = ry[np.newaxis, :] - ry[:, np.newaxis]
        dz = rz[np.newaxis, :] - rz[:, np.newaxis]
    else:
        dx = rx[:, np.newaxis] - rx[np.newaxis, :]
        dy = ry[:, np.newaxis] - ry[np.newaxis, :]
        dz = rz[:, np.newaxis] - rz[np.newaxis, :]

    jx = (ix0[:, None, None] + dx[None, :, :]) % Lx
    jy = (iy0[:, None, None] + dy[None, :, :]) % Ly
    jz = (iz0[:, None, None] + dz[None, :, :]) % Lz
    jsite = jz + Lz * (jy + Ly * jx)                      # (Nvol, norb, norb)

    spin = np.arange(ns)
    # out[R, s, aa, t, bb] = green[jsite[R, aa, bb], s, a[aa], t, a[bb]]
    out = green[jsite[:, None, :, None, :],
                spin[None, :, None, None, None],
                a[None, None, :, None, None],
                spin[None, None, None, :, None],
                a[None, None, None, None, :]]
    return np.ascontiguousarray(out, dtype=np.complex128)


#: Members that describe the lattice of a UHFk file.
UHFK_LATTICE_MARKERS = ("uhfk_cellshape", "uhfk_subshape", "uhfk_spin_orbital")


def read_uhfk_lattice(data, *, cellshape, label):
    """Read and validate :data:`UHFK_LATTICE_MARKERS` of a UHFk file.

    Returns the SubShape as a tuple of int and the spin-orbital flag. Raises
    ValueError for a missing or malformed member, a CellShape other than
    ``cellshape``, or a SubShape that does not divide it.
    """
    if any(k not in data for k in UHFK_LATTICE_MARKERS):
        raise ValueError("{}: incomplete UHFk lattice metadata".format(label))
    cell, sub, so = (np.asarray(data[k]) for k in UHFK_LATTICE_MARKERS)
    if cell.dtype.kind not in "iu" or not np.array_equal(cell, cellshape):
        raise ValueError("{}: UHFk CellShape {} does not match {}".format(
            label, cell, [int(n) for n in cellshape]))
    if (sub.shape != (3,) or sub.dtype.kind not in "iu"
            or any(b < 1 or n % int(b) for n, b in zip(cellshape, sub))):
        raise ValueError("{}: invalid UHFk SubShape {}".format(label, sub))
    if so.shape != () or so.dtype.kind != "b":
        raise ValueError("{}: invalid UHFk spin-orbital flag {!r}".format(label, so))
    return tuple(int(b) for b in sub), bool(so)


#: The members of a ``hwave.initial`` file with the same three settings, in
#: the order of :data:`UHFK_LATTICE_MARKERS`; each holds its value as JSON.
_SEED_LATTICE_MEMBERS = ("cellshape", "subshape", "spin_orbital")

#: The ``initial_state_schema`` read here, that of ``hwave.initial.writer``.
_SEED_SCHEMA = 1


def _seed_lattice(data, label):
    """The lattice settings of a ``hwave.initial`` file under the names of
    :data:`UHFK_LATTICE_MARKERS`."""
    def decode(key):
        if key not in data:
            raise ValueError("{}: provenance member {!r} is missing".format(label, key))
        value = np.asarray(data[key])
        if value.shape != () or value.dtype.kind != "U":
            raise ValueError("{}: provenance member {!r} must be a 0-d unicode string".format(
                label, key))
        try:
            return json.loads(str(value[()]))
        except ValueError as exc:
            raise ValueError("{}: provenance member {!r} is not JSON: {}".format(
                label, key, exc)) from None

    schema = decode("initial_state_schema")
    if schema != _SEED_SCHEMA:
        raise ValueError("{}: initial_state_schema {!r} is not {}".format(
            label, schema, _SEED_SCHEMA))
    return {marker: decode(key)
            for marker, key in zip(UHFK_LATTICE_MARKERS, _SEED_LATTICE_MEMBERS)}


def recorded_lattice(data, *, cellshape, label):
    """The SubShape and spin-orbital flag recorded in a file, or None.

    The record is that of :data:`UHFK_LATTICE_MARKERS` or the provenance of
    a ``hwave.initial`` file (issue #522). It is validated by
    :func:`read_uhfk_lattice`; a partial record, or two that differ, is an
    error.
    """
    records = []
    if any(key in data for key in UHFK_LATTICE_MARKERS):
        records.append(read_uhfk_lattice(data, cellshape=cellshape, label=label))
    if "initial_state_schema" in data:
        records.append(read_uhfk_lattice(_seed_lattice(data, label), cellshape=cellshape,
                                         label=label))
    if not records:
        return None
    if records[0] != records[-1]:
        raise ValueError("{}: the UHFk lattice metadata and the provenance differ".format(label))
    return records[0]


def check_uhfk_restart_lattice(data, *, cellshape, subshape, enable_spin_orbital,
                               label):
    """Check a UHFk restart against its recorded layout, if present.

    Return False for an archive without a record (:func:`recorded_lattice`).
    Even equal-volume sublattices can index different sites, and falling back
    to the primitive view can lose order. A UHFk file written without a
    sublattice loses nothing when it is folded, so it fits any SubShape.
    """
    record = recorded_lattice(data, cellshape=cellshape, label=label)
    if record is None:
        return False
    sub, so = record
    full = "green_sublattice" in data
    if sub != (1, 1, 1) and not full:
        raise ValueError("{}: green_sublattice is missing for the recorded SubShape {}".format(
            label, list(sub)))
    primitive = sub == (1, 1, 1) and not full and "initial_state_schema" not in data
    if sub != tuple(subshape) and not primitive:
        raise ValueError("{}: UHFk SubShape {} does not match {}".format(
            label, list(sub), [int(n) for n in subshape]))
    if so != enable_spin_orbital:
        raise ValueError("{}: UHFk enable_spin_orbital {} does not match {}".format(
            label, so, enable_spin_orbital))
    return True


#: Largest refolding difference accepted by :func:`check_primitive_view`,
#: relative to the scale of the full matrix. The sites of a converged
#: symmetric state still differ by about the SCF tolerance, far below this.
PRIMITIVE_VIEW_RTOL = 1e-3
PRIMITIVE_VIEW_ATOL = 1e-12


def primitive_view_error(primitive, full, *, cellshape, subshape, norb_orig,
                         ns, hamiltonian):
    """Largest difference between ``full`` and the refolded ``primitive``,
    and the limit below which :func:`check_primitive_view` accepts it.

    The limit is ``PRIMITIVE_VIEW_RTOL`` times a scale: 1 for a Green
    function, and for a Hamiltonian the largest element after removing the
    mean on-site energy, so that a common band shift cannot hide a staggered
    field. ``PRIMITIVE_VIEW_ATOL`` is only for a band of zero width, where
    the scale itself is round-off.
    """
    nvol = int(np.prod(cellshape)) // int(np.prod(subshape))
    refolded = fold_layout(
        primitive.reshape(-1, ns, norb_orig, ns, norb_orig),
        cellshape=cellshape, subshape=subshape, norb_orig=norb_orig, ns=ns,
        hamiltonian=hamiltonian)
    full = full.reshape(nvol, ns * refolded.shape[2], -1)
    error = np.max(np.abs(refolded.reshape(full.shape) - full))
    scale = 1.0
    if hamiltonian:
        nd = full.shape[-1]
        rest = np.array(full)
        rest[0] -= np.trace(full[0]) / nd * np.eye(nd)
        scale = np.max(np.abs(rest))
    return error, max(PRIMITIVE_VIEW_RTOL * scale, PRIMITIVE_VIEW_ATOL)


def find_source_subshapes(primitive, full, *, cellshape, nd, ns, layouts):
    """The sublattices whose array ``full`` gives ``primitive`` exactly.

    ``nd`` is the matrix dimension on the original lattice, spin included,
    ``ns`` the number of spin blocks, and ``layouts`` the ``hamiltonian``
    flags of :func:`unfold_layout` to try. Returns the matching
    ``(subshape, hamiltonian)`` pairs. The list is empty also when the array
    sizes fit no sublattice.
    """
    cellshape = tuple(int(n) for n in cellshape)
    cellvol = int(np.prod(cellshape))
    nvol = full.shape[0] if full.ndim else 0
    if nvol < 1 or cellvol % nvol or primitive.size != cellvol * nd ** 2:
        return []
    subvol = cellvol // nvol
    if full.size != nvol * (nd * subvol) ** 2:
        return []
    norb = nd // ns
    source = full.reshape(nvol, ns, norb * subvol, ns, norb * subvol)
    divisors = [[b for b in range(1, n + 1) if n % b == 0] for n in cellshape]
    return [(sub, h) for sub in itertools.product(*divisors)
            if int(np.prod(sub)) == subvol
            for h in layouts
            if np.array_equal(primitive.ravel(), unfold_layout(
                source, cellshape=cellshape, subshape=sub, norb_orig=norb, ns=ns,
                hamiltonian=h).ravel())]


AMBIGUOUS_ADVICE = ("The SubShape of the UHFk run is not known. To keep the asymmetry, regenerate "
                    "the file with the current UHFk, which records its SubShape.")
LEGACY_ADVICE = "Write the file again with the current UHFk, which records the lattice settings."


def legacy_source_subshapes(primitive, full, *, cellshape, nd, so, layouts, member,
                            label):
    """The SubShapes that can have written a UHFk file without lattice
    metadata.

    UHFk derives the primitive array from the full one, which identifies the
    SubShape. If more than one fits, the file is refused, unless the state is
    symmetric for all of them: then they all describe the same matrix. ``so``
    is the spin-orbital mode of the reader; a file of the other mode is
    refused when the arrays show it.
    """
    ns = 1 if so else 2
    found = find_source_subshapes(primitive, full, cellshape=cellshape, nd=nd, ns=ns,
                                  layouts=layouts)
    # Arrays without spin axes may come from the other spin mode. A file
    # that fits both is accepted only if the two index orders agree.
    if 5 not in (full.ndim, primitive.ndim) and find_source_subshapes(
            primitive, full, cellshape=cellshape, nd=nd, ns=3 - ns, layouts=layouts):
        if not (found and np.array_equal(
                full, spin_orbital.interleaved_to_spinblock(full, full.shape[-1] // 2))):
            reason = ("also fits a UHFk run with enable_spin_orbital = {}. The two index orders "
                      "differ, so the spin-orbital mode is ambiguous." if found else
                      "fits only a UHFk run with enable_spin_orbital = {}. Use the spin-orbital "
                      "mode of the UHFk run.").format(not so)
            raise ValueError("{}: no UHFk lattice metadata. {} is read with "
                             "enable_spin_orbital = {}, but {} {}".format(
                                 label, member, bool(so), reason, LEGACY_ADVICE))
    if not found:
        raise ValueError("{}: no UHFk lattice metadata, and {} (shape {}) does not fit the "
                         "primitive array (shape {}) with CellShape {} for any SubShape. {}"
                         .format(label, member, full.shape, primitive.shape,
                                 [int(n) for n in cellshape], LEGACY_ADVICE))
    subshapes = sorted({b for b, _ in found})
    if len(subshapes) > 1:
        for b, hamiltonian in found:
            error, limit = primitive_view_error(
                primitive, full, cellshape=cellshape, subshape=b, norb_orig=nd // ns,
                ns=ns, hamiltonian=hamiltonian)
            if error > limit:
                raise ValueError("{}: no UHFk lattice metadata, and {} fits more than one "
                                 "SubShape: {}. {}".format(
                                     label, member, [list(c) for c in subshapes],
                                     LEGACY_ADVICE))
    return subshapes


def check_primitive_view(primitive, full, *, cellshape, subshape, norb_orig,
                         ns, hamiltonian, label, log=logger, remedy=None):
    """Check that the original-lattice view of a sublattice array keeps the
    full matrix, by folding it back onto the source sublattice.

    The arrays are ``(vol, ns*norb, ns*norb)`` in the layouts of
    :func:`fold_layout`. A difference above the limit of
    :func:`primitive_view_error` (an ordered state) or a non-finite one is
    refused, a smaller one is a warning, and round-off is only logged.
    ``remedy`` ends the messages (default: run with the SubShape of the UHFk
    run).
    """
    if remedy is None:
        remedy = "To keep it, set [mode.param] SubShape = {}, as in the UHFk run.".format(
            [int(b) for b in subshape])
    if not (np.all(np.isfinite(full)) and np.all(np.isfinite(primitive))):
        raise ValueError("{}: the array has non-finite elements".format(label))
    error, limit = primitive_view_error(
        primitive, full, cellshape=cellshape, subshape=subshape,
        norb_orig=norb_orig, ns=ns, hamiltonian=hamiltonian)
    if error > limit:
        raise ValueError(
            "{}: the original-lattice array loses the order of the sublattice "
            "array (max difference {:.3g}, limit {:.3g}). {}"
            .format(label, error, limit, remedy))
    if error <= 8 * np.finfo(float).eps * np.max(np.abs(full)):
        if error:
            log.info("%s: refolding differs by up to %g (round-off).", label, error)
        return
    log.warning(
        "%s: refolding the original-lattice array differs from the sublattice "
        "array by up to %g. This small asymmetry is dropped. %s",
        label, error, remedy)


def unfold_layout(green_sub, *, cellshape, subshape, norb_orig, ns,
                  hamiltonian=False):
    """Unfold a sublattice-basis R-space array back to the original lattice.

    ``(Nvol, ns, norb, ns, norb)`` -> ``(Lvol, ns, norb_orig, ns,
    norb_orig)``, the layouts of :func:`fold_layout`. The original site
    ``r`` decomposes per axis into the supercell site ``R`` and the in-cell
    offset ``ir``, and ``green[r, s, a, t, b] = green_sub[R, s, aa, t, bb]``
    with

    * ``hamiltonian=False`` (Green convention): ``aa = a + norb_orig*ir``,
      ``bb = b``;
    * ``hamiltonian=True`` (Hamiltonian / transfer convention): ``aa = a``,
      ``bb = b + norb_orig*ir``.

    This is ``UHFk._deflate_green``. ``unfold_layout(fold_layout(g))`` is
    ``g`` exactly, for either convention (the same flag on both calls). The
    result is a new C-contiguous complex128 array.

    Raises
    ------
    ValueError
        If ``green_sub`` does not have the shape above, or ``subshape`` does
        not divide ``cellshape``.
    """
    cellshape, subshape, shape = _layout_dims(cellshape, subshape)
    Lx, Ly, Lz = cellshape
    Bx, By, Bz = subshape
    Nx, Ny, Nz = shape
    norb_orig, ns = int(norb_orig), int(ns)
    Lvol = Lx * Ly * Lz
    Nvol = Nx * Ny * Nz
    norb = norb_orig * Bx * By * Bz

    green_sub = np.asarray(green_sub)
    expected = (Nvol, ns, norb, ns, norb)
    if green_sub.shape != expected:
        raise ValueError(
            "unfold_layout expects the sublattice shape (Nvol, ns, "
            "norb_orig*Bvol, ns, norb_orig*Bvol) = {} for cellshape {}, "
            "subshape {}, ns = {}, norb_orig = {}; got {}".format(
                expected, cellshape, subshape, ns, norb_orig,
                green_sub.shape))

    jsite = np.arange(Lvol)
    ix = (jsite // (Lz * Ly)) % Lx
    iy = (jsite // Lz) % Ly
    iz = jsite % Lz
    isite = (iz // Bz) + Nz * ((iy // By) + Ny * (ix // Bx))
    ir = (ix % Bx) + Bx * ((iy % By) + By * (iz % Bz))

    orb = np.arange(norb_orig)
    shifted = orb[None, :] + norb_orig * ir[:, None]      # (Lvol, norb_orig)
    plain = np.broadcast_to(orb[None, :], shifted.shape)
    if hamiltonian:
        aa, bb = plain, shifted
    else:
        aa, bb = shifted, plain

    spin = np.arange(ns)
    # out[r, s, a, t, b] = green_sub[isite[r], s, aa[r, a], t, bb[r, b]]
    out = green_sub[isite[:, None, None, None, None],
                    spin[None, :, None, None, None],
                    aa[:, None, :, None, None],
                    spin[None, None, None, :, None],
                    bb[:, None, None, None, :]]
    return np.ascontiguousarray(out, dtype=np.complex128)
