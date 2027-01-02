"""The checks that read the files an input names."""
import copy
import os
import zipfile

import numpy as np
from requests.structures import CaseInsensitiveDict

from hwave import input_spec

_FILES = "file.input"
_INTERACTION = "file.input.interaction"
_PAIRING = "eliashberg"
_TWO_BODY = ("Coulomb", "CoulombIntra", "CoulombInter", "Hund", "Exchange", "Ising",
             "PairLift", "PairHop")
#: keys for an archive of an earlier run, and the arrays of which one is read
_ARCHIVES = {"chi0q_init": ("chi0q",), "trans_mod": ("trans_mod", "trans_mod_sublattice"),
             "green_init": ("green", "green_sublattice"), "sigma_init": ("sigma",),
             "bond_green": ("green",), "seed_eigenvector": ("gap",)}


def contents(tables, name):
    """The table ``name`` of the nested ``tables``; empty when it is absent."""
    for part in name.split("."):
        tables = tables.get(part) if isinstance(tables, dict) else None
    return tables if isinstance(tables, dict) else {}


def _named(tables, table, solver):
    """``{key: name}`` of the files that ``solver`` reads from ``table``."""
    given = contents(tables, table)
    return {spec.name: given[spec.name] for spec in input_spec.specs(table, solver)
            if spec.kind == "path" and not spec.name.startswith("path_to_")
            and isinstance(given.get(spec.name), str) and given[spec.name]}


def _pairing_files(tables, solver):
    """The keys of ``[eliashberg]`` with a file that this calculation reads."""
    from hwave.solver.eliashberg import config
    pairing = contents(tables, _PAIRING)
    if solver == "FLEX":
        channels = contents(tables, "mode.param").get("longitudinal_bond_pairing", "none")
        return () if str(channels).strip().lower() == "none" else ("seed_eigenvector",)
    if solver != "hwave_sc":
        return ()
    dynamic = str(pairing.get("frequency", "static")).lower() == "dynamic"
    try:
        bond = config._bond_bool_option(pairing, "bond_channels")
    except ValueError:      # reported with the other values
        bond = False
    return (("seed_eigenvector",) if dynamic else ()) + (("bond_green",) if bond else ())


def _band_ignored(tables, solver):
    """Why hwave_sc reads no one-body terms other than Transfer, or None."""
    if solver != "hwave_sc":
        return None
    from hwave.solver.eliashberg import config
    pairing = contents(tables, _PAIRING)
    try:
        if config._resolve_spin_orbital_flag(tables):
            return None
        bond = config._bond_bool_option(pairing, "bond_channels")
    except ValueError:      # reported with the other values
        return None
    if str(pairing.get("frequency", "static")).lower() == "dynamic":
        return 'frequency = "dynamic"'
    if str(pairing.get("chi0q_mode", "load")).lower() == "flex":
        return 'chi0q_mode = "flex"'
    return "bond_channels with bond_green" if bond and pairing.get("bond_green") else None


def _folder(tables, table):
    folder = contents(tables, table).get("path_to_input", "")
    return folder if isinstance(folder, str) else ""


def check(found, tables, solver, settings_good, base, other_runs="warning"):
    """Add to the :class:`~hwave.check._collect.Collector` ``found`` what the
    files show. ``solver`` is the mode of ``hwave`` or ``"hwave_sc"``,
    ``settings_good`` tells whether the settings have no error, and ``base``
    is the directory of the input file. ``other_runs`` is the level of a
    missing file that another run has to write first, or None."""
    found.checked.append("the input files exist and can be read")
    files = {}
    folder = _folder(tables, _FILES)
    ignored = ("trans_mod", "green_init", "Extern") if _band_ignored(tables, solver) else ()
    for key, name in _named(tables, _INTERACTION, solver).items():
        # UHFr has one directory for all files
        inner = folder if solver == "UHFr" else _folder(tables, _INTERACTION)
        if key not in ignored:
            files[_INTERACTION, key] = os.path.join(inner, name)
    for key, name in _named(tables, _FILES, solver).items():
        if key not in ignored:
            files[_FILES, key] = os.path.join(folder, name)
    # the results that hwave_sc takes from an earlier run are looked up by _results
    for key in _pairing_files(tables, solver):
        name = contents(tables, _PAIRING).get(key)
        if isinstance(name, str) and name:
            files[_PAIRING, key] = name

    # RPA and FLEX can take the one-body terms from elsewhere; that is checked
    # with the values
    required = {"UHFr": ("Trans",), "hwave_sc": ("Geometry", "Transfer")}.get(
        solver, ("Geometry",))
    missing = 0
    for key in required:
        name = contents(tables, _INTERACTION).get(key)
        if not (isinstance(name, str) and name):
            missing += 1
            if not any(f.level == "error" and f.key == key for f in found.findings):
                found.add("error", "missing-key", "{} needs this file.".format(solver),
                          _INTERACTION, key)
    for (table, key), path in files.items():
        if os.path.isfile(path):
            continue
        missing += 1
        if os.path.isdir(path):
            text = "this is a directory, not a file"
        else:
            text = "no such file"
            elsewhere = os.path.join(base, path)
            if not os.path.isabs(path) and os.path.isfile(elsewhere):
                text += " here, but it exists in {}; names are relative to the current " \
                        "directory, so run the program there".format(base)
        found.add("error", "missing-file", "{}: {}.".format(path, text), table, key, path)

    model = None
    if not missing:
        model = _read(found, tables, solver, files)
    if model is None:
        found.not_checked.append("the settings against the contents of the files: "
                                 "the files have errors")
        return
    try:
        if not _finite(found, model, files):
            return
        if not settings_good:
            found.not_checked.append("the settings against the contents of the files: "
                                     "the settings have errors")
            return
        found.checked.append("the settings and the contents of the files fit together")
        if solver == "UHFr":
            _uhfr(found, tables, model, files)
        elif solver == "UHFk":
            _uhfk(found, tables, model, files)
        elif solver == "hwave_sc":
            _pairing(found, tables, model, files, other_runs)
        else:
            _susceptibility(found, tables, model, files, solver)
    finally:
        model.close()


# reading ---------------------------------------------------------------------

class _Model:
    """The tables of the files, and what the reader returned."""

    def __init__(self, ham, green=None):
        self.ham = ham
        self.green = {} if green is None else green

    def close(self):
        initial = self.green.get("initial")
        if hasattr(initial, "close"):
            initial.close()


def _reader(tables, solver, files):
    """A call without arguments that reads the files as the program does."""
    from hwave.qlmsio import read_input, read_input_k
    if solver == "UHFr":
        names = CaseInsensitiveDict({key: path for (_, key), path in files.items()})

        def read():
            reader = read_input.QLMSInput(names)
            return _Model(reader.get_param("ham"), reader.get_param("green"))
    elif solver == "hwave_sc":
        from hwave.solver.eliashberg import io

        def read():
            geometry, transfer, interactions = io._read_interaction_files(tables)
            return _Model(dict(interactions, Geometry=geometry, Transfer=transfer))
    else:
        section = dict(contents(tables, _FILES))
        if solver != "UHFk":
            # keys of UHFk in the same table are not read for the others
            for key in ("initial", "initial_uhf", "geometry_uhf", "onebodyg_uhf"):
                section.pop(key, None)

        def read():
            reader = read_input_k.QLMSkInput(section)
            return _Model(reader.get_param("ham"), reader.get_param("green"))
    return read


def _read(found, tables, solver, files):
    """The :class:`_Model`, or None after the error of every file."""
    before = len(found.findings)
    good, model = found.call(_reader(tables, solver, files), code="unreadable-file",
                             table=_INTERACTION)
    if good:
        return model
    # each file by itself, so that every broken one is named
    together = found.findings[before:]
    del found.findings[before:]
    errors = found.errors()
    for (table, key), path in files.items():
        if key in _ARCHIVES:
            continue
        good, one = found.call(_single(solver, table, key, path), code="unreadable-file",
                               table=table, key=key, file=path)
        if good:
            one.close()
    if found.errors() == errors:
        found.findings.extend(together)
    return None


def _single(solver, table, key, path):
    from hwave.qlmsio import read_input, read_input_k
    if solver == "UHFr":
        def read():
            reader = read_input.QLMSInput(CaseInsensitiveDict({key: path}))
            return _Model(reader.get_param("ham"), reader.get_param("green"))
    else:
        section = {"interaction": {key: path}} if table == _INTERACTION else {key: path}

        def read():
            reader = read_input_k.QLMSkInput(section)
            return _Model(reader.get_param("ham"), reader.get_param("green"))
    return read


def _rows(table):
    """``(indices, value)`` of a table; a list of rows for the index files."""
    return table.items() if hasattr(table, "items") else ()


def _place(files, key):
    """The keywords of ``found.add`` for the file that gave the table ``key``."""
    names = {"Transfer": ("Transfer", "Trans"), "Interall": ("InterAll",),
             "CoulombIntra": ("CoulombIntra", "Coulomb"),
             "CoulombInter": ("CoulombInter", "Coulomb"), "Initial": ("initial",),
             "OneBodyG": ("onebodyg",)}.get(key, (key,))
    for (table, name), path in files.items():
        if name in names:
            return dict(table=table, key=name, file=path)
    return dict(table=_INTERACTION, key=key)


def _finite(found, model, files):
    errors = found.errors()
    for source in (model.ham, model.green):
        for key, table in source.items():
            if key == "Geometry" or key in ("initial", "initial_mode", "geometry_uhf"):
                continue
            for row, value in _rows(table):
                if isinstance(value, (int, float, complex, np.number)) \
                        and not np.isfinite(value):
                    found.add("error", "not-finite", "the value {} in the row {} is not a "
                              "finite number.".format(value, _written(row)),
                              **_place(files, key))
                    break
    geometry = model.ham.get("Geometry")
    if geometry is not None:
        for name in ("rvec", "center"):
            values = geometry.get(name)
            if values is not None and not np.all(np.isfinite(np.asarray(values, dtype=float))):
                found.add("error", "not-finite", "a lattice vector or a position is not a "
                          "finite number.", **_place(files, "Geometry"))
                break
    return found.errors() == errors


def _written(row):
    """The indices ``row`` as they stand in the file."""
    if len(row) == 2 and isinstance(row[0], tuple):
        cell, orbitals = row
        return " ".join(str(int(x)) for x in tuple(cell) + tuple(int(o) + 1 for o in orbitals))
    return " ".join(str(int(x)) for x in row)


# UHFr ------------------------------------------------------------------------

_WIDTHS = {"Transfer": 4, "CoulombIntra": 1, "Interall": 8, "Initial": 4}


def _log_table(tables):
    log = dict(contents(tables, "log"))
    log.setdefault("print_level", 1)
    log.setdefault("print_step", 1)
    return log


def _mode_table(tables):
    from hwave.solver.base import ParamDict
    mode = copy.deepcopy(contents(tables, "mode"))
    mode["param"] = ParamDict(mode.get("param", {}) or {})
    return mode


def _uhfr(found, tables, model, files):
    from hwave.solver import uhfr
    good, solver = found.call(uhfr.UHFr, copy.deepcopy(model.ham), _log_table(tables),
                              _mode_table(tables), table="mode.param")
    if not good:
        return
    sites, errors, used = solver.Nsize, found.errors(), set()
    given = [(key, table) for key, table in model.ham.items() if table]
    given += [("Initial", model.green.get("Initial") or {})]
    for key, table in given:
        width = _WIDTHS.get(key, 2)
        for row in table:
            if len(row) != width:
                found.add("error", "unreadable-file", "a row has {} indices instead of {}: {}."
                          .format(len(row), width, _written(row)), **_place(files, key))
                break
        else:
            used.update(_sites(found, key, table, width, sites, files))
    pairs = model.green.get("OneBodyG")
    if pairs is not None:
        if np.ndim(pairs) != 2 or np.shape(pairs)[1] != 4:
            found.add("error", "unreadable-file", "the rows need four indices (i, s, j, t).",
                      **_place(files, "OneBodyG"))
        elif not np.all(np.isfinite(pairs)):
            found.add("error", "not-finite", "an index is not a finite number.",
                      **_place(files, "OneBodyG"))
        else:
            _sites(found, "OneBodyG", [tuple(int(x) for x in row) for row in pairs], 4,
                   sites, files)
    if found.errors() > errors:
        return
    unused = sorted(set(range(sites)) - used)
    if used and unused:
        found.add("warning", "unused-site", "no term of the Hamiltonian contains {} of the "
                  "Nsite = {} sites: {}{}.".format(
                      len(unused), sites, ", ".join(str(i) for i in unused[:10]),
                      ", ..." if len(unused) > 10 else ""), "mode.param", "Nsite")
    _uhfr_hermitian(found, solver, model, files)
    if solver.param_mod["2Sz"] is not None and model.ham.get("Transfer"):
        good, hopping = found.call(uhfr.Transfer_UHFr, model.ham["Transfer"], sites,
                                   **_place(files, "Transfer"))
        if good:
            found.call(solver._check_spin_flip_with_fixed_sz, np.abs(hopping.get_data()), sites,
                       code="conflict", **_place(files, "Transfer"))
    _output_names(found, tables, solver)
    if model.green.get("Initial"):
        found.call(solver._initial_G, model.green, **_place(files, "Initial"))


def _output_names(found, tables, solver):
    """The output names that depend on the solver, as qlms.run checks them."""
    output = copy.deepcopy(contents(tables, "file.output"))
    output.setdefault("path_to_output", "output")
    found.call(solver.check_output_paths, output, contents(tables, "log").get("print_check"),
               code="conflict", table="file.output")


def _sites(found, key, table, width, sites, files):
    """Check the site and spin indices, and return the sites."""
    with_spin = width in (4, 8)
    used = set()
    for row in table:
        places = row[::2] if with_spin else row
        spins = row[1::2] if with_spin else ()
        if not all(0 <= i < sites for i in places):
            found.add("error", "index-out-of-range", "the row {} has a site outside 0..{} "
                      "(Nsite = {}).".format(_written(row), sites - 1, sites),
                      **_place(files, key))
            break
        if not all(s in (0, 1) for s in spins):
            found.add("error", "index-out-of-range", "the row {} has a spin other than 0 and 1."
                      .format(_written(row)), **_place(files, key))
            break
        used.update(places)
    return used


def _uhfr_hermitian(found, solver, model, files):
    for key, order in (("Transfer", (2, 3, 0, 1)), ("Interall", (6, 7, 4, 5, 2, 3, 0, 1))):
        table = model.ham.get(key) or {}
        for row, value in table.items():
            partner = tuple(row[i] for i in order)
            if abs(value - np.conj(table.get(partner, 0))) > solver.hermite_tolerance:
                found.add("error" if solver.strict_hermite else "warning", "not-hermitian",
                          "the row {} needs the row {} with the complex conjugate value."
                          .format(_written(row), _written(partner)), **_place(files, key))
                break


# UHFk ------------------------------------------------------------------------

def _copied(ham):
    """Tables that a constructor may change."""
    from hwave.solver import spin_orbital
    result = spin_orbital.private_table_container(ham)
    for key in list(result):
        result[key] = copy.copy(result[key])
    return result


def _uhfk(found, tables, model, files):
    from hwave.solver import uhfk
    good, solver = found.call(uhfk.UHFk, _copied(model.ham), _log_table(tables),
                              _mode_table(tables))
    if not good:
        return
    # the steps of UHFk.solve() before its first iteration
    good, _ = found.call(solver._make_ham_trans, **_place(files, "Transfer"))
    if good:
        good, _ = found.call(solver._make_ham_inter, code="conflict", table=_INTERACTION)
    if good:
        found.call(solver._detect_blocks, code="conflict", table="mode.param", key="2Sz")
    for key in ("initial", "initial_uhf"):
        if key in model.green:
            found.call(solver._initial_green, model.green, table=_FILES, key=key,
                       file=files[_FILES, key])
    _output_names(found, tables, solver)
    if contents(tables, "file.output").get("onebodyg"):
        if not {"onebodyg_uhf", "geometry_uhf"} <= set(model.green):
            found.add("warning", "missing-key", "this file is not written without "
                      "onebodyg_uhf and geometry_uhf in [file.input].", "file.output",
                      "onebodyg")
        else:
            found.not_checked.append("the indices in onebodyg_uhf")


# RPA, FLEX and hwave_sc --------------------------------------------------------

def _one_body(found, ham, files, norb, spin_orbital_mode, cell, drops_spin):
    """Index range and Hermiticity of a 7-column Transfer. ``drops_spin``:
    the program ignores orbitals beyond ``norb`` (the second spin block)."""
    table = ham.get("Transfer") or {}
    place = _place(files, "Transfer")
    limit = 2 * norb if drops_spin and not spin_orbital_mode else norb
    for row in table:
        if not all(0 <= int(o) < limit for o in row[1]):
            found.add("error", "index-out-of-range", "the row {} has an orbital outside 1..{} "
                      "(the orbital number of Geometry).".format(_written(row), norb), **place)
            return
    total = {}
    for (shift, orbitals), value in table.items():
        if all(int(o) < norb for o in orbitals):
            key = tuple(int(r) % n for r, n in zip(shift, cell)), tuple(int(o) for o in orbitals)
            total[key] = total.get(key, 0) + value
    tolerance = max(1e-12, 1e-8 * max((abs(value) for value in total.values()), default=0))
    for (shift, (a, b)), value in total.items():
        back = tuple(-r % n for r, n in zip(shift, cell))
        if abs(value - np.conj(total.get((back, (b, a)), 0))) > tolerance:
            found.add("warning", "not-hermitian", "the transfer from cell {} orbitals {} {} has "
                      "no Hermitian partner (the complex conjugate for the opposite cell and "
                      "exchanged orbitals); cells are counted modulo CellShape.".format(
                          shift, a + 1, b + 1), **place)
            return


def _interactions_in_range(found, ham, files, norb_phys):
    for key in _TWO_BODY:
        for row, _ in _rows(ham.get(key) or {}):
            if not all(0 <= int(o) < norb_phys for o in row[1]):
                found.add("error", "index-out-of-range", "the row {} has an orbital outside "
                          "1..{}.".format(_written(row), norb_phys), **_place(files, key))
                break


def _electrons(found, param, states, keys=("Ncond", "Nelec", "filling")):
    for key in keys:
        value = param.get(key)
        if value is None:
            continue
        number = value * states if key == "filling" else value
        if not 0 < number < states:
            found.add("error", "out-of-range", "{} electrons do not fit: the lattice has {} "
                      "states, and the number must lie between 0 and {}, both excluded."
                      .format(number, states, states), "mode.param", key)


def _susceptibility(found, tables, model, files, solver):
    from hwave.solver import hamiltonian_k, rpa, sites, spin_orbital
    found.not_checked.append("the remaining checks that {} makes when it starts, in particular "
                             "the memory it needs".format(solver))
    ham = _copied(model.ham)
    mode = _mode_table(tables)
    param = mode["param"]
    norb = ham["Geometry"]["norb"]
    good, so = found.call(spin_orbital.resolve_flag, mode, table="mode",
                          key="enable_spin_orbital")
    if not good:
        return
    transfer = _place(files, "Transfer")
    good, lattice = found.call(rpa.Lattice, param, table="mode.param", key="CellShape")
    good_norb, norb_phys = found.call(
        spin_orbital.physical_norb, norb, so, check_norb=norb, source="Geometry",
        **_place(files, "Geometry"))
    if not (good and good_norb):
        return
    resolved = spin_orbital.spin_resolved_transfer_format(ham) is not None
    found.call(spin_orbital.check_spin_resolved_clash, ham, so, **transfer)
    found.call(spin_orbital.check_spin_resolved_norb, ham, norb, "RPA/FLEX", **transfer)
    if "Transfer" not in ham:
        pass        # trans_mod or chi0q_init replaces it
    elif resolved:
        found.call(spin_orbital.validate_spin_resolved_closure, ham["Transfer"], norb,
                   source=transfer["file"], **transfer)
    else:
        _one_body(found, ham, files, norb, so, lattice.cellshape, drops_spin=True)
        if not so:
            found.call(hamiltonian_k.drop_spin_block, ham["Transfer"], norb, label="Transfer",
                       **transfer)
    _extern(found, ham.get("Extern"), files, norb_phys, so, lattice.cellshape)
    _interactions_in_range(found, ham, files, norb_phys)
    good, site = found.call(sites.parse_orbital_site, None if so else param.get("orbital_site"),
                            norb_phys, table="mode.param", key="orbital_site")
    if good and not so:
        found.call(sites.warn_if_undeclared, ham, site, solver, table="mode.param",
                   key="orbital_site")
    _scheme(found, mode, ham)
    _electrons(found, param, lattice.cellvol * 2 * norb_phys)
    _archives(found, param, files)


def _extern(found, table, files, norb_phys, so, cell):
    """The field ``Extern``, as the solvers check it."""
    if table is None:
        return
    from hwave.qlmsio import wan90
    from hwave.solver import declarations, spin_orbital
    place = _place(files, "Extern")
    good, declared = found.call(wan90.read_w90_header_dim, place["file"], **place)
    if good:
        good, _ = found.call(spin_orbital.check_extern_indices, table, norb_phys, place["file"],
                             declared_norb=declared, spin_orbital=so, **place)
    if good:
        found.call(declarations.validate_extern_hermitian, table, source=place["file"],
                   cell_shape=cell, **place)


def _scheme(found, mode, ham):
    from hwave.solver import rpa
    scheme = rpa.canonical_scheme_name(str(mode.get("calc_scheme", "auto")))
    place = dict(table="mode", key="calc_scheme")
    if scheme == "auto" and not any(ham.get(key) for key in _TWO_BODY):
        found.add("error", "conflict", "without an interaction only chi0q is computed, and then "
                  "calc_scheme must be given.", **place)
    if scheme != "reduced":
        return
    dropped = [key for key in ("Exchange", "PairHop") if ham.get(key)]
    if dropped:
        found.add("error", "conflict", "{} would have no effect with calc_scheme = \"reduced\"; "
                  "use \"general\".".format(" and ".join(dropped)), **place)
    if ham.get("PairLift"):
        found.add("warning", "warned", rpa.PAIRLIFT_INERT_WARNING, **place)


# archives of other runs ----------------------------------------------------------

def _contents_of_archive(path, members):
    """The names in the ``.npz`` file ``path``, and its scalars that record the
    settings. Of the arrays ``members`` only the headers are read."""
    from hwave.solver.npy_header import read_npy_header_shape
    recorded = {}
    with zipfile.ZipFile(path) as archive:
        inside = {name[:-4] if name.endswith(".npy") else name: name
                  for name in archive.namelist()}
        for member in members:
            if member in inside:
                with archive.open(inside[member]) as stream:
                    read_npy_header_shape(stream)
        for name in ("nmat", "state_nmat", "state_beta"):
            if name in inside:
                with archive.open(inside[name]) as stream:
                    if read_npy_header_shape(stream) != ():
                        continue
                with archive.open(inside[name]) as stream:
                    recorded[name] = np.lib.format.read_array(stream, allow_pickle=False)[()]
    return sorted(inside), recorded


def _archive(found, path, members, param, table, key):
    """Whether ``path`` holds one of the arrays ``members``, and whether it was
    made with the same settings, as far as it records them."""
    place = dict(table=table, key=key, file=path)
    try:
        names, scalars = _contents_of_archive(path, members)
    except Exception as error:      # zipfile and NumPy raise many kinds for a broken file
        found.add("error", "unreadable-file", "this is not a NumPy .npz file ({}).".format(
            str(error) or type(error).__name__), **place)
        return
    if members and not set(members) & set(names):
        found.add("error", "unreadable-file", "the file has no array {!r}; it has {}.".format(
            members[0], ", ".join(names) or "none"), **place)
        return
    recorded = {}
    for name, value in scalars.items():
        try:
            recorded[name] = float(value)
        except (TypeError, ValueError):
            found.add("warning", "archive-mismatch", "the value {} in the file is not a number."
                      .format(name), **place)
    nmat = recorded.get("state_nmat", recorded.get("nmat"))
    wanted = param.get("Nmat")
    if nmat is not None and wanted is not None and nmat != wanted:
        found.add("warning", "archive-mismatch", "the file was made with Nmat = {:g}, and the "
                  "input has Nmat = {}.".format(nmat, wanted), **place)
    beta, temperature = recorded.get("state_beta"), param.get("T")
    if beta and temperature and abs(beta * temperature - 1) > 1e-8:
        found.add("warning", "archive-mismatch", "the file was made at T = {:g}, and the input "
                  "has T = {}.".format(1 / beta, temperature), **place)
    if "state_beta" not in recorded:
        text = "the temperature and the filling with which {} was made: the file does not " \
               "record them".format(path)
        if text not in found.not_checked:
            found.not_checked.append(text)


def _archives(found, param, files):
    for (table, key), path in files.items():
        if key in _ARCHIVES:
            _archive(found, path, _ARCHIVES[key], param, table, key)


def _pairing(found, tables, model, files, other_runs):
    from hwave.solver import so_pairing, spin_orbital
    from hwave.solver.eliashberg import band, config, io, vertex
    found.not_checked.append("the remaining checks that hwave_sc makes when it starts, in "
                             "particular the memory it needs")
    tables = copy.deepcopy(tables)
    output = tables["file"].setdefault("output", {})
    output.setdefault("path_to_output", "output")
    eliashberg = tables.setdefault("eliashberg", {})
    param = contents(tables, "mode.param")
    mode = eliashberg.get("chi0q_mode", "load")
    norb = model.ham["Geometry"]["norb"]
    interactions = {key: table for key, table in model.ham.items()
                    if key not in ("Geometry", "Transfer")}
    geometry = _place(files, "Geometry")

    good, so = found.call(config._resolve_spin_orbital_flag, tables, table="mode",
                          key="enable_spin_orbital")
    if not good:
        return
    good, norb_phys = found.call(spin_orbital.physical_norb, norb, so, source="Geometry",
                                 **geometry)
    if not good:
        return
    cell = param.get("CellShape", 1)
    cell = [int(n) for n in (cell if isinstance(cell, (list, tuple)) else [cell])]
    cell = tuple(cell + [1] * (3 - len(cell)))
    _one_body(found, model.ham, files, norb, so, cell, drops_spin=False)
    errors = found.errors()
    _interactions_in_range(found, interactions, files, norb_phys)
    in_range = found.errors() == errors
    if (_INTERACTION, "Extern") in files:
        from hwave.qlmsio import wan90
        place = _place(files, "Extern")
        good, field = found.call(wan90.read_w90, place["file"], code="unreadable-file", **place)
        if good:
            _extern(found, field, files, norb_phys, so, cell)

    bond = config._bond_bool_option(eliashberg, "bond_channels", False)
    if so:
        dynamic = so_pairing.so_frequency(tables) == "dynamic"
        good, _ = found.call(so_pairing.check_so_config, tables, table=_PAIRING)
        if good and in_range:
            found.call(so_pairing.check_so_supported, tables, interactions, norb_phys=norb_phys,
                       table=_INTERACTION)
    else:
        dynamic = config._eliashberg_frequency(tables) == "dynamic"
        good = True
        if dynamic:
            good, _ = found.call(config._validate_dynamic_prereqs, tables, table=_PAIRING)
        elif bond:
            good, _ = found.call(config._validate_bond_prereqs, mode, norb, interactions,
                                 table=_INTERACTION)
    # hwave_sc does not read Ncond and Nelec
    _electrons(found, param, int(np.prod(cell)) * 2 * norb_phys, ("filling",))
    ignored = _band_ignored(tables, "hwave_sc")
    if ignored:
        found.call(band._warn_one_body_band_ignored, tables, ignored, table=_FILES)
    _archives(found, param, files)
    if not good:
        return

    _results(found, tables, mode, so, dynamic, bond, param, other_runs)
    if so or bond:
        return
    source = "flex" if dynamic else mode
    good, _ = found.call(io._preflight_refuse_so_archives, tables, source, table=_PAIRING)
    if not good:
        return
    good, result = found.call(io._archive_pair_space, tables, source, norb,
                              table="mode.param", key="orbital_site")
    if not good:
        return
    good, site = found.call(vertex._nonbond_site, result[0], norb, table="mode.param",
                            key="orbital_site")
    if good:
        found.call(config._check_nonbond_offsite, interactions,
                   "hwave_sc{} (bond_channels = false)".format(" dynamic" if dynamic else ""),
                   site, table=_INTERACTION)


def _results(found, tables, mode, so, dynamic, bond, param, other_runs):
    """The files of the earlier RPA or FLEX run that hwave_sc reads."""
    from hwave.solver.eliashberg import io
    options = tables["eliashberg"]
    folder = io._resolve_flex_dir(tables)
    wanted = []
    if bond:
        if dynamic and mode == "flex":
            wanted = [("flex_bond_archive", "longitudinal_bond.npz", ()),
                      ("flex_green", "green.npz", ("green",))]
    elif mode == "flex" or (dynamic and not so):
        wanted = [("flex_green", "green.npz", ("green",))]
        if so:
            wanted += [("flex_chiq", "chiq.npz", ("chiq",)),
                       ("flex_chi0q", "chi0q.npz", ("chi0q",)),
                       ("flex_sigma", "sigma.npz", ("sigma",))]
        else:
            wanted += [("flex_chi_s", "chiq_s.npz", ()), ("flex_chi_c", "chiq_c.npz", ())]
    elif mode == "load":
        folder = None
    found_files = [(_PAIRING, key, os.path.join(folder, str(options.get(key, name))), members)
                   for key, name, members in wanted]
    if folder is None:
        found_files = [("file.output", "chi0q", io._resolve_chi0q_path(tables), ("chi0q",))]
    for table, key, path, members in found_files:
        if os.path.isfile(path):
            _archive(found, path, members, param, table, key)
        elif other_runs is not None:
            found.add(other_runs, "missing-archive", "{}: no such file yet; hwave_sc reads the "
                      "result of an earlier {} run from it.".format(
                          path, "RPA" if folder is None else "FLEX"), table, key, path)
