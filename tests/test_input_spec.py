"""The list of the input keys (``hwave.input_spec``) against the sources and
the manual: a key that is read must be listed for the programs that read it,
a listed key must be read, and the listed defaults and choices must be those
of the code (issue #376)."""
import ast
import glob
import os
import re
import subprocess
import sys
import unittest

from hwave import input_spec
from hwave.check import KeyInfo, key_schema
from hwave.input_spec import KEYS, PROGRAMS, REQUIRED, SOLVER_MODES, TABLES, KeySpec

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_SRC = os.path.join(_ROOT, "src", "hwave")

#: The source files each program reads its tables in.
_SOURCES = {
    "UHFr": ("qlms.py", "solver/base.py", "solver/uhfr.py"),
    "UHFk": ("qlms.py", "qlmsio/read_input_k.py", "solver/base.py", "solver/uhfk.py"),
    "RPA": ("qlms.py", "solver/rpa.py"),
    "FLEX": ("qlms.py", "solver/rpa.py", "solver/flex.py"),
    "hwave_sc": ("solver/eliashberg/*.py", "solver/so_pairing.py"),
    "hwave_dos": ("dos.py",),
    "hwave_tsweep": ("tsweep.py",),
}

#: The names the sources use for each table.
_TABLE_NAMES = {
    "mode": {"info_mode", "mode"},
    "mode.param": {"param_mod", "mode_param", "param", "_param", "params"},
    "eliashberg": {"eli", "eli_param", "eli_raw", "eliashberg", "p"},
    "file.input": {"info_inputfile", "input", "file_input", "fin", "ci"},
    "file.output": {"info_outputfile", "output", "output_info", "output_info_dict"},
    "log": {"info_log"},
    "continuation": {"cont"},
}

#: Functions that read the key given as their first or second argument.
_HELPERS = {
    "eliashberg": {"_bond_bool_option", "_bond_int_option", "_bond_float_option",
                   "_pos_int", "_pos_float", "_bool", "_fft_workers", "_read_integer"},
    "mode.param": {"_even_int"},
}

#: Keys a program reads without effect on its run; not listed for it.
_NO_EFFECT = {
    # warned about
    ("mode.param", "UHFr"): {"gpu"},
    ("mode.param", "UHFk"): {"gpu", "Nsite",         # Nsite: a default is set
                             "flag_fock"},           # warned about: misplaced
    ("file.output", "UHFk"): {"initial"},
    # Ncond_round_mode: used at T = 0, which is refused afterwards;
    # the others: FLEX keys that RPA warns about
    ("mode.param", "RPA"): {
        "Ncond_round_mode", "flex_guard_policy", "flex_hartree_fock",
        "flex_hf_density_tol", "flex_hf_double_counting", "flex_pair_space",
        "flex_second_order", "longitudinal_bond_freq_batch",
        "longitudinal_bond_half_grid", "longitudinal_bond_output_full",
        "longitudinal_bond_store"},
    # the transverse channel belongs to calc_type = "ring+ladder"
    ("mode.param", "FLEX"): {
        "Ncond_round_mode", "transverse_bond_channels",
        "transverse_bond_max_shells", "transverse_bond_memory_cap_gb"},
    # refused by name
    ("mode.param", "hwave_sc"): {"Ncond"},
    ("eliashberg", "hwave_sc"): {"parity_leakage_policy"},
    # stored only
    ("log", "RPA"): {"print_level", "print_step", "print_check"},
    ("log", "FLEX"): {"print_level", "print_step", "print_check"},
    ("log", "hwave_sc"): {"print_level", "print_step"},
    # an internal mark, not a key of the input file
    ("mode", "RPA"): {"_orbital_site_reported"},
    ("mode", "FLEX"): {"_orbital_site_reported"},
}

#: Listed keys that are read in a way the scan does not follow.
_NOT_SCANNED = {
    # spin_orbital.resolve_flag(info_mode); flag_fock: a loop over its name
    ("mode", "UHFk"): {"enable_spin_orbital", "flag_fock"},
    ("mode", "RPA"): {"enable_spin_orbital"},
    ("mode", "hwave_sc"): {"enable_spin_orbital"},
    # read by the RPA solver that hwave_sc runs
    ("mode.param", "hwave_sc"): {"ene_cutoff", "fft_workers", "gpu", "gpu_required"},
    ("file.input", "hwave_sc"): {"green_init", "trans_mod"},
    # qlms.run compares the lower-cased names of the whole table
    ("file.input", "UHFr"): {"initial", "onebodyg"},
    # helpers that take the table, and loops over class constants
    ("file.output", "FLEX"): {
        "chi_full", "scf_status", "eliashberg_bond_singlet",
        "eliashberg_bond_triplet", "eigenvalue_bond_singlet",
        "eigenvalue_bond_triplet", "gap_bond_singlet", "gap_bond_triplet"},
}

#: Keys that the configuration reference does not describe, per reference
#: (the directory under docs/<language>/source). Remove an entry when the key
#: is documented; a new key belongs into the reference, not here.
_UNDOCUMENTED = {
    "uhfr": {"mode.param": {"Nelec"}},
    "uhfk": {"mode.param": {"Nelec"}, "file.output": {"export_hamiltonian"}},
    "rpa": {
        "mode.param": {
            "EPS", "IterationMax", "Mix", "Nelec", "ir_tol", "ir_wmax",
            "matsubara_basis", "sigma_init_on_error", "transverse_bond_channels",
            "transverse_bond_max_shells", "transverse_bond_memory_cap_gb",
            "write_densified"},
        "eliashberg": {
            "accept_up_block_only", "alpha", "bond_coeff_tail", "bond_diagnostics",
            "bond_green", "bond_max_shells", "bond_precondition_atol",
            "bond_precondition_dense_limit", "bond_precondition_rtol", "chi0q_mode",
            "chi0q_tensor", "convergence_tol", "eigenvalue_method", "fft_workers",
            "flex_chi_c", "flex_chi_s", "flex_green", "flex_sigma", "frequency",
            "g2_tail", "gpu", "gpu_required", "init_gap", "ir_keep_static_chi",
            "ir_tol", "ir_wmax", "matsubara_basis", "max_iter", "mem_limit_gb",
            "num_eigenvalues", "output_eigenvalue", "output_gap", "pairing_type",
            "seed_eigenvector", "sigma_shift", "so_bond_layout", "solver_mode",
            "spectral_shift", "spin_free_tol", "zero_chi_c", "zero_chi_s"},
        "file.input": {
            "path_to_flex_output"},
        "file.input.interaction": {
            "Coulomb"},
        "file.output": {
            "chiq_c", "chiq_s", "energy", "green", "sigma"},
        "continuation": {
            "T_start", "T_stop", "num", "output_dir", "resume", "run_eliashberg",
            "seed_gap", "spacing", "summary_file", "temperatures", "warm_start"},
    },
}

#: Keys that a reference describes although they have no effect there.
_DOCUMENTED_NO_EFFECT = {
    "rpa": {"mode.param": {"RndSeed", "Ncond_round_mode"}, "log": {"print_level"}},
}

_REFERENCE_OF = {"uhfr": ("UHFr",), "uhfk": ("UHFk", "hwave_dos"),
                 "rpa": ("RPA", "FLEX", "hwave_sc", "hwave_tsweep")}


def _paths(patterns):
    return [f for p in patterns for f in sorted(glob.glob(os.path.join(_SRC, p)))]


def _parse(path):
    with open(path, encoding="utf-8") as f:
        return ast.parse(f.read())


def _name(node):
    """The name of a table expression: a variable, an attribute, or the key
    it was looked up under (as in tests/test_sc_unknown_keys.py)."""
    if isinstance(node, ast.Name):
        return node.id
    if isinstance(node, ast.Attribute):
        return node.attr
    if isinstance(node, ast.Index):                  # Python 3.8
        return _name(node.value)
    if isinstance(node, ast.Subscript):
        return _name(node.slice)
    if isinstance(node, ast.Constant):
        return node.value
    if isinstance(node, ast.BoolOp):
        return _name(node.values[0])
    if isinstance(node, ast.Call):
        if isinstance(node.func, ast.Attribute) and node.func.attr == "keys":
            return _name(node.func.value)
        return _name(node.args[0]) if node.args else None
    return None


def _loop_strings(target, iterable):
    """``{variable: strings}`` of a loop over a literal tuple or list; of
    ``for a, b in ((..., ...), ...)`` the first variable."""
    if not isinstance(iterable, (ast.Tuple, ast.List)):
        return {}
    items = iterable.elts
    if isinstance(target, ast.Tuple):
        target = target.elts[0]
        items = [e.elts[0] for e in items if isinstance(e, (ast.Tuple, ast.List))]
    if not isinstance(target, ast.Name):
        return {}
    return {target.id: [e.value for e in items
                        if isinstance(e, ast.Constant) and isinstance(e.value, str)]}


def _reads(paths, tables, helpers=()):
    """``{key: [node of the default or None, ...]}`` of the string keys read
    from a table named in ``tables`` (``t["k"]``, ``t.get("k", default)``,
    ``"k" in t``) or through a function in ``helpers``; ``k`` may be the
    variable of a loop over literal names."""
    found = {}

    def visit(node, loops):
        if isinstance(node, ast.For):
            loops = dict(loops, **_loop_strings(node.target, node.iter))
        for generator in getattr(node, "generators", ()):
            loops = dict(loops, **_loop_strings(generator.target, generator.iter))

        def strings(key):
            if isinstance(key, ast.Index):           # Python 3.8
                key = key.value
            if isinstance(key, ast.Constant):
                return [key.value] if isinstance(key.value, str) else []
            return loops.get(key.id, []) if isinstance(key, ast.Name) else []

        keys, default = [], None
        if isinstance(node, ast.Subscript) and _name(node.value) in tables:
            keys = strings(node.slice)
        elif (isinstance(node, ast.Compare) and isinstance(node.ops[0], (ast.In, ast.NotIn))
              and _name(node.comparators[0]) in tables):
            keys = strings(node.left)
        elif isinstance(node, ast.Call) and node.args:
            args = []
            if isinstance(node.func, ast.Attribute) and node.func.attr == "get":
                args = node.args if _name(node.func.value) in tables else []
            elif _name(node.func) in helpers:
                args = node.args if strings(node.args[0]) else node.args[1:]
            if args:
                keys, default = strings(args[0]), args[1] if len(args) > 1 else None
        for key in keys:
            found.setdefault(key, []).append(default)
        for child in ast.iter_child_nodes(node):
            visit(child, loops)

    for path in paths:
        visit(_parse(path), {})
    return found


def _table_reads(table, program):
    return _reads(_paths(_SOURCES[program]), _TABLE_NAMES[table], _HELPERS.get(table, ()))


def _listed(table, program):
    return {spec.name for spec in input_spec.specs(table, program)}


class TestTheList(unittest.TestCase):
    def test_names_are_unique_in_any_case(self):
        for table in TABLES:
            names = [spec.name.lower() for spec in KEYS if spec.table == table]
            self.assertEqual(sorted(names), sorted(set(names)), table)

    def test_entries_are_consistent(self):
        for spec in KEYS:
            for program in sorted(spec.used_by):
                with self.subTest(table=spec.table, key=spec.name, program=program):
                    self._check(spec.for_program(program))

    def _check(self, spec):
        kinds = spec.kind.split("|")
        numeric = bool({"int", "float", "int_list", "float_list"} & set(kinds))
        self.assertTrue(spec.doc.endswith(".") and spec.doc[0].isupper(), spec.doc)
        self.assertIsInstance(spec.choices, tuple)
        self.assertEqual(len(spec.choices), len(set(spec.choices)))
        if spec.choices:
            self.assertIn("str", kinds)
        else:
            self.assertFalse(spec.any_case)
        if spec.alias_of is not None:
            self.assertIsNotNone(input_spec.find(spec.table, spec.alias_of))
        self.assertFalse(spec.minimum is not None and spec.open_minimum is not None)
        self.assertFalse(spec.maximum is not None and spec.open_maximum is not None)
        bounds = (spec.minimum, spec.maximum, spec.open_minimum, spec.open_maximum)
        if not numeric:
            self.assertEqual(bounds, (None,) * 4)
        value = spec.default
        if value is None or value is REQUIRED:
            return
        if isinstance(value, bool):
            self.assertIn("bool", kinds)
        elif isinstance(value, str):
            self.assertTrue({"str", "path"} & set(kinds))
            if spec.choices:
                self.assertIn(value, spec.choices)
        else:
            self.assertIn(type(value).__name__, kinds)
            low, high, open_low, open_high = bounds
            self.assertTrue((low is None or value >= low)
                            and (high is None or value <= high)
                            and (open_low is None or value > open_low)
                            and (open_high is None or value < open_high))

    def test_entry_refuses_a_bad_field(self):
        used_by = frozenset(("RPA", "FLEX"))
        for args, fields in ((("k", "t", frozenset(("rpa",)), "int", "D."), {}),
                             (("k", "t", used_by, "integer", "D."), {}),
                             (("k", "t", used_by, "int", "D."), {"default": {"RPA": 1}})):
            with self.subTest(args=args, fields=fields), self.assertRaises(ValueError):
                KeySpec(*args, **fields)

    def test_lookup(self):
        self.assertEqual(input_spec.canonical_name("mode.param", "cellshape"), "CellShape")
        self.assertEqual(input_spec.canonical_name("file.input.interaction", "GEOMETRY"),
                         "Geometry")
        self.assertIsNone(input_spec.canonical_name("mode.param", "alpha"))
        self.assertEqual(input_spec.find("eliashberg", "ALPHA").default, 0.5)
        mix = input_spec.find("mode.param", "Mix")
        self.assertEqual((mix.for_program("UHFk").default, mix.for_program("FLEX").default),
                         (0.5, 0.2))
        self.assertEqual((mix.for_program("UHFk").maximum, mix.for_program("FLEX").maximum),
                         (1.0, None))
        for call in (lambda: mix.for_program("RPA"), lambda: input_spec.specs("mod"),
                     lambda: input_spec.find("mod", "mode"),
                     lambda: input_spec.specs("mode", "SC")):
            self.assertRaises(ValueError, call)

    def test_import_is_light(self):
        """The solvers import the list, and asking for it must not load them."""
        code = ("import sys, hwave.input_spec, hwave.check\n"
                "hwave.check.key_schema('FLEX')\n"
                "print(sorted(m for m in sys.modules if m.split('.')[0] in "
                "('numpy', 'scipy', 'requests', 'tomli', 'hwave')))")
        env = dict(os.environ, PYTHONPATH=os.path.join(_ROOT, "src"))
        out = subprocess.run([sys.executable, "-c", code], env=env, check=True,
                             stdout=subprocess.PIPE, universal_newlines=True).stdout
        self.assertEqual(ast.literal_eval(out),
                         ["hwave", "hwave.check", "hwave.input_spec"])


class TestAgainstTheSources(unittest.TestCase):
    def test_keys_of_every_program(self):
        """Both directions, for every table and program."""
        for table in _TABLE_NAMES:
            for program in PROGRAMS:
                if program == "hwave_tsweep" and table != "continuation":
                    continue            # it hands the other tables on
                read = {input_spec.canonical_name(table, key) or key
                        for key in _table_reads(table, program)}
                if table == "file.input":
                    # dos.py calls its [file.input.interaction] table so, too
                    read -= {"path_to_input", "Geometry"} if program == "hwave_dos" else set()
                if table == "eliashberg" and program == "FLEX":
                    continue            # see test_pairing_keys_of_flex
                listed = _listed(table, program)
                no_effect = _NO_EFFECT.get((table, program), set())
                not_scanned = _NOT_SCANNED.get((table, program), set())
                with self.subTest(table=table, program=program):
                    self.assertEqual(read - no_effect, listed - not_scanned)
                    # no exception that is not needed
                    self.assertLessEqual(no_effect, read)
                    self.assertLessEqual(not_scanned, listed)

    def test_pairing_keys_of_flex(self):
        """The [eliashberg] keys of the pairing calculation at the end of a
        FLEX run are those PairingControls.from_param reads."""
        path = os.path.join(_SRC, "solver", "eliashberg", "bond_io.py")
        function = next(node for node in ast.walk(_parse(path))
                        if isinstance(node, ast.FunctionDef) and node.name == "from_param")
        listed = _listed("eliashberg", "FLEX")
        strings = {node.value for node in ast.walk(function)
                   if isinstance(node, ast.Constant) and isinstance(node.value, str)}
        self.assertEqual(strings & set(input_spec.key_names("eliashberg")), listed)

    def test_file_names_of_the_solvers(self):
        """The class constants with the [file.output] names."""
        from hwave.solver.flex import FLEX
        from hwave.solver.rpa import RPA
        from hwave.solver.uhfk import UHFk
        from hwave.solver.uhfr import UHFr
        others = {"path_to_output", "scf_status", "chi_full"}
        for solver, extra in ((UHFr, ()), (UHFk, ()), (RPA, ()),
                              (FLEX, FLEX._PAIRING_OUTPUTS)):
            with self.subTest(solver=solver.__name__):
                self.assertEqual(
                    set(solver._output_name_keys) | set(extra),
                    _listed("file.output", solver.__name__) - others)

    def test_interaction_keys(self):
        from hwave.qlmsio import keys
        from hwave.qlmsio.read_input import QLMSInput
        table = "file.input.interaction"
        self.assertEqual(
            {name.lower() for name in _listed(table, "UHFr")} | {"initial", "onebodyg"},
            set(QLMSInput.valid_namelist))
        # the names qlms.run accepts for UHFr
        lists = [[e.value for e in node.comparators[0].elts]
                 for node in ast.walk(_parse(os.path.join(_SRC, "qlms.py")))
                 if isinstance(node, ast.Compare) and isinstance(node.ops[0], ast.In)
                 and isinstance(node.comparators[0], ast.List)]
        self.assertEqual([set(names) for names in lists],
                         [{name.lower() for name in _listed(table, "UHFr")}])
        for program in ("UHFk", "RPA", "FLEX", "hwave_sc", "hwave_dos"):
            self.assertLessEqual(_listed(table, program), set(keys.KSPACE_KEYS))
        self.assertEqual(set(input_spec.key_names(table)), set(keys.ALL_KEYS))

    def test_key_tuples(self):
        """The tuples other modules publish, with their order: it is the
        order of the messages that list the keys."""
        from hwave.qlms import MODE_TABLE_KEYS
        from hwave.qlmsio import keys
        from hwave.solver.eliashberg import input_keys
        self.assertEqual(MODE_TABLE_KEYS, ("mode", "param", "calc_scheme", "calc_type",
                                           "enable_spin_orbital", "flag_fock"))
        self.assertEqual(keys.KSPACE_KEYS, (
            "path_to_input", "Geometry", "Transfer", "Coulomb", "CoulombIntra",
            "CoulombInter", "Hund", "Ising", "PairLift", "Exchange", "PairHop", "Extern"))
        self.assertEqual(keys.REALSPACE_KEYS, (
            "path_to_input", "Trans", "CoulombIntra", "CoulombInter", "Hund", "Ising",
            "PairLift", "Exchange", "PairHop", "InterAll"))
        for names in (input_keys.ELIASHBERG_KEYS, input_keys.PARAM_KEYS):
            self.assertIsInstance(names, tuple)
            self.assertEqual(list(names), sorted(names))


def _constants():
    """The named constants that the sources give as defaults."""
    from hwave.solver import flex, flex_bond, rpa
    from hwave.solver.eliashberg import band, config, dynamic_so, static
    return {
        "DEFAULT_SOLVER_MODE": static.DEFAULT_SOLVER_MODE,
        "default_solver_mode": static.IN_PROCESS_DEFAULT_SOLVER_MODE,
        "_BOND_MEMORY_CAP_GB": config._BOND_MEMORY_CAP_GB,
        "_DEFAULT_NMAT": 1024,
        "DEFAULT_INIT_GAP": dynamic_so.DEFAULT_INIT_GAP,
        "SPIN_FREE_ATOL": band.SPIN_FREE_ATOL,
        "TRANSVERSE_BOND_MEMORY_CAP_GB_DEFAULT": rpa.TRANSVERSE_BOND_MEMORY_CAP_GB_DEFAULT,
        "LONGITUDINAL_BOND_MEMORY_CAP_GB_DEFAULT":
            rpa.LONGITUDINAL_BOND_MEMORY_CAP_GB_DEFAULT,
        "_GUARD_BOND_COND_TOL": flex.FLEX._GUARD_BOND_COND_TOL,
        "_GUARD_DENSITY_TOL": flex.FLEX._GUARD_DENSITY_TOL,
        "longitudinal_bond": flex_bond._DEFAULT_FILES["longitudinal_bond"],
    }


class TestDefaults(unittest.TestCase):
    #: defaults of the sources that differ from the listed one on purpose
    _OTHER = {
        # 0.0 is refused, so T must be given
        ("mode.param", "T", "RPA", 0.0), ("mode.param", "T", "FLEX", 0.0),
        # the program ends before when [mode] has no mode
        ("mode", "mode", "RPA", "RPA"), ("mode", "mode", "FLEX", "RPA"),
        # the default depends on the kind of calculation
        ("eliashberg", "bond_memory_cap_gb", "hwave_sc", 8.0),
        ("eliashberg", "init_gap", "hwave_sc", "random"),
        ("eliashberg", "chi0q_mode", "hwave_sc", "load"),
        ("mode.param", "longitudinal_bond_memory_cap_gb", "FLEX", 8.0),
        ("mode.param", "longitudinal_bond_output_layout", "FLEX", "npz"),
        # fallbacks of functions that run after the key was required
        ("mode.param", "CellShape", "hwave_sc", (1, 1, 1)),
        ("file.output", "path_to_output", "hwave_sc", "output"),
    }

    #: keys with a default that no lookup shows: it is given in another
    #: statement. The tests below compare most of them.
    _UNSEEN = {
        ("mode.param", "RndSeed"), ("mode.param", "flex_guard_policy"),
        ("mode.param", "flex_hartree_fock"), ("mode.param", "flex_hf_density_tol"),
        ("mode.param", "flex_hf_double_counting"), ("mode.param", "flex_second_order"),
        ("mode.param", "matsubara_frequency"), ("mode.param", "so_bond_layout"),
        ("eliashberg", "bond_coeff_tail"), ("eliashberg", "bond_precondition_atol"),
        ("eliashberg", "bond_precondition_dense_limit"),
        ("eliashberg", "bond_precondition_rtol"), ("eliashberg", "so_bond_layout"),
        ("eliashberg", "spin_free_tol"), ("file.input", "initial_mode"),
        ("file.input.interaction", "path_to_input"), ("file.output", "chi_full"),
        ("file.output", "eliashberg_bond_singlet"),
        ("file.output", "eliashberg_bond_triplet"),
        ("file.output", "eigenvalue_bond_singlet"),
        ("file.output", "eigenvalue_bond_triplet"),
        ("file.output", "gap_bond_singlet"), ("file.output", "gap_bond_triplet"),
    }

    def test_defaults_of_the_sources(self):
        """Every default written next to a lookup is the listed one."""
        constants, checked, needed = _constants(), set(), set()
        for table in _TABLE_NAMES:
            for program in PROGRAMS:
                for key, nodes in _table_reads(table, program).items():
                    spec = input_spec.find(table, key)
                    if spec is None or program not in spec.used_by or spec.kind == "table":
                        continue
                    listed = spec.for_program(program).default
                    for node in nodes:
                        if node is None:
                            continue
                        if _name(node) in constants and not isinstance(node, ast.Constant):
                            value = constants[_name(node)]
                        else:
                            try:
                                value = ast.literal_eval(node)
                            except ValueError:
                                continue
                        value = tuple(value) if isinstance(value, list) else value
                        case = (table, spec.name, program, value)
                        if value == listed and type(value) in (type(listed), int, float):
                            checked.add((table, spec.name))
                        elif case in self._OTHER:
                            needed.add(case)
                        else:
                            self.fail("[{}] {} of {}: the sources say {!r}, the list {!r}"
                                      .format(table, key, program, value, listed))
        self.assertEqual(needed, self._OTHER)
        unseen = {(spec.table, spec.name) for spec in KEYS
                  if any(spec.for_program(p).default not in (None, REQUIRED)
                         for p in spec.used_by)} - checked
        self.assertEqual(unseen, self._UNSEEN)

    def test_base_defaults(self):
        """UHFr and UHFk: PARAM_DEFAULTS."""
        from hwave.solver.base import PARAM_DEFAULTS
        for key, value in PARAM_DEFAULTS.items():
            spec = input_spec.find("mode.param", key)
            for program in spec.used_by & {"UHFr", "UHFk"}:
                listed = spec.for_program(program).default
                if key == "Nsite":              # 0 is refused
                    self.assertIs(listed, REQUIRED)
                elif key == "Ncond":            # 0 stands for "not given"
                    self.assertIsNone(listed)
                else:
                    self.assertEqual(listed, value, key)

    def test_flex_defaults(self):
        """What the parser of the FLEX keys returns for an empty table."""
        from hwave.solver.flex import FLEX
        parsed = FLEX._parse_flex_keys({"param": {}})
        # the default of a spin-orbital calculation is another one
        for name, value in (("longitudinal_bond_memory_cap_gb", 8.0),
                            ("longitudinal_bond_output_layout", "npz")):
            self.assertEqual(parsed.pop(name), value)
        for spec in input_spec.specs("mode.param", "FLEX"):
            if spec.name in parsed and spec.name != "so_bond_layout":
                self.assertEqual(spec.default, parsed[spec.name], spec.name)
        for name in ("flex_second_order", "flex_hartree_fock", "flex_guard_policy",
                     "flex_hf_double_counting", "flex_hf_density_tol"):
            self.assertIn(name, parsed)

    def test_other_defaults(self):
        import inspect
        from hwave.solver import base, bond_channels, flex, flex_bond, rpa
        from hwave.solver.eliashberg import band, config, static

        def default(table, key, program):
            return input_spec.find(table, key).for_program(program).default

        self.assertEqual(default("mode.param", "matsubara_frequency", "RPA"),
                         rpa.RPA._default_freq_range)
        self.assertEqual(default("mode.param", "matsubara_frequency", "FLEX"),
                         flex.FLEX._default_freq_range)
        self.assertEqual(default("mode.param", "flex_hf_density_tol", "FLEX"),
                         flex.FLEX._GUARD_DENSITY_TOL)
        for key, value in flex_bond._DEFAULT_FILES.items():
            self.assertEqual(default("file.output", key, "FLEX"), value)
        self.assertEqual(default("file.output", "scf_status", "UHFr"),
                         base.scf_status_file_name({}))
        self.assertEqual(default("eliashberg", "spin_free_tol", "hwave_sc"),
                         band.SPIN_FREE_ATOL)
        self.assertEqual(default("eliashberg", "solver_mode", "FLEX"),
                         static.IN_PROCESS_DEFAULT_SOLVER_MODE)
        self.assertEqual(default("eliashberg", "bond_coeff_tail", "hwave_sc"),
                         config._resolve_bond_coeff_tail({})[0])
        signature = inspect.signature(bond_channels.check_hermitian_preconditions)
        for name in ("atol", "rtol", "dense_limit"):
            self.assertEqual(default("eliashberg", "bond_precondition_" + name, "hwave_sc"),
                             signature.parameters[name].default)


class TestChoices(unittest.TestCase):
    def _equal(self, table, key, program, accepted):
        self.assertEqual(
            set(input_spec.find(table, key).for_program(program).choices),
            set(accepted), key)

    def test_constants_of_the_parsers(self):
        from hwave.solver import hf_double_counting, pair_space, so_bond
        from hwave.solver.eliashberg import bond_io
        from hwave.solver.flex import FLEX
        for key, accepted in (
                ("flex_second_order", FLEX._SECOND_ORDER_VALUES),
                ("flex_guard_policy", FLEX._GUARD_POLICIES),
                ("flex_pair_space", pair_space.MODES),
                ("flex_hf_double_counting", hf_double_counting.SCHEMES),
                ("longitudinal_bond_pairing", FLEX._PAIRING_VALUES),
                ("longitudinal_bond_output_layout", FLEX._BOND_OUTPUT_LAYOUTS),
                ("longitudinal_bond_store", FLEX._BOND_STORE_VALUES),
                ("so_bond_layout", so_bond.LAYOUT_KEY_VALUES)):
            self._equal("mode.param", key, "FLEX", accepted)
        for program in ("FLEX", "hwave_sc"):
            self._equal("eliashberg", "solver_mode", program, bond_io._SOLVER_MODES)
            self._equal("eliashberg", "eigenvalue_method", program,
                        bond_io._EIGENVALUE_METHODS)
        self._equal("eliashberg", "so_bond_layout", "hwave_sc", so_bond.LAYOUT_KEY_VALUES)

    def test_literals_of_the_parsers(self):
        """``if <variable> not in ("a", "b"): raise`` of the parser."""
        for table, key, program, source, variable in (
                ("mode", "calc_type", "RPA", "rpa.py", "calc_type"),
                ("mode.param", "mixing_scheme", "FLEX", "flex.py", "mixing_scheme"),
                ("mode.param", "matsubara_basis", "FLEX", "flex.py", "matsubara_basis"),
                ("mode.param", "sigma_init_on_error", "FLEX", "flex.py",
                 "sigma_init_on_error"),
                ("mode.param", "longitudinal_bond_guard_freqs", "FLEX", "flex.py", "gf"),
                ("mode.param", "longitudinal_bond_guard_exact", "FLEX", "flex.py", "ge"),
                ("eliashberg", "matsubara_basis", "FLEX", "eliashberg/bond_io.py", "mb"),
                ("eliashberg", "matsubara_basis", "hwave_sc", "eliashberg/dynamic.py",
                 "matsubara_basis"),
                ("eliashberg", "pairing_type", "hwave_sc", "eliashberg/eigen.py",
                 "pairing_type"),
                ("eliashberg", "frequency", "hwave_sc", "eliashberg/config.py", "freq"),
                ("eliashberg", "solver_mode", "hwave_sc", "so_pairing.py", "solver_mode"),
                ("eliashberg", "chi0q_mode", "hwave_sc", "so_pairing.py", "chi0q_mode")):
            accepted = []
            for node in ast.walk(_parse(os.path.join(_SRC, "solver", source))):
                if (isinstance(node, ast.Compare) and isinstance(node.ops[0], ast.NotIn)
                        and isinstance(node.comparators[0], (ast.Tuple, ast.List))):
                    names = {n.id if isinstance(n, ast.Name) else n.attr
                             for n in ast.walk(node.left)
                             if isinstance(n, (ast.Name, ast.Attribute))}
                    if variable in names:
                        accepted.append(ast.literal_eval(node.comparators[0]))
            with self.subTest(table=table, key=key):
                self.assertTrue(accepted)
                for names in accepted:
                    self._equal(table, key, program, names)

    def test_solver_modes(self):
        """The branches of qlms.run on the mode."""
        found = {node.comparators[0].value
                 for node in ast.walk(_parse(os.path.join(_SRC, "qlms.py")))
                 if isinstance(node, ast.Compare) and _name(node.left) == "mode"
                 and isinstance(node.ops[0], ast.Eq)}
        self.assertEqual(found, set(SOLVER_MODES))
        self._equal("mode", "mode", "RPA", SOLVER_MODES)

    def test_initial_gap(self):
        tree = _parse(os.path.join(_SRC, "solver", "eliashberg", "eigen.py"))
        table = next(node.value for node in ast.walk(tree) if isinstance(node, ast.Assign)
                     and _name(node.targets[0]) == "form_factors")
        names = {key.value for key in table.keys}
        self._equal("eliashberg", "init_gap", "hwave_sc", names | {"random"})
        self._equal("eliashberg", "init_gap", "FLEX", names | {"random"})

    def _strings_compared_with(self, path, function, variable):
        node = next(n for n in ast.walk(_parse(os.path.join(_SRC, path)))
                    if isinstance(n, ast.FunctionDef) and n.name == function)
        found = set()
        for test in ast.walk(node):
            if isinstance(test, ast.Compare) and _name(test.left) == variable:
                found |= {n.value for c in test.comparators for n in ast.walk(c)
                          if isinstance(n, ast.Constant) and isinstance(n.value, str)}
        return found

    def test_compared_words(self):
        """Parsers that compare the value with one word after the other."""
        for path, function, variable, key, program in (
                ("solver/base.py", "_round_to_int", "mode", "Ncond_round_mode", "UHFk"),
                ("solver/rpa.py", "_find_index_range", "freq_range",
                 "matsubara_frequency", "RPA")):
            self._equal("mode.param", key, program,
                        self._strings_compared_with(path, function, variable))
        self._equal("continuation", "spacing", "hwave_tsweep",
                    self._strings_compared_with("tsweep.py", "build_ladder", "spacing"))
        words = set()
        for node in ast.walk(_parse(os.path.join(_SRC, "solver", "uhfk.py"))):
            if isinstance(node, ast.Compare) and _name(node.left) == "initial_mode":
                words |= {n.value for n in ast.walk(node.comparators[0])
                          if isinstance(n, ast.Constant)}
        self._equal("file.input", "initial_mode", "UHFk", words)


def _documented(path):
    """``{table: names}`` of the items of a configuration reference: the list
    items ``- ``key`` `` (also ``- ``a``, ``b``,`` over several lines) below a
    title that names the table."""
    with open(path, encoding="utf-8") as f:
        lines = f.read().split("\n")
    found, table, more = {}, None, False
    for line, following in zip(lines, lines[1:] + [""]):
        if line and re.fullmatch(r"([=~^-])\1{3,}\s*", following):
            title = re.match(r"``([a-z.]+)``", line)
            table, more = title.group(1) if title else None, False
        elif line.startswith("- ``") or (more and line.startswith("  ``")):
            names = re.findall(r"``([A-Za-z0-9_]+)``", re.split(r"\s\(", line)[0])
            found.setdefault(table, set()).update(
                input_spec.canonical_name(table, name) or name for name in names)
            more = re.sub(r"[\\\s]+$", "", line)[-1] in ",、"
        else:
            more = False
    return found


class TestConfigurationReference(unittest.TestCase):
    def _references(self):
        for reference, programs in _REFERENCE_OF.items():
            for language in ("en", "ja"):
                path = os.path.join(_ROOT, "docs", language, "source", reference,
                                    "filespecification", "config", "index_config.rst")
                yield reference, programs, language, _documented(path)

    def test_every_key_is_documented(self):
        """Both languages; the gaps are listed in _UNDOCUMENTED, which must
        not name a documented key."""
        for reference, programs, language, documented in self._references():
            for table in TABLES:
                listed = {spec.name for spec in input_spec.specs(table)
                          if spec.used_by & set(programs) and spec.kind != "table"}
                with self.subTest(reference=reference, language=language, table=table):
                    self.assertEqual(listed - documented.get(table, set()),
                                     _UNDOCUMENTED[reference].get(table, set()))

    def test_every_documented_key_is_listed(self):
        for reference, programs, language, documented in self._references():
            self.assertLessEqual(set(documented), set(TABLES))
            for table, names in documented.items():
                listed = set(input_spec.key_names(table, programs))
                with self.subTest(reference=reference, language=language, table=table):
                    self.assertEqual(
                        names - listed,
                        _DOCUMENTED_NO_EFFECT.get(reference, {}).get(table, set()))


class TestKeySchema(unittest.TestCase):
    def test_modes(self):
        for mode in SOLVER_MODES + ("hwave_sc",):
            schema = key_schema(mode)
            for table in TABLES:
                self.assertEqual(set(schema.get(table, ())), _listed(table, mode))
            for table, keys in schema.items():
                for name, info in keys.items():
                    self.assertIsInstance(info, KeyInfo)
                    self.assertEqual((info.table, info.name), (table, name))
                    self.assertIsInstance(info.choices, tuple)

    def test_values_of_the_mode(self):
        self.assertEqual(key_schema("FLEX")["mode.param"]["IterationMax"].default, 100)
        self.assertEqual(key_schema("UHFk")["mode.param"]["IterationMax"].default, 20000)
        self.assertEqual(key_schema("FLEX")["mode"]["calc_type"].choices, ("ring",))
        info = key_schema("RPA")["mode.param"]["T"]
        self.assertEqual((info.required, info.default, info.open_minimum), (True, None, 0))
        self.assertFalse(key_schema("UHFr")["mode.param"]["T"].required)
        self.assertNotIn("Ncond", key_schema("hwave_sc")["mode.param"])

    def test_read_only(self):
        schema = key_schema("RPA")
        with self.assertRaises(TypeError):
            schema["mode"] = {}
        with self.assertRaises(TypeError):
            schema["mode"]["mode"] = None

    def test_unknown_mode(self):
        for mode in ("rpa", "SC", "hwave_dos", None):
            with self.subTest(mode=mode), self.assertRaisesRegex(
                    ValueError, "'UHFr', 'UHFk', 'RPA', 'FLEX', 'hwave_sc'"):
                key_schema(mode)


if __name__ == "__main__":
    unittest.main()
