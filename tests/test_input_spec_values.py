"""The values that ``hwave.input_spec`` lists against those the programs
accept (issue #376): every program is run on a chain of four sites, once per
key, value and path, with values at and just outside the listed bounds, the
choices, also in another case, and an unknown one.

``hwave`` checks the values against the list before its solver starts. Here
that check is left out of the runs, so that the list is compared with the
solvers, and is called by itself on the same inputs."""
import contextlib
import copy
import io
import logging
import os
import shutil
import tempfile
import unittest
import warnings
from unittest import mock
from importlib.util import find_spec

from hwave import input_spec, input_values

E, P, I = "eliashberg", "mode.param", "file.input.interaction"
_UHF, _PH = ("UHFr", "UHFk"), ("RPA", "FLEX")

#: The paths of [eliashberg] in hwave_sc. "st": static, "dyn": dynamic, "ir":
#: intermediate representation, "bond": off-site by bond, "so": spin-orbital.
_STATIC = ("st", "st_bond", "so_st", "so_st_bond")
_DYNAMIC = ("dyn", "dyn_ir", "dyn_bond", "so_dyn", "so_dyn_bond")

#: The paths that read a key and can be run here, by program. A path that
#: ignores a key accepts every value of it and says nothing.
_READ_BY = {
    ("mode", "calc_scheme"): {"RPA": ("plain",), "FLEX": ("plain",)},
    ("mode", "calc_type"): {"RPA": ("plain",), "FLEX": ("plain",)},
    ("mode", "enable_spin_orbital"): {
        "UHFk": ("plain", "so"), "RPA": ("plain", "so"), "FLEX": ("plain", "so"),
        "hwave_sc": ("st", "so_st")},
    ("mode", "flag_fock"): {"UHFr": ("plain",), "UHFk": ("plain",)},
    (P, "2Sz"): {"UHFr": ("plain",), "UHFk": ("plain",)},
    (P, "CellShape"): {"UHFk": ("plain",), "RPA": ("plain",), "FLEX": ("plain",),
                       "hwave_sc": _STATIC + _DYNAMIC},
    (P, "EPS"): {"UHFr": ("plain",), "UHFk": ("plain",), "FLEX": ("plain", "hf")},
    (P, "IterationMax"): {"UHFr": ("plain",), "UHFk": ("plain",), "FLEX": ("plain", "hf")},
    (P, "Mix"): {"UHFr": ("plain",), "UHFk": ("plain",), "FLEX": ("plain", "hf")},
    (P, "Ncond"): {"UHFr": ("plain", "sz"), "UHFk": ("plain", "sz"),
                   "RPA": ("plain", "so"), "FLEX": ("plain", "so")},
    (P, "Ncond_round_mode"): {"UHFr": ("filling_t",), "UHFk": ("filling_t",)},
    (P, "Nelec"): {"UHFr": ("plain",), "UHFk": ("plain",),
                   "RPA": ("plain",), "FLEX": ("plain",)},
    (P, "Nmat"): {"RPA": ("plain", "bond"), "FLEX": ("plain", "hf"),
                  "hwave_sc": _STATIC + ("so_dyn",)},
    (P, "Nsite"): {"UHFr": ("plain",)},
    (P, "RndSeed"): {"UHFr": ("plain",), "UHFk": ("random",)},
    (P, "SubShape"): {"UHFk": ("plain",), "RPA": ("plain",), "FLEX": ("plain",),
                      "hwave_sc": _STATIC + _DYNAMIC},
    (P, "T"): {"UHFr": ("plain",), "UHFk": ("plain",), "RPA": ("plain",),
               "FLEX": ("plain",), "hwave_sc": _STATIC + ("dyn", "so_dyn")},
    (P, "anderson_depth"): {"FLEX": ("anderson",)},
    (P, "fft_workers"): {"RPA": ("plain",), "FLEX": ("plain",), "hwave_sc": ("st",)},
    (P, "filling"): {"UHFr": ("filling",), "UHFk": ("filling",), "RPA": ("plain", "so"),
                     "FLEX": ("plain", "so"),
                     "hwave_sc": _STATIC + ("dyn_wmax", "so_dyn")},
    (P, "flex_guard_policy"): {"FLEX": ("hf",)},
    (P, "flex_hartree_fock"): {"FLEX": ("general",)},
    (P, "flex_hf_density_tol"): {"FLEX": ("hf",)},
    (P, "flex_hf_double_counting"): {"FLEX": ("hf",)},
    (P, "flex_pair_space"): {"FLEX": ("general",)},
    (P, "flex_second_order"): {"FLEX": ("hf",)},
    (P, "flex_sigma_hermitian_projection"): {"FLEX": ("plain",)},
    (P, "flex_stoner_cap"): {"FLEX": ("plain", "hf")},
    (P, "gpu"): {"RPA": ("plain",), "FLEX": ("plain",), "hwave_sc": ("st",)},
    (P, "gpu_required"): {"RPA": ("plain",), "FLEX": ("plain",), "hwave_sc": ("st",)},
    (P, "ir_tol"): {"FLEX": ("ir",)},
    (P, "ir_wmax"): {"FLEX": ("ir",)},
    (P, "longitudinal_bond_channels"): {"RPA": ("bond",), "FLEX": ("bond",)},
    (P, "longitudinal_bond_cond_tol"): {"FLEX": ("bond",)},
    (P, "longitudinal_bond_freq_batch"): {"FLEX": ("bond",)},
    (P, "longitudinal_bond_guard_exact"): {"FLEX": ("bond",)},
    (P, "longitudinal_bond_guard_freqs"): {"FLEX": ("bond",)},
    (P, "longitudinal_bond_half_grid"): {"FLEX": ("bond",)},
    (P, "longitudinal_bond_max_shells"): {"RPA": ("bond",), "FLEX": ("bond", "so_bond")},
    (P, "longitudinal_bond_memory_cap_gb"): {"RPA": ("bond",), "FLEX": ("bond", "so_bond")},
    (P, "longitudinal_bond_output_full"): {"FLEX": ("bond",)},
    (P, "longitudinal_bond_output_layout"): {"FLEX": ("bond", "so_bond")},
    (P, "longitudinal_bond_pairing"): {"FLEX": ("bond",)},
    (P, "longitudinal_bond_store"): {"FLEX": ("bond",)},
    (P, "matsubara_basis"): {"FLEX": ("ir",)},
    (P, "matsubara_frequency"): {"RPA": ("plain",), "FLEX": ("plain",)},
    (P, "mixing_scheme"): {"FLEX": ("plain",)},
    (P, "orbital_site"): {"RPA": ("plain",), "FLEX": ("plain",), "hwave_sc": ("st", "dyn")},
    (P, "sigma_init_on_error"): {"FLEX": ("plain",)},
    (P, "so_bond_layout"): {"FLEX": ("so_bond",)},
    (P, "spinful_vertex_exchange"): {"RPA": ("so",)},
    (P, "strict_hermite"): {"UHFr": ("plain",), "UHFk": ("plain",)},
    (P, "transverse_bond_channels"): {"RPA": ("ladder", "transverse")},
    (P, "transverse_bond_max_shells"): {"RPA": ("transverse",)},
    (P, "transverse_bond_memory_cap_gb"): {"RPA": ("transverse",)},
    (P, "trustme_interaction_range"): {"UHFr": ("plain",), "UHFk": ("plain",)},
    (P, "write_densified"): {"FLEX": ("ir",)},
    (E, "accept_up_block_only"): {"hwave_sc": ("dyn",)},
    (E, "alpha"): {"FLEX": ("pairing",)},
    (E, "bond_channels"): {"hwave_sc": ("st", "dyn", "so_st")},
    (E, "bond_diagnostics"): {"hwave_sc": ("st_bond",)},
    (E, "bond_max_shells"): {"hwave_sc": ("st_bond", "so_st_bond_onsite")},
    (E, "bond_memory_cap_gb"): {
        "FLEX": ("pairing",),
        "hwave_sc": ("st_bond", "dyn_bond", "so_st_bond", "so_dyn_bond")},
    (E, "bond_precondition_atol"): {"hwave_sc": ("st_bond",)},
    (E, "bond_precondition_dense_limit"): {"hwave_sc": ("st_bond",)},
    (E, "bond_precondition_rtol"): {"hwave_sc": ("st_bond",)},
    (E, "chi0q_mode"): {"hwave_sc": ("st", "dyn", "so_st", "so_dyn")},
    (E, "chi0q_tensor"): {"hwave_sc": ("st",)},
    (E, "convergence_tol"): {"FLEX": ("pairing",)},
    (E, "eigenvalue_method"): {"FLEX": ("pairing",),
                               "hwave_sc": ("st", "dyn", "dyn_bond", "so_st")},
    (E, "fft_workers"): {"FLEX": ("pairing",), "hwave_sc": ("dyn", "dyn_bond", "so_dyn")},
    (E, "frequency"): {"hwave_sc": ("st", "so_st")},
    (E, "g2_tail"): {"hwave_sc": ("st", "so_st")},
    (E, "gpu"): {"hwave_sc": ("st", "dyn", "so_dyn")},
    (E, "gpu_required"): {"hwave_sc": ("st", "dyn", "so_dyn")},
    (E, "init_gap"): {"FLEX": ("pairing",), "hwave_sc": ("st_both", "dyn_both")},
    (E, "ir_fit_tol"): {"FLEX": ("pairing_ir",), "hwave_sc": ("dyn_bond",)},
    (E, "ir_keep_static_chi"): {"FLEX": ("pairing",), "hwave_sc": ("dyn_ir",)},
    (E, "ir_tol"): {"FLEX": ("pairing_ir",), "hwave_sc": ("dyn_ir",)},
    (E, "ir_wmax"): {"FLEX": ("pairing_ir",), "hwave_sc": ("dyn_ir",)},
    (E, "matsubara_basis"): {"FLEX": ("pairing_ir",), "hwave_sc": ("dyn_ir",)},
    (E, "max_iter"): {"FLEX": ("pairing",), "hwave_sc": ("st_both", "dyn_both")},
    (E, "mem_limit_gb"): {"hwave_sc": ("dyn", "so_dyn")},
    (E, "num_eigenvalues"): {"FLEX": ("pairing",), "hwave_sc": ("st", "dyn", "so_st")},
    (E, "pairing_type"): {"hwave_sc": ("st", "dyn", "dyn_bond")},
    (E, "parity_leakage_tol"): {"FLEX": ("pairing",), "hwave_sc": ("dyn_bond",)},
    (E, "so_bond_layout"): {"hwave_sc": ("so_st_bond",)},
    (E, "solver_mode"): {"FLEX": ("pairing",), "hwave_sc": ("dyn_bond", "so_st")},
    (E, "spectral_shift"): {"FLEX": ("pairing",),
                            "hwave_sc": ("st", "dyn", "dyn_bond", "so_st", "so_st_bond")},
    (E, "spin_free_tol"): {"hwave_sc": ("st",)},
    (E, "zero_chi_c"): {"hwave_sc": ("dyn",)},
    (E, "zero_chi_s"): {"hwave_sc": ("dyn",)},
    ("file.input", "initial_mode"): {"UHFk": ("plain",)},
    ("file.output", "chi_full"): {"FLEX": ("plain",)},
    ("log", "print_level"): {"UHFr": ("plain",), "UHFk": ("plain",)},
    ("log", "print_step"): {"UHFr": ("plain",), "UHFk": ("plain",)},
}

#: Keys that are not tested here. [continuation]: test_continuation.
_UNCOVERED = {
    # hwave ends before any solver with another value
    ("mode", "mode"),
    # no bound and no choice; the value enters the calculation as it is
    (P, "coeff_extern"), (P, "coeff_tail"), (P, "ene_cutoff"), (P, "mu"),
    (P, "hermite_tolerance"), (E, "bond_coeff_tail"), (E, "sigma_shift"),
}
#: hwave_dos has no entry in _READ_BY: it needs the package libtetrabz.

#: Values besides those that _values() derives from an entry.
_EXTRA = {
    ("mode", "calc_type"): ("ring+ladder",),
    (P, "2Sz"): (-2, 2),
    (P, "CellShape"): (4, [4], [4, 1], [4, 1, 1], [4, 0, 1]),
    (P, "SubShape"): (1, [1], [1, 1], [1, 1, 1], [2, 1, 1], [0, 1, 1]),
    (P, "Nsite"): (5,),
    (P, "RndSeed"): (2**32,),
    (P, "Nmat"): (4,),
    (P, "matsubara_frequency"): (0, 7, [0], [0, 3], [3, 0, -1]),
    (P, "orbital_site"): ([0], [1]),
    (P, "fft_workers"): (0, -1),
    (P, "longitudinal_bond_memory_cap_gb"): (10**30,),
    (E, "fft_workers"): (0, -1),
}

#: Accepted by a program and not listed on purpose, as the comments of the
#: list say: a word that selects some branch instead of being refused, and
#: numbers that make no sense.
_NOT_LISTED = {
    (P, "EPS", "FLEX"): (-0.25,),
    (P, "Mix", "FLEX"): (-0.25, 1.25),
    ("mode", "calc_scheme", "RPA"): ("no-such-word",),
    (E, "chi0q_tensor", "hwave_sc"): ("no-such-word", "AUTO", "REDUCED"),
}

#: Listed, but refused by the paths above.
_LISTED_ONLY = {
    # "not given", so that filling is needed; with T > 0 filling = 0 fails
    (P, "Ncond", "UHFr"): (0,), (P, "Ncond", "UHFk"): (0,),
    (P, "Nelec", "UHFr"): (0,), (P, "Nelec", "UHFk"): (0,),
    # any_case holds for the other word, "none"
    (E, "spectral_shift", "FLEX"): ("AUTO",), (E, "spectral_shift", "hwave_sc"): ("AUTO",),
    # shorter than the interaction or the hopping files of the model
    (P, "Nsite", "UHFr"): (1, 3),
    # A list has three numbers, but one may do where a number may. The
    # shortest cell is too short for the bonds of the only solver of hwave_sc
    # that takes a number.
    (P, "CellShape", "UHFk"): ([1], [4], [4, 1]),
    (P, "SubShape", "UHFk"): ([1], [1, 1]),
    (P, "CellShape", "hwave_sc"): (1,),
    # the calculation needs an off-site interaction
    (P, "transverse_bond_max_shells", "RPA"): (0,),
    # needs gpu = true
    (P, "longitudinal_bond_store", "FLEX"): ("device", "DEVICE"),
    # needs the file of an earlier run
    (E, "chi0q_mode", "hwave_sc"): ("load",),
    # refused by the pairing step of FLEX only
    (E, "fft_workers", "FLEX"): (0,),
    # print_step = 0, which only UHFk with print_level = 0 accepts
    ("log", "print_step", "UHFr"): (0,), ("log", "print_step", "UHFk"): (0,),
}

#: Left out: the result depends on rounding errors.
_SKIPPED = {(E, "parity_leakage_tol"): (0,)}

#: Integer keys whose solvers refuse a floating-point number with an integral
#: value.
_NO_INTEGRAL_FLOAT = {
    (P, name) for name in (
        "CellShape", "SubShape", "IterationMax", "Nsite", "Nmat", "RndSeed",
        "longitudinal_bond_freq_batch", "longitudinal_bond_max_shells",
        "matsubara_frequency", "orbital_site", "transverse_bond_max_shells")}

#: What the switches of the solvers accept besides true and false: "yes", 1, an unknown word.
_STRICT, _WORDS, _NUMBERS, _ANY = "", "w", "wn", "wna"
_BOOLEANS = {
    ("mode", "enable_spin_orbital"): _NUMBERS,
    ("mode", "flag_fock"): _NUMBERS,
    ("mode", "flag_fock", "UHFr"): _ANY,
    (E, "ir_keep_static_chi", "FLEX"): _WORDS,
    (E, "ir_keep_static_chi", "hwave_sc"): _NUMBERS,
}
_BOOLEANS.update({(P, name): _ANY for name in (
    "gpu", "gpu_required", "write_densified", "strict_hermite", "trustme_interaction_range")})
_BOOLEANS.update({(E, name): _ANY for name in (
    "gpu", "gpu_required", "zero_chi_c", "zero_chi_s")})
_BOOLEANS.update({(E, name): _WORDS for name in ("bond_channels", "bond_diagnostics")})
_BOOLEANS[E, "g2_tail"] = _NUMBERS
_BOOLEANS[P, "flex_sigma_hermitian_projection"] = _NUMBERS
_BOOLEANS["file.output", "chi_full"] = _NUMBERS

#: The switches whose truth value is used: even "no" would mean true.
_TRUTH_VALUES = {"strict_hermite", "trustme_interaction_range", ("flag_fock", "UHFr")}

_HEADER = "=====\nN {}\n=====\n=====\n=====\n"


def _write_model(directory, spin_orbital):
    """A chain of four sites with one orbital, in both input formats."""
    norb = 2 if spin_orbital else 1

    def wannier(name, rows, norb):
        points = sorted({row[0] for row in rows})
        lines = ["x", str(norb), str(len(points)), " ".join("1" for _ in points)]
        for r in points:
            for a in range(1, norb + 1):
                for b in range(1, norb + 1):
                    value = sum(v for q, c, d, v in rows if (q, c, d) == (r, a, b))
                    lines.append("{} 0 0 {} {} {} 0".format(r, a, b, value))
        with open(os.path.join(directory, name), "w") as f:
            f.write("\n".join(lines) + "\n")

    wannier("transfer.dat", [(r, a, a, -1.0) for r in (1, -1) for a in range(1, norb + 1)],
            norb)
    wannier("intra.dat", [(0, 1, 1, 0.5)], 1)
    wannier("inter.dat", [(r, 1, 1, 0.1) for r in (1, -1)], 1)
    wannier("extern.dat", [(0, 1, 1, 1.0)], 1)
    with open(os.path.join(directory, "geometry.dat"), "w") as f:
        f.write("1 0 0\n0 1 0\n0 0 1\n{}\n".format(norb) + "0 0 0\n" * norb)
    hops = [(i, s, (i + d) % 4, s) for i in range(4) for d in (1, 3) for s in (0, 1)]
    with open(os.path.join(directory, "trans.def"), "w") as f:
        f.write(_HEADER.format(len(hops))
                + "".join("{} {} {} {} 1.0 0.0\n".format(*hop) for hop in hops))
    with open(os.path.join(directory, "intra.def"), "w") as f:
        f.write(_HEADER.format(4) + "".join("{} 1.0\n".format(i) for i in range(4)))


class _Runs:
    """The input of every path, below the directory ``root``."""

    def __init__(self, root):
        self.root = root
        for name in ("model", "model_so"):
            os.mkdir(os.path.join(root, name))
            _write_model(os.path.join(root, name), name == "model_so")
        general = {"calc_scheme": "general"}
        hf = {"flex_hartree_fock": True}
        bond = {"longitudinal_bond_channels": True}
        ir = {"matsubara_basis": "ir", "ir_wmax": 4.0}
        converge = {"IterationMax": 200, "EPS": 3}
        pairing = dict(hf, longitudinal_bond_pairing="singlet", **bond)
        pairing.update(converge)
        eli = {"num_eigenvalues": 2, "max_iter": 2, "solver_mode": "both"}
        self.inputs = {
            "UHFr": {
                "plain": self.solver("UHFr"),
                "sz": self.solver("UHFr", {"2Sz": 0}),
                "filling": self.solver("UHFr", {"T": 0.0, "Ncond": None, "filling": 0.5}),
                "filling_t": self.solver("UHFr", {"Ncond": None, "filling": 0.5})},
            "UHFk": {
                "plain": self.solver("UHFk"),
                "sz": self.solver("UHFk", {"2Sz": 0}),
                "so": self.solver("UHFk", so=True),
                "random": self.solver("UHFk", initial_mode="random"),
                "filling": self.solver("UHFk", {"T": 0.0, "Ncond": None, "filling": 0.5}),
                "filling_t": self.solver("UHFk", {"Ncond": None, "filling": 0.5})},
            "RPA": {
                "plain": self.solver("RPA"),
                "bond": self.solver("RPA", bond, general, inter=True),
                "transverse": self.solver(
                    "RPA", {"transverse_bond_channels": True, "coeff_extern": 0.01},
                    dict(general, calc_type="ring+ladder"), inter=True, extern=True),
                "ladder": self.solver(
                    "RPA", {"coeff_extern": 0.01},
                    dict(general, calc_type="ring+ladder"), extern=True),
                "so": self.solver("RPA", {}, general, so=True)},
            "FLEX": {
                "plain": self.solver("FLEX"),
                "anderson": self.solver("FLEX", {"mixing_scheme": "anderson"}),
                "general": self.solver("FLEX", {}, general),
                "hf": self.solver("FLEX", hf, general),
                "ir": self.solver("FLEX", dict(hf, Nmat=64, **ir), general),
                "bond": self.solver("FLEX", dict(hf, **bond), general, inter=True),
                "pairing": self.solver("FLEX", pairing, general, inter=True, eliashberg=eli),
                "pairing_ir": self.solver("FLEX", dict(pairing, Nmat=64), general, inter=True,
                                          eliashberg=dict(eli, **ir)),
                "so": self.solver("FLEX", hf, general, so=True),
                "so_bond": self.solver("FLEX", dict(hf, **bond), general, inter=True, so=True)},
            "hwave_sc": {
                "st": self.pairing(),
                "st_both": self.pairing(solver_mode="both"),
                "st_bond": self.pairing(bond_channels=True),
                "dyn": self.pairing("hf"),
                "dyn_both": self.pairing("hf", solver_mode="both"),
                "dyn_ir": self.pairing("ir", nmat=64, **ir),
                "dyn_wmax": self.pairing("ir", nmat=64, matsubara_basis="ir"),
                "dyn_bond": self.pairing("bond", bond_channels=True),
                "so_st": self.pairing(so=True),
                "so_st_bond": self.pairing(so=True, bond_channels=True),
                "so_st_bond_onsite": self.pairing(so=True, inter=False, bond_channels=True),
                "so_dyn": self.pairing(so=True, frequency="dynamic"),
                "so_dyn_bond": self.pairing(so=True, frequency="dynamic", bond_channels=True)}}
        # the FLEX results that the dynamic solvers of hwave_sc read
        for name in ("hf", "ir", "bond"):
            run = copy.deepcopy(self.inputs["FLEX"][name])
            run["mode"]["param"].update(converge)
            if name == "bond":
                run["mode"]["param"]["longitudinal_bond_output_full"] = True
            run["file"]["output"].update(
                path_to_output=os.path.join(root, "flex_" + name),
                green="green", chi0q="chi0q", chiq="chiq", sigma="sigma")
            error = self.error("FLEX", run)
            if error is not None:
                raise AssertionError("FLEX, {}: {}".format(name, error))

    def solver(self, mode, param=None, table=None, so=False, inter=False, extern=False,
               initial_mode=None, eliashberg=None):
        model = os.path.join(self.root, "model_so" if so else "model")
        if mode == "UHFr":
            values = {"Nsite": 4, "Ncond": 4, "T": 0.1, "IterationMax": 2}
            interaction = {"Trans": "trans.def", "CoulombIntra": "intra.def"}
        else:
            values = {"CellShape": [4, 1, 1], "SubShape": [1, 1, 1], "T": 0.5}
            values.update({"Ncond": 4} if mode == "UHFk" else {"filling": 0.4, "Nmat": 8})
            if mode != "RPA":
                values["IterationMax"] = 2
            interaction = {"path_to_input": model, "Geometry": "geometry.dat",
                           "Transfer": "transfer.dat", "CoulombIntra": "intra.dat"}
            if inter:
                interaction["CoulombInter"] = "inter.dat"
            if extern:
                interaction["Extern"] = "extern.dat"
        values.update(param or {})
        values = {key: value for key, value in values.items() if value is not None}
        run = {"log": {}, "mode": dict(table or {}, mode=mode, param=values),
               "file": {"input": {"path_to_input": model, "interaction": interaction},
                        "output": {"path_to_output": os.path.join(self.root, "output")}}}
        if so:
            run["mode"]["enable_spin_orbital"] = True
        if initial_mode is not None:
            run["file"]["input"]["initial_mode"] = initial_mode
        if eliashberg is not None:
            run["eliashberg"] = eliashberg
        return run

    def pairing(self, flex=None, so=False, nmat=8, inter=None, **eliashberg):
        if inter is None:
            inter = eliashberg.get("bond_channels", False)
        run = self.solver("RPA", {"Nmat": nmat}, so=so, inter=inter)
        run["eliashberg"] = {"num_eigenvalues": 2, "max_iter": 2, "chi0q_mode": "calc"}
        if flex is not None:
            run["eliashberg"].update(frequency="dynamic", chi0q_mode="flex")
            run["file"]["input"]["path_to_flex_output"] = os.path.join(
                self.root, "flex_" + flex)
        run["eliashberg"].update(eliashberg)
        return run

    def error(self, program, run):
        """None when ``program`` accepts the input ``run``, else its message."""
        from hwave import qlms
        from hwave.solver.eliashberg.static import calc_eliashberg
        output = os.path.join(self.root, "output")
        shutil.rmtree(output, ignore_errors=True)
        run = copy.deepcopy(run)
        text = io.StringIO()
        try:
            with contextlib.redirect_stdout(text), contextlib.redirect_stderr(text), \
                    warnings.catch_warnings():
                warnings.simplefilter("ignore")
                if program == "hwave_sc":
                    calc_eliashberg(run)
                else:
                    with mock.patch.object(input_values, "checked", input_spec.checked):
                        qlms.run(input_dict=run)
        except (Exception, SystemExit) as exc:
            return "{}: {}".format(type(exc).__name__, exc)
        # a failure of the pairing step does not end a FLEX run
        pairing = run["mode"]["param"].get("longitudinal_bond_pairing", "none")
        if program == "FLEX" and "eliashberg" in run and pairing != "none" and \
                not os.path.exists(os.path.join(output, "gap_bond_singlet.dat")):
            return "no pairing results"
        return None

    def with_value(self, program, path, table, key, value):
        """The input of ``path`` with ``value`` for ``key``."""
        run = copy.deepcopy(self.inputs[program][path])
        entries = run
        for name in table.split("."):
            entries = entries.setdefault(name, {})
        if key in ("Ncond", "Nelec", "filling"):    # one of them at a time
            for name in ("Ncond", "Nelec", "filling"):
                entries.pop(name, None)
        # both shapes must have the same length, a number counting as one
        if program in _PH and key in ("CellShape", "SubShape"):
            length = len(value) if isinstance(value, list) else 1
            entries["CellShape"] = [12, 1, 1][:length]
            entries["SubShape"] = [1, 1, 1][:length]
        entries[key] = value
        return run

    def accepting(self, program, table, key, value):
        """The paths that accept ``value``, and the messages of the others."""
        paths, messages = [], []
        for path in _READ_BY[table, key][program]:
            message = self.error(program, self.with_value(program, path, table, key, value))
            if message is None:
                paths.append(path)
            else:
                messages.append("{}: {}".format(path, message[:200]))
        return paths, messages

    def refused(self, program, table, key, value):
        """The paths for which the check of ``hwave`` refuses this ``value``,
        under whatever key."""
        paths = []
        for path in _READ_BY[table, key][program]:
            run = self.with_value(program, path, table, key, value)
            findings = input_values.check_settings(run, "hwave")[1]
            if any(f.level == "error" for f in findings):
                paths.append(path)
        return paths


def _allows(spec, value):
    """Whether the entry ``spec`` of one program allows ``value``."""
    kinds = spec.kind.split("|")
    if isinstance(value, str):
        return "str" in kinds and (value in spec.choices or bool(
            spec.any_case and value.lower() in [c.lower() for c in spec.choices]))
    if isinstance(value, list):
        if "float_list" in kinds:
            return all(_allows(input_spec.replace(spec, kind="float"), v) for v in value)
        return "int_list" in kinds and all(
            _allows(input_spec.replace(spec, kind="int"), v) for v in value)
    if not (("float" in kinds) or ("int" in kinds and value == int(value))):
        return False
    return ((spec.minimum is None or value >= spec.minimum)
            and (spec.maximum is None or value <= spec.maximum)
            and (spec.open_minimum is None or value > spec.open_minimum)
            and (spec.open_maximum is None or value < spec.open_maximum))


def _values(spec):
    """Values at and just outside the bounds, every choice, two choices in
    another case, and an unknown one."""
    kinds, values = spec.kind.split("|"), []
    if "int" in kinds or "float" in kinds:
        step = 0.25 if "float" in kinds else 1
        for low, high in ((spec.minimum, spec.maximum),
                          (spec.open_minimum, spec.open_maximum)):
            if low is not None:
                values += [low, low - step, low + 2 * step]
            if high is not None:
                values += [high, high + step, high - 2 * step]
        if spec.minimum is None and spec.open_minimum is None and not spec.choices:
            values.append(-1)
        if "int" in kinds:
            values.append(1.5)
    if spec.choices:
        values += [spec.choices[0].upper(), spec.choices[-1].upper(), "no-such-word"]
        # those of the other programs too
        entry = input_spec.find(spec.table, spec.name)
        for program in entry.used_by:
            values += entry.for_program(program).choices
    if "int_list" in kinds:
        values += [[spec.minimum], [spec.minimum - 1]] if spec.minimum is not None else []
    values += _EXTRA.get((spec.table, spec.name), ())
    skipped = _SKIPPED.get((spec.table, spec.name), ())
    return [value for i, value in enumerate(values) if value not in skipped
            and (value, type(value)) not in [(v, type(v)) for v in values[:i]]]


@unittest.skipUnless(find_spec("sparse_ir"), "sparse-ir not installed")
class TestValues(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.addClassCleanup(logging.disable, logging.root.manager.disable)
        logging.disable(logging.CRITICAL)
        root = tempfile.mkdtemp(prefix="hwave_input_spec_")
        cls.addClassCleanup(shutil.rmtree, root, ignore_errors=True)
        cls.runs = _Runs(root)

    def test_paths(self):
        """Every path runs as it is, so that a refusal below is due to the
        value; and every path is used."""
        used = {(program, path) for programs in _READ_BY.values()
                for program, paths in programs.items() for path in paths}
        existing = {(program, path) for program, paths in self.runs.inputs.items()
                    for path in paths}
        self.assertEqual(used, existing)
        for program, path in sorted(existing):
            with self.subTest(program=program, path=path):
                run = self.runs.inputs[program][path]
                self.assertIsNone(self.runs.error(program, run))
                if program != "hwave_sc":
                    self.assertEqual(input_values.check_settings(run, "hwave"), (run, []))

    def test_covered_keys(self):
        """Every key but the names of files and tables is tested or named in
        _UNCOVERED."""
        left = {
            # hwave_sc does not check the value
            (E, "alpha"): {"hwave_sc"}, (E, "convergence_tol"): {"hwave_sc"},
            # see test_booleans
            (P, "spinful_vertex_exchange"): {"FLEX", "hwave_sc"}}
        for spec in input_spec.KEYS:
            if spec.kind in ("path", "table") or spec.table == "continuation":
                continue
            case = (spec.table, spec.name)
            with self.subTest(key=case):
                if case in _UNCOVERED:
                    self.assertNotIn(case, _READ_BY)
                    continue
                tested = set(_READ_BY.get(case, ()))
                self.assertEqual(tested, set(spec.used_by) - {"hwave_dos"}
                                 - left.get(case, set()))

    def test_numbers_and_choices(self):
        used = set()
        for (table, key), programs in _READ_BY.items():
            for program in programs:
                spec = input_spec.find(table, key).for_program(program)
                for value in _values(spec):
                    case = (table, key, program)
                    listed = _allows(spec, value)
                    paths, messages = self.runs.accepting(program, table, key, value)
                    with self.subTest(table=table, key=key, program=program, value=value):
                        if value in _NOT_LISTED.get(case, ()):
                            used.add(case)
                            self.assertFalse(listed)
                            self.assertTrue(paths, messages)
                        elif value in _LISTED_ONLY.get(case, ()):
                            self.assertTrue(listed)
                            self.assertFalse(paths)
                        elif listed:
                            self.assertTrue(paths, messages)
                        else:
                            self.assertFalse(paths)
                        if program == "hwave_sc" or table == E:    # not checked there
                            continue
                        refused = self.runs.refused(program, table, key, value)
                        if not listed:
                            self.assertEqual(refused, list(programs[program]))
                        else:    # nothing that the solver takes is refused
                            self.assertEqual(set(refused) & set(paths), set())
        self.assertEqual(used, set(_NOT_LISTED))

    def test_integral_floats(self):
        """An integer written as 4.0, see the docstring of the list."""
        for (table, key), programs in _READ_BY.items():
            for program in programs:
                spec = input_spec.find(table, key).for_program(program)
                kinds = spec.kind.split("|")
                if "float" in kinds or not {"int", "int_list"} & set(kinds):
                    continue
                run = self.runs.inputs[program][programs[program][0]]
                value = run
                for name in table.split("."):
                    value = value.get(name, {})
                value = value.get(key, 2)
                if "int" not in kinds and not isinstance(value, list):
                    value = [value]
                value = [float(v) for v in value] if isinstance(value, list) else float(value)
                paths, messages = self.runs.accepting(program, table, key, value)
                with self.subTest(table=table, key=key, program=program, value=value):
                    self.assertTrue(_allows(spec, value))
                    if (table, key) in _NO_INTEGRAL_FLOAT:
                        self.assertNotIn(programs[program][0], paths)
                    else:
                        self.assertTrue(paths, messages)
                    if program != "hwave_sc" and table != E:
                        self.assertEqual(self.runs.refused(program, table, key, value), [])
                        # the solver takes what the check makes of it
                        for path in {programs[program][0], *paths}:
                            tables, _ = input_values.check_settings(
                                self.runs.with_value(program, path, table, key, value), "hwave")
                            self.assertIsNone(self.runs.error(program, tables), path)

    def test_booleans(self):
        """True and false for every switch, and what else it accepts."""
        for program, path in (("FLEX", "so"), ("hwave_sc", "so_st")):
            for value, accepted in ((True, True), (False, False)):
                with self.subTest(key="spinful_vertex_exchange", program=program, value=value):
                    run = self.runs.with_value(program, path, P, "spinful_vertex_exchange", value)
                    self.assertEqual(self.runs.error(program, run) is None, accepted)
        for (table, key), programs in _READ_BY.items():
            if input_spec.find(table, key).kind != "bool":
                continue
            for program in programs:
                accepted = _BOOLEANS.get((table, key, program),
                                         _BOOLEANS.get((table, key), _STRICT))
                for value, expected in ((False, True), (True, True), ("yes", "w" in accepted),
                                        (1, "n" in accepted), ("no-such-word", "a" in accepted)):
                    paths, messages = self.runs.accepting(program, table, key, value)
                    with self.subTest(table=table, key=key, program=program, value=value):
                        self.assertEqual(bool(paths), expected, messages)
                        # a word only where the solver knows it as a word
                        if program == "hwave_sc" or table == E:
                            continue
                        if value != "no-such-word":
                            if value == "yes" and (key in _TRUTH_VALUES or
                                                   (key, program) in _TRUTH_VALUES):
                                expected = False
                        else:
                            expected = False
                        self.assertEqual(
                            self.runs.refused(program, table, key, value),
                            [] if expected else list(_READ_BY[table, key][program]))

    def test_continuation(self):
        from hwave.tsweep import build_ladder
        ladder = {"T_start": 0.2, "T_stop": 0.1, "num": 2}
        # accepted: the resulting temperatures
        for key, cases in {
                "num": ((1, [0.2]), (0, None), (1.5, [0.2]), (2.0, [0.2, 0.1])),
                "spacing": (("linear", [0.2, 0.1]), ("log", [0.2, 0.1]), ("LOG", None),
                            ("no-such-word", None)),
                "T_start": ((0.3, [0.3, 0.1]),), "T_stop": ((0.05, [0.2, 0.05]),),
                "temperatures": (([0.5, 0.4, 0.3], [0.5, 0.4, 0.3]),)}.items():
            spec = input_spec.find("continuation", key).for_program("hwave_tsweep")
            for value, expected in cases:
                with self.subTest(key=key, value=value):
                    self.assertEqual(_allows(spec, value), expected is not None)
                    if expected is not None:
                        got = build_ladder(dict(ladder, **{key: value}))
                        self.assertEqual(len(got), len(expected))
                        for a, b in zip(got, expected):
                            self.assertAlmostEqual(a, b)
                    else:
                        with self.assertRaises(ValueError):
                            build_ladder(dict(ladder, **{key: value}))

    def test_keys_that_must_be_given(self):
        """Transfer: RPA and FLEX can take the one-body terms from trans_mod."""
        for program, path in (("UHFk", "plain"), ("RPA", "plain"), ("FLEX", "plain"),
                              ("hwave_sc", "st")):
            for table, key in ((I, "Transfer"), (I, "Geometry"), (P, "CellShape"), (P, "T")):
                if (program, key) == ("UHFk", "T"):
                    continue
                with self.subTest(program=program, key=key):
                    run = copy.deepcopy(self.runs.inputs[program][path])
                    entries = run
                    for name in table.split("."):
                        entries = entries[name]
                    del entries[key]
                    self.assertIsNotNone(self.runs.error(program, run))
                    if key == "Transfer":
                        listed = input_spec.find(table, key).for_program(program).default
                        self.assertEqual(listed is input_spec.REQUIRED,
                                         program in ("UHFk", "hwave_sc"))
        run = copy.deepcopy(self.runs.inputs["UHFk"]["plain"])
        run["file"]["output"]["rpa"] = "one_body"
        model = os.path.join(self.runs.root, "model")
        run["file"]["output"]["path_to_output"] = model
        self.assertIsNone(self.runs.error("UHFk", run))
        for program, accepted in (("RPA", True), ("FLEX", True), ("hwave_sc", False)):
            run = copy.deepcopy(self.runs.inputs[program]["st" if program == "hwave_sc"
                                                          else "plain"])
            run["file"]["input"]["trans_mod"] = "one_body.npz"
            del run["file"]["input"]["interaction"]["Transfer"]
            with self.subTest(program=program, trans_mod=True):
                self.assertEqual(self.runs.error(program, run) is None, accepted)


if __name__ == "__main__":
    unittest.main()
