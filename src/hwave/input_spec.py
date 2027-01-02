"""The keys of the TOML input files, one entry per key.

:data:`KEYS` lists every key that ``hwave`` (UHFr, UHFk, RPA, FLEX),
``hwave_sc``, ``hwave_dos`` and ``hwave_tsweep`` read, with its type, its
accepted values, its default and the programs that use it (GitHub issue
#376). A new option must be added here; ``tests/test_input_spec.py`` compares
the list with the sources. :mod:`hwave.input_values` checks the values of an
input of ``hwave`` against it before the solver starts.

What the list says and does not say:

* A program has several paths (static and dynamic, by bond, spin-orbital, ...),
  and they do not check values alike. For one program an entry allows every
  value that at least one path that reads the key accepts, so that a check
  against the list refuses nothing that works. What a single path refuses stays
  in that solver, and a comment here says so. Some values that a solver alone
  would take are left out on purpose: values that pass only because
  ``trustme_interaction_range`` relaxes a check, values out of range that the
  run does not use (ir_tol = 1 on uniform frequencies), a Mix outside 0 ... 1
  and a negative EPS in FLEX, and a fractional Nmat, which the dynamic
  spin-orbital solver of hwave_sc cuts to an integer.
* Some values are accepted by a solver although they are of the wrong type, or
  are read as another value: numbers and booleans in quotes, any string where
  its truth value is used, a word outside ``choices`` that selects some
  branch. They are not in ``kind`` and ``choices``; a comment names them.
* A floating-point number with an integral value (``4.0``) counts as an
  integer for ``"int"``, although several solvers refuse it (IterationMax,
  Nsite, RndSeed, Nmat, the shapes, the shell limits of ``[mode.param]``,
  matsubara_frequency and orbital_site); ``hwave`` converts it before its
  solver starts. A list of integers follows the same rule.
* ``used_by`` names the programs whose run the key can change. A program that
  reads a key only to store it, or to warn that it has no effect, is not named.
* An entry describes one key. Rules between keys ("exactly one of ``mu``,
  ``Ncond`` and ``filling``") are not expressed here; they are code.
* ``hwave_tsweep`` is named for ``[continuation]`` only. It hands every other
  table on to FLEX and hwave_sc. Before that it asks for CellShape, Nmat and
  exactly one of filling and Ncond in ``[mode.param]``; Nelec and mu do not count.
* The defaults are documentation: each solver keeps its own.
* The programs find sections and keys in any case: each passes its input through
  :func:`normalise`, which writes them in the spelling of this list.

Only the standard library is imported: the solvers import this module.
"""
import contextlib
import difflib
import logging
import sys
from collections.abc import Mapping
from dataclasses import dataclass, replace
from types import MappingProxyType
from typing import Any, FrozenSet, Optional, Union


class _Required:
    """The type of :data:`REQUIRED`."""

    def __repr__(self):
        return "REQUIRED"


#: ``default`` of a key that must be given.
REQUIRED = _Required()

#: The programs; the first four are the values of ``[mode] mode``.
SOLVER_MODES = ("UHFr", "UHFk", "RPA", "FLEX")
PROGRAMS = SOLVER_MODES + ("hwave_sc", "hwave_dos", "hwave_tsweep")

#: The values of ``KeySpec.kind``. Alternatives are joined with ``|``.
KINDS = ("bool", "int", "float", "str", "path", "int_list", "float_list", "table")

#: The fields of :class:`KeySpec` that may differ between programs.
_PER_PROGRAM = ("kind", "choices", "minimum", "maximum", "open_minimum",
                "open_maximum", "default", "any_case")


@dataclass(frozen=True)
class KeySpec:
    """One key of an input table.

    ``kind``, ``choices``, the bounds, ``default`` and ``any_case`` are either
    one value for all programs or a mapping from every program in ``used_by``
    to its value; :meth:`for_program` picks one.
    """
    #: canonical spelling
    name: str
    #: the table, e.g. ``"mode.param"``
    table: str
    #: names from :data:`PROGRAMS`
    used_by: FrozenSet[str]
    #: from :data:`KINDS`, e.g. ``"int"`` or ``"int|str"``
    kind: Union[str, Mapping]
    #: one English sentence
    doc: str
    #: the accepted strings; empty when any string (or none) is accepted
    choices: Union[tuple, Mapping] = ()
    #: inclusive bounds of a number, or of each number of a list
    minimum: Any = None
    maximum: Any = None
    #: exclusive bounds
    open_minimum: Any = None
    open_maximum: Any = None
    #: :data:`REQUIRED`, or None for "not set" (``doc`` says what follows)
    default: Any = None
    unit: str = ""
    #: the key this one is another name of
    alias_of: Optional[str] = None
    #: at least one path accepts ``choices`` in any case
    any_case: Union[bool, Mapping] = False

    def __post_init__(self):
        if not self.used_by or not self.used_by <= set(PROGRAMS):
            raise ValueError("[{}] {}: unknown program in {}".format(
                self.table, self.name, sorted(self.used_by)))
        kinds = self.kind.values() if isinstance(self.kind, Mapping) else (self.kind,)
        for kind in kinds:
            if not set(kind.split("|")) <= set(KINDS):
                raise ValueError("[{}] {}: unknown kind {!r}".format(
                    self.table, self.name, kind))
        for field in _PER_PROGRAM:
            value = getattr(self, field)
            if isinstance(value, Mapping):
                if set(value) != self.used_by:
                    raise ValueError("[{}] {}: {} must name the programs {}".format(
                        self.table, self.name, field, sorted(self.used_by)))
                object.__setattr__(self, field, MappingProxyType(dict(value)))

    def for_program(self, program):
        """This entry with the values of ``program``: no field is a mapping."""
        if program not in self.used_by:
            raise ValueError("[{}] {} is not used by {}".format(
                self.table, self.name, program))
        return replace(self, **{
            field: getattr(self, field)[program] for field in _PER_PROGRAM
            if isinstance(getattr(self, field), Mapping)})


_UHFR = ("UHFr",)
_UHFK = ("UHFk",)
_UHF = ("UHFr", "UHFk")
_RPA = ("RPA",)
_FLEX = ("FLEX",)
_PH = ("RPA", "FLEX")
_SC = ("hwave_sc",)
_DOS = ("hwave_dos",)
_SWEEP = ("hwave_tsweep",)
_KSPACE = ("UHFk",) + _PH + _SC


def _table(table):
    """A constructor of the entries of ``table``."""
    def key(name, used_by, kind, doc, **fields):
        return KeySpec(name, table, frozenset(used_by), kind, doc, **fields)
    return key


def _by(*groups):
    """``_by((programs, value), ...)``: a value per program."""
    return {program: value for programs, value in groups for program in programs}


# The comments on values describe the solvers. Of these values, the check of
# hwave (hwave.input_values) lets only those pass that are listed, and for the
# switches the words and numbers named there.

# ---------------------------------------------------------------- [mode]
# flag_fock: UHFk also accepts 0/1 and words such as "true" and "off" (with a
# warning), UHFr uses the truth value of whatever is given.
_key = _table("mode")
_MODE = (
    _key("mode", SOLVER_MODES, "str", "The solver that hwave runs.",
         choices=SOLVER_MODES, default=REQUIRED),
    _key("param", SOLVER_MODES + _SC + _DOS, "table", "The table of the solver parameters."),
    # another string is not refused, and "squashed" is refused as removed
    _key("calc_scheme", _PH, "str",
         "The index structure of the susceptibility matrices.",
         choices=("auto", "general", "reduced"), any_case=True, default="auto"),
    _key("calc_type", _PH, "str",
         "Whether ladder diagrams are added to the ring diagrams.",
         choices=_by((_RPA, ("ring", "ring+ladder")), (_FLEX, ("ring",))),
         default="ring"),
    _key("enable_spin_orbital", _KSPACE, "bool",
         "Whether the orbital indices of the input files include the spin.",
         default=False),
    _key("flag_fock", _UHF, "bool", "Whether the Fock term is included.",
         default=True),
)

# ---------------------------------------------------------- [mode.param]
# Booleans: gpu, gpu_required and write_densified also accept 0/1 and any
# string (an unknown word is false), flex_sigma_hermitian_projection 0/1 and
# words such as "true" and "off"; strict_hermite and trustme_interaction_range
# use the truth value of whatever is given; the others accept true and false
# only.
# trustme_interaction_range = true turns the range checks of T, IterationMax,
# Mix and EPS in UHFr and UHFk into warnings, so that values outside the bounds
# below are used.
# hwave_tsweep: see the module docstring for CellShape, Nmat, filling, Ncond.
_key = _table("mode.param")
_PARAM = (
    _key("2Sz", _UHF, "int|str",
         "Twice the total Sz; \"free\", like no value, leaves Sz free.",
         choices=("free",)),
    # UHFk and hwave_dos: a list of three; the others complete a shorter list
    # with 1 (in RPA and FLEX both shapes must have the same length). RPA and
    # FLEX, and in hwave_sc the dynamic spin-orbital solver by bond only, take a
    # number as a list of one.
    _key("CellShape", _KSPACE + _DOS,
         _by((_UHFK + _DOS, "int_list"), (_PH + _SC, "int|int_list")),
         "The numbers of unit cells along the three directions.",
         minimum=1, default=REQUIRED),
    # FLEX: a float below 1 is the threshold itself. UHFr and UHFk refuse a
    # value so large that 10^(-EPS) is 0. The solver of FLEX takes a negative
    # value.
    _key("EPS", _UHF + _FLEX, "int|float",
         "The convergence threshold is 10^(-EPS).", minimum=0, default=6),
    _key("IterationMax", _UHF + _FLEX, "int",
         "The largest number of self-consistency steps.",
         minimum=0, default=_by((_UHF, 20000), (_FLEX, 100))),
    # the solver of FLEX does not check the range
    _key("Mix", _UHF + _FLEX, "float",
         "The weight of the new solution in the update.",
         minimum=0.0, maximum=1.0,
         default=_by((_UHF, 0.5), (_FLEX, 0.2))),
    # UHFr and UHFk treat 0 as "not given", and take a fractional number with
    # T > 0 and without 2Sz only
    _key("Ncond", SOLVER_MODES, "int|float", "The number of electrons.",
         minimum=_by((_UHF, 0), (_PH, None)),
         open_minimum=_by((_UHF, None), (_PH, 0))),
    _key("Ncond_round_mode", _UHF, "str",
         "How the electron number that filling gives is made an integer.",
         choices=("as-is", "round", "round-up", "round-down", "round-to-zero",
                  "round-off", "strict", "exact"),
         any_case=True, default="strict"),
    _key("Nelec", SOLVER_MODES, "int|float", "The number of electrons.",
         minimum=_by((_UHF, 0), (_PH, None)),
         open_minimum=_by((_UHF, None), (_PH, 0)), alias_of="Ncond"),
    # an even number; FLEX with matsubara_basis = "ir" needs enough frequencies
    # for the fit
    _key("Nmat", _PH + _SC, "int", "The number of Matsubara frequencies.",
         minimum=2, default=1024),
    _key("Nsite", _UHFR, "int", "The number of sites.",
         minimum=1, default=REQUIRED),
    # UHFk uses it for a random initial state only
    _key("RndSeed", _UHF, "int", "The seed of the random initial state.",
         minimum=0, maximum=2**32 - 1, default=1234),
    # It must divide CellShape. UHFk and hwave_dos: a list of three; RPA and
    # FLEX: as many numbers as CellShape has in the input (three when SubShape
    # is not given), and off-site by bond, flex_hartree_fock and the
    # intermediate representation refuse a sublattice. hwave_sc has no
    # sublattices, so that the default is refused unless CellShape is 1.
    _key("SubShape", _KSPACE + _DOS,
         _by((_UHFK + _SC + _DOS, "int_list"), (_PH, "int|int_list")),
         "The shape of the sublattice, CellShape by default; hwave_sc accepts "
         "[1, 1, 1] only.", minimum=1,
         maximum=_by((_UHFK + _PH + _DOS, None), (_SC, 1))),
    _key("T", SOLVER_MODES + _SC, "float", "The temperature.",
         minimum=_by((_UHF, 0), (_PH + _SC, None)),
         open_minimum=_by((_UHF, None), (_PH + _SC, 0)),
         default=_by((_UHF, 0.0), (_PH + _SC, REQUIRED))),
    # truncated to an integer; 0 and less act like 1; also a string holding an
    # integer
    _key("anderson_depth", _FLEX, "int|float",
         "The number of previous steps the Anderson mixing uses.", default=5),
    _key("coeff_extern", _PH + _SC, "float",
         "The factor of the external field read from Extern.", default=0.0),
    _key("coeff_tail", _PH + _SC, "float",
         "The coefficient of the 1/(i omega) tail subtracted from the Green function.",
         default=0.0),
    _key("ene_cutoff", SOLVER_MODES + _SC, "float",
         "The largest exponent used in the Fermi function.", default=100.0),
    # also a string holding an integer; 0 is serial like 1, and -k means all
    # but k-1 of the cores, with k not larger than their number
    _key("fft_workers", _PH + _SC, "int",
         "The number of threads of the Fourier transforms; -1 means all cores.",
         default=1),
    # UHFr and UHFk: 0 with T = 0 only. The dynamic solvers of hwave_sc do not
    # use the value when the chemical potential comes from the archive.
    _key("filling", SOLVER_MODES + _SC, "float",
         "The number of electrons divided by the number of states.",
         minimum=_by((_UHF, 0.0), (_PH + _SC, None)),
         maximum=_by((_UHF, 1.0), (_PH + _SC, None)),
         open_minimum=_by((_UHF, None), (_PH + _SC, 0.0)),
         open_maximum=_by((_UHF, None), (_PH + _SC, 1.0))),
    _key("flex_guard_policy", _FLEX, "str",
         "What happens when a consistency check of the off-site calculation fails.",
         choices=("refuse", "warn"), any_case=True, default="refuse"),
    _key("flex_hartree_fock", _FLEX, "bool",
         "Whether the Hartree-Fock self-energy is calculated self-consistently.",
         default=False),
    _key("flex_hf_density_tol", _FLEX, "float",
         "The tolerance of the density check of the Hartree-Fock term.",
         open_minimum=0, default=1.0e-8),
    _key("flex_hf_double_counting", _FLEX, "str",
         "The double-counting correction of the Hartree-Fock term.",
         choices=("none", "fll_noninteracting"), any_case=True, default="none"),
    _key("flex_pair_space", _FLEX, "str",
         "The set of orbital pairs of the general scheme.",
         choices=("auto", "full"), any_case=True, default="auto"),
    _key("flex_second_order", _FLEX, "str",
         "The treatment of the second-order self-energy.",
         choices=("local",), any_case=True, default="local"),
    _key("flex_sigma_hermitian_projection", _FLEX, "bool",
         "Whether Sigma(-i omega) = Sigma(i omega)^dagger is enforced at every step.",
         default=True),
    _key("flex_stoner_cap", _FLEX, "float",
         "The Stoner factor above which the interaction is weakened during the "
         "iteration; never weakened by default.",
         open_minimum=0, open_maximum=1),
    _key("gpu", _PH + _SC, "bool", "Whether a GPU is used.", default=False),
    _key("gpu_required", _PH + _SC, "bool",
         "Whether a missing GPU is an error instead of a fall back to the CPU.",
         default=False),
    _key("hermite_tolerance", _UHF, "float",
         "The tolerance of the Hermiticity check of the input.", default=1.0e-8),
    # ir_tol and ir_wmax are checked with matsubara_basis = "ir" only
    _key("ir_tol", _FLEX, "float",
         "The accuracy of the intermediate-representation basis.",
         open_minimum=0, open_maximum=1, default=1.0e-8),
    _key("ir_wmax", _FLEX, "float",
         "The energy cutoff of the intermediate-representation basis, "
         "estimated by default.", open_minimum=0),
    _key("longitudinal_bond_channels", _PH, "bool",
         "Whether off-site interactions enter the longitudinal channel by bond.",
         default=False),
    _key("longitudinal_bond_cond_tol", _FLEX, "float",
         "The smallest reciprocal condition number accepted in the bond equations.",
         open_minimum=0, open_maximum=1, default=1.0e-3),
    _key("longitudinal_bond_freq_batch", _FLEX, "int",
         "The number of frequencies solved together, chosen from the memory "
         "limit by default (at most Nmat).", minimum=1),
    _key("longitudinal_bond_guard_exact", _FLEX, "str",
         "Whether the condition numbers are always calculated exactly or only "
         "where the estimate does not decide.",
         choices=("decide", "always"), any_case=True, default="decide"),
    _key("longitudinal_bond_guard_freqs", _FLEX, "str",
         "The bosonic frequencies whose condition numbers are checked.",
         choices=("all", "static"), any_case=True, default="all"),
    _key("longitudinal_bond_half_grid", _FLEX, "bool",
         "Whether only half of the bosonic frequencies is calculated.",
         default=False),
    _key("longitudinal_bond_max_shells", _PH, "int",
         "The largest number of neighbour shells, no limit by default.", minimum=1),
    # FLEX: 0 is accepted in spin-orbital calculations only
    _key("longitudinal_bond_memory_cap_gb", _PH, "float",
         "The memory limit of the bond matrices, 8 by default; in spin-orbital "
         "FLEX 0.8 times the available memory by default, and 0 removes it.",
         minimum=_by((_RPA, None), (_FLEX, 0)),
         open_minimum=_by((_RPA, 0), (_FLEX, None)),
         default=_by((_RPA, 8.0), (_FLEX, None)), unit="GiB"),
    _key("longitudinal_bond_output_full", _FLEX, "bool",
         "Whether the bond susceptibilities are written.", default=False),
    _key("longitudinal_bond_output_layout", _FLEX, "str",
         "Whether the bond susceptibilities go into the archive or into files "
         "next to it; the archive by default, except for large arrays of "
         "spin-orbital calculations.",
         choices=("npz", "sidecar"), any_case=True),
    _key("longitudinal_bond_pairing", _FLEX, "str",
         "The pairing channels solved at the end of the run.",
         choices=("none", "singlet", "triplet", "both"), any_case=True,
         default="none"),
    _key("longitudinal_bond_store", _FLEX, "str",
         "Where the bond matrices are kept.",
         choices=("auto", "host", "device"), any_case=True, default="auto"),
    _key("matsubara_basis", _FLEX, "str",
         "The representation of the Matsubara frequencies.",
         choices=("uniform", "ir"), any_case=True, default="uniform"),
    # an index, [index], [min, max] or [min, max, step], or a word ("zero" is
    # another name of "center"); indices are 0 ... Nmat-1, the step may be
    # negative
    _key("matsubara_frequency", _PH, "int|int_list|str",
         "The bosonic frequencies written to the output files.",
         choices=("all", "center", "zero", "none"), any_case=True,
         default=_by((_RPA, "center"), (_FLEX, "all"))),
    _key("mixing_scheme", _FLEX, "str", "The mixing of the self-energy.",
         choices=("linear", "anderson"), any_case=True, default="linear"),
    _key("mu", _PH + _SC, "float", "The chemical potential."),
    _key("orbital_site", _PH + _SC, "int_list",
         "The site each orbital belongs to, one site per orbital by default.",
         minimum=0),
    _key("sigma_init_on_error", _FLEX, "str",
         "What happens when sigma_init cannot be used.",
         choices=("warn", "abort", "zero"), any_case=True, default="warn"),
    _key("so_bond_layout", _FLEX, "str",
         "The layout of the bond matrices of spin-orbital calculations.",
         choices=("auto", "dense"), any_case=True, default="auto"),
    # hwave_sc refuses false in spin-orbital calculations, the only ones that
    # use the key
    _key("spinful_vertex_exchange", _PH + _SC, "bool",
         "Whether the exchange part of the interaction is included in "
         "spin-orbital calculations.", default=True),
    _key("strict_hermite", _UHF, "bool",
         "Whether an input that is not Hermitian is an error instead of a warning.",
         default=False),
    _key("transverse_bond_channels", _RPA, "bool",
         "Whether off-site interactions enter the transverse channel by bond.",
         default=False),
    # 0 is in range but never works: transverse_bond_channels needs an off-site
    # interaction
    _key("transverse_bond_max_shells", _RPA, "int",
         "The largest number of neighbour shells, no limit by default.", minimum=0),
    _key("transverse_bond_memory_cap_gb", _RPA, "float",
         "The memory limit of the bond matrices.",
         open_minimum=0, default=8.0, unit="GiB"),
    _key("trustme_interaction_range", _UHF, "bool",
         "Whether failed parameter checks are warnings instead of errors.",
         default=False),
    _key("write_densified", _FLEX, "bool",
         "Whether output of the intermediate representation is written on the "
         "uniform frequencies.", default=True),
)

# --------------------------------------------------------- [eliashberg]
# FLEX reads the keys it is named for when longitudinal_bond_pairing is set.
# hwave_sc has several solvers (static, dynamic, by bond, spin-orbital), which
# do not check values alike.
# The choices of solver_mode, eigenvalue_method and pairing_type are matched
# in any case by FLEX and by the dynamic bond solver only. Elsewhere hwave_sc
# refuses another spelling, except that the spin-free solvers take an unknown
# solver_mode without a message. hwave_tsweep needs "eigenvalue" or "both".
# Booleans: accept_up_block_only accepts true and false only. The ones named
# bond_* and, in FLEX and the dynamic bond solver, ir_keep_static_chi also
# accept the words true/yes/on/1 and false/no/off/0 in quotes; g2_tail and
# ir_keep_static_chi elsewhere accept these and the numbers 0/1; gpu,
# gpu_required, zero_chi_c and zero_chi_s accept 0/1 and any string (an unknown
# word is false), but the dynamic solvers by bond and spin-orbital refuse
# zero_chi_c and zero_chi_s with any value but false.
# FLEX runs its pairing step after the self-consistency: a wrong init_gap,
# spectral_shift or sigma_shift costs the pairing results but not the run.
_key = _table("eliashberg")
_BOTH = _FLEX + _SC
_ELIASHBERG = (
    _key("accept_up_block_only", _SC, "bool",
         "Whether the spin-up part of a spin-resolved Green function may stand "
         "for both spins.", default=False),
    _key("alpha", _BOTH, "float", "The mixing weight of the power iteration.",
         open_minimum=_by((_FLEX, 0), (_SC, None)), default=0.5),
    _key("bond_channels", _SC, "bool",
         "Whether off-site interactions enter the pairing interaction by bond.",
         default=False),
    _key("bond_coeff_tail", _SC, "float",
         "The tail coefficient of the static bond bubble.", default=1.0),
    _key("bond_diagnostics", _SC, "bool",
         "Whether the bond calculation writes additional diagnostics.",
         default=False),
    _key("bond_green", _SC, "path",
         "The Green function of the static bond calculation, the "
         "non-interacting one by default."),
    _key("bond_max_shells", _SC, "int",
         "The largest number of neighbour shells, no limit by default.", minimum=0),
    # hwave_sc: 0 is accepted in spin-orbital calculations only
    _key("bond_memory_cap_gb", _BOTH, "float",
         "The memory limit of the bond matrices, 8 in spin-free static "
         "calculations and 0.8 times the available memory otherwise by default; in "
         "spin-orbital calculations 0 removes it.",
         minimum=_by((_FLEX, None), (_SC, 0)),
         open_minimum=_by((_FLEX, 0), (_SC, None)), unit="GiB"),
    _key("bond_precondition_atol", _SC, "float",
         "The absolute tolerance of the consistency check of the bond kernel.",
         minimum=0, default=1.0e-8),
    _key("bond_precondition_dense_limit", _SC, "int",
         "The largest matrix size at which the consistency check of the bond "
         "kernel builds the matrix.", minimum=0, default=1024),
    _key("bond_precondition_rtol", _SC, "float",
         "The relative tolerance of the consistency check of the bond kernel.",
         minimum=0, default=1.0e-8),
    # The static solver by bond does not read it, except that it refuses
    # "flex". The static on-site solver takes another string like "load".
    _key("chi0q_mode", _SC, "str",
         "Where the susceptibility comes from: \"load\" by default in static "
         "calculations; dynamic ones need \"flex\", spin-orbital ones also "
         "accept \"calc\".",
         choices=("calc", "load", "flex")),
    # another string is not refused; it means "reduced"
    _key("chi0q_tensor", _SC, "str",
         "The index structure of the susceptibility matrices.",
         choices=("auto", "general", "reduced"), default="auto"),
    _key("convergence_tol", _BOTH, "float",
         "The convergence threshold of the power iteration.",
         open_minimum=_by((_FLEX, 0), (_SC, None)), default=1.0e-5),
    # spin-orbital calculations accept "arnoldi" only
    _key("eigenvalue_method", _BOTH, "str", "The eigenvalue solver.",
         choices=("arnoldi", "shift-invert-bicgstab", "shift-invert-gmres",
                  "shift-invert-lgmres"), any_case=True, default="arnoldi"),
    # hwave_sc: read by the dynamic solvers, except the spin-orbital one by
    # bond. The on-site ones also accept 0 (serial like 1) and a string holding
    # an integer; FLEX and the dynamic bond solver refuse both.
    _key("fft_workers", _BOTH, "int",
         "The number of threads of the Fourier transforms; -1 means all cores.",
         default=1),
    _key("flex_bond_archive", _SC, "path",
         "The bond susceptibilities written by FLEX.",
         default="longitudinal_bond.npz"),
    _key("flex_chi0q", _SC, "path", "The irreducible susceptibility written by FLEX.",
         default="chi0q.npz"),
    _key("flex_chi_c", _SC, "path", "The charge susceptibility written by FLEX.",
         default="chiq_c.npz"),
    _key("flex_chi_s", _SC, "path", "The spin susceptibility written by FLEX.",
         default="chiq_s.npz"),
    _key("flex_chiq", _SC, "path",
         "The susceptibility written by spin-orbital FLEX.", default="chiq.npz"),
    _key("flex_green", _SC, "path", "The Green function written by FLEX.",
         default="green.npz"),
    _key("flex_sigma", _SC, "path", "The self-energy written by FLEX.",
         default="sigma.npz"),
    _key("frequency", _SC, "str",
         "Whether the gap function depends on the frequency.",
         choices=("static", "dynamic"), default="static"),
    _key("g2_tail", _SC, "bool",
         "Whether the static pair propagator includes the frequencies beyond Nmat.",
         default=True),
    _key("gpu", _SC, "bool", "Whether a GPU is used.", default=False),
    _key("gpu_required", _SC, "bool",
         "Whether a missing GPU is an error instead of a fall back to the CPU.",
         default=False),
    _key("init_gap", _BOTH, "str",
         "The initial gap function: \"cos\" for singlet, \"p_x\" for triplet and "
         "\"random\" in spin-orbital calculations by default.",
         choices=("cos", "s", "s_ext", "s_ext_2d", "d_x2y2", "d_y2z2", "d_xy",
                  "d_xz", "d_yz", "d_z2", "p_x", "p_y", "p_z", "f_x", "f_y",
                  "random")),
    _key("ir_fit_tol", _BOTH, "float",
         "The largest relative error of the fit of the pairing interaction to "
         "the intermediate representation.", minimum=0, default=0.5),
    _key("ir_keep_static_chi", _BOTH, "bool",
         "Whether the static susceptibility is kept apart from the fit to the "
         "intermediate representation.", default=False),
    # The bounds of ir_tol and ir_wmax are checked with matsubara_basis = "ir";
    # the spin-orbital solver by bond has no such basis.
    _key("ir_tol", _BOTH, "float",
         "The accuracy of the intermediate-representation basis.",
         open_minimum=0, open_maximum=1, default=1.0e-8),
    _key("ir_wmax", _BOTH, "float",
         "The energy cutoff of the intermediate-representation basis, "
         "estimated by default.", open_minimum=0),
    _key("matsubara_basis", _BOTH, "str",
         "The representation of the Matsubara frequencies.",
         choices=("uniform", "ir"), any_case=True, default="uniform"),
    # hwave_sc: the solvers by bond refuse numbers below 1, except max_iter in
    # the dynamic spin-orbital one; the same holds for num_eigenvalues
    _key("max_iter", _BOTH, "int",
         "The largest number of steps of the power iteration.",
         minimum=_by((_FLEX, 1), (_SC, None)), default=1000),
    # read by the on-site dynamic solvers
    _key("mem_limit_gb", _SC, "float",
         "The memory limit of the dynamic calculation, 0.8 times the available "
         "memory by default; 0 removes it.", minimum=0, unit="GiB"),
    _key("num_eigenvalues", _BOTH, "int", "The number of eigenvalues.",
         minimum=_by((_FLEX, 1), (_SC, None)), default=10),
    _key("output_eigenvalue", _SC, "path", "The output file of the eigenvalues.",
         default="eigenvalue.dat"),
    _key("output_gap", _SC, "path", "The output file of the gap function.",
         default="gap.dat"),
    # refused in spin-orbital calculations
    _key("pairing_type", _SC, "str", "The spin symmetry of the pair.",
         choices=("singlet", "triplet"), any_case=True, default="singlet"),
    # hwave_sc: read by the dynamic bond solver, refused by the dynamic
    # spin-orbital ones
    _key("parity_leakage_tol", _BOTH, "float",
         "The largest part of the wrong parity accepted in a gap function, 1e-8 "
         "on uniform frequencies and 2e-2 in the intermediate representation by "
         "default.", minimum=0),
    _key("seed_eigenvector", _BOTH, "path",
         "A gap function of an earlier dynamic calculation to start from."),
    _key("sigma_shift", _BOTH, "float",
         "The shift of the shift-invert eigenvalue solvers."),
    _key("so_bond_layout", _SC, "str",
         "The layout of the bond matrices of spin-orbital calculations.",
         choices=("auto", "dense"), any_case=True, default="auto"),
    # the on-site solvers of hwave_sc accept this spelling only
    _key("solver_mode", _BOTH, "str",
         "Whether the power iteration, the eigenvalue solver or both are run.",
         choices=("iteration", "eigenvalue", "both"), any_case=True,
         default="eigenvalue"),
    # "none" is accepted in any case, "auto" in this spelling only
    _key("spectral_shift", _BOTH, "float|str",
         "A shift that makes the largest eigenvalue dominant; by default "
         "\"auto\" for the power iteration and none for the eigenvalue solver.",
         choices=("auto", "none"), any_case=True, open_minimum=0),
    _key("spin_free_tol", _SC, "float",
         "The largest difference of the spin-up and spin-down bands that is taken "
         "as no difference.", minimum=0, default=1.0e-10),
    _key("zero_chi_c", _SC, "bool",
         "Whether the charge susceptibility is left out.", default=False),
    _key("zero_chi_s", _SC, "bool",
         "Whether the spin susceptibility is left out.", default=False),
)

# --------------------------------------------------------- [file.input]
_key = _table("file.input")
_FILE_INPUT = (
    _key("path_to_input", SOLVER_MODES + _SC, "path",
         "The directory of the files named in this table.", default=""),
    _key("interaction", SOLVER_MODES + _SC + _DOS, "table",
         "The table of the files that define the model.", default=REQUIRED),
    _key("initial", _UHF, "path", "The initial Green function."),
    _key("onebodyg", _UHFR, "path",
         "The indices of the Green function components to write."),
    _key("initial_uhf", _UHFK, "path",
         "An initial Green function in the format of UHFr."),
    _key("initial_mode", _UHFK, "str",
         "The initial Green function when no file is given.",
         choices=("zero", "one", "unity", "random", "conventional_random"),
         default="zero"),
    _key("geometry_uhf", _UHFK, "path",
         "The site positions that initial_uhf and onebodyg_uhf refer to."),
    _key("onebodyg_uhf", _UHFK, "path",
         "The indices of the Green function components to write, in the format of UHFr."),
    _key("chi0q_init", _PH, "path", "A calculated irreducible susceptibility to use."),
    _key("trans_mod", _PH + _SC, "path",
         "The one-body Hamiltonian that UHFk writes with the output key rpa."),
    _key("green_init", _PH + _SC, "path",
         "A Green function that adds a mean field to the one-body Hamiltonian."),
    _key("sigma_init", _FLEX, "path", "The initial self-energy."),
    _key("path_to_flex_output", _SC, "path",
         "The directory of the FLEX output, path_to_output by default."),
)

# --------------------------------------------- [file.input.interaction]
# One table for both readers. The order is the one of the messages that list
# the keys.
_key = _table("file.input.interaction")
_INTERACTION = (
    # the reader of UHFr knows this name, but hwave refuses it for UHFr
    _key("path_to_input", _KSPACE + _DOS, "path",
         "The directory of the files named in this table.",
         default=_by((_KSPACE, ""), (_DOS, REQUIRED))),
    _key("Geometry", _KSPACE + _DOS, "path",
         "The lattice vectors and the orbital positions.", default=REQUIRED),
    # RPA and FLEX need it unless trans_mod is given
    _key("Transfer", _KSPACE, "path",
         "The one-body terms; RPA and FLEX can take them from trans_mod instead.",
         default=_by((_UHFK + _SC, REQUIRED), (_PH, None))),
    _key("Trans", _UHFR, "path", "The one-body terms."),
    _key("Coulomb", _KSPACE, "path",
         "The on-site and off-site density-density interactions in one file."),
    _key("CoulombIntra", SOLVER_MODES + _SC, "path",
         "The on-site interaction within an orbital."),
    _key("CoulombInter", SOLVER_MODES + _SC, "path",
         "The interaction between the densities of two orbitals or sites."),
    _key("Hund", SOLVER_MODES + _SC, "path", "The Hund coupling."),
    _key("Ising", SOLVER_MODES + _SC, "path", "The Ising coupling."),
    _key("PairLift", SOLVER_MODES + _SC, "path", "The pair-lift term."),
    _key("Exchange", SOLVER_MODES + _SC, "path", "The exchange coupling."),
    _key("PairHop", SOLVER_MODES + _SC, "path", "The pair hopping."),
    _key("InterAll", _UHFR, "path", "General two-body terms."),
    # the reader of UHFk accepts it, but UHFk does not use it
    _key("Extern", _PH + _SC, "path", "The external field."),
)

# -------------------------------------------------------- [file.output]
# A result whose default is None is written only when its key is given.
_key = _table("file.output")
_FILE_OUTPUT = (
    _key("path_to_output", SOLVER_MODES + _SC + _DOS, "path", "The output directory.",
         default=_by((SOLVER_MODES, "output"), (_SC + _DOS, REQUIRED))),
    _key("energy", _UHF + _FLEX + _DOS, "path",
         "The energy file; hwave_dos reads the chemical potential from it.",
         default=_by((_UHF + _FLEX, None), (_DOS, "energy.dat"))),
    _key("eigen", _UHF + _DOS, "path",
         "The eigenvalues and eigenvectors; hwave_dos reads them.",
         default=_by((_UHF, None), (_DOS, REQUIRED))),
    # UHFk: "" disables the file
    _key("green", _UHF + _FLEX, "path", "The Green function.",
         default=_by((_UHFR + _FLEX, None), (_UHFK, "green"))),
    # UHFk only warns that it does not support this key
    _key("initial", _UHFR, "path",
         "The Green function in the format of the initial state."),
    _key("fij", _UHFR, "path", "The pair wave function."),
    _key("onebodyg", _UHFK, "path", "The components named by onebodyg_uhf."),
    _key("rpa", _UHFK, "path", "The one-body Hamiltonian for trans_mod."),
    _key("export_hamiltonian", _UHFK, "path",
         "The prefix of files with the interactions of the calculation."),
    # hwave_sc reads this file with chi0q_mode = "load"
    _key("chi0q", _PH + _SC, "path",
         "The irreducible susceptibility; hwave_sc reads it.",
         default=_by((_PH, None), (_SC, "chi0q"))),
    _key("chiq", _PH, "path", "The susceptibility."),
    _key("chiq_s", _FLEX, "path", "The spin susceptibility.", default="chiq_s"),
    _key("chiq_c", _FLEX, "path", "The charge susceptibility.", default="chiq_c"),
    _key("chi_full", _FLEX, "bool",
         "Whether the susceptibilities are written for all orbital pairs.",
         default=False),
    _key("sigma", _FLEX, "path", "The self-energy."),
    _key("longitudinal_bond", _FLEX, "path", "The bond susceptibilities.",
         default="longitudinal_bond.npz"),
    _key("eliashberg_bond_singlet", _FLEX, "path",
         "The archive of the singlet pairing calculation.",
         default="eliashberg_bond_singlet"),
    _key("eliashberg_bond_triplet", _FLEX, "path",
         "The archive of the triplet pairing calculation.",
         default="eliashberg_bond_triplet"),
    _key("eigenvalue_bond_singlet", _FLEX, "path", "The singlet eigenvalues.",
         default="eigenvalue_bond_singlet.dat"),
    _key("eigenvalue_bond_triplet", _FLEX, "path", "The triplet eigenvalues.",
         default="eigenvalue_bond_triplet.dat"),
    _key("gap_bond_singlet", _FLEX, "path", "The singlet gap function.",
         default="gap_bond_singlet.dat"),
    _key("gap_bond_triplet", _FLEX, "path", "The triplet gap function.",
         default="gap_bond_triplet.dat"),
    _key("scf_status", _UHF + _FLEX, "path",
         "The status of the convergence; \"\" disables the file.",
         default="scf_status.dat"),
)

# ---------------------------------------------------------------- [log]
# The other programs store these values without using them.
_key = _table("log")
_LOG = (
    # negative and fractional numbers are accepted. print_step = 0 fails in UHFr,
    # and in UHFk unless print_level is 0.
    _key("print_level", _UHF, "int|float",
         "Whether the iteration steps are reported; 0 suppresses them.",
         default=1),
    _key("print_step", _UHF, "int|float",
         "The interval of the reported steps.", default=1),
    _key("print_check", _UHF, "path", "A file with the residual of every step."),
)

# ------------------------------------------------------- [continuation]
# Booleans: the truth value of whatever is given is used.
_key = _table("continuation")
_CONTINUATION = (
    _key("temperatures", _SWEEP, "float_list",
         "The temperatures in the order of the sweep."),
    _key("T_start", _SWEEP, "float", "The first temperature without temperatures."),
    _key("T_stop", _SWEEP, "float", "The last temperature without temperatures."),
    # truncated to an integer; also a string holding an integer
    _key("num", _SWEEP, "int|float",
         "The number of temperatures without temperatures.", minimum=1),
    _key("spacing", _SWEEP, "str", "The spacing between T_start and T_stop.",
         choices=("linear", "log"), default="linear"),
    _key("warm_start", _SWEEP, "bool",
         "Whether FLEX starts from the self-energy of the previous temperature.",
         default=True),
    _key("seed_gap", _SWEEP, "bool",
         "Whether the pairing calculation starts from the previous gap function.",
         default=True),
    _key("run_eliashberg", _SWEEP, "bool",
         "Whether hwave_sc is run at every temperature.", default=True),
    _key("output_dir", _SWEEP, "path", "The output directory of the sweep.",
         default="tsweep"),
    _key("summary_file", _SWEEP, "path",
         "The table of the eigenvalues, in output_dir.", default="lambda_vs_T.dat"),
    _key("resume", _SWEEP, "bool",
         "Whether temperatures with complete results are skipped.", default=False),
)

#: Every key, table by table.
KEYS = (_MODE + _PARAM + _ELIASHBERG + _FILE_INPUT + _INTERACTION
        + _FILE_OUTPUT + _LOG + _CONTINUATION)

#: The names of the tables.
TABLES = tuple(dict.fromkeys(spec.table for spec in KEYS))

_BY_NAME = {table: {spec.name.lower(): spec for spec in KEYS if spec.table == table}
            for table in TABLES}


def _lookup_table(table):
    if table not in _BY_NAME:
        raise ValueError("unknown table {!r}; the tables are {}".format(
            table, ", ".join(TABLES)))
    return _BY_NAME[table]


def specs(table, program=None):
    """The entries of ``table``, in the order of the list. With ``program``,
    those it uses, with its own values (:meth:`KeySpec.for_program`)."""
    entries = tuple(_lookup_table(table).values())
    if program is None:
        return entries
    if program not in PROGRAMS:
        raise ValueError("unknown program {!r}; the programs are {}".format(
            program, ", ".join(PROGRAMS)))
    return tuple(spec.for_program(program) for spec in entries
                 if program in spec.used_by)


def key_names(table, programs=None):
    """The canonical names of the keys of ``table``, in the order of the
    list; with ``programs``, of those that any of them uses."""
    return tuple(spec.name for spec in specs(table)
                 if programs is None or spec.used_by & set(programs))


def find(table, name):
    """The entry of the key ``name``, in any case, or None."""
    return _lookup_table(table).get(str(name).lower())


def canonical_name(table, name):
    """The canonical spelling of the key ``name``, or None when ``table`` has
    no such key in any case."""
    spec = find(table, name)
    return None if spec is None else spec.name


# ----------------------------------------------------- the names of an input

#: The commands, as :func:`normalise` takes them.
COMMANDS = ("hwave", "hwave_sc", "hwave_dos", "hwave_tsweep")

#: The sections that hold tables only, with the names of these tables.
_SECTIONS = {"": ("mode", "file", "eliashberg", "log", "continuation"),
             "file": ("input", "output")}

_INTERACTION_TABLE = "file.input.interaction"

#: The one-body key of the other reader.
_OTHER_READER = {"Trans": "Transfer", "Transfer": "Trans"}


@dataclass(frozen=True)
class Finding:
    """One remark on an input."""
    #: ``"error"`` or ``"warning"``
    level: str
    #: the kind of problem, e.g. ``"unknown-key"``; does not change
    code: str
    #: one or two English sentences; may change
    message: str
    #: the table, e.g. ``"mode.param"``; ``""`` is the top level
    table: str
    #: the key in the canonical spelling, as given when it is not known
    key: Optional[str] = None
    #: the name that was probably meant
    suggestion: Optional[str] = None


class InputError(ValueError):
    """An input that cannot be used. ``findings`` holds every error, and
    ``source`` the name of the file, which the text then begins with."""

    def __init__(self, findings, source=None):
        self.findings = tuple(f for f in findings if f.level == "error")
        self.source = source
        super().__init__(self.findings, source)

    def __str__(self):
        text = "\n".join(f.message for f in self.findings)
        return text if self.source is None else "{}: {}".format(self.source, text)


def _path(table, name):
    return "{}.{}".format(table, name) if table else name


def _label(table):
    return "[{}]".format(table) if table else "top level:"


def _names(table):
    """Lower-case name -> canonical name of what ``table`` can hold."""
    names = _SECTIONS[table] if table in _SECTIONS else key_names(table)
    return {name.lower(): name for name in names}


def _homes(name):
    """Where a key or table ``name`` belongs: ``(table, canonical name)``."""
    return [(table, _names(table)[name.lower()])
            for table in tuple(_SECTIONS) + TABLES if name.lower() in _names(table)]


def _is_table(table, name):
    return table in _SECTIONS or find(table, name).kind == "table"


def _copy(value):
    if isinstance(value, Mapping):
        return {key: _copy(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_copy(item) for item in value]
    return value


class _Normaliser:
    """One call of :func:`normalise`."""

    def __init__(self, program):
        self.program = program
        self.solver = None
        self.findings = []

    def add(self, level, code, table, key, message, suggestion=None):
        self.findings.append(Finding(
            level, code, "{} {}".format(_label(table), message), table, key, suggestion))

    def unknown(self, table, key, value):
        homes = _homes(key)
        # "mode" names a section and a key: prefer the kind that was given
        homes = [home for home in homes
                 if _is_table(*home) == isinstance(value, Mapping)] or homes
        if table == "mode.param" and key.lower() == "param":
            self.add("error", "misplaced-key", table, key,
                     "{!r}: [mode.param] has no nested param table.".format(key), "mode.param")
            return
        if homes:
            where = " or ".join(
                "the section [{}]".format(_path(home, name))
                if _is_table(home, name)
                else "{!r} in [{}]".format(name, home) for home, name in homes)
            self.add("error", "misplaced-key", table, key,
                     "{!r} is not read here; write it as {}.".format(key, where),
                     _path(*homes[0]))
            return
        names = _names(table)
        near = difflib.get_close_matches(key.lower(), names, n=1)
        suggestion = names[near[0]] if near else None
        kind = "section" if table in _SECTIONS else "key"
        self.add("error", "unknown-" + kind, table, key, "unknown {} {!r}.{}".format(
            kind, key, " Did you mean {!r}?".format(suggestion) if suggestion else ""),
            suggestion)

    def table(self, given, table):
        """``given``, the contents of ``table``, with canonical names."""
        names = _names(table)
        spellings = {}
        for key in given:
            lower = str(key).lower()
            notes = not table and lower.startswith("x-")
            spellings.setdefault(key if notes else lower, []).append(key)
        result = {}
        for lower, group in spellings.items():
            known = lower in names
            name = names[lower] if known else group[-1]
            if len(group) > 1:
                self.add("error", "duplicate-key", table, name,
                         "{} is given more than once with different spellings ({}); the "
                         "case of a name does not matter.".format(
                             name, ", ".join(repr(key) for key in group)))
            value = given[name if name in group else group[-1]]
            inner = _path(table, str(name))
            if not known:
                result[name] = _copy(value)
                if table or not str(name).lower().startswith("x-"):
                    self.unknown(table, str(name), value)
            elif inner not in _SECTIONS and inner not in TABLES:
                result[name] = _copy(value)
            elif isinstance(value, Mapping):
                result[name] = self.table(value, inner)
            else:
                result[name] = value
                if value is not None:
                    self.add("error", "not-a-table", table, name,
                             "{} must be a table, got {!r}.".format(name, value))
        return result

    def mode(self, tables):
        """Set :attr:`solver` from ``[mode] mode``."""
        mode = tables.get("mode")
        if not isinstance(mode, Mapping) or "mode" not in mode:
            self.findings.insert(0, Finding(
                "error", "missing-mode", "mode is not defined in [mode]. The values are "
                "{}.".format(", ".join(SOLVER_MODES)), "mode", "mode"))
            return
        value = mode["mode"]
        if value in SOLVER_MODES:
            self.solver = value
            return
        suggestion = {name.lower(): name for name in SOLVER_MODES}.get(str(value).lower())
        self.findings.insert(0, Finding(
            "error", "wrong-mode", "mode is incorrect: mode={}. {}".format(
                value, "Write it as {!r}.".format(suggestion) if suggestion else
                "The values are {}.".format(", ".join(SOLVER_MODES))),
            "mode", "mode", suggestion))

    def interaction(self, table):
        """Refuse the keys that only the other reader knows."""
        if self.program == "hwave" and self.solver is None:
            return
        real_space = self.solver == "UHFr"
        for name in table:
            spec = find(_INTERACTION_TABLE, name)
            if spec is None or ("UHFr" in spec.used_by if real_space
                                else spec.used_by - {"UHFr"}):
                continue
            other = _OTHER_READER.get(name)
            self.add("error", "wrong-reader", _INTERACTION_TABLE, name,
                     "{!r} is not a key of {}.{}".format(
                         name, self.solver or self.program,
                         " Write {!r}.".format(other) if other else ""), other)

    def unused(self, contents, table, with_sc):
        """Warn of the keys that other solvers of hwave read."""
        for name in contents:
            spec = find(table, name)
            if (spec is None or self.solver in spec.used_by
                    or not spec.used_by & set(SOLVER_MODES)
                    or (with_sc and "hwave_sc" in spec.used_by)
                    or any(f.level == "error" and (f.table, f.key) == (table, name)
                           for f in self.findings)):
                continue
            self.add("warning", "unused-key", table, name,
                     "{!r} has no effect in {}.".format(name, self.solver))


def normalise(tables, program):
    """The input ``tables`` with sections and keys in the spelling of
    :data:`KEYS`, and the :class:`Finding` list of the names.

    ``program`` is one of :data:`COMMANDS`. ``tables`` is not changed; the
    result consists of plain dicts in the same order. Errors are: a name given
    in two spellings, a key in the wrong table, an unknown key or section, a
    value where a table belongs, an interaction key that the reader of the
    program does not know and, for ``hwave``, a missing or wrong ``mode``. A
    key that only other solvers of ``hwave`` read is a warning, and a key of
    another program passes silently, because one file can serve several
    programs. Sections whose name starts with ``x-`` are for notes of the
    user. Values are not checked.

    With errors the result is still complete: unknown names stay, and of two
    spellings the canonical one, or else the last, is kept.
    """
    if program not in COMMANDS:
        raise ValueError("unknown program {!r}; the programs are {}".format(
            program, ", ".join(COMMANDS)))
    run = _Normaliser(program)
    if not isinstance(tables, Mapping):
        run.add("error", "not-a-table", "", None,
                "the input must be a table, got {!r}.".format(tables))
        return {}, run.findings
    result = run.table(tables, "")
    if program == "hwave":
        run.mode(result)

    def contents(table):
        inner = result
        for part in table.split("."):
            inner = inner.get(part) if isinstance(inner, Mapping) else None
        return inner if isinstance(inner, Mapping) else {}

    run.interaction(contents(_INTERACTION_TABLE))
    if run.solver is not None:
        for table in TABLES:
            # print_level and print_step are in most files and harmless
            given = [name for name in contents(table)
                     if name not in ("print_level", "print_step")]
            run.unused(given, table, "eliashberg" in result)
    return result, run.findings


def checked(tables, program, logger, source=None):
    """The tables of :func:`normalise`. Raises :class:`InputError` with every
    error, and logs the warnings on the logger named ``logger`` (not at all
    with ``None``)."""
    result, findings = normalise(tables, program)
    if any(finding.level == "error" for finding in findings):
        raise InputError(findings, source)
    if logger is not None:
        for finding in findings:
            logging.getLogger(logger).warning(finding.message)
    return result


@contextlib.contextmanager
def exit_on_input_error(logger):
    """For the commands: log every error of an :class:`InputError` and exit
    with status 1."""
    try:
        yield
    except InputError as error:
        for finding in error.findings:
            logging.getLogger(logger).error(finding.message)
        sys.exit(1)
