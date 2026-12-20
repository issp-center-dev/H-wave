"""The self-consistent Hartree-Fock FLEX (``flex_hartree_fock = true``) on
the sparse-ir Matsubara basis (``matsubara_basis = "ir"``, issue #400):
the configuration surface. The combination is accepted for the spin-free,
non-bond-gate general FLEX; every combination outside that scope is refused
with a message that names ``matsubara_basis`` and the combination."""
import contextlib
import copy
import logging
import os
import shutil
import tempfile
import unittest

import hwave.qlmsio.read_input_k as read_input_k

_HERE = os.path.dirname(os.path.abspath(__file__))
_IN = os.path.join(_HERE, "rpa", "input_2orb")
_SPIN_DIR = os.path.join(_HERE, "equivalence_input", "spin")

try:
    import sparse_ir  # noqa: F401
    _HAVE_SPARSE_IR = True
except ImportError:      # pragma: no cover - CI installs it
    _HAVE_SPARSE_IR = False

#: the snippet of issue #400
_ISSUE_PARAM = {"flex_hartree_fock": True, "longitudinal_bond_channels": False,
                "matsubara_basis": "ir"}


@contextlib.contextmanager
def _quiet():
    prev = logging.root.manager.disable
    logging.disable(logging.WARNING)
    try:
        yield
    finally:
        logging.disable(prev)


def _build(param_extra=None, interactions=None, info_extra=None, path=_IN):
    idict = {"path_to_input": path, "Geometry": "geom.dat", "Transfer": "transfer.dat"}
    idict.update({"CoulombIntra": "coulombintra.dat", "CoulombInter": "coulombinter.dat"}
                 if interactions is None else interactions)
    r = read_input_k.QLMSkInput({"path_to_input": path, "interaction": idict})
    par = {"T": 0.5, "filling": 0.5, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
           "Nmat": 32, "IterationMax": 2, "Mix": 0.5, "EPS": 8, "ir_wmax": 10.0}
    par.update(param_extra or {})
    info = {"mode": "FLEX", "param": par, "enable_spin_orbital": False,
            "calc_scheme": "general"}
    info.update(info_extra or {})
    import hwave.solver.flex as flex_mod
    with _quiet():
        return flex_mod.FLEX(r.get_param("ham"), {}, info)


def _run_input(d, param, interaction, enable_spin_orbital=False):
    """The ``hwave.qlms.run`` input of a general FLEX run on ``d``."""
    inter = {"path_to_input": d}
    inter.update(interaction)
    return {"log": {"print_level": 0},
            "mode": {"mode": "FLEX", "calc_scheme": "general",
                     "enable_spin_orbital": enable_spin_orbital, "param": dict(param)},
            "file": {"input": {"path_to_input": d, "interaction": inter},
                     "output": {"path_to_output": os.path.join(d, "output"),
                                "sigma": "sigma.npz"}}}


@unittest.skipUnless(_HAVE_SPARSE_IR, "sparse-ir not installed")
class TestIrHfAccepted(unittest.TestCase):

    def test_ir_hf_accepted(self):
        import hwave.solver.flex as flex_mod
        out = flex_mod.FLEX._parse_phase_b_keys(
            {"calc_scheme": "general", "param": dict(_ISSUE_PARAM)})
        self.assertTrue(out["phase_b_ir"])
        # mixed-case keys and value, through the solver construction
        s = _build({"Flex_Hartree_Fock": True, "LONGITUDINAL_BOND_CHANNELS": False,
                    "Matsubara_Basis": "IR"})
        self.assertTrue(s.flex_hartree_fock)
        self.assertFalse(s.longitudinal_bond_channels)
        self.assertTrue(s.use_ir)
        self.assertTrue(s._phase_b_active)
        self.assertTrue(s._phase_b_ir)

    def test_flag_false_elsewhere(self):
        # uniform Phase B, plain IR FLEX and plain uniform FLEX
        for extra in ({"flex_hartree_fock": True}, {"matsubara_basis": "ir"}, {}):
            with self.subTest(extra=extra):
                self.assertFalse(_build(extra)._phase_b_ir)

    def test_offsite_density_terms_accepted(self):
        # off-site CoulombInter (the default fixture) and off-site Hund pass
        # the interaction admissibility of the IR Hartree-Fock FLEX
        for inter in ({"CoulombIntra": "coulombintra.dat",
                       "CoulombInter": "coulombinter.dat"},
                      {"CoulombIntra": "coulombintra.dat", "Hund": "offsite_hund.dat"}):
            with self.subTest(inter=sorted(inter)):
                s = _build(_ISSUE_PARAM, interactions=inter)
                split = s._validate_phase_b_interactions()
                self.assertTrue(split.offsite_types)

    def test_offsite_exchange_still_refused(self):
        s = _build(_ISSUE_PARAM, interactions={"CoulombIntra": "coulombintra.dat",
                                               "Exchange": "offsite_hund.dat"})
        with self.assertRaises(ValueError) as cm:
            s._validate_phase_b_interactions()
        self.assertIn("off-site 'Exchange'", str(cm.exception))

    def test_accepted_run_does_not_fall_back_to_uniform(self):
        # until the IR Phase B loop exists, an accepted run stops with a
        # NotImplementedError instead of silently running the uniform loop
        import hwave.qlms as qlms
        d = tempfile.mkdtemp(prefix="flex_hf_ir_")
        self.addCleanup(shutil.rmtree, d, True)
        for f in ("geom.dat", "transfer.dat", "coulombintra.dat", "coulombinter.dat"):
            shutil.copy(os.path.join(_IN, f), os.path.join(d, f))
        par = {"T": 0.5, "filling": 0.5, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
               "Nmat": 32, "IterationMax": 2, "ir_wmax": 10.0,
               "Flex_Hartree_Fock": True, "Matsubara_Basis": "Ir"}
        inp = _run_input(d, par, {"Geometry": "geom.dat", "Transfer": "transfer.dat",
                                  "CoulombIntra": "coulombintra.dat",
                                  "CoulombInter": "coulombinter.dat"})
        with _quiet():
            with self.assertRaises(NotImplementedError) as cm:
                qlms.run(input_dict=copy.deepcopy(inp))
        self.assertIn("matsubara_basis", str(cm.exception))
        self.assertFalse(os.path.exists(os.path.join(d, "output", "sigma.npz")))


@unittest.skipUnless(_HAVE_SPARSE_IR, "sparse-ir not installed")
class TestIrHfRefusals(unittest.TestCase):

    def _assert_refused(self, fn, *fragments):
        with self.assertRaises(ValueError) as cm:
            fn()
        msg = str(cm.exception)
        self.assertIn("matsubara_basis", msg)
        for frag in fragments:
            self.assertIn(frag, msg)

    def test_ir_hf_refusals(self):
        # the bond gate
        self._assert_refused(
            lambda: _build(dict(_ISSUE_PARAM, Longitudinal_Bond_Channels=True)),
            "longitudinal_bond_channels")
        # spin-orbital mode
        self._assert_refused(
            lambda: _build(_ISSUE_PARAM, info_extra={"enable_spin_orbital": True}),
            "enable_spin_orbital")
        # a sublattice
        self._assert_refused(lambda: _build(dict(_ISSUE_PARAM, SubShape=[2, 1, 1])),
                             "SubShape")
        # the GPU backend
        self._assert_refused(lambda: _build(dict(_ISSUE_PARAM, GPU=True)), "gpu")
        # an unknown basis
        self._assert_refused(lambda: _build(dict(_ISSUE_PARAM, matsubara_basis="dense")),
                             "dense")

    def test_ir_hf_refuses_spin_resolved_transfer(self):
        # a spin-dependent 9-column Transfer takes the spinful route without
        # enable_spin_orbital; the uniform Phase B accepts it, IR refuses it
        d = tempfile.mkdtemp(prefix="flex_hf_ir_")
        self.addCleanup(shutil.rmtree, d, True)
        with open(os.path.join(d, "geom.dat"), "w") as f:
            f.write("1.0 0.0 0.0\n0.0 1.0 0.0\n0.0 0.0 1.0\n1\n0.0 0.0 0.0\n")
        with open(os.path.join(d, "transfer.dat"), "w") as f:
            f.write("\n".join([
                "Transfer in wannier90-like format for uhfk w90spin/1", "1", "3", "1 1 1",
                " 1 0 0  1 1  0 0  -1.0 0.0", "-1 0 0  1 1  0 0  -1.0 0.0",
                " 1 0 0  1 1  1 1  -1.0 0.0", "-1 0 0  1 1  1 1  -1.0 0.0",
                " 0 0 0  1 1  0 1   0.2 0.0", " 0 0 0  1 1  1 0   0.2 0.0"]) + "\n")
        with open(os.path.join(d, "coulombintra.dat"), "w") as f:
            f.write("CoulombIntra\n1\n1\n1\n 0 0 0 1 1 1.0 0.0\n")
        inter = {"CoulombIntra": "coulombintra.dat"}
        par = {"CellShape": [4, 1, 1], "Nmat": 16}
        s = _build(dict(_ISSUE_PARAM, matsubara_basis="uniform", **par),
                   interactions=inter, path=d)
        self.assertTrue(s._so_spinful)
        self._assert_refused(lambda: _build(dict(_ISSUE_PARAM, **par), interactions=inter,
                                            path=d), "spin-resolved")

    def test_ir_hf_refuses_spin_free_extern(self):
        import hwave.qlms as qlms
        d = tempfile.mkdtemp(prefix="flex_hf_ir_")
        self.addCleanup(shutil.rmtree, d, True)
        for f in ("geom.dat", "transfer.dat", "extern_zeeman.dat", "coulombintra.dat"):
            shutil.copy(os.path.join(_SPIN_DIR, f), os.path.join(d, f))
        par = {"T": 1.0, "filling": 0.4, "CellShape": [4, 4, 1], "SubShape": [1, 1, 1],
               "Nmat": 16, "coeff_extern": 1.0, "IterationMax": 1, "ir_wmax": 10.0,
               "flex_hartree_fock": True, "matsubara_basis": "ir"}
        inp = _run_input(d, par, {"Geometry": "geom.dat", "Transfer": "transfer.dat",
                                  "Extern": "extern_zeeman.dat",
                                  "CoulombIntra": "coulombintra.dat"})
        with _quiet():
            self._assert_refused(lambda: qlms.run(input_dict=copy.deepcopy(inp)),
                                 "external field")


if __name__ == "__main__":
    unittest.main()
