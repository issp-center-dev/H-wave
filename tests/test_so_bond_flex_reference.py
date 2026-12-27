"""Opt-in bitwise comparison of the spin-orbital bond-resolved FLEX host
outputs with the reference revision :data:`SO_BOND_REFERENCE_COMMIT`.

The device path of the spin-orbital bond FLEX added after that revision
must leave every host run unchanged, a run that asks for ``gpu = true`` on
a machine without a usable device included. This module runs the same
inputs on the reference checkout and on this tree, each in its own
subprocess (``PYTHONPATH=<tree>/src``, BLAS/OpenMP threads pinned to one),
and compares the outputs (:func:`output_mismatches`, the rules of
:mod:`tests.test_so_onsite_reference` with a bitwise member test): the
same file names; every ``.npz`` member BITWISE equal -- the same dtype, the
same shape and the same bytes, so ``+0.0`` and ``-0.0`` and two NaN
payloads differ -- except ``producer_version`` (which names the producing
tree); every other file (sidecar ``.npy`` files included) byte for byte, a
``# producer_version = ...`` line only at the same place in both, and the
last line of ``scf_status.dat`` that the reference revision does not write yet
(:data:`ADDED_STATUS_LINE`) left out of this tree's. The bond
archive's ``archive_nonce`` is a fresh random value of every write, carried
by the sidecar file names ``<block>.<nonce>.npy`` and the index members
``archive_nonce`` and ``<block>_file``; this tree's nonce is replaced by
the reference's there, and only there (:func:`nonce_normalised`), before
the comparison.

The runs (inputs written once, by this tree's fixture writers of
:mod:`tests.so_bond_flex_fixtures`, and read by both trees), each at a
fixed chemical potential with ``IterationMax = 3``,
``longitudinal_bond_memory_cap_gb = 8.0`` (unset, the cap follows the
memory available at run time) and ``fft_workers = 1``:

* ``zeeman_packed`` -- ``ZEEMAN_SZ_ALL`` (the S_z-packed layout);
* ``zeeman_dense`` -- the same with ``so_bond_layout = "dense"``;
* ``soc_dense`` -- ``SOC_ALL_TYPES`` (spin-flip terms: the dense layout);
* ``zeeman_output_full`` -- ``ZEEMAN_SZ_ALL`` with
  ``longitudinal_bond_output_full = true`` (the bond archive), and
  ``zeeman_output_full_sidecar`` -- the same with
  ``longitudinal_bond_output_layout = "sidecar"``;
* ``zeeman_gpu`` -- ``ZEEMAN_SZ_ALL`` with ``gpu = true``. On the reference
  revision the spin-orbital bond FLEX ignores the request with a WARNING
  (asserted); on this tree, without a usable device, the backend falls
  back to numpy. Either way the outputs must be those of the host run.
  The whole class is a skip when a usable device is present (that row
  would then run on the device).

Each subprocess reports the ``hwave`` package it imported; the test
asserts it lies under that tree's ``src`` and that the reference side's
``producer_version`` names the reference commit while this tree's does not,
so no equality row can pass by running one tree twice.

Non-vacuity row: ``zeeman_packed`` with a different ``Nmat`` differs from
the reference.

NUMPY >= 2 ONLY. With numpy 1.26.4 (its OpenBLAS build, measured also
with one thread) two runs of ONE tree, each in its own process, already
differ at round-off on these paths, so a bitwise comparison there says
nothing about the code. That is a property of the BLAS build, not of the
numpy version as such: numpy 2 linked to Accelerate and numpy 2 with its
bundled scipy-openblas (arm64) reproduced every run bitwise. The gate stays
on numpy < 2, the measured case; it is a unittest skip with that reason
even when the comparison is required (after the checkout check, so an
unusable checkout still fails under the require flag).

OPT-IN. The comparison runs only when ``HWAVE_SO_BOND_REFERENCE_CHECKOUT``
names a clean checkout at :data:`SO_BOND_REFERENCE_COMMIT` (verified by
:func:`tests.test_flex_second_order_compat.develop_checkout`); otherwise it
is a unittest skip, and with ``HWAVE_REQUIRE_SO_BOND_REFERENCE=1`` a
failure. CI does not provision that checkout."""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from tests.test_so_onsite_reference import EXCLUDED_MEMBERS, _files, _same_text

#: the reference revision of this comparison
SO_BOND_REFERENCE_COMMIT = "caa18cd7a8d78047d415b88e8e995cfed56c269a"
#: the reference checkout
SO_BOND_REFERENCE_PATH_ENV = "HWAVE_SO_BOND_REFERENCE_CHECKOUT"
#: set to a true-ish value: an unusable reference checkout is a failure
SO_BOND_REFERENCE_REQUIRE_ENV = "HWAVE_REQUIRE_SO_BOND_REFERENCE"

#: the numpy 1.26 build is not reproducible from run to run on these paths
#: (module docstring)
NUMPY_BELOW_2 = int(np.__version__.split(".")[0]) < 2

#: the [mode.param] keys every run shares
COMMON_PARAM = {"IterationMax": 3, "longitudinal_bond_memory_cap_gb": 8.0, "fft_workers": 1}
#: the outputs every run writes
OUTPUTS = {"green": "green", "sigma": "sigma", "chi0q": "chi0q", "chiq": "chiq"}
#: the last line of this tree's scf_status.dat (#433), absent on the reference
ADDED_STATUS_LINE = re.compile(
    rb"^sigma_max_im_eigenvalue = (nan|-?inf|-?\d+(\.\d+)?(e[+-]\d+)?)\n\Z", re.M)
#: the WARNING of the reference revision for gpu = true on this path
REFERENCE_GPU_WARNING = ("runs on the host only in this version; gpu = true is ignored for "
                         "this run.")

_RUN = r'''
import json, os, sys
import hwave
sys.stderr.write("HWAVE_PACKAGE=" + os.path.realpath(os.path.dirname(hwave.__file__)) + "\n")
sys.stderr.flush()
with open(sys.argv[1]) as fh:
    inp = json.load(fh)
from hwave import qlms
qlms.run(input_dict=inp)
'''


def _fixture(name):
    from tests import so_bond_entry_fixtures as F
    from tests import so_bond_flex_fixtures as X
    return getattr(X, name) if hasattr(X, name) else getattr(F, name)


#: name -> (fixture name, extra [mode.param])
CASES = {
    "zeeman_packed": ("ZEEMAN_SZ_ALL", {}),
    "zeeman_dense": ("ZEEMAN_SZ_ALL", {"so_bond_layout": "dense"}),
    "soc_dense": ("SOC_ALL_TYPES", {}),
    "zeeman_output_full": ("ZEEMAN_SZ_ALL", {"longitudinal_bond_output_full": True}),
    "zeeman_output_full_sidecar": ("ZEEMAN_SZ_ALL", {"longitudinal_bond_output_full": True,
                                                     "longitudinal_bond_output_layout":
                                                         "sidecar"}),
    "zeeman_gpu": ("ZEEMAN_SZ_ALL", {"gpu": True}),
}


def _build(fixture_name, extra):
    def build(d, out):
        from tests import so_bond_flex_fixtures as X
        param = dict(COMMON_PARAM)
        param.update(extra)
        output = dict(OUTPUTS, path_to_output=out)
        return X.write_flex_case(d, _fixture(fixture_name), param=param, output=output)
    return build


_NONCE = re.compile(r"^[0-9a-f]{32}$")


def member_difference(a, b):
    """``None`` when the arrays ``a`` and ``b`` are bitwise equal (dtype,
    shape and ``tobytes()``), otherwise a readable description of how they
    differ."""
    if a.dtype != b.dtype or a.shape != b.shape:
        return "dtype/shape {} {} vs {} {}".format(a.dtype, a.shape, b.dtype, b.shape)
    if a.tobytes() == b.tobytes():
        return None
    if a.dtype.kind in "fc":
        # array_equal only words the message: equal values that differ in
        # their bits are a signed zero or a NaN payload
        if np.array_equal(a, b, equal_nan=True):
            return "bits differ at equal values (a signed zero or a NaN payload)"
        diff = np.abs(a.astype(np.complex128) - b.astype(np.complex128))
        return "values differ (max abs difference {:.3e})".format(float(np.nanmax(diff)))
    return "values differ"


def _without_added_status_line(new, ref):
    """The ``scf_status.dat`` text ``new`` without its
    :data:`ADDED_STATUS_LINE`; unchanged when ``ref`` has that line too."""
    return new if ADDED_STATUS_LINE.search(ref) else ADDED_STATUS_LINE.sub(b"", new)


def output_mismatches(ref_dir, new_dir, excluded=EXCLUDED_MEMBERS):
    """The list of differences between the reference output directory and
    this tree's (empty when they agree): file sets; ``.npz`` member sets and
    every member bitwise (:func:`member_difference`; ``excluded`` members
    only required present where the reference has them); other files byte
    for byte (``tests.test_so_onsite_reference._same_text``), except the
    :data:`ADDED_STATUS_LINE` of ``scf_status.dat`` when only this tree has it."""
    bad = []
    ref_files, new_files = _files(ref_dir), _files(new_dir)
    if ref_files != new_files:
        bad.append("file sets differ: only reference {}, only this tree {}".format(
            sorted(set(ref_files) - set(new_files)), sorted(set(new_files) - set(ref_files))))
    for fn in sorted(set(ref_files) & set(new_files)):
        a, b = os.path.join(ref_dir, fn), os.path.join(new_dir, fn)
        if not fn.endswith(".npz"):
            with open(a, "rb") as fa, open(b, "rb") as fb:
                ref, new = fa.read(), fb.read()
                if os.path.basename(fn) == "scf_status.dat":
                    new = _without_added_status_line(new, ref)
                if not _same_text(ref, new):
                    bad.append("{}: bytes differ".format(fn))
            continue
        with np.load(a, allow_pickle=False) as da, np.load(b, allow_pickle=False) as db:
            ra, rb = set(da.files), set(db.files)
            if ra != rb:
                bad.append("{}: member sets differ: only reference {}, only this tree {}"
                           .format(fn, sorted(ra - rb), sorted(rb - ra)))
            for m in sorted(ra & rb):
                if m in excluded:
                    continue
                why = member_difference(da[m], db[m])
                if why is not None:
                    bad.append("{}: member {} differs: {}".format(fn, m, why))
    return bad


def _archive_nonce(out_dir):
    """``(file name, archive_nonce)`` of the bond archive index in
    ``out_dir`` (the ``.npz`` that carries ``archive_nonce``), or ``None``."""
    for fn in _files(out_dir):
        if fn.endswith(".npz"):
            with np.load(os.path.join(out_dir, fn), allow_pickle=False) as z:
                if "archive_nonce" in z.files:
                    return fn, str(z["archive_nonce"])
    return None


def nonce_normalised(new_dir, ref_nonce, dest):
    """A copy of ``new_dir`` at ``dest`` in which this run's bond archive
    nonce is replaced by ``ref_nonce``: in the sidecar file names
    ``<block>.<nonce>.npy`` (no other file is renamed) and in the
    0-d string members of the index that carry it. Returns the names of the
    rewritten members.

    The nonce is a fresh random value of every archive write (it ties the
    sidecars to their index), so two runs of one tree never share it; every
    other member and file must still be equal. Only ``archive_nonce`` (equal
    to the nonce) and ``<block>_file`` members (equal to
    ``<block>.<nonce>.npy``) may carry it (``AssertionError`` otherwise), so
    the substitution cannot hide any other difference."""
    found = _archive_nonce(new_dir)
    shutil.copytree(new_dir, dest)
    if found is None:
        return set()
    index, nonce = found
    if not (_NONCE.match(nonce) and _NONCE.match(ref_nonce)):
        raise AssertionError("archive_nonce is not 32 lowercase hex: {!r}, {!r}".format(
            nonce, ref_nonce))
    suffix = ".{}.npy".format(nonce)
    for fn in _files(dest):
        name = os.path.basename(fn)
        if name.endswith(suffix) and len(name) > len(suffix):
            src = os.path.join(dest, fn)
            os.rename(src, os.path.join(os.path.dirname(src),
                                        name[:-len(suffix)] + ".{}.npy".format(ref_nonce)))
    path = os.path.join(dest, index)
    with np.load(path, allow_pickle=False) as z:
        members = {k: z[k] for k in z.files}
    rewritten, bad = set(), set()
    for k, v in members.items():
        if v.dtype.kind == "U" and v.ndim == 0 and nonce in str(v):
            members[k] = np.array(str(v).replace(nonce, ref_nonce), dtype=v.dtype)
            rewritten.add(k)
            # the index's own nonce, or the sidecar name of block k[:-5]
            if not (k == "archive_nonce" and str(v) == nonce
                    or k.endswith("_file") and str(v) == "{}.{}.npy".format(k[:-5], nonce)):
                bad.add(k)
    if "archive_nonce" not in rewritten or bad:
        raise AssertionError("unexpected members carry the archive nonce: {}".format(
            sorted(rewritten)))
    os.remove(path)
    np.savez(path, **members)
    return rewritten


def _device_present():
    try:
        from hwave.solver import backend
    except ImportError:               # pragma: no cover - this tree always has it
        return False
    return backend.gpu_available()


class TestSOBondFlexReference(unittest.TestCase):
    """The spin-orbital bond FLEX host outputs of this tree equal the
    reference revision's (module docstring)."""

    @classmethod
    def setUpClass(cls):
        from tests.test_flex_second_order_compat import develop_checkout
        ref, why = develop_checkout(expected_commit=SO_BOND_REFERENCE_COMMIT,
                                    path_env=SO_BOND_REFERENCE_PATH_ENV,
                                    require_env=SO_BOND_REFERENCE_REQUIRE_ENV)
        if ref is None:
            raise unittest.SkipTest(why)
        if NUMPY_BELOW_2:
            raise unittest.SkipTest(
                "numpy {} < 2: with this BLAS build two runs of one tree differ at round-off, "
                "so the bitwise comparison needs numpy >= 2".format(np.__version__))
        if _device_present():
            raise unittest.SkipTest(
                "a usable GPU is present: the gpu = true row would run on the device, so it "
                "is not a host comparison")
        cls.ref = ref
        cls.mine = os.getcwd()
        cls.work = tempfile.mkdtemp(prefix="so_bond_flex_reference_")
        cls.runs = {}
        try:
            for name, (fx, extra) in CASES.items():
                for side, tree in (("reference", cls.ref), ("mine", cls.mine)):
                    cls.runs[name, side] = cls._run(tree, name, side, _build(fx, extra))
            fx, extra = CASES["zeeman_packed"]
            cls.runs["zeeman_packed_other_nmat", "mine"] = cls._run(
                cls.mine, "zeeman_packed_other_nmat", "mine", _build(fx, dict(extra, Nmat=24)))
        except BaseException:
            # tearDownClass does not run when setUpClass raises
            shutil.rmtree(cls.work, ignore_errors=True)
            raise

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.work, ignore_errors=True)

    @classmethod
    def _run(cls, tree, name, side, build):
        """Write the inputs into a fresh directory, run them on ``tree`` and
        return ``(output dir, stderr)``."""
        from tests.test_flex_second_order_compat import (own_tree_subprocess_env,
                                                         reference_subprocess_env)
        base = os.path.join(cls.work, name + "_" + side)
        out = os.path.join(base, "out")
        os.makedirs(base)
        # the inputs live under one fixed name per case, so that every
        # recorded input path is the same on both trees
        shared = os.path.join(cls.work, "input_" + name)
        if os.path.exists(shared):
            shutil.rmtree(shared)
        os.makedirs(shared)
        inp = build(shared, out)
        path = os.path.join(base, "input.json")
        with open(path, "w") as fh:
            json.dump(inp, fh)
        env = (own_tree_subprocess_env(tree) if tree == cls.mine
               else reference_subprocess_env(tree))
        env["PYTHONDONTWRITEBYTECODE"] = "1"
        proc = subprocess.run([sys.executable, "-B", "-c", _RUN, path], env=env, cwd=base,
                              capture_output=True, text=True)
        if proc.returncode != 0:
            raise AssertionError("{} failed on {} (exit {}):\n{}".format(
                name, tree, proc.returncode, proc.stderr[-4000:]))
        return out, proc.stderr

    def test_outputs_equal(self):
        expected = {"green.npz", "sigma.npz", "chi0q.npz", "chiq.npz"}
        for name in CASES:
            with self.subTest(case=name):
                ref_out, _ = self.runs[name, "reference"]
                new_out, _ = self.runs[name, "mine"]
                files = set(_files(ref_out))
                self.assertTrue(expected <= files, (name, sorted(files)))
                if CASES[name][1].get("longitudinal_bond_output_full"):
                    self.assertIn("longitudinal_bond.npz", files)
                if CASES[name][1].get("longitudinal_bond_output_layout") == "sidecar":
                    self.assertTrue(any(f.endswith(".npy") for f in files), sorted(files))
                ref_nonce = _archive_nonce(ref_out)
                rewritten = set()
                if ref_nonce is not None:
                    # the archive nonce is random per write (nonce_normalised)
                    norm = os.path.join(self.work, "normalised_" + name)
                    shutil.rmtree(norm, ignore_errors=True)
                    rewritten = nonce_normalised(new_out, ref_nonce[1], norm)
                    new_out = norm
                full = bool(CASES[name][1].get("longitudinal_bond_output_full"))
                self.assertEqual(bool(rewritten), full, (name, rewritten))
                self.assertEqual(output_mismatches(ref_out, new_out), [], name)
                for fn in sorted(files):
                    if not fn.endswith(".npz"):
                        continue
                    with np.load(os.path.join(ref_out, fn)) as da, \
                            np.load(os.path.join(new_out, fn)) as db:
                        if "producer_version" in da.files:
                            self.assertIn("producer_version", db.files, (name, fn))

    def test_reference_ignored_the_gpu_request(self):
        """The ``gpu = true`` row: the reference revision ran it on the host
        with its WARNING (so the row compares two host runs)."""
        _, err = self.runs["zeeman_gpu", "reference"]
        self.assertIn(REFERENCE_GPU_WARNING, err)
        _, plain = self.runs["zeeman_packed", "reference"]
        self.assertNotIn(REFERENCE_GPU_WARNING, plain)

    def test_each_side_ran_its_own_tree(self):
        marker = SO_BOND_REFERENCE_COMMIT[:7]
        trees = {"reference": self.ref, "mine": self.mine}
        for (name, side), (out, err) in sorted(self.runs.items()):
            with self.subTest(case=name, side=side):
                pkgs = re.findall(r"^HWAVE_PACKAGE=(.*)$", err, flags=re.M)
                self.assertEqual(pkgs, [os.path.realpath(
                    os.path.join(trees[side], "src", "hwave"))])
                versions = []
                for fn in _files(out):
                    if fn.endswith(".npz"):
                        with np.load(os.path.join(out, fn)) as z:
                            if "producer_version" in z.files:
                                versions.append(str(z["producer_version"]))
                self.assertTrue(versions, (name, side))
                for v in versions:
                    if side == "reference":
                        self.assertIn(marker, v)
                    else:
                        self.assertNotIn(marker, v)

    def test_a_different_nmat_differs(self):
        ref_out, _ = self.runs["zeeman_packed", "reference"]
        new_out, _ = self.runs["zeeman_packed_other_nmat", "mine"]
        bad = output_mismatches(ref_out, new_out)
        self.assertTrue(any("sigma.npz" in s for s in bad), bad)
        self.assertTrue(any("green.npz" in s for s in bad), bad)


class TestAddedStatusLine(unittest.TestCase):
    """Only the added line of ``scf_status.dat`` is left out, without a
    reference checkout."""

    REF = b"converged = true\nnote = \n"
    ADDED = b"sigma_max_im_eigenvalue = -0.01\n"

    def _bad(self, new, ref=REF, name="scf_status.dat"):
        with tempfile.TemporaryDirectory() as d:
            for side, text in (("a", ref), ("b", new)):
                os.makedirs(os.path.join(d, side))
                with open(os.path.join(d, side, name), "wb") as fh:
                    fh.write(text)
            return output_mismatches(os.path.join(d, "a"), os.path.join(d, "b"))

    def test_the_added_line_is_left_out(self):
        for value in (b"-0.01", b"0.0", b"-1.5e-17", b"nan"):
            with self.subTest(value=value):
                self.assertEqual(self._bad(self.REF + self.ADDED.replace(b"-0.01", value)), [])

    def test_every_other_difference_is_reported(self):
        both = self.REF + self.ADDED
        for new, kw in ((both.replace(b"true", b"false"), {}),
                        (both + b"other = 1\n", {}),
                        (both + self.ADDED, {}),
                        (self.ADDED + self.REF, {}),
                        (both.replace(b"-0.01", b"None"), {}),
                        (both[:-1], {}),
                        (self.REF, {"ref": both}),
                        (both.replace(b"-0.01", b"0.02"), {"ref": both}),
                        (both, {"name": "energy.dat"})):
            with self.subTest(new=new, **kw):
                self.assertEqual(len(self._bad(new, **kw)), 1)


class TestNonceNormalised(unittest.TestCase):
    """The nonce substitution, without a reference checkout: it equalises
    exactly the nonce and nothing else."""

    REF, NEW = "a" * 32, "b" * 32

    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="so_bond_nonce_")
        self.a, self.b = os.path.join(self.d, "a"), os.path.join(self.d, "b")
        for x in (self.a, self.b):
            os.makedirs(x)

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def _write(self, root, nonce, value=1.0, extra=None):
        sidecar = "chi_w@0.{}.npy".format(nonce)
        np.save(os.path.join(root, sidecar), np.arange(3.0))
        members = {"archive_nonce": np.array(nonce, dtype="<U32"),
                   "chi_w@0_file": np.str_(sidecar), "v": np.array([value]),
                   "producer_version": np.str_(root)}
        members.update(extra or {})
        np.savez(os.path.join(root, "longitudinal_bond.npz"), **members)

    def _compare(self):
        norm = os.path.join(self.d, "norm")
        shutil.rmtree(norm, ignore_errors=True)
        rewritten = nonce_normalised(self.b, _archive_nonce(self.a)[1], norm)
        return rewritten, output_mismatches(self.a, norm)

    def test_only_the_nonce_is_equalised(self):
        self._write(self.a, self.REF)
        self._write(self.b, self.NEW)
        self.assertNotEqual(output_mismatches(self.a, self.b), [])
        rewritten, bad = self._compare()
        self.assertEqual(rewritten, {"archive_nonce", "chi_w@0_file"})
        self.assertEqual(bad, [])
        self._write(self.b, self.NEW, value=2.0)
        self.assertTrue(any("member v differs" in s for s in self._compare()[1]))

    def test_only_sidecar_names_are_renamed(self):
        self._write(self.a, self.REF)
        self._write(self.b, self.NEW)
        for root, nonce in ((self.a, self.REF), (self.b, self.NEW)):
            with open(os.path.join(root, "note.{}.txt".format(nonce)), "w") as fh:
                fh.write("x")
        rewritten, bad = self._compare()
        self.assertEqual(rewritten, {"archive_nonce", "chi_w@0_file"})
        self.assertTrue(any("file sets differ" in s and "note." in s for s in bad), bad)

    def test_nonce_in_another_member_is_refused(self):
        self._write(self.a, self.REF)
        for extra in ({"green_file": np.str_(self.NEW + ".npz")},
                      {"note": np.str_("x" + self.NEW)},
                      {"chi_w@0_file": np.str_("chi_w@1.{}.npy".format(self.NEW))}):
            with self.subTest(extra=extra):
                self._write(self.b, self.NEW, extra=extra)
                with self.assertRaises(AssertionError):
                    self._compare()


class TestBitwiseComparison(unittest.TestCase):
    """:func:`output_mismatches` tells apart arrays that differ in one ulp
    or only in the sign of a zero, also after :func:`nonce_normalised`."""

    def setUp(self):
        self.d = tempfile.mkdtemp(prefix="so_bond_bitwise_")
        self.a, self.b = os.path.join(self.d, "a"), os.path.join(self.d, "b")
        for x in (self.a, self.b):
            os.makedirs(x)

    def tearDown(self):
        shutil.rmtree(self.d, ignore_errors=True)

    def _pair(self, v):
        base = np.array([[0.25 + 1.0j, 0.0], [3.0, np.nan]], dtype=np.complex128)
        for root, arr in ((self.a, base), (self.b, v(base.copy()))):
            np.savez(os.path.join(root, "sigma.npz"), sigma=arr,
                     producer_version=np.str_(root))
            nonce = ("a" if root == self.a else "b") * 32
            np.savez(os.path.join(root, "longitudinal_bond.npz"),
                     archive_nonce=np.array(nonce, dtype="<U32"),
                     chi=arr.real.copy())

    def _bad(self):
        direct = output_mismatches(self.a, self.b)
        norm = os.path.join(self.d, "norm")
        shutil.rmtree(norm, ignore_errors=True)
        nonce_normalised(self.b, _archive_nonce(self.a)[1], norm)
        return direct, output_mismatches(self.a, norm)

    def test_equal_outputs_agree(self):
        self._pair(lambda x: x)
        self.assertEqual(self._bad()[1], [])

    def test_one_ulp_is_reported(self):
        def bump(x):
            x[0, 0] = np.nextafter(x[0, 0].real, np.inf) + 1j * x[0, 0].imag
            return x
        self._pair(bump)
        for bad in self._bad():
            self.assertIn("sigma.npz: member sigma differs: values differ (max abs "
                          "difference 5.551e-17)", bad)
            self.assertIn("longitudinal_bond.npz: member chi differs: values differ (max "
                          "abs difference 5.551e-17)", bad)

    def test_signed_zero_is_reported(self):
        def flip(x):
            x[0, 1] = complex(-0.0, 0.0)
            return x
        self._pair(flip)
        self.assertTrue(np.array_equal(np.complex128(-0.0), np.complex128(0.0)))
        for bad in self._bad():
            self.assertIn("sigma.npz: member sigma differs: bits differ at equal values "
                          "(a signed zero or a NaN payload)", bad)

    def test_nan_payload_is_reported(self):
        payload = np.array([0x7FF8000000000001], dtype=np.uint64).view(np.float64)[0]
        def renan(x):
            x[1, 1] = complex(payload, 0.0)
            return x
        self._pair(renan)
        for bad in self._bad():
            self.assertIn("sigma.npz: member sigma differs: bits differ at equal values "
                          "(a signed zero or a NaN payload)", bad)


class TestNumpyBelow2Skip(unittest.TestCase):
    """With numpy < 2 the comparison is a skip even when it is required
    (after a usable checkout is confirmed)."""

    def test_skip_under_require_flag(self):
        from unittest import mock
        import tests.test_flex_second_order_compat as compat
        me = sys.modules[__name__]
        with mock.patch.object(compat, "develop_checkout", return_value=("/ref", None)), \
                mock.patch.object(me, "NUMPY_BELOW_2", True), \
                mock.patch.dict(os.environ, {SO_BOND_REFERENCE_REQUIRE_ENV: "1"}):
            with self.assertRaises(unittest.SkipTest) as cm:
                TestSOBondFlexReference.setUpClass()
        self.assertIn("< 2", str(cm.exception))

    def test_unusable_checkout_fails_under_require_flag(self):
        from unittest import mock
        with mock.patch.dict(os.environ, {SO_BOND_REFERENCE_REQUIRE_ENV: "1",
                                          SO_BOND_REFERENCE_PATH_ENV: os.path.join(
                                              tempfile.gettempdir(), "no-such-checkout")}):
            with self.assertRaises(AssertionError):
                TestSOBondFlexReference.setUpClass()


if __name__ == "__main__":
    unittest.main()
