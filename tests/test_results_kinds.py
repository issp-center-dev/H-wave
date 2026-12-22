"""Tests of ``hwave.results.kinds``: the kind of an output file, decided
from its content (archive members, 0-d markers, text grammar), never from
its name."""
import contextlib
import dataclasses
import io
import os
import shutil
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest import mock

import numpy as np

from hwave.results import (
    FileKind, MissingConfigError, MissingOutputError, detect_kind, open_run)
from hwave.results import _io, kinds
from hwave.solver.npy_header import read_npy_header
from tests import results_writers as W
from tests.results_fixtures import assert_deep_frozen, fixture

#: the bound of every 0-d read and of the text head
LIMIT = 65536


def triple(kind):
    return kind.kind, kind.key, kind.producers


@contextlib.contextmanager
def payload_guard():
    """Fail on any read of array data: ``numpy.lib.format.read_array`` is
    accepted only on an ``io.BytesIO`` of at most 64 KiB whose header has
    shape ``()``; ``numpy.load`` and ``NpzFile.__getitem__`` always fail.
    Yields the list of the dtypes of the accepted 0-d reads."""
    original = np.lib.format.read_array
    calls = []

    def guarded(fp, *args, **kwargs):
        if not isinstance(fp, io.BytesIO):
            raise AssertionError("read_array on {!r}".format(type(fp)))
        buf = fp.getvalue()
        if len(buf) > LIMIT:
            raise AssertionError("read_array on {} bytes".format(len(buf)))
        copy = io.BytesIO(buf)
        copy.seek(fp.tell())
        header = read_npy_header(copy)
        if header.shape != ():
            raise AssertionError("read_array of shape {}".format(header.shape))
        calls.append(header.dtype)
        return original(fp, *args, **kwargs)

    def refused(*args, **kwargs):
        raise AssertionError("an array payload was loaded")

    with mock.patch.object(np.lib.format, "read_array", guarded), \
            mock.patch.object(np, "load", refused), \
            mock.patch.object(np.lib.npyio.NpzFile, "__getitem__", refused):
        yield calls


class _KindCase(unittest.TestCase):

    def assertKind(self, path, kind, key, producers):
        self.assertEqual(triple(detect_kind(path)), (kind, key, producers), path)

    def assertPayloadFree(self, *tomls, scalars=True):
        """detect_kind on every file of the fixture trees reads no payload,
        and reads every 0-d member once through the bounded path (at least
        one unless ``scalars`` is false: the UHFr archives have none)."""
        files = [p for toml in tomls for p in sorted(Path(toml).parent.rglob("*"))
                 if p.is_file()]
        expected = sum(1 for path in files if path.suffix == ".npz"
                       for shape, _ in _io.member_headers(path).values() if shape == ())
        with payload_guard() as calls:
            for path in files:
                detect_kind(path)
        self.assertEqual(len(calls), expected)
        if scalars:
            self.assertGreater(len(calls), 0)


class TestUHFrKinds(_KindCase):

    @classmethod
    def setUpClass(cls):
        cls.toml = fixture("uhfr_tutorial")
        cls.toml_u8 = fixture("uhfr_u8")
        cls.out = cls.toml.parent / "output"

    def test_eigen_blocks(self):
        # the block is never taken from the file name: no key, the prefix
        # is a hint in meta only
        for name, block in (("spin-up_eigen.npz", "spin-up"),
                            ("spin-down_eigen.npz", "spin-down")):
            kind = detect_kind(self.out / name)
            self.assertEqual(triple(kind), ("uhfr_eigen", None, ("UHFr",)), name)
            self.assertEqual(kind.meta["name_prefix"], block)
        kind = detect_kind(self.toml_u8.parent / "output" / "sz-free_eigen.dat.npz")
        self.assertEqual(triple(kind), ("uhfr_eigen", None, ("UHFr",)))
        self.assertEqual(kind.meta["name_prefix"], "sz-free")
        self.assertNotIn("block", kind.meta)
        self.assertEqual(kind.format, "npz")
        self.assertEqual(kind.evidence, ("eigenvalue", "eigenvector"))

    def test_text_outputs(self):
        green = detect_kind(self.out / "green.dat")
        self.assertEqual(triple(green), ("index_value_text", None, ("UHFr", "UHFk")))
        self.assertIn("UHFr green or UHFk onebodyg", green.meta["note"])
        self.assertKind(self.out / "energy.dat", "energy", "energy", ("UHFr",))
        self.assertKind(self.out / "scf_status.dat", "scf_status", "scf_status", ("UHFr",))

    def test_initial_written_by_the_solver(self):
        # output_ref/green_init.dat of tests/uhfr/coulombintra was written by
        # the solver's "initial" output (the 5-line header, then i s j t re im)
        self.assertKind(self.toml_u8.parent / "output_ref" / "green_init.dat",
                        "uhfr_initial", "initial", ("UHFr",))

    def test_input_files_have_no_key(self):
        for name in ("coulombintra.def", "greenone.def", "trans.def", "input.toml"):
            kind = detect_kind(self.toml.parent / name)
            self.assertEqual(kind.kind, "text_unknown", name)
            self.assertIsNone(kind.key)

    def test_payload_never_loaded(self):
        self.assertPayloadFree(self.toml, self.toml_u8, scalars=False)


class TestUHFkKinds(_KindCase):

    EXPECTED = {"energy": ("energy", "energy", ("UHFk",)),
                "eigen": ("uhfk_eigen", "eigen", ("UHFk",)),
                "green": ("uhfk_green", "green", ("UHFk",)),
                "scf_status": ("scf_status", "scf_status", ("UHFk",)),
                "print_check": ("print_check", "print_check", ("UHFr", "UHFk"))}

    @classmethod
    def setUpClass(cls):
        cls.toml = fixture("uhfk_u8")

    def test_every_output_key(self):
        outputs = open_run(self.toml).outputs
        self.assertEqual(set(outputs), set(self.EXPECTED))
        for key, path in outputs.items():
            self.assertEqual(triple(detect_kind(path)), self.EXPECTED[key], key)
            self.assertEqual(detect_kind(path).key, key)

    def test_input_files_have_no_key(self):
        for path in sorted(self.toml.parent.iterdir()):
            if path.is_file():
                kind = detect_kind(path)
                self.assertIn(kind.kind, ("text_unknown", "index_value_text"), path)
                self.assertIsNone(kind.key, path)

    def test_payload_never_loaded(self):
        self.assertPayloadFree(self.toml)


class TestRPAKinds(_KindCase):

    @classmethod
    def setUpClass(cls):
        cls.out = fixture("rpa_1orb_reduced").parent / "output"

    def test_chi(self):
        self.assertKind(self.out / "chi0q.npz", "chi0q", "chi0q", ("RPA", "FLEX"))
        self.assertKind(self.out / "chiq.npz", "chiq", "chiq", ("RPA", "FLEX"))

    def test_payload_never_loaded(self):
        self.assertPayloadFree(fixture("rpa_1orb_reduced"))


class TestFLEXPlainKinds(_KindCase):

    @classmethod
    def setUpClass(cls):
        cls.toml = fixture("flex_2orb_reduced")
        cls.toml_dyn = fixture("flex_1orb_dynamic")
        cls.out = cls.toml.parent / "output"
        cls.out_dyn = cls.toml_dyn.parent / "output"

    def test_channels(self):
        self.assertKind(self.out / "chiq_s.npz", "flex_chiq_s", "chiq_s", ("FLEX",))
        self.assertKind(self.out / "chiq_c.npz", "flex_chiq_c", "chiq_c", ("FLEX",))

    def test_combined_chiq(self):
        path = open_run(self.toml_dyn).outputs["chiq"]
        self.assertTrue({"chiq_s", "chiq_c"} <= set(_io.member_headers(path)))
        self.assertKind(path, "flex_chiq", "chiq", ("FLEX",))

    def test_plain_flex_files(self):
        self.assertKind(self.out / "chi0q.npz", "chi0q", "chi0q", ("RPA", "FLEX"))
        self.assertKind(self.out / "sigma.npz", "flex_sigma", "sigma", ("FLEX",))
        self.assertKind(self.out / "green.npz", "flex_green", "green", ("FLEX",))
        self.assertKind(self.out / "energy.dat", "energy", "energy", ("FLEX",))
        self.assertKind(self.out / "scf_status.dat", "scf_status", "scf_status", ("FLEX",))

    def test_hwave_sc_outputs(self):
        gap = detect_kind(self.out_dyn / "gap_dynamic.npz")
        self.assertEqual(triple(gap), ("sc_gap_dynamic", "eliashberg:gap_dynamic",
                                       ("hwave_sc",)))
        self.assertNotIn("bond", gap.meta)
        self.assertKind(self.out_dyn / "eigenvalue.dat", "sc_eigenvalue",
                        "eliashberg:eigenvalue", ("hwave_sc",))
        self.assertKind(self.out_dyn / "gap.dat", "gap_text", None, ("FLEX", "hwave_sc"))

    def test_payload_never_loaded(self):
        self.assertPayloadFree(self.toml, self.toml_dyn)


class TestFLEXPhaseBKinds(_KindCase):

    @classmethod
    def setUpClass(cls):
        cls.toml = fixture("flex_bond_sidecar")
        cls.out = cls.toml.parent / "output"

    def test_phase_b_files(self):
        self.assertKind(self.out / "chi0q.npz", "chi0q", "chi0q", ("FLEX",))
        self.assertKind(self.out / "green.npz", "flex_green", "green", ("FLEX",))
        self.assertKind(self.out / "sigma.npz", "flex_sigma", "sigma", ("FLEX",))
        self.assertKind(self.out / "chiq_s.npz", "flex_chiq_s", "chiq_s", ("FLEX",))
        self.assertKind(self.out / "longitudinal_bond.npz", "flex_bond_archive",
                        "longitudinal_bond", ("FLEX",))

    def test_sidecars(self):
        for name in ("longitudinal_bond_chi_s_w.npy", "longitudinal_bond_chi_c_w.npy"):
            kind = detect_kind(self.out / name)
            self.assertEqual(triple(kind), ("npy", None, ()))
            self.assertEqual(kind.format, "npy")

    def test_payload_never_loaded(self):
        self.assertPayloadFree(self.toml)


class TestFLEXBondInlineKinds(_KindCase):

    @classmethod
    def setUpClass(cls):
        cls.toml = fixture("flex_bond")

    def test_inline_archive(self):
        self.assertKind(self.toml.parent / "output" / "longitudinal_bond.npz",
                        "flex_bond_archive", "longitudinal_bond", ("FLEX",))

    def test_payload_never_loaded(self):
        self.assertPayloadFree(self.toml)


class TestSOKinds(_KindCase):

    @classmethod
    def setUpClass(cls):
        cls.toml_rpa = fixture("so_rpa")
        cls.toml_flex = fixture("so_flex_dynamic")
        cls.out_rpa = cls.toml_rpa.parent / "output"
        cls.out_flex = cls.toml_flex.parent / "output"

    def test_gaps(self):
        self.assertKind(self.out_rpa / "gap.npz", "sc_gap_npz", "eliashberg:gap_npz",
                        ("hwave_sc",))
        self.assertKind(self.out_flex / "gap_dynamic.npz", "sc_gap_dynamic",
                        "eliashberg:gap_dynamic", ("hwave_sc",))
        self.assertKind(self.out_flex / "gap.dat", "gap_text", None, ("FLEX", "hwave_sc"))

    def test_so_flex_chiq(self):
        path = open_run(self.toml_flex).outputs["chiq"]
        members = set(_io.member_headers(path))
        if {"chiq_s", "chiq_c"} & members:
            expected = ("flex_chiq", "chiq", ("FLEX",))
        else:
            expected = ("chiq", "chiq", ("RPA", "FLEX"))
        self.assertEqual(triple(detect_kind(path)), expected)
        self.assertKind(self.out_flex / "chi0q.npz", "chi0q", "chi0q", ("FLEX",))

    def test_provenance_first_eigenvalue(self):
        path = self.out_rpa / "eigenvalue.dat"
        with open(path, encoding="utf-8") as f:
            self.assertTrue(f.readline().startswith("# fingerprint_version"))
        self.assertKind(path, "sc_eigenvalue", "eliashberg:eigenvalue", ("hwave_sc",))
        self.assertKind(self.out_flex / "eigenvalue_dynamic.dat", "sc_eigenvalue",
                        "eliashberg:eigenvalue", ("hwave_sc",))

    def test_payload_never_loaded(self):
        self.assertPayloadFree(self.toml_rpa, self.toml_flex)


class _TempCase(_KindCase):

    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.tmp, ignore_errors=True)


class TestWriterKinds(_TempCase):

    def test_in_process_bond_pairing_gap(self):
        path = W.write_dynamic_gap(self.tmp, W.BOND_PAIRING_META,
                                   npz_file="eliashberg_bond_singlet.npz",
                                   gap_file="gap_bond_singlet.dat")
        self.assertKind(path, "flex_bond_pairing_gap", None, ("FLEX",))
        self.assertKind(self.tmp / "gap_bond_singlet.dat", "gap_text", None,
                        ("FLEX", "hwave_sc"))

    def test_standalone_bond_gap(self):
        path = W.write_dynamic_gap(self.tmp, W.STANDALONE_BOND_META)
        kind = detect_kind(path)
        self.assertEqual(triple(kind), ("sc_gap_dynamic", "eliashberg:gap_dynamic",
                                        ("hwave_sc",)))
        self.assertIs(kind.meta["bond"], True)

    def test_in_process_bond_pairing_eigenvalue(self):
        path = W.write_dynamic_eigenvalue(
            self.tmp / "eigenvalue_bond_singlet.dat",
            ["bond_channels=true", "scf_converged=true", "state=final"])
        self.assertKind(path, "flex_bond_pairing_eigenvalue", None, ("FLEX",))

    def test_standalone_bond_eigenvalue(self):
        path = W.write_dynamic_eigenvalue(self.tmp / "eigenvalue.dat",
                                          ["bond_channels=true", "residency=host"])
        self.assertKind(path, "sc_eigenvalue", "eliashberg:eigenvalue", ("hwave_sc",))

    def test_provenance_first_static_eigenvalue(self):
        _, path = W.write_static_outputs(
            self.tmp, provenance={"bond_channels": "true", "lambda_rayleigh": 0.25})
        with open(path, encoding="utf-8") as f:
            self.assertTrue(f.readline().startswith("# bond_channels = "))
        self.assertKind(path, "sc_eigenvalue", "eliashberg:eigenvalue", ("hwave_sc",))


class TestTextKinds(_TempCase):

    def test_uhfr_initial(self):
        path = self.tmp / "initial.dat"
        rule = "===============================\n"
        path.write_text(rule + "NCisAjs 2\n" + rule * 3
                        + "0 0 0 0 0.5 0.0\n0 1 0 1 0.5 0.0\n")
        self.assertKind(path, "uhfr_initial", "initial", ("UHFr",))

    def test_fij(self):
        text = "".join(" {:3} {:3}  0.5 0.0\n".format(i, j)
                       for i in range(2) for j in range(2))
        for name, prefix in (("Sz0_fij.dat", "Sz0"), ("sz-free_fij.dat", "sz-free"),
                             ("other.dat", None)):
            path = self.tmp / name
            path.write_text(text)
            kind = detect_kind(path)
            # the file name never gives the key
            self.assertEqual(triple(kind), ("two_index_value_text", None, ("UHFr",)), name)
            self.assertIn("UHFr fij", kind.meta["note"])
            self.assertEqual(kind.meta.get("name_prefix"), prefix, name)

    def test_energy_with_unknown_producer(self):
        path = self.tmp / "energy.dat"
        path.write_text("Energy_Total = 1.0\nEnergy_total = 1.0\nNCond = 2.0\nSz = 0.0\n")
        kind = detect_kind(path)
        self.assertEqual(triple(kind), ("energy", "energy", ()))
        self.assertIn("note", kind.meta)

    def test_status_grammar_of_the_reader(self):
        # a log with the two status lines among other lines is not a status
        path = self.tmp / "run.log"
        path.write_text("starting\nformat_version = 1\nsolver = UHFk\ndone\n")
        self.assertKind(path, "text_unknown", None, ())
        # version 1 knows its keys; another version is recognised (and the
        # reader then names the version)
        path = self.tmp / "params.txt"
        path.write_text("format_version = 1\nsolver = UHFk\nU = 4\n")
        self.assertKind(path, "text_unknown", None, ())
        path.write_text("format_version = 2\nsolver = UHFk\nU = 4\n")
        self.assertKind(path, "scf_status", "scf_status", ("UHFk",))

    def test_energy_keys_of_the_writers(self):
        path = self.tmp / "summary.dat"
        # a parameter summary with NCond is not an energy file
        path.write_text("NCond = 1.0\nbeta = 20\nU = 4\n")
        self.assertKind(path, "text_unknown", None, ())
        path.write_text("NCond = 1.0\nU = 4\nSz = 0.0\nChemicalPotential = 0.1\n")
        self.assertKind(path, "text_unknown", None, ())
        # FLEX always writes ChemicalPotential
        path.write_text("NCond = 1.0\nSz = 0.0\n")
        self.assertKind(path, "text_unknown", None, ())
        path.write_text("NCond = 1.0\nSz = 0.0\nChemicalPotential = 0.1\n")
        self.assertKind(path, "energy", "energy", ("FLEX",))
        path.write_text("Energy_Total = 1.0\nNCond = 1.0\nSz = 0.0\n"
                        "ChemicalPotential_0 = 0.1\nSx = 0\nSy = 0\n")
        self.assertKind(path, "energy", "energy", ("UHFk",))

    def test_print_check_fields(self):
        path = self.tmp / "check.dat"
        path.write_text("sample,1.5,ok,foo,bar\n")
        self.assertKind(path, "text_unknown", None, ())
        path.write_text("1.5, 0.5, -1.0, 2, 0\n")
        self.assertKind(path, "text_unknown", None, ())
        path.write_text("0, 0.5, -1.0, 2, 0\n1, 1e-09, -1.0, 2, 0\n")
        self.assertKind(path, "print_check", "print_check", ("UHFr", "UHFk"))

    def test_status_of_unknown_solver(self):
        path = self.tmp / "scf_status.dat"
        path.write_text("format_version = 1\nsolver = RPA\n")
        self.assertKind(path, "text_unknown", None, ())


class TestEdgeCases(_TempCase):

    def test_empty_file(self):
        path = self.tmp / "check.dat"
        path.write_bytes(b"")
        kind = detect_kind(path)
        self.assertEqual(triple(kind), ("empty", None, ()))
        self.assertEqual(kind.format, "empty")

    def test_binary(self):
        path = self.tmp / "blob.dat"
        path.write_bytes(bytes(range(256)))
        kind = detect_kind(path)
        self.assertEqual(triple(kind), ("binary", None, ()))
        self.assertEqual(kind.format, "binary")

    def test_unknown_npz(self):
        path = self.tmp / "x.npz"
        np.savez(path, x=1)
        kind = detect_kind(path)
        self.assertEqual(triple(kind), ("npz_unknown", None, ()))
        self.assertEqual(kind.format, "npz")

    def test_kind_ignores_name(self):
        out = fixture("uhfk_u8").parent / "output"
        shutil.copy(out / "eigen.dat.npz", self.tmp / "green.npz")
        self.assertKind(self.tmp / "green.npz", "uhfk_eigen", "eigen", ("UHFk",))
        shutil.copy(out / "energy.dat", self.tmp / "chiq.npz")
        self.assertKind(self.tmp / "chiq.npz", "energy", "energy", ("UHFk",))

    def test_truncated_npz(self):
        source = fixture("uhfk_u8").parent / "output" / "eigen.dat.npz"
        path = self.tmp / "eigen.npz"
        path.write_bytes(source.read_bytes()[:100])
        kind = detect_kind(path)
        self.assertEqual(triple(kind), ("npz_unreadable", None, ()))
        self.assertEqual(kind.format, "npz")
        self.assertRegex(kind.meta["error"], r"^\w+Error: ")

    def test_pickled_scalar(self):
        path = self.tmp / "chiq_s.npz"
        np.savez(path, chiq_s=np.zeros((2, 1)), x=np.array(object(), dtype=object))
        with payload_guard() as calls:
            kind = detect_kind(path)
        self.assertEqual(triple(kind), ("flex_chiq_s", "chiq_s", ("FLEX",)))
        self.assertIn("|O", kind.meta["omitted_scalars"]["x"])
        self.assertEqual(calls, [])

    def test_omitted_member_present_value_absent(self):
        # an omitted 0-d member counts as present for the membership tests and
        # absent for the value tests
        path = self.tmp / "gap_dynamic.npz"
        np.savez(path, gap=np.zeros((1, 1, 2, 2, 1, 2)), iomega=np.zeros(2),
                 frequency=np.array("dynamic", dtype=object))
        kind = detect_kind(path)
        self.assertEqual(triple(kind), ("npz_unknown", None, ()))
        self.assertIn("frequency", kind.meta["omitted_scalars"])
        # a FLEX marker stored as an object is still a FLEX marker: one of the
        # two is present, so the archive is ambiguous, never keyed
        np.savez(path, gap=np.zeros((1, 1, 2, 2, 1, 2)), iomega=np.zeros(2),
                 frequency=np.array("dynamic"), state=np.array("x", dtype=object))
        kind = detect_kind(path)
        self.assertEqual(triple(kind), ("ambiguous", None, ("FLEX", "hwave_sc")))
        self.assertEqual(kind.meta["matches"], ("flex_bond_pairing_gap", "sc_gap_dynamic"))
        self.assertIn("state", kind.meta["omitted_scalars"])
        # both markers as objects next to bond_channels: the FLEX in-process
        # pairing archive (no key), not the hwave_sc dynamic gap
        np.savez(path, gap=np.zeros((1, 1, 2, 2, 1, 2)), iomega=np.zeros(2),
                 frequency=np.array("dynamic"), bond_channels=np.array(True),
                 scf_converged=np.array(True, dtype=object),
                 state=np.array("x", dtype=object))
        self.assertKind(path, "flex_bond_pairing_gap", None, ("FLEX",))

    def test_damaged_zip_directory(self):
        # a central directory that zipfile refuses with exceptions other than
        # BadZipFile: an unknown zip version (NotImplementedError) and a
        # member name flagged UTF-8 that is not UTF-8 (UnicodeDecodeError)
        source = self.tmp / "source.npz"
        np.savez(source, chiq=np.zeros((2, 1)))
        data = source.read_bytes()
        central = data.index(b"PK\x01\x02")

        def damaged(name, edit):
            raw = bytearray(data)
            edit(raw)
            path = self.tmp / name
            path.write_bytes(bytes(raw))
            return path

        def version(raw):
            raw[central + 6:central + 8] = b"\xff\x00"

        def utf8_name(raw):
            flags = int.from_bytes(raw[central + 8:central + 10], "little") | 0x800
            raw[central + 8:central + 10] = flags.to_bytes(2, "little")
            raw[central + 46] = 0xFF

        for name, edit, cause in (("version.npz", version, "NotImplementedError"),
                                  ("name.npz", utf8_name, "UnicodeDecodeError")):
            path = damaged(name, edit)
            with self.assertRaises(Exception) as ctx:
                zipfile.ZipFile(path)
            self.assertEqual(type(ctx.exception).__name__, cause)
            kind = detect_kind(path)
            self.assertEqual(triple(kind), ("npz_unreadable", None, ()), name)
            self.assertEqual(kind.format, "npz")
            self.assertIn(cause, kind.meta["error"])

    def test_spin_orbital_bond_static_gap(self):
        # the member set the writer of the spin-orbital bond static gap
        # archive writes (eliashberg/static.py:1532, so_solve.py:308-345),
        # with its producer_stage
        from hwave.solver.eliashberg.so_solve import _so_bond_gap_members
        members = {name: np.zeros(2) for name in _so_bond_gap_members(listed=True)}
        members.update(gap=np.zeros((2, 2, 4, 1, 1)),
                       producer_stage=np.array("sc_so_bond_static"))
        path = self.tmp / "gap.npz"
        np.savez(path, **members)
        kind = detect_kind(path)
        self.assertEqual(triple(kind), ("sc_so_bond_gap", None, ("hwave_sc",)))
        self.assertEqual(kind.evidence, ("gap", "producer_stage"))

    def test_scf_token_only_in_header(self):
        # a scf_converged= token in a comment after the value line is not a
        # header token
        path = self.tmp / "eigenvalue.dat"
        path.write_text("# Dynamic Eliashberg leading eigenvalue\n2.5e-01\n"
                        "# note scf_converged=true\n")
        self.assertKind(path, "sc_eigenvalue", "eliashberg:eigenvalue", ("hwave_sc",))

    def test_eigenvalue_title_after_data_line(self):
        path = self.tmp / "eigenvalue.dat"
        path.write_text("0.25\n# Iteration eigenvalue\n0.25\n")
        self.assertKind(path, "text_unknown", None, ())
        path.write_text("# a = 1\n# Iteration eigenvalue\n0.25\n")
        self.assertKind(path, "sc_eigenvalue", "eliashberg:eigenvalue", ("hwave_sc",))

    def test_bad_npy_header(self):
        path = self.tmp / "side.npy"
        path.write_bytes(b"\x93NUMPY\x01\x00\x10\x00{'descr': garbage" + b"\0" * 32)
        kind = detect_kind(path)
        self.assertEqual(triple(kind), ("npy_unreadable", None, ()))
        self.assertEqual(kind.format, "npy")
        self.assertIn("error", kind.meta)

    def test_permission_denied(self):
        if os.geteuid() == 0:
            self.skipTest("root reads any file")
        path = self.tmp / "energy.dat"
        path.write_text("NCond = 1.0\n")
        os.chmod(path, 0)
        self.addCleanup(os.chmod, path, 0o600)
        kind = detect_kind(path)
        self.assertEqual(triple(kind), ("unreadable", None, ()))
        self.assertEqual(kind.format, "unreadable")
        self.assertTrue(kind.meta["error"].startswith("PermissionError: "))

    def test_ambiguous_signature(self):
        path = self.tmp / "both.npz"
        np.savez(path, chiq_s=np.zeros((2, 1)), sigma=np.zeros((2, 1)))
        kind = detect_kind(path)
        self.assertEqual(triple(kind), ("ambiguous", None, ("FLEX",)))
        self.assertEqual(kind.meta["matches"], ("flex_chiq_s", "flex_sigma"))

    def test_gap_text_neutral(self):
        gap, _ = W.write_static_outputs(self.tmp)
        kind = detect_kind(gap)
        self.assertEqual(triple(kind), ("gap_text", None, ("FLEX", "hwave_sc")))
        self.assertEqual(kind.meta["note"], "hwave_sc gap or FLEX in-process "
                         "bond-pairing gap; the content does not tell which")

    def test_gap_one_flex_marker(self):
        cases = {"scf_only": {"scf_converged": True},
                 "state_only": {"state": "final_green"},
                 "both_no_bond": {"scf_converged": True, "state": "final_green"},
                 "bond_scf_only": {"bond_channels": True, "scf_converged": True}}
        for name, meta in cases.items():
            path = W.write_dynamic_gap(self.tmp, meta, npz_file=name + ".npz")
            kind = detect_kind(path)
            self.assertEqual(triple(kind), ("ambiguous", None, ("FLEX", "hwave_sc")), name)
            self.assertEqual(kind.meta["matches"],
                             ("flex_bond_pairing_gap", "sc_gap_dynamic"), name)

    def test_spin_orbital_combined_chiq(self):
        # the combined FLEX archive of a spin-orbital run: chiq with chiq_s
        # and/or chiq_c (flex.py:6262-6279)
        path = self.tmp / "chiq.npz"
        for extra in (("chiq_s",), ("chiq_c",), ("chiq_s", "chiq_c")):
            np.savez(path, chiq=np.zeros((2, 1)), index_convention=np.array("spin_block"),
                     **{name: np.zeros((2, 1)) for name in extra})
            kind = detect_kind(path)
            self.assertEqual(triple(kind), ("flex_chiq", "chiq", ("FLEX",)), extra)
            self.assertEqual(kind.evidence, tuple(sorted(("chiq",) + extra)))

    def test_gap_without_stage_is_unknown(self):
        path = self.tmp / "gap.npz"
        np.savez(path, gap=np.zeros((1, 1, 2, 2, 1)))
        self.assertKind(path, "npz_unknown", None, ())

    def test_oversized_scalar(self):
        path = self.tmp / "chiq_c.npz"
        np.savez(path, chiq_c=np.zeros((2, 1)), x=np.array("a" * 100000))
        kind = detect_kind(path)
        self.assertEqual(triple(kind), ("flex_chiq_c", "chiq_c", ("FLEX",)))
        self.assertEqual(kind.meta["omitted_scalars"]["x"], "itemsize 400000 > 4096")

    def test_structured_scalar(self):
        path = self.tmp / "sigma.npz"
        rec = np.zeros((), dtype=[("a", "<f8"), ("b", "<i4")])
        np.savez(path, sigma=np.zeros((2, 1)), x=rec)
        kind = detect_kind(path)
        self.assertEqual(triple(kind), ("flex_sigma", "sigma", ("FLEX",)))
        self.assertTrue(kind.meta["omitted_scalars"]["x"].startswith("dtype "))
        self.assertTrue(kind.meta["omitted_scalars"]["x"].endswith(" not read"))

    def test_compressed_expansion(self):
        # a 0-d S4096 member is read; a 0-d member whose stream inflates past
        # 64 KiB (header of a float, then 200 000 bytes) is omitted after at
        # most 64 KiB + 1 bytes
        path = self.tmp / "chiq.npz"
        np.savez_compressed(path, chiq=np.zeros((2, 1)), s=np.array(b"x" * 4096))
        buf = io.BytesIO()
        np.lib.format.write_array(buf, np.array(1.0))
        with zipfile.ZipFile(path, "a", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("big.npy", buf.getvalue() + b"\0" * 200000)
        original_open = zipfile.ZipFile.open
        reads = {}

        def recording_open(self, name, *args, **kwargs):
            stream = original_open(self, name, *args, **kwargs)
            original_read = stream.read
            key = name if isinstance(name, str) else name.filename

            def read(n=-1):
                data = original_read(n)
                reads.setdefault(key, []).append(len(data))
                return data
            stream.read = read
            return stream

        with mock.patch.object(zipfile.ZipFile, "open", recording_open):
            values, omitted = _io.bounded_scalars(path)
            kind = detect_kind(path)
        self.assertEqual(values["s"], b"x" * 4096)
        self.assertEqual(omitted, {"big": "more than 65536 bytes"})
        self.assertNotIn("big", values)
        self.assertTrue(reads["big.npy"])
        self.assertTrue(all(n <= LIMIT + 1 for n in reads["big.npy"]))
        self.assertEqual(triple(kind), ("chiq", "chiq", ("RPA", "FLEX")))
        self.assertEqual(kind.meta["omitted_scalars"]["big"], "more than 65536 bytes")

    def test_utf8_cut_at_boundary(self):
        path = self.tmp / "text.dat"
        text = "a" * (LIMIT - 2) + "日" + "\nmore\n"
        data = text.encode("utf-8")
        self.assertEqual(len(data[:LIMIT]), LIMIT)
        with self.assertRaises(UnicodeDecodeError):
            data[:LIMIT].decode("utf-8")
        path.write_bytes(data)
        kind = detect_kind(path)
        self.assertEqual(kind.format, "text")
        self.assertEqual(kind.kind, "text_unknown")

    def test_partial_last_line(self):
        prefix = "NCond = 1.0\nChemicalPotential = 0.0\n"
        fill = LIMIT - 3 - len(prefix)
        n, rest = divmod(fill, 9)
        body = prefix + "Sz = 0.0\n" * (n - 1) + "Sx = " + "0" * (rest + 3) + "\n"
        self.assertEqual(len(body), LIMIT - 3)
        data = (body + "NCo" + "nd = 2.00\n").encode()
        self.assertEqual(len(data), LIMIT + 10)
        path = self.tmp / "energy.dat"
        path.write_bytes(data)
        self.assertKind(path, "energy", "energy", ("FLEX",))
        # the same head at EOF keeps its last line: "NCo" is not key = value
        path.write_bytes(data[:LIMIT])
        self.assertKind(path, "text_unknown", None, ())

    def test_path_with_nul(self):
        with self.assertRaises(MissingOutputError):
            detect_kind(str(self.tmp / "a\x00b"))

    def test_empty_archive(self):
        path = self.tmp / "empty.npz"
        np.savez(path)
        self.assertEqual(path.read_bytes()[:4], b"PK\x05\x06")
        kind = detect_kind(path)
        self.assertEqual(triple(kind), ("npz_unknown", None, ()))
        self.assertEqual(kind.format, "npz")

    def test_directory_refused(self):
        with self.assertRaises(MissingConfigError) as ctx:
            detect_kind(self.tmp)
        self.assertTrue(ctx.exception.message.startswith(
            "{} is a directory".format(self.tmp)))
        self.assertEqual(ctx.exception.hint, "use discover_run(directory)")

    def test_missing_path(self):
        with self.assertRaises(MissingOutputError):
            detect_kind(self.tmp / "absent.dat")

    def test_long_text_reads_64k(self):
        path = self.tmp / "green.dat"
        path.write_text("0 0 0 0 0.5 0.0\n" * (1 << 16))
        self.assertEqual(path.stat().st_size, 1 << 20)
        original = kinds._read_head
        limits = []

        def recording(p, limit=LIMIT):
            limits.append(limit)
            return original(p, limit)

        with mock.patch.object(kinds, "_read_head", recording):
            kind = detect_kind(path)
        self.assertEqual(kind.kind, "index_value_text")
        self.assertEqual(limits, [LIMIT])

    def test_read_head(self):
        path = self.tmp / "x.dat"
        path.write_bytes(b"abc")
        self.assertEqual(kinds._read_head(path, 3), (b"abc", True))
        self.assertEqual(kinds._read_head(path, 2), (b"ab", False))
        self.assertEqual(kinds._read_head(path, 5), (b"abc", True))


class TestFileKind(_TempCase):

    def test_frozen(self):
        path = self.tmp / "x.npz"
        np.savez(path, chiq_s=np.zeros((2, 1)), x=np.array(object(), dtype=object))
        kind = detect_kind(path)
        self.assertIsInstance(kind, FileKind)
        assert_deep_frozen(kind)
        with self.assertRaises(dataclasses.FrozenInstanceError):
            kind.kind = "other"
        with self.assertRaises(TypeError):
            kind.meta["note"] = "x"
        with self.assertRaises(TypeError):
            kind.meta["omitted_scalars"]["y"] = "x"
        self.assertEqual(kind.path, path)
        self.assertEqual(kind.evidence, ("chiq_s",))

    def test_no_field_defaults(self):
        for f in dataclasses.fields(FileKind):
            self.assertIs(f.default, dataclasses.MISSING, f.name)
            self.assertIs(f.default_factory, dataclasses.MISSING, f.name)

    def test_signature_table(self):
        npz = {name for name, sig in kinds.KIND_SIGNATURES.items() if sig.format == "npz"}
        text = {name for name, sig in kinds.KIND_SIGNATURES.items() if sig.format == "text"}
        self.assertEqual(npz, {
            "flex_bond_archive", "flex_bond_pairing_gap", "sc_gap_dynamic", "sc_gap_npz",
            "flex_chiq", "flex_chiq_s", "flex_chiq_c", "chiq", "chi0q", "flex_sigma",
            "flex_green", "uhfk_green", "uhfk_eigen", "uhfr_eigen", "uhfk_trans_mod",
            "sc_so_bond_gap"})
        self.assertEqual(text, {
            "scf_status", "energy", "sc_eigenvalue", "flex_bond_pairing_eigenvalue",
            "gap_text", "print_check", "uhfr_initial", "index_value_text",
            "two_index_value_text"})
        for name, sig in kinds.KIND_SIGNATURES.items():
            self.assertEqual(sig.kind, name)
            self.assertTrue(set(sig.producers) <= set(kinds.PRODUCERS), name)

    def test_member_headers(self):
        path = fixture("uhfk_u8").parent / "output" / "eigen.dat.npz"
        headers = _io.member_headers(path)
        self.assertEqual(headers["eigenvalue"][0], (4, 8))
        self.assertEqual(headers["momentum_convention"][0], ())
        self.assertEqual(headers["momentum_convention"][1].kind, "U")


if __name__ == "__main__":
    unittest.main()
