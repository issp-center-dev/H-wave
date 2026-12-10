"""The device rows of the spin-orbital bond admission plan
(``so_bond.plan_so_bond(..., compute="device")``).

* ``compute = "host"`` (the default, explicit or omitted) keeps every row,
  peak, reason and refusal of the host plan: the digests of every parameter
  set of ``tests/test_so_bond_plan_flex.py`` (``existing_plan_cases`` and the
  four ``_FLEX_ROWS`` keys) hash to the total recorded at caa18cd7
  (numpy 2.4.6 and 1.26.4 give the same total).
* ``compute = "device"`` keeps the host rows except that a device store
  (``placement_request = "device"``) drops the host ``chibar`` (and
  ``w_slot``) rows; it adds the host rows of a device run (the pinned
  stager, the exact-guard gathers, the host copy of the archive slot) and
  the device rows, each checked here against a formula written out in this
  module.
* The device peak is ``1.25 x`` the largest device phase total; over the
  device cap the refusal is ``so_bond.DEVICE_OVER_TEXT``; over the host cap
  the refusal is the host text, also under device compute.
"""
import hashlib
import itertools
import json
import unittest
from unittest import mock

from hwave.solver import flex_so_bond, so_bond, staging
from hwave.solver.so_bond import SOBondCaps, plan_so_bond

from tests import test_so_bond_plan_flex as PF

E = 16
NOCAP = SOBondCaps(None, None, None)
_PACKED = "so bond layout: sz_packed (S_z conserved)"
#: sha256 over the host literals of the 446 parameter sets at caa18cd7
_HOST_TOTAL = "f442b3cfd63a869d36661fd0543c27e48ea3ace6baf0d8fbd9f94d9747511c71"
#: the (nmat, nvol, B, nd, nb, layout) of the row-formula cases
_CASES = ((8, 16, 3, 2, 4, "dense"), (8, 16, 3, 2, 4, "sz_packed"),
          (32, 64, 5, 4, 8, "sz_packed"))
_SCF = dict(depth=2, mixing="anderson", n_types=3)


def _entries(layout, B, nd):
    """S: the entries of one ND x ND code-slot matrix."""
    if layout == "dense":
        return (B * nd * nd) ** 2
    norb = nd // 2
    n0, n1 = 2 * B * norb * norb, B * norb * norb
    return n0 * n0 + 2 * n1 * n1


def _kwargs(nmat, nvol, B, nd, nb, layout, keep, placement="host", compute="device",
            caps=NOCAP, **more):
    """plan_so_bond arguments of a FLEX plan with the SCF rows and (for
    device compute) the device rows of flex_so_bond."""
    res, ext = flex_so_bond.flex_so_bond_rows(
        nmat=nmat, nvol=nvol, nd=nd, archive=("npz", 2 ** 20) if keep else None, **_SCF)
    kw = dict(nmat=nmat, nvol=nvol, B=B, nd=nd, nb=nb, consumers=("flex_scf",), caps=caps,
              layout=layout, layout_reason=None if layout == "dense" else _PACKED,
              keep_chi=keep, resident_rows=res, extra_rows=ext, compute=compute,
              placement_request=placement)
    if compute == "device":
        dres, dext = flex_so_bond.flex_so_bond_device_rows(nmat=nmat, nvol=nvol, nd=nd, B=B,
                                                           layout=layout)
        kw.update(device_resident_rows=dres, device_extra_rows=dext)
    kw.update(more)
    return kw


def _expected(nmat, nvol, B, nd, nb, layout, keep, placement, guard=True):
    """(host rows to add, host row names to drop, device rows): the formulas."""
    P = nd * nd
    ND = B * P
    S = _entries(layout, B, nd)
    G = E * nmat * nvol * P
    C = E * nmat * nvol * P * P
    pair = E * nvol * (3 * nmat * P * P + 3 * nmat * P + 8 * P)
    dev = placement == "device"
    book = 65536 + (0 if layout == "dense" else 8 * (2 * ND + 2 * P) + P * P)
    host_add = [("resident", "pinned_stager", 268435456),
                ("dressing", "guard_exact_gather", E * nb * nvol * S)]
    if dev and keep:
        host_add += [("archive_transfer", "archive_slot_host", E * nmat * nvol * S),
                     ("archive_write", "archive_slot_host", E * nmat * nvol * S)]
    host_drop = {("resident", "chibar")} if dev else set()
    staged = [] if dev else [("x_batch_staged", E * nb * nvol * S)]
    d = [("resident", "gamma_b", E * nvol * S)]
    if dev:
        d += [("resident", "chibar", E * nmat * nvol * S)]
    d += [("resident", "fft_plan_cache", 2 * E * nmat * nvol * P * P),
          ("resident", "flex_arrays", 5 * G), ("resident", "green_tails", 2 * G),
          ("resident", "eigenpairs", 2 * E * nvol * nd * nd),
          ("resident", "device_bookkeeping", book),
          ("bubble", "bubble_pair_block", pair),
          ("dressing", "dress_batch", 7 * E * nb * nvol * S),
          ("dressing", "guard_workspace", 4 * E * nb * nvol * S if guard else 0),
          ("dressing", "channel0_copy", 2 * E * nb * nvol * P * P)]
    d += [("dressing",) + s for s in staged]
    d += [("w_conversion", "w_batch_workspace", 4 * E * nb * nvol * S),
          ("w_conversion", "y_batch", E * nb * nvol * S),
          ("w_conversion", "w_batch_out", E * nb * nvol * S)]
    d += [("w_conversion",) + s for s in staged]
    d += [("transport", "transport", 4 * G + 6 * C)]
    if not dev:
        d += [("transport", "transport_pair_staged", C)]
    for ph in ("green_mu", "convergence", "post_scf"):
        d += [(ph, "dyson", 3 * G)]
    if keep:
        d += [("archive_bubble", "bubble_pair_block", pair),
              ("archive_dressing", "dress_batch", 7 * E * nb * nvol * S),
              ("archive_dressing", "guard_workspace", 4 * E * nb * nvol * S if guard else 0)]
        d += [("archive_dressing",) + s for s in staged]
    return host_add, host_drop, d


def _all_cases():
    return itertools.product(_CASES, (False, True), ("host", "device"))


def _host_literal_total(extra_kw):
    """The caa18cd7 record of the host literals, with ``extra_kw`` added to
    every call (sha256 over the per-case digest, peak, phase and reason)."""
    cases = list(PF.existing_plan_cases())
    for (nmat, nvol, B, nd, layout) in PF._FLEX_ROWS:
        kw = dict(nmat=nmat, nvol=nvol, B=B, nd=nd, consumers=("flex_scf",), caps=PF.NOCAP,
                  layout=layout, layout_reason=None if layout == "dense" else PF._PACKED)
        cases.append(("flex {}".format((nmat, nvol, B, nd, layout)), kw))
    rec = {}
    plans = []
    for label, kw in cases:
        try:
            p = plan_so_bond(**dict(kw, **extra_kw))
            o = (p.rows, float(p.peak_host), p.reason, p.peak_phase)
            plans.append(p)
        except ValueError as e:
            o = ("ValueError", str(e))
        ok = o[0] != "ValueError"
        rec[label] = {"digest": PF._digest(o), "peak_host": o[1] if ok else None,
                      "peak_phase": o[3] if ok else None, "reason": o[2] if ok else o[1]}
    total = hashlib.sha256(json.dumps(rec, sort_keys=True).encode()).hexdigest()
    return len(rec), total, plans


class TestHostUnchanged(unittest.TestCase):

    def test_host_literals(self):
        for extra in ({}, {"compute": "host"}, {"compute": "host", "placement_request": "host"}):
            with self.subTest(extra=extra):
                n, total, plans = _host_literal_total(extra)
                self.assertEqual(n, 446)
                self.assertEqual(total, _HOST_TOTAL)
                self.assertEqual(len(plans), 430)
                for p in plans:
                    self.assertEqual((p.compute, p.placement, p.kernel_residency), ("host",) * 3)
                    self.assertEqual(p.device_rows, ())
                    self.assertIsNone(p.peak_device)
                    self.assertEqual(p.peak_device_phase, "")

    def test_phase_total_device_refused_on_host(self):
        p = plan_so_bond(**_kwargs(8, 16, 3, 2, 4, "dense", False, compute="host"))
        with self.assertRaises(ValueError) as cm:
            p.phase_total_device("dressing")
        self.assertEqual(str(cm.exception), "SOBondPlan.phase_total_device: the plan computes "
                                            "on the host (no device rows)")


class TestDeviceRows(unittest.TestCase):

    def test_row_formulas(self):
        for case, keep, placement in _all_cases():
            nmat, nvol, B, nd, nb, layout = case
            with self.subTest(case=case, keep=keep, placement=placement):
                host = plan_so_bond(**_kwargs(*case, keep, compute="host"))
                plan = plan_so_bond(**_kwargs(*case, keep, placement=placement))
                add, drop, dev = _expected(*case, keep, placement)
                want_host = [r for r in host.rows if r[:2] not in drop] + add
                self.assertEqual(sorted(plan.rows), sorted(want_host))
                self.assertEqual(sorted(plan.device_rows), sorted(dev))
                self.assertEqual(len(set(plan.device_rows)), len(plan.device_rows))
                names = {(ph, n) for ph, n, _ in plan.device_rows}
                staged = {("dressing", "x_batch_staged"), ("w_conversion", "x_batch_staged"),
                          ("transport", "transport_pair_staged")}
                self.assertEqual(staged <= names, placement == "host")
                self.assertFalse(staged & names and placement == "device")
                self.assertEqual(("resident", "chibar") in names, placement == "device")
                host_names = {(ph, n) for ph, n, _ in plan.rows}
                self.assertEqual(("resident", "chibar") not in host_names,
                                 placement == "device")
                self.assertIn(("resident", "pinned_stager", 268435456), plan.rows)
                self.assertEqual(staging.PINNED_STAGING_BYTES, 268435456)
                self.assertIn(("dressing", "guard_exact_gather"), host_names)
                self.assertEqual((plan.compute, plan.placement, plan.kernel_residency),
                                 ("device", placement, "device"))
                self.assertTrue(all(type(b) is int for _, _, b in plan.device_rows))
                # every non-device field of the plan is the host plan's
                for f in ("nmat", "nb", "dress_capacity", "consumers", "slots", "aliases",
                          "layout", "keep_chi", "ND"):
                    self.assertEqual(getattr(plan, f), getattr(host, f))

    def test_w_slot_follows_placement(self):
        for placement in ("host", "device"):
            with self.subTest(placement=placement):
                plan = plan_so_bond(**_kwargs(8, 16, 3, 2, 4, "dense", False,
                                              placement=placement, w_in_place=False))
                slot = E * 8 * 16 * _entries("dense", 3, 2)
                dev = ("resident", "w_slot", slot) in plan.device_rows
                hst = ("resident", "w_slot", slot) in plan.rows
                self.assertEqual((dev, hst), (placement == "device", placement == "host"))

    def test_device_bookkeeping_formula(self):
        bb = flex_so_bond.device_bookkeeping_bytes
        self.assertEqual(flex_so_bond.HEADER_ALLOWANCE, 65536)
        self.assertEqual(bb(B=5, nd=4, layout="sz_packed"), 8 * (2 * 80 + 2 * 16) + 16 ** 2
                         + 65536)
        self.assertEqual(bb(B=5, nd=4, layout="dense"), 65536)
        for B, nd, layout in itertools.product((1, 3, 5, 9), (2, 4, 6),
                                               ("dense", "sz_packed")):
            with self.subTest(B=B, nd=nd, layout=layout):
                total = 0
                for spec in flex_so_bond.DEVICE_INDEX_CACHE:
                    if spec.lifetime in ("store", "solve") and layout in spec.layouts:
                        for shape in spec.shape(B, nd):
                            n = 1
                            for s in shape:
                                n *= s
                            total += n * spec.dtype.itemsize
                self.assertEqual(bb(B=B, nd=nd, layout=layout),
                                 total + flex_so_bond.HEADER_ALLOWANCE)
        cached = {s.name for s in flex_so_bond.DEVICE_INDEX_CACHE
                  if s.lifetime in ("store", "solve")}
        self.assertEqual(cached, {"local_d", "rp_d", "off_mask_d", "c0_d", "pb_perm_d"})
        self.assertFalse({"pp_gather", "gp_cross"} & {s.name for s in
                                                      flex_so_bond.DEVICE_INDEX_CACHE})

    def test_peak_device_is_max_phase(self):
        for case, keep, placement in _all_cases():
            with self.subTest(case=case, keep=keep, placement=placement):
                plan = plan_so_bond(**_kwargs(*case, keep, placement=placement))
                phases = list(plan.consumers)
                for ph, _, _ in plan.rows + plan.device_rows:
                    if ph != "resident" and ph not in phases:
                        phases.append(ph)
                resident = sum(b for ph, _, b in plan.device_rows if ph == "resident")
                totals = {ph: resident + sum(b for p, _, b in plan.device_rows if p == ph)
                          for ph in phases}
                for ph in phases:
                    self.assertEqual(plan.phase_total_device(ph), totals[ph])
                peak = max(totals.values())
                self.assertEqual(plan.peak_device, 1.25 * peak)
                first = next(ph for ph in phases if totals[ph] == peak)
                self.assertEqual(plan.peak_device_phase, first)
                # the host peak keeps the host arithmetic over the host rows
                self.assertEqual(plan.peak_host, 1.25 * max(plan.phase_total(ph)
                                                            for ph in phases))
                with self.assertRaises(ValueError):
                    plan.phase_total_device("no_such_phase")
                cap = "unchecked"
                self.assertTrue(plan.reason.endswith(
                    "; compute on the device, bond store in {} memory; estimated device peak "
                    "{:.3f} GiB in phase {}; device cap {}".format(
                        placement, plan.peak_device / 2 ** 30, first, cap)), plan.reason)
                self.assertIn("{} layout, {} placement;".format(case[5], placement),
                              plan.reason)
        plan = plan_so_bond(**_kwargs(*_CASES[0], False, caps=SOBondCaps(None, None, 2.0e9)))
        self.assertTrue(plan.reason.endswith("; device cap 1.863 GiB"), plan.reason)
        self.assertEqual(plan.cap_device, 2.0e9)

    def test_guard_row_zero_without_guard(self):
        for case, keep, placement in _all_cases():
            with self.subTest(case=case, keep=keep, placement=placement):
                plan = plan_so_bond(**_kwargs(*case, keep, placement=placement,
                                              device_guard=False))
                _, _, dev = _expected(*case, keep, placement, guard=False)
                self.assertEqual(sorted(plan.device_rows), sorted(dev))
                guard = [r for r in plan.device_rows if r[1] == "guard_workspace"]
                self.assertEqual(len(guard), 2 if keep else 1)
                self.assertTrue(all(b == 0 for _, _, b in guard))

    def test_device_over_cap_text(self):
        kw = _kwargs(*_CASES[1], True, placement="device")
        ref = plan_so_bond(**kw)
        cap = ref.peak_device * 0.9
        table = "rows (phase  name  bytes):\n" + "\n".join(
            "  {}  {}  {}".format(*r) for r in ref.device_rows)
        for note, rem in ((None, None), ("N.", None), ("N.", "A.")):
            with self.subTest(note=note, rem=rem):
                with self.assertRaises(ValueError) as cm:
                    plan_so_bond(**dict(kw, caps=SOBondCaps(None, None, cap), remedy_note=note,
                                        archive_remedy=rem))
                text = ""
                if note is not None:
                    text = " " + note
                if rem is not None and ref.peak_device_phase.startswith("archive_"):
                    text += " " + rem
                want = so_bond.DEVICE_OVER_TEXT.format(
                    solver="FLEX", peak=ref.peak_device / 2 ** 30, phase=ref.peak_device_phase,
                    B=3, ND=12, nvol=16, nmat=8, nb=4, placement="device", cap=cap / 2 ** 30,
                    note=text, rows=table)
                self.assertEqual(str(cm.exception), want)
        self.assertTrue(so_bond.DEVICE_OVER_TEXT.startswith(
            "spin-orbital bond {solver} needs an estimated device peak of {peak:.2f} GiB in "
            "phase {phase} (B = {B} channels, ND = B·(2·norb_phys)² = {ND}, nvol = {nvol}, "
            "Nmat = {nmat}, frequency batch {nb}, bond store in {placement} memory) but 0.9 × "
            "the available device memory is {cap:.2f} GiB.{note} Reduce Nmat or the k grid, "
            "set [mode.param] longitudinal_bond_store = \"host\" when the store is the excess, "
            "or run with gpu = false.\n{rows}"))
        # at the cap: admitted
        plan_so_bond(**dict(kw, caps=SOBondCaps(None, None, ref.peak_device)))

    def test_host_over_cap_text_on_device_compute(self):
        for placement in ("host", "device"):
            for keyed in (False, True):
                with self.subTest(placement=placement, keyed=keyed):
                    kw = _kwargs(*_CASES[0], False, placement=placement)
                    ref = plan_so_bond(**kw)
                    more = dict(cap_key=PF.KEY) if keyed else {}
                    for dcap in (None, ref.peak_device * 0.5):
                        caps = SOBondCaps(ref.peak_host * 0.9, None, dcap)
                        with self.assertRaises(ValueError) as cm:
                            plan_so_bond(**dict(kw, caps=caps, **more))
                        msg = str(cm.exception)
                        self.assertTrue(msg.startswith(
                            "spin-orbital bond FLEX needs an estimated peak of {:.2f} GiB in "
                            "phase {} (B = 3".format(ref.peak_host / 2 ** 30, ref.peak_phase)),
                            msg)
                        self.assertIn("but the cap is", msg)
                        self.assertNotIn("device", msg.split("\n")[0])
                        self.assertIn("  resident  pinned_stager  268435456", msg)

    def test_refusals(self):
        base = dict(nmat=8, nvol=5, B=3, nd=2, consumers=("flex_scf",), caps=NOCAP)
        for kw, msg in (
                (dict(placement_request="gpu"),
                 "plan_so_bond: placement_request must be 'host' or 'device', got 'gpu'"),
                (dict(compute="cuda"),
                 "plan_so_bond: compute must be 'host' or 'device', got 'cuda'"),
                (dict(placement_request="device"),
                 "plan_so_bond: a device store needs compute = 'device'"),
                (dict(placement_request="device", compute="host"),
                 "plan_so_bond: a device store needs compute = 'device'"),
                (dict(device_resident_rows=(("x", 1),)),
                 "plan_so_bond: device rows need compute = 'device'"),
                (dict(device_extra_rows=(("transport", "x", 1),), compute="host"),
                 "plan_so_bond: device rows need compute = 'device'"),
                (dict(compute="device", consumers=("chi_dynamic",)),
                 "plan_so_bond: compute = 'device' needs the consumer flex_scf, got the "
                 "consumers vertex, chi_dynamic"),
                (dict(compute="device", caps=SOBondCaps(None, None, -1.0)),
                 "plan_so_bond: caps.device_bytes must be None (unchecked) or a finite number "
                 "of bytes >= 0, got -1.0"),
                (dict(compute="device", device_resident_rows=(("gamma_b", 1),)),
                 "plan_so_bond: device resident row 'gamma_b' duplicates a device row of the "
                 "plan"),
                (dict(compute="device", device_extra_rows=(("resident", "x", 1),)),
                 "plan_so_bond: device_extra_rows must hold (phase, name, bytes) tuples with "
                 "non-empty string phase and name, a phase other than 'resident' and bytes an "
                 "integer >= 0, got ('resident', 'x', 1)")):
            with self.subTest(kw=kw):
                with self.assertRaises(ValueError) as cm:
                    plan_so_bond(**dict(base, **kw))
                self.assertEqual(str(cm.exception), msg)
        self.assertEqual(so_bond.PLACEMENTS, ("host", "device"))
        self.assertEqual(so_bond.COMPUTES, ("host", "device"))


class TestMutation(unittest.TestCase):

    def test_dropping_a_device_row_fails(self):
        case = _CASES[2]
        # the reference first
        _, _, want = _expected(*case, True, "host")
        plan = plan_so_bond(**_kwargs(*case, True, placement="host"))
        self.assertEqual(sorted(plan.device_rows), sorted(want))
        original = so_bond._device_plan_rows
        calls = []

        def dropped(*args, **kw):
            calls.append(1)
            return tuple(r for r in original(*args, **kw) if r[1] != "guard_workspace")

        with mock.patch.object(so_bond, "_device_plan_rows", dropped):
            broken = plan_so_bond(**_kwargs(*case, True, placement="host"))
        self.assertTrue(calls)                                   # the break applied
        self.assertFalse(any(r[1] == "guard_workspace" for r in broken.device_rows))
        self.assertNotEqual(sorted(broken.device_rows), sorted(want))
        miss = 1.0 - broken.phase_total_device("dressing") / plan.phase_total_device("dressing")
        self.assertGreaterEqual(miss, 1e-3)


class TestFlexDeviceRows(unittest.TestCase):

    def test_literal(self):
        # nmat 8, nvol 16, nd 4, B 3: G = 32768, C = 524288, P = 16, ND = 48
        packed = flex_so_bond.flex_so_bond_device_rows(nmat=8, nvol=16, nd=4, B=3,
                                                       layout="sz_packed")
        dense = flex_so_bond.flex_so_bond_device_rows(nmat=8, nvol=16, nd=4, B=3,
                                                      layout="dense")
        extra = (("transport", "transport", 3276800), ("green_mu", "dyson", 98304),
                 ("convergence", "dyson", 98304), ("post_scf", "dyson", 98304))
        self.assertEqual(packed, ((("flex_arrays", 163840), ("green_tails", 65536),
                                   ("eigenpairs", 8192), ("device_bookkeeping", 66816)),
                                  extra))
        self.assertEqual(dense, ((("flex_arrays", 163840), ("green_tails", 65536),
                                  ("eigenpairs", 8192), ("device_bookkeeping", 65536)),
                                 extra))
        for rows in packed + dense:
            self.assertTrue(all(type(r[-1]) is int for r in rows))
        with self.assertRaises(ValueError):
            flex_so_bond.flex_so_bond_device_rows(nmat=8, nvol=16, nd=4, B=3, layout="packed")


if __name__ == "__main__":
    unittest.main()
