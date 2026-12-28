import tracemalloc

import numpy as np
import pytest
from hwave.solver import matsubara as ms
from tests.bit_identity import same_values
from tests.isolated_trace import start_tracing


def test_fermion_tau_roundtrip():
    rng = np.random.default_rng(0)
    x = rng.standard_normal((3, 8, 5)) + 1j*rng.standard_normal((3, 8, 5))
    back = ms.tau_to_fermion(ms.fermion_to_tau(x, axis=1), axis=1)
    assert np.allclose(back, x, atol=1e-12)


def test_boson_tau_roundtrip():
    rng = np.random.default_rng(1)
    x = rng.standard_normal((8, 4)) + 1j*rng.standard_normal((8, 4))
    back = ms.tau_to_boson(ms.boson_to_tau(x, axis=0), axis=0)
    assert np.allclose(back, x, atol=1e-12)


def test_fermion_to_tau_matches_inline_formula():
    rng = np.random.default_rng(2)
    x = rng.standard_normal((2, 6)) + 1j*rng.standard_normal((2, 6))
    from hwave.solver.perf import FFT
    n = 6
    omg = np.exp(-1j*np.pi*(1.0/n - 1.0)*np.arange(n))
    expected = FFT.fft(x, axis=1) * omg[np.newaxis, :]
    assert np.allclose(ms.fermion_to_tau(x, axis=1), expected, atol=1e-14)


def _reference(name, x, axis):
    """The transforms as written before #309 (layout aside)."""
    n = x.shape[axis]
    shape = [1] * x.ndim
    shape[axis] = n
    m = np.arange(n)
    phase = {"fermion_to_tau": np.exp(-1j * np.pi * (1.0 / n - 1.0) * m),
             "boson_to_tau": np.exp(-1j * np.pi * m),
             "tau_to_fermion": np.exp(1j * np.pi * (1.0 / n - 1.0) * m),
             "tau_to_boson": np.exp(1j * np.pi * (-1) * m)}[name].reshape(shape)
    if name.endswith("_to_tau"):
        return np.fft.fft(x, axis=axis) * phase
    return np.fft.ifft(x * phase, axis=axis)


@pytest.mark.parametrize("name", ["fermion_to_tau", "boson_to_tau",
                                  "tau_to_fermion", "tau_to_boson"])
@pytest.mark.parametrize("axis", [0, 1, 2, -1])
def test_transforms_return_c_ordered_values_unchanged(name, axis):
    # numpy < 2 leaves the transformed axis with unit stride; the transforms
    # return a C-ordered array (#309) with the same values, bit for bit
    rng = np.random.default_rng(3)
    x = rng.standard_normal((6, 8, 5)) + 1j * rng.standard_normal((6, 8, 5))
    out = getattr(ms, name)(x, axis=axis)
    assert out.flags.c_contiguous
    assert out.dtype == np.complex128
    assert same_values(out, _reference(name, x, axis))


def test_transforms_accept_real_complex64_and_non_contiguous_input():
    rng = np.random.default_rng(4)
    z = rng.standard_normal((6, 8, 4)) + 1j * rng.standard_normal((6, 8, 4))
    inputs = {"real": rng.standard_normal((8, 6, 4)),
              "complex64": z.astype(np.complex64),
              "F-ordered": np.asfortranarray(z),
              "transposed": z.transpose(2, 0, 1),
              "sliced": z[:, ::2, :]}
    for name in ("fermion_to_tau", "boson_to_tau", "tau_to_fermion", "tau_to_boson"):
        for label, arr in inputs.items():
            for axis in (0, 1, 2):
                out = getattr(ms, name)(arr, axis=axis)
                ref = _reference(name, arr, axis)
                assert out.flags.c_contiguous, (name, label, axis)
                assert out.dtype == ref.dtype, (name, label, axis)
                assert same_values(out, ref), (name, label, axis)


@pytest.mark.parametrize("name", ["fermion_to_tau", "boson_to_tau",
                                  "tau_to_fermion", "tau_to_boson"])
@pytest.mark.parametrize("axis", [0, 1, 2, -1])
def test_threaded_transforms_equal_the_serial_ones(name, axis, monkeypatch):
    # large host arrays are transformed in chunks by worker threads (#391)
    pytest.importorskip("threadpoolctl")
    rng = np.random.default_rng(4)
    x = rng.standard_normal((6, 8, 5)) + 1j * rng.standard_normal((6, 8, 5))
    monkeypatch.setattr(ms, "_THREAD_MIN_SIZE", 1)
    calls = []
    run_slices = ms._threaded.run_slices
    monkeypatch.setattr(ms._threaded, "run_slices",
                        lambda *a, **k: calls.append(k["workers"]) or run_slices(*a, **k))
    monkeypatch.setenv("HWAVE_RPA_THREADS", "1")
    serial = getattr(ms, name)(x, axis=axis)
    assert calls == []
    monkeypatch.setenv("HWAVE_RPA_THREADS", "3")
    out = getattr(ms, name)(x, axis=axis)
    # at most half the length of the cut axis
    assert calls == [min(3, {0: 40, 1: 6, 2: 48, -1: 48}[axis] // 2)]
    assert out.flags.c_contiguous and out.dtype == np.complex128
    assert same_values(out, serial)
    # a non-contiguous view gives the same values
    assert same_values(getattr(ms, name)(x.transpose(2, 0, 1), axis=0),
                       getattr(ms, name)(np.ascontiguousarray(x.transpose(2, 0, 1)), axis=0))


@pytest.mark.parametrize("contiguous", [True, False])
@pytest.mark.parametrize("shape,axis", [((2, 2, 4, 4, 1, 2048), -1), ((2 ** 14, 2, 2, 2), 0),
                                        ((2, 8192, 2, 2), 1), ((40, 4096), 1),
                                        ((5, 16384, 3), 1), ((4096, 37), 0), ((33, 4096), 1)])
@pytest.mark.parametrize("name", ["fermion_to_tau", "tau_to_fermion"])
def test_threaded_transform_needs_no_more_memory(name, shape, axis, contiguous, monkeypatch):
    # the output and one more array like the serial code (up to 2.4 arrays with
    # numpy's own buffers), however few lines a worker gets
    pytest.importorskip("threadpoolctl")
    x = np.ones(shape, dtype=complex)
    if not contiguous:
        x = np.asfortranarray(x)
        assert not x.flags.c_contiguous
    monkeypatch.setattr(ms, "_THREAD_MIN_SIZE", 1)
    monkeypatch.setenv("HWAVE_RPA_THREADS", "16")
    getattr(ms, name)(x, axis=axis)              # start the pool
    start_tracing()
    try:
        getattr(ms, name)(x, axis=axis)
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert peak < 2.5 * x.nbytes


def test_threaded_transform_splits_many_short_axes(monkeypatch):
    # the axes before the transformed one are cut together: 64 lines for 8
    # workers, not 4 lines for 2
    pytest.importorskip("threadpoolctl")
    monkeypatch.setattr(ms, "_THREAD_MIN_SIZE", 1)
    monkeypatch.setenv("HWAVE_RPA_THREADS", "8")
    calls = []
    run_slices = ms._threaded.run_slices
    monkeypatch.setattr(ms._threaded, "run_slices",
                        lambda n, *a, **k: calls.append((n, k["workers"]))
                        or run_slices(n, *a, **k))
    ms.fermion_to_tau(np.ones((2, 2, 4, 4, 1, 16), dtype=complex), axis=-1)
    assert calls == [(64, 8)]


def test_threaded_transform_leaves_other_inputs_serial(monkeypatch):
    monkeypatch.setenv("HWAVE_RPA_THREADS", "3")
    monkeypatch.setattr(ms, "_THREAD_MIN_SIZE", 1)
    monkeypatch.setattr(ms._threaded, "run_slices", None)      # must not be reached
    ms.boson_to_tau(np.ones(8, dtype=complex), axis=0)         # nothing to split
    ms.boson_to_tau(np.ones((8, 1), dtype=complex), axis=0)
    ms.boson_to_tau(np.ones((8, 4)), axis=0)                   # real
    monkeypatch.setattr(ms, "_THREAD_MIN_SIZE", 2 ** 20)
    ms.boson_to_tau(np.ones((8, 4), dtype=complex), axis=0)    # small
