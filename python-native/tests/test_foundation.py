import json
import subprocess
import sys
import tomllib

import numpy as np
import pytest

from _checks import oracle_root
from amalthea_native import EnvGrid, RealGrid
from amalthea_native._native import ComplexFft, RealFft
from amalthea_native.grid import planck_taper


@pytest.mark.parametrize("n", [1, 2, 7, 8, 31, 64, 257, 1024])
def test_portable_transforms(n):
    rng = np.random.default_rng(812)
    x = rng.normal(size=n) + 1j * rng.normal(size=n)
    plan = ComplexFft(n)
    for data in (x, x[::-1] * -0.5j, x):
        values = data.tolist()
        actual = plan.transform(values)
        np.testing.assert_allclose(actual, np.fft.fft(data), rtol=1e-13, atol=2e-13)
        np.testing.assert_array_equal(values, data)
        before = actual.copy()
        np.testing.assert_allclose(np.asarray(plan.transform(actual, True)) / n,
                                   data, rtol=1e-13, atol=2e-13)
        assert actual == before
    real = RealFft(n)
    values = x.real.tolist()
    spectrum = np.asarray(real.forward(values))
    np.testing.assert_array_equal(values, x.real)
    np.testing.assert_allclose(spectrum, np.fft.rfft(x.real), rtol=1e-13, atol=2e-13)
    # Deliberately nonzero imaginary DC/Nyquist bins must be ignored, as FFTW does.
    spectrum[0] += 3j
    if n % 2 == 0:
        spectrum[-1] += 5j
    values = spectrum.tolist()
    restored = np.asarray(real.inverse(values)) / n
    np.testing.assert_allclose(restored, np.fft.irfft(spectrum, n=n), rtol=1e-13, atol=2e-13)
    np.testing.assert_array_equal(values, spectrum)


def test_fft_validation_and_reuse_after_error():
    for cls in (ComplexFft, RealFft):
        with pytest.raises(ValueError, match="FFT length"):
            cls(0)
        with pytest.raises(ValueError, match="FFT length"):
            cls(2**24 + 1)
    plan = ComplexFft(2)
    for bad in ([1j], [1j] * 3, [float("nan"), 1], [1, float("inf")]):
        for inverse in (False, True):
            with pytest.raises(ValueError, match="FFT input"):
                plan.transform(bad, inverse)
    assert plan.transform([1, 0]) == [1, 1]
    real = RealFft(4)
    for bad in ([1], [1] * 5, [0, 0, 0, np.nan]):
        with pytest.raises(ValueError, match="FFT input"):
            real.forward(bad)
    for bad in ([0j] * 2, [0j] * 4, [0j, complex(0, float("nan")), 0j]):
        with pytest.raises(ValueError, match="FFT input"):
            real.inverse(bad)
    assert real.forward([1, 0, 0, 0]) == [1, 1, 1]
    assert real.inverse([1, 1, 1]) == [4, 0, 0, 0]


@pytest.mark.parametrize("n", [31, 32])
def test_hilbert_and_convolution_fft_conventions(n):
    # Analytic signal has a known phase, independent of an FFT implementation.
    t = np.arange(n) * (2 * np.pi / n)
    k = n // 2
    x = 0.5 + np.cos(3 * t) + 0.2 * np.cos(k * t)
    expected = 0.5 + np.exp(3j * t) + 0.2 * np.exp(1j * k * t)
    fft = ComplexFft(n)
    spectrum = np.asarray(fft.transform(x.astype(complex).tolist()))
    multiplier = np.zeros(n)
    multiplier[0] = 1
    multiplier[1:(n + 1) // 2] = 2
    if n % 2 == 0:
        multiplier[n // 2] = 1
    analytic = np.asarray(fft.transform((spectrum * multiplier).tolist(), True)) / n
    np.testing.assert_allclose(analytic, expected, rtol=1e-13, atol=1e-13)
    # Raman-style padded causal convolution compared with direct time-domain sum.
    response = np.exp(-np.arange(n) / 4) * np.sin(np.arange(n) / 3)
    intensity = x**2
    real = RealFft(2 * n)
    a = np.asarray(real.forward(np.pad(response, (0, n)).tolist()))
    b = np.asarray(real.forward(np.pad(intensity, (0, n)).tolist()))
    convolution = np.asarray(real.inverse((a * b).tolist()))[:n] / (2 * n)
    reference = np.convolve(response, intensity)[:n]
    assert np.linalg.norm(reference) > 1
    np.testing.assert_allclose(convolution, reference, rtol=1e-13, atol=1e-13)


@pytest.mark.parametrize("cls", [RealGrid, EnvGrid])
def test_grid_axes(cls):
    grid = cls(1, 800e-9, (400e-9, 1600e-9), 300e-15)
    assert grid.to.size >= grid.t.size
    assert grid.to.size & (grid.to.size - 1) == 0
    assert 0 in grid.t
    assert grid.omega.shape == grid.omega_win.shape == grid.sidx.shape
    assert np.all((grid.omega_win >= 0) & (grid.omega_win <= 1))
    assert np.any((grid.omega_win > 0) & (grid.omega_win < 1))
    assert np.any(grid.twin < 1) and np.any(grid.twin == 1)
    assert not np.shares_memory(grid.omega, grid.omega_over)
    assert grid.ω is grid.omega
    assert grid.ωo is grid.omega_over and grid.ωwin is grid.omega_win
    assert grid.referenceλ == 800e-9
    for times, bins in [(grid.t, grid.omega), (grid.to, grid.omega_over)]:
        dt = times[1 + len(times) // 2]
        assert times[len(times) // 2] == 0 and dt > 0
        freq = np.fft.rfftfreq if cls is RealGrid else np.fft.fftfreq
        offset = 0 if cls is RealGrid else 2 * np.pi * 299792458 / 800e-9
        expected = 2 * np.pi * freq(len(times), dt) + offset
        np.testing.assert_allclose(bins, expected, rtol=1e-13, atol=1e-15 * abs(bins).max())


@pytest.mark.parametrize("cls", [RealGrid, EnvGrid])
@pytest.mark.parametrize("kw", [dict(zmax=0), dict(reference_lambda=float("nan")),
    dict(lambda_lims=(1600e-9, 400e-9)), dict(trange=-1),
    dict(delta_t=0), dict(max_samples=2), dict(trange=1e300)])
def test_invalid_grid(cls, kw):
    args = dict(zmax=1, reference_lambda=800e-9, lambda_lims=(400e-9, 1600e-9), trange=300e-15)
    args.update(kw)
    key = next(iter(kw))
    reason = "max_samples" if key == "trange" and kw[key] > 0 else key
    with pytest.raises(ValueError, match=reason):
        cls(**args)


def test_taper_edges():
    x = np.array([-2, -1, 0, 1, 2, 3, 4, 5])
    np.testing.assert_array_equal(planck_taper(x, -1, 1, 2, 4), [0, 0, .5, 1, 1, .5, 0, 0])


def test_import_does_not_load_julia():
    # Other pytest plugins and modules may already have imported Julia.
    script = """
import sys
import amalthea_native
from amalthea_native import _native
assert not any(name.split('.')[0] in {'juliacall', 'juliapkg', 'julia'} for name in sys.modules)
"""
    subprocess.run([sys.executable, "-I", "-c", script], check=True, timeout=60)


def test_independent_julia_grid_oracle():
    root = oracle_root("GRID")
    cases = tomllib.loads((root / "cases.toml").read_text())["cases"]
    assert sorted(case["name"] for case in cases) == [
        "env-fine", "env-standard", "env-thg", "real-fine", "real-standard"]
    errors = {}
    for case in cases:
        assert case["kind"] == case["name"].split("-")[0]
        grid = (RealGrid if case["kind"] == "real" else EnvGrid)(**case["kwargs"])
        for pyname in ("t", "to", "omega", "omega_over", "omega_win", "twin", "towin", "sidx"):
            reference = np.atleast_1d(np.loadtxt(root / f'{case["name"]}-{pyname}.txt'))
            actual = getattr(grid, pyname)
            assert actual.shape == reference.shape
            if pyname == "sidx":
                assert np.isin(reference, [0, 1]).all()
                np.testing.assert_array_equal(actual, reference.astype(bool))
            else:
                scale = np.max(np.abs(reference))
                error = np.max(np.abs(actual - reference)) / scale
                errors[f'{case["name"]}/{pyname}'] = float(error)
                assert error < 1e-13, (case["name"], pyname, error)
    print("Grid oracle relative errors:", json.dumps(errors, sort_keys=True))
