"""Resident lifecycle and complete-path checks, independent of its implementation."""
from functools import partial

import numpy as np
import pytest

from _checks import check_scalar_backend, gnlse_inputs, relative
from _resident import check_adaptive, check_config, run
from amalthea_native import _native, prop_gnlse, solve_precon
from amalthea_native.gnlse import _Gnlse

BASE, BETAS = gnlse_inputs()
native_run = partial(run, _native.solve_envelope)


def setup(windows=False):
    n = 8
    time = .8 + .2j + .1*np.cos(2*np.pi*np.arange(n)/n)
    initial = np.fft.fft(time)
    linop = -.08 + 1j*np.linspace(.3, .8, n)
    twin = np.linspace(.94, 1., n) if windows else np.ones(n)
    owin = np.linspace(1., .97, n) if windows else np.ones(n)
    config = ([1j]*n, np.ones(n).tolist(), twin.tolist(), owin.tolist(), 4/3, 1., None, .1)
    def rhs(z, field):
        e = np.fft.ifft(field)
        return 1j*np.fft.fft(e*np.abs(e)**2)
    def window(z, field):
        return np.fft.fft(twin*np.fft.ifft(owin*field))
    return initial, linop, config, rhs, window


@pytest.mark.parametrize('fifth',[False,True])
@pytest.mark.parametrize('dt',[.001,.2])
def test_resident_initial_step_outside_subsequent_bounds(fifth,dt):
    initial,linop,config,rhs,_=setup()
    options=dict(dt=dt,min_dt=.01,max_dt=.01,rtol=1e-9)
    expected=solve_precon(rhs,linop,initial,.25,**options,atol=1e-12,saveN=21,locextrap=fifth)
    actual,accepted,rejected,positions=native_run(initial,linop,config,expected.z,**options,fifth=fifth)
    assert relative(actual,expected.field)<1e-13
    if dt < .01:
        assert rejected == 0 and positions[0] == dt
    else:
        assert rejected == 1 and positions[0] == .01
    np.testing.assert_allclose(np.diff(positions), .01, rtol=1e-13, atol=0)
    np.testing.assert_allclose(positions,expected.metadata['accepted_positions'],rtol=1e-12,atol=1e-14)
    assert accepted==expected.metadata['accepted_steps'] and rejected==expected.metadata['rejected_steps']


@pytest.mark.parametrize('fifth', [False, True])
@pytest.mark.parametrize('windows', [False, True])
def test_native_lifecycle_vs_callback(fifth, windows):
    initial, linop, config, rhs, window = setup(windows)
    expected = solve_precon(rhs, linop, initial, .3, dt=.01, min_dt=.01, max_dt=.01,
                            saveN=37, locextrap=fifth, step_filter=window)
    actual, accepted, rejected, endpoints = native_run(initial, linop, config, expected.z,
        fifth=fifth, dt=.01, min_dt=.01, max_dt=.01)
    error = relative(actual, expected.field)
    print(f'resident fixed fifth={fifth} windows={windows}: {error:.3e}')
    assert error < 1e-13
    np.testing.assert_array_equal(endpoints, expected.metadata['accepted_positions'])
    assert accepted == expected.metadata['accepted_steps'] and rejected == 0
    if windows:
        plain = native_run(initial, linop, setup(False)[2], expected.z,
                          fifth=fifth, dt=.01, min_dt=.01, max_dt=.01)[0]
        assert relative(actual, plain) > 1e-2


@pytest.mark.parametrize('fifth', [False, True])
def test_native_rejection_retry_restart_and_stopping(fifth):
    initial, linop, config, rhs, window = setup()
    expected = solve_precon(rhs, linop, initial, .3, dt=.3, max_dt=.3, saveN=19,
                            rtol=1e-10, atol=1e-12, locextrap=fifth, step_filter=window)
    check_adaptive(native_run, initial, linop, config, expected, fifth)


@pytest.mark.parametrize('fifth,min_ratio', [(False, 20), (True, 35)])
def test_native_dense_convergence_against_analytic(fifth, min_ratio):
    n = 8; a = -.08; b = .3; amplitude = .8+.2j
    initial = np.zeros(n, complex); initial[0] = n*amplitude
    linop = np.full(n, a+1j*b)
    config = setup()[2]
    errors=[]
    for h in [.4, .2, .1]:
        positions = np.array([0., .37*h, .999999*h, h])
        actual = native_run(initial, linop, config, positions,
                            fifth=fifth, dt=h, min_dt=h, max_dt=h)[0]
        reference = initial[:,None]*np.exp(a*positions+1j*(b*positions+
                          abs(amplitude)**2*np.expm1(2*a*positions)/(2*a)))
        errors.append(relative(actual, reference))
        linear = initial[:, None] * np.exp((a + 1j*b) * positions)
        assert relative(linear, reference) > 1e-3
    ratios = np.array(errors[:-1])/errors[1:]
    print(f'resident analytic dense fifth={fifth}: errors={errors}, ratios={ratios}')
    assert errors[0] > errors[1] > errors[2] > 0
    assert errors[-1] < (1e-9 if fifth else 2e-8)
    assert np.all(ratios > min_ratio)


def test_native_backend_selection_and_no_python_stages(monkeypatch):
    expected = prop_gnlse(.01, .03, BETAS, **BASE, backend='python')
    def forbidden(*args):
        raise AssertionError('Python stage/filter entered during native solve')
    monkeypatch.setattr(_Gnlse, 'rhs', forbidden)
    monkeypatch.setattr(_Gnlse, 'window', forbidden)
    for backend in ['native', 'auto']:
        for _ in range(3):
            actual = prop_gnlse(.01, .03, BETAS, **BASE, backend=backend)
            check_scalar_backend(actual, 'native', requested=backend)
            assert relative(actual.field, expected.field) < 1e-6


def test_native_private_config_validation_and_ownership():
    initial, linop, config, _, _ = setup()
    check_config(native_run, initial, linop, config)
