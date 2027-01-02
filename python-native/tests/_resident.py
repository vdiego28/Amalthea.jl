"""Identical public binding controls for two independent resident fixtures."""
import copy

import numpy as np
import pytest

from _checks import relative


def run(solve, initial, linop, config, positions, *, fifth=True, dt=.01,
        min_dt=1e-14, max_dt=.1, rtol=1e-10, max_attempts=10000, repeat_limit=10):
    samples, accepted, rejected, endpoints = solve(
        linop.tolist(), initial.tolist(), config, list(positions), dt, rtol, 1e-12,
        .9, min_dt, max_dt, fifth, max_attempts, repeat_limit)
    return np.array(samples).T, accepted, rejected, np.array(endpoints)


def check_adaptive(native_run, initial, linop, config, expected, fifth):
    actual, accepted, rejected, endpoints = native_run(
        initial, linop, config, expected.z, fifth=fifth, dt=.3, max_dt=.3)
    error = relative(actual, expected.field)
    print(f'resident adaptive bins={initial.size} fifth={fifth}: {error:.3e}, rejected={rejected}')
    assert error < 1e-6
    assert rejected == expected.metadata['rejected_steps'] > 0
    assert accepted == expected.metadata['accepted_steps'] > 2
    assert endpoints.shape == (accepted,)
    assert np.all(np.diff(endpoints) > 0) and 0 < endpoints[0] < .3
    assert endpoints[-1] > expected.z[-1]
    assert relative(endpoints, expected.metadata['accepted_positions']) < 1e-6
    restarted = native_run(actual[:, 9], linop, config, expected.z[9:], fifth=fifth)[0]
    assert relative(restarted, actual[:, 9:]) < 1e-6
    with pytest.raises(RuntimeError, match='maximum step attempts'):
        native_run(initial, linop, config, [0, 1], max_attempts=1, fifth=fifth)
    with pytest.raises(RuntimeError, match='repetition limit'):
        native_run(initial, linop, config, [0, 1], dt=1., max_dt=1., repeat_limit=0, fifth=fifth)


def check_config(native_run, initial, linop, config, *, extra=()):
    preserved = copy.deepcopy(config)
    n = len(config[1])
    for index, value in [(0, [1j]), (1, [1.]), (2, [1.]), (3, [1.]),
                         (4, float('nan')), (5, 0.), *extra]:
        bad = list(config)
        bad[index] = value
        with pytest.raises(ValueError, match='mode-averaged configuration'):
            native_run(initial, linop, tuple(bad), [0, .1])
    for samples, dt in [([1.] * (n-1), .1), ([1.] * n, 0.), ([1.] * n, np.nan),
                        ([1.] * (n-1) + [np.inf], .1)]:
        with pytest.raises(ValueError, match='Raman samples'):
            native_run(initial, linop, (*config[:6], samples, dt), [0, .1])
    for value in [np.full(initial.size, np.nan), np.ones(initial.size-1)]:
        with pytest.raises(ValueError, match='wrong length or nonfinite'):
            native_run(value, linop, config, [0, .1])
    for controls in [dict(dt=0), dict(min_dt=.2, max_dt=.1), dict(rtol=float('nan'))]:
        with pytest.raises(ValueError, match='solver controls'):
            native_run(initial, linop, config, [0, .1], **controls)
    for positions in [[0], [0, 0], [1, .1], [0, np.nan]]:
        with pytest.raises(ValueError, match='positions'):
            native_run(initial, linop, config, positions)
    # A valid Raman configuration differs only in the values rejected above.
    raman = (*config[:6], [1.] * n, .1)
    active = native_run(initial, linop, raman, [0, .1])[0]
    original = native_run(initial, linop, config, [0, .1])[0]
    assert relative(active, original) > 1e-3
    np.testing.assert_array_equal(original[:, 0], initial)
    for _ in range(3):
        np.testing.assert_array_equal(native_run(initial, linop, config, [0, .1])[0], original)
    assert config == preserved
