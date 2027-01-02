"""Common Julia controls for position-dependent scalar and mixture solves."""
import numpy as np

from _checks import complex_field, relative
from amalthea_native import _native, solve_precon


def _same_input_operator(model, monkeypatch, position, index, beta1, beta0):
    """Inject Julia's optical values only at their actual sample coordinates."""
    calls = []

    def neff(omega, *, z):
        assert z == position
        np.testing.assert_array_equal(omega, model.grid.omega[model.grid.sidx])
        calls.append('neff')
        return index.copy()

    def dispersion(order, omega, *, z):
        assert order == 1 and omega == model.omega0 and z == position
        calls.append('beta1')
        return beta1

    def gradient(density):
        assert density == model.profile.density(position)
        calls.append('gradient')
        return beta1

    def beta(omega, *, z):
        assert omega == model.omega0 and z == position
        calls.append('beta0')
        return beta0

    graded = model._gradient_beta1 is not None
    with monkeypatch.context() as patch:
        patch.setattr(model.mode, 'neff', neff)
        patch.setattr(model.mode, 'dispersion', dispersion)
        patch.setattr(model.mode, 'beta', beta)
        if graded:
            patch.setattr(model, '_gradient_beta1', gradient)
        operator = model.linear_operator(position)
    expected = {'neff', 'gradient' if graded else 'beta1'}
    if not model.grid.is_real:
        expected.add('beta0')
    assert set(calls) == expected
    return operator


def check_setup(root, model, monkeypatch, backend, *, raman):
    initial, = complex_field(root / 'initial.txt').T
    assert np.any(initial)
    errors = {'input': relative(model.initial, initial)}
    selected = model.grid.sidx
    active = [response.h is not None for response in model.responses]
    assert active == raman
    for i, position in enumerate((0., .000037, .000137, .00024), 1):
        material = np.loadtxt(root / f'material-{i}.txt')
        if model.is_mixture:
            z, area, beta1, beta0, *density = material
            frame = beta1
        else:
            z, density, area, beta1, beta0, frame = material
        assert z == position
        data = np.loadtxt(root / f'setup-{i}.txt')
        assert data.shape == (model.n, 6)
        operator = data[:, 2] + 1j * data[:, 3]
        if backend == 'python':
            actual = model.rhs(z, initial.copy())
        else:
            assert model.native_eligible and not model.variable
            rhs = _native.real_rhs if model.grid.is_real else _native.envelope_rhs
            actual = rhs(operator.tolist(), initial.tolist(), model.native_config())
        errors[f'rhs-{i}'] = relative(actual, data[:, 0] + 1j * data[:, 1])
        errors[f'density-{i}'] = relative(model.density, density)
        errors[f'area-{i}'] = relative(model.area, area)
        errors[f'beta1-{i}'] = relative(model.mode.dispersion(1, model.omega0, z=z), beta1)
        if model._gradient_beta1 is not None:
            errors[f'frame-{i}'] = relative(model._frame_beta1(z), frame)
        else:
            assert frame == beta1
        errors[f'beta0-{i}'] = relative(model.mode.beta(model.omega0, z=z), beta0)
        neff = data[selected, 4] + 1j * data[selected, 5]
        errors[f'neff-{i}'] = relative(model.mode.neff(model.grid.omega[selected], z=z), neff)
        for j, response in enumerate(model.responses, 1):
            if raman[j-1]:
                suffix = f'{i}-{j}' if model.is_mixture else str(i)
                reference = np.loadtxt(root / f'raman-{suffix}.txt')
                assert np.any(reference)
                errors[f'raman-{suffix}'] = relative(response.h, reference)
        if model.variable:
            same = _same_input_operator(model, monkeypatch, z, neff, frame, beta0)
            errors[f'linear-same-input-{i}'] = relative(same, operator)
        else:
            errors[f'loss-{i}'] = relative(model.linop.real, operator.real)
            errors[f'phase-{i}'] = np.linalg.norm(model.linop.imag - operator.imag) / np.linalg.norm(model.beta)
    print(root.name, backend, 'setup', errors)
    assert all(error < 1e-13 for error in errors.values())
    return initial


def check_interval(root, model, initial, step, fifth, *, native=None):
    samples = complex_field(root / 'linear-samples.txt')
    positions = np.loadtxt(root / 'linear-positions.txt')
    assert samples.shape == (initial.size, positions.size)
    assert positions[0] == 0. and positions[-1] == 2 * step
    if native is None:
        # Keep duplicate coordinates. Fifth order revisits the two-fifths stage.
        calls = []

        def recorded(z):
            i = len(calls)
            assert i < positions.size and positions[i] == z, (i, z)
            calls.append(z)
            return samples[:, i]

        result = solve_precon(model.rhs, recorded, initial, step, dt=step, min_dt=step, max_dt=step,
                              rtol=1e-9, atol=1e-12, saveN=7, locextrap=fifth, step_filter=model.window)
        np.testing.assert_array_equal(calls, positions)
    else:
        assert not native.variable
        np.testing.assert_array_equal(samples, np.broadcast_to(samples[:, :1], samples.shape))
        native.initial, native.linop = initial.copy(), samples[:, 0].copy()
        result = native.solve_native(step)
    assert result.metadata['locextrap'] is fifth
    np.testing.assert_array_equal(result.z, np.loadtxt(root / 'interval-z.txt'))
    error = relative(result.field, complex_field(root / 'interval.txt'))
    print(root.name, 'interval', error)
    assert error < 1e-13
