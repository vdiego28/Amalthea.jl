"""Julia export checks for constant, scalar, single-gas capillaries."""
import tomllib

import numpy as np

from _checks import check_scalar_backend, complex_field, relative
from amalthea_native import _native, prop_capillary, solve_precon
from amalthea_native.capillary import _Capillary
from amalthea_native.pulses import energy_t


def inputs(root, ppt_cache):
    kw = tomllib.loads((root / 'parameters.toml').read_text())
    if 'PPT_options' in kw:
        assert ppt_cache is not None
        kw['PPT_options'] = kw['PPT_options'] | {'cachedir': ppt_cache}
    args = [kw.pop(key) for key in ('radius', 'flength', 'gas', 'pressure')]
    return args, kw


def _material_errors(root, model, beta, linop):
    density, area, energy = np.loadtxt(root / 'material.txt')
    grid = model.grid
    time = (np.fft.irfft(model.initial, n=grid.t.size) if grid.is_real
            else np.fft.ifft(model.initial))
    # β + Im(L) = β₁ ω for carrier grids, β₁ (ω - ω₀) + β₀ for envelopes.
    selected = grid.sidx
    omega = grid.omega[selected]
    frame = beta[selected] + linop.imag[selected]
    left, right = np.argmin(omega), np.argmax(omega)
    slope = (frame[right] - frame[left]) / (omega[right] - omega[left])
    errors = dict(beta=relative(model.beta, beta), beta1=abs(model.beta1 / slope - 1),
                  density=abs(model.density / density - 1), area=abs(model.area / area - 1),
                  energy=abs(energy_t(grid, time) / energy - 1))
    if not grid.is_real:
        intercept = frame[left] - slope * (omega[left] - model.omega0)
        errors['beta0'] = abs(model.beta0 / intercept - 1)
    return errors


def check_case(root, backend, *, step, envelope, entrypoint, material=False,
               raman=False, plasma=False, ppt_cache=None):
    args, kw = inputs(root, ppt_cache)
    kw['backend'] = backend
    fifth = not root.name.endswith('fourth')
    assert kw.get('locextrap', True) is fifth
    assert kw['envelope'] is envelope and kw['saveN'] == 7
    assert kw['plasma'] == plasma
    model = _Capillary(*args, **kw)
    assert model.grid.is_real == (not envelope)
    assert (model.h is not None) == raman
    assert (model.plasma is not None) == bool(plasma)
    data = np.loadtxt(root / 'setup.txt')
    assert data.shape == (model.n, 7 if material else 6)
    initial = data[:, 0] + 1j * data[:, 1]
    linop = data[:, 2] + 1j * data[:, 3]
    if backend == 'python':
        rhs = model.rhs(0., initial.copy())
    elif envelope:
        rhs = _native.envelope_rhs(linop.tolist(), initial.tolist(), model.native_config())
    else:
        rhs = _native.real_rhs(linop.tolist(), initial.tolist(), model.native_config(),
                               model.native_plasma_config())
    # Frame subtraction is ill-conditioned. Bound the residual on the raw β scale.
    inactive = ~model.grid.sidx
    assert inactive.any() and not np.any(linop[inactive]) and not np.any(model.linop[inactive])
    assert np.any(initial) and np.any(linop)
    errors = dict(input=relative(model.initial, initial),
                  rhs=relative(rhs, data[:, 4] + 1j * data[:, 5]),
                  loss=relative(model.linop.real, linop.real),
                  phase=np.linalg.norm(model.linop.imag - linop.imag) / np.linalg.norm(model.beta))
    if material:
        errors.update(_material_errors(root, model, data[:, 6], linop))
    if raman:
        response = np.loadtxt(root / 'raman.txt')
        assert np.any(response)
        errors['raman'] = relative(model.h, response)
    print(root.name, backend, 'setup', errors)
    assert all(error < 1e-13 for error in errors.values())

    def compare(result, suffix, tolerance):
        np.testing.assert_array_equal(result.z, np.loadtxt(root / f'{suffix}-z.txt'))
        assert result.metadata['locextrap'] is fifth
        error = relative(result.field, complex_field(root / f'{suffix}.txt'))
        print(root.name, backend, suffix, error)
        assert error < tolerance, (root.name, backend, suffix, error)

    controls = dict(init_dz=step, max_dz=step, rtol=1e-9, atol=1e-12)
    short = _Capillary(args[0], step, *args[2:], **kw, **controls, min_dz=step)
    short.initial, short.linop = initial.copy(), linop.copy()
    if backend == 'native':
        interval = short.solve_native(step)
    else:
        interval = solve_precon(short.rhs, linop, initial, step, dt=step, min_dt=step,
                                max_dt=step, rtol=1e-9, atol=1e-12, saveN=7,
                                step_filter=short.window, locextrap=fifth)
    compare(interval, 'interval', 1e-13)
    for suffix, minimum in [('fixed', step), ('adaptive', 1e-15)]:
        result = prop_capillary(*args, **kw, **controls, min_dz=minimum)
        check_scalar_backend(result, backend)
        compare(result, suffix, 1e-6)
    if entrypoint:
        result = prop_capillary(*args, **kw)
        check_scalar_backend(result, backend)
        compare(result, 'entrypoint', 1e-6)
