"""Frequency batching must preserve math and the public callback contract."""
import numpy as np
import pytest

from _checks import relative
from amalthea_native import MarcatiliMode, materials, modes
from amalthea_native.capillary import _Capillary
from amalthea_native.differentiation import derivative, _evaluate, _evaluate_batched
from amalthea_native.envelope import solve_envelope_model

LENGTH = 1e-4
OPTIONS = dict(lambda0=800e-9, lambda_lims=(200e-9, 1700e-9), trange=100e-15,
               tau_fwhm=20e-15, energy=1e-5, envelope=True, plasma=False,
               raman=False, init_dz=LENGTH/4, max_dz=LENGTH/4,
               rtol=1e-9, atol=1e-12, saveN=7)


def test_stencil_batch_preserves_positions_and_scalar_values():
    scalar_positions = []
    batch_positions = []

    def scalar(x):
        scalar_positions.append(x)
        return x*x + 3*x

    def batched(x):
        batch_positions.append(x.copy())
        return x*x + 3*x

    grid = tuple(range(-4, 5))
    reference = _evaluate(scalar, grid, 1.25, 0.00137)
    result = _evaluate_batched(batched, grid, 1.25, 0.00137)
    assert len(batch_positions) == 1
    expected = [1.25 + offset * 0.00137 for offset in grid]
    np.testing.assert_array_equal(scalar_positions, expected)
    np.testing.assert_array_equal(batch_positions[0], expected)
    assert result == reference and all(type(value) is float for value in result)


@pytest.mark.parametrize('output,reason', [
    (1., 'frequency-sample shape'), (np.ones((3, 1)), 'frequency-sample shape'),
    (np.ones((2, 2)), 'frequency-sample shape'),
    ([1., np.nan, 2.], 'nonfinite'), ([1., 2., np.inf], 'nonfinite'),
])
def test_batched_result_must_match_shape_and_be_finite(output, reason):
    with pytest.raises(ValueError, match=reason):
        _evaluate_batched(lambda x: output, (-1, 0, 1), 1., .01)


def _check_stencils(seen, center):
    # The bound estimate and derivative each visit the center exactly once.
    assert len(seen) == 16
    for stencil in (seen[:9], seen[9:]):
        assert np.all(np.diff(stencil) > 0)
        assert stencil[len(stencil)//2] == center


def test_public_derivative_keeps_ordered_scalar_calls():
    seen = []

    def callback(x):
        assert np.ndim(x) == 0
        seen.append(float(x))
        return x*x + 3*x

    result = derivative(callback, 1.25)
    assert abs(result/5.5-1) < 1e-13
    _check_stencils(seen, 1.25)


def test_public_custom_mode_never_enables_batching():
    seen = []

    def core(omega, *, z):
        assert np.ndim(omega) == 0
        assert z == .137
        seen.append(float(omega))
        return 1.0001 + z*1e-5

    mode = MarcatiliMode(125e-6, core_index=core)
    assert mode.dispersion(1, 2.35e15, z=.137) > 0
    _check_stencils(seen, 2.35e15)


@pytest.mark.parametrize('kind,expected', [
    ('constant', False), ('rise', True), ('multi', True), ('mixture', True),
    ('radius_callback', False), ('pressure_callback', False),
    ('mixture_callback', False), ('flat_callback', False),
])
def test_only_data_defined_variable_modes_batch(kind, expected, monkeypatch):
    radius, gas, pressure = 125e-6, 'Ar', (2., 4.)
    profile_calls = []

    def radius_callback(z):
        profile_calls.append(z)
        return 125e-6*(1+.01*z)

    def pressure_callback(z):
        profile_calls.append(z)
        return 2.+z

    def flat_callback(z):
        profile_calls.append(z)
        return 2.

    if kind == 'constant':
        pressure = 2.
    elif kind == 'multi':
        pressure = ([0., LENGTH/3, LENGTH], [2., 4., 3.])
    elif kind == 'mixture':
        gas, pressure = ('Ar', 'Ne'), ((2., 4.), 1.)
    elif kind == 'radius_callback':
        radius = radius_callback
    elif kind == 'pressure_callback':
        pressure = pressure_callback
    elif kind == 'mixture_callback':
        gas, pressure = ('Ar', 'Ne'), ((2., 4.), pressure_callback)
    elif kind == 'flat_callback':
        pressure = flat_callback
    else:
        assert kind == 'rise'
    if not expected:
        monkeypatch.setattr(materials, '_cached_spectrum',
                            lambda function: pytest.fail("unexpected spectral cache"))
    model = _Capillary(radius, LENGTH, gas, pressure, **OPTIONS)
    original = model.mode.beta
    frequencies = []

    def record(omega, *, z=0.):
        assert z == position
        frequencies.append(np.copy(omega))
        return original(omega, z=z)

    monkeypatch.setattr(model.mode, 'beta', record)
    for position in (.137*LENGTH, .81*LENGTH):
        frequencies.clear()
        profile_calls.clear()
        assert model.mode.dispersion(1, model.omega0, z=position) > 0
        assert [axis.shape for axis in frequencies] == ([(9,), (7,)] if expected else [()]*16)
        _check_stencils(np.concatenate(frequencies, axis=None), model.omega0)
        if 'callback' in kind:
            assert profile_calls == [position]*16


@pytest.mark.parametrize('order', [0, 2, 7])
def test_other_orders_keep_scalar_calls(order):
    model = _Capillary(125e-6, LENGTH, 'Ar', (2., 4.), **OPTIONS)
    original = model.mode.beta
    shapes = []

    def record(omega, *, z=0.):
        shapes.append(np.shape(omega))
        return original(omega, z=z)

    model.mode.beta = record
    assert np.isfinite(model.mode.dispersion(order, model.omega0, z=LENGTH/3))
    # Order zero evaluates the position once. Higher orders add two
    # bound samples to a stencil of min(order+6, 11) coordinates.
    assert shapes == [()] * {0: 1, 2: 18, 7: 24}[order]


CASES = [
    ('Ar', (2., 4.), dict()),
    ('Ar', (4., 2.), dict(envelope=False)),
    ('Ar', ([0., LENGTH/3, LENGTH], [2., 4., 3.]), dict(model='reduced', loss=False)),
    (('Ar', 'Ne'), ((2., 4.), 1.), dict()),
    ('N2', (2., 4.), dict(raman=True)),
    ('N2', (4., 2.), dict(raman=True, envelope=False)),
]


def _scalar_reference(monkeypatch, gas, pressure, options):
    # Disable both optimizations from construction, including the initial beta1.
    with monkeypatch.context() as patch:
        patch.setattr(materials, '_cached_spectrum', lambda function: function)
        patch.setattr(modes, '_batched_derivative', derivative)
        model = _Capillary(125e-6, LENGTH, gas, pressure, **options)
    model.mode._batch_dispersion = False
    return model


@pytest.mark.parametrize('gas,pressure,extra', CASES, ids=[
    'ar-rise', 'ar-fall-real', 'ar-multi-reduced', 'ar-ne', 'n2-rise', 'n2-fall-real',
])
def test_complete_gradient_transport_and_same_input_operators(gas, pressure, extra, monkeypatch):
    options = OPTIONS | extra
    reference = _scalar_reference(monkeypatch, gas, pressure, options)
    candidate = _Capillary(125e-6, LENGTH, gas, pressure, **options)
    assert candidate.mode._batch_dispersion
    assert candidate.grid.is_real == (not options['envelope'])
    assert relative(candidate.beta1, reference.beta1) < 1e-13
    operators = []
    for z in (0., .1*LENGTH, LENGTH/3, .371*LENGTH, LENGTH, 1.1*LENGTH):
        assert relative(candidate.mode.dispersion(1, candidate.omega0, z=z),
                        reference.mode.dispersion(1, reference.omega0, z=z)) < 1e-13
        operators.append(candidate.linear_operator(z))
        assert relative(operators[-1], reference.linear_operator(z)) < 1e-13
    effect = relative(operators[2], operators[0])
    assert effect > 1e-6
    np.testing.assert_array_equal(operators[-2], operators[-1])
    old = solve_envelope_model(reference)
    new = solve_envelope_model(candidate)
    error = relative(new.field, old.field)
    print(gas, pressure, 'gradient effect', effect, 'transport error', error)
    assert error < 1e-13 and np.any(old.field[:, -1])
    for result in (new, old):
        assert result.metadata['linear_operator'] == 'python'
        assert result.metadata['backend'] == 'python'
        assert result.z.shape == (options['saveN'],) and result.z[-1] == LENGTH
    np.testing.assert_array_equal(new.z, old.z)
    np.testing.assert_array_equal(new.metadata['accepted_positions'], old.metadata['accepted_positions'])
    for key in ('accepted_steps', 'rejected_steps'):
        assert new.metadata[key] == old.metadata[key]


def test_nonlinear_callback_trace_and_exceptions_unchanged(monkeypatch):
    traces = [[], []]
    results = []
    for batched, trace in zip((False, True), traces):
        def response(field, context):
            assert field.shape == (model.no, 1) and context.gases == ('Ar',)
            trace.append((context.z, tuple(context.densities)))
            return np.zeros_like(field)

        options = OPTIONS | dict(responses=response)
        if batched:
            model = _Capillary(125e-6, LENGTH, 'Ar', (2., 4.), **options)
        else:
            model = _scalar_reference(monkeypatch, 'Ar', (2., 4.), options)
        assert model.mode._batch_dispersion is batched
        assert not trace
        result = solve_envelope_model(model)
        assert result.metadata['custom_response_calls'] == len(trace)
        assert trace[0][0] == 0 and trace[-1][0] > LENGTH
        assert any(0 < z < LENGTH/4 for z, _ in trace)
        assert trace[0][1][0] < trace[-1][1][0]
        results.append(result)
    assert traces[0] == traces[1] and len(traces[0]) > 10
    assert relative(results[0].field, results[1].field) < 1e-13

    error = RuntimeError('original response failure')
    seen = []

    def fail(field, context):
        seen.append(context.z)
        if len(seen) == 3:
            raise error
        return np.zeros_like(field)

    model = _Capillary(125e-6, LENGTH, 'Ar', (2., 4.), responses=fail, **OPTIONS)
    with pytest.raises(RuntimeError) as caught:
        solve_envelope_model(model)
    assert caught.value is error and seen == [z for z, _ in traces[1][:3]]


def test_spectrum_keys_include_shape_and_exact_values():
    calls = []

    def spectrum(wavelength):
        calls.append(wavelength.shape)
        return wavelength.copy()

    lookup = materials._cached_spectrum(spectrum)
    axis = np.array([800e-9, 790e-9])
    first = lookup(axis)
    assert not first.flags.writeable and not np.shares_memory(first, axis)
    with pytest.raises(ValueError, match='read-only'):
        first[0] = 0.
    original = first.copy()
    np.testing.assert_array_equal(lookup(axis.copy()), first)
    assert lookup(axis.reshape(1, 2)).shape == (1, 2)
    axis[0] = np.nextafter(axis[0], np.inf)
    np.testing.assert_array_equal(first, original)
    np.testing.assert_array_equal(lookup(axis), axis)
    np.testing.assert_array_equal(lookup(original), original)
    assert calls == [(2,), (1, 2), (2,)]


def test_gradient_reuses_only_material_spectra(monkeypatch):
    calls = []
    silica = modes.silica_index
    polar = materials.polarizability

    def cladding(wavelength):
        calls.append('silica')
        return silica(wavelength)

    def gas_index(gas, wavelength):
        calls.append(gas)
        return polar(gas, wavelength)

    monkeypatch.setattr(modes, 'silica_index', cladding)
    monkeypatch.setattr(materials, 'polarizability', gas_index)
    for _ in range(2):
        model = _Capillary(125e-6, LENGTH, ('Ar', 'Ne'), ((2., 4.), 1.), **OPTIONS)
        omega = np.array([2.31e15, 2.33e15])
        calls.clear()
        start = model.mode.neff(omega, z=0.)
        middle = model.mode.neff(omega, z=.5*LENGTH)
        end = model.mode.neff(omega.copy(), z=LENGTH)
        assert np.all(start.real < middle.real) and np.all(middle.real < end.real)
        assert relative(start, end) > 1e-5
        end[:] = np.nan
        np.testing.assert_array_equal(model.mode.neff(omega, z=0.), start)
        assert calls == ['silica', 'Ar', 'Ne']
