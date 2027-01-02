"""Portable native point arrays, ownership, dispatch, and modal trajectories."""
import gc
import weakref

import numpy as np
import pytest

from _checks import oracle_root, readfield, relative
from _modal import BASE, LENGTH, KINDS, setup, check_interval, check_trajectory, solver_options
from amalthea_native import prop_capillary, quadrature, _native
from amalthea_native.modal import _ModalCapillary
from amalthea_native._point_native import _NativePoints


@pytest.mark.parametrize('envelope',[False,True])
@pytest.mark.parametrize('kind',['scalar','vector','raman','mixture'])
def test_point_arrays_and_repeated_calls(envelope,kind):
    gas=('N2','H2') if kind=='mixture' else 'N2' if kind=='raman' else 'Ar'
    pressure=(2.,1.) if kind=='mixture' else 2.
    kw=BASE|dict(envelope=envelope,modes=2,polarisation='circular' if kind=='vector' else 'linear',
                raman=kind in ('raman','mixture'),backend='python')
    model=_ModalCapillary(125e-6,LENGTH,gas,pressure,**kw)
    points=np.array([[.13*125e-6,.2],[.51*125e-6,.73],[.87*125e-6,2.1]])
    spectrum=model.space.at(0.).synthesize(model.initial,points);before=spectrum.copy()
    native=_NativePoints(model)
    retained = []
    for scale in (1., 0., .7):
        incoming = spectrum*scale
        expected = model.point_response(incoming.copy(), points)
        actual = native(incoming)
        assert relative(actual, expected) < 1e-13
        assert bool(np.any(actual)) == bool(scale)
        assert not np.shares_memory(actual, incoming)
        np.testing.assert_array_equal(incoming, before*scale)
        retained.append((actual, actual.copy()))
        native(spectrum*.3)
    np.testing.assert_array_equal(spectrum, before)
    for bad in (spectrum[0], spectrum[:, :-1], spectrum[:, :, :0]):
        with pytest.raises(ValueError, match='point/frequency/component'):
            native(bad)
    assert native(np.zeros((0,model.n,model.npol),complex)).shape==(0,model.n,model.npol)
    ref = weakref.ref(native)
    del native
    gc.collect()
    assert ref() is None
    for actual, snapshot in retained:
        np.testing.assert_array_equal(actual, snapshot)


NATIVE_CASES=[f'{kind}-{grid}' for grid in ('env','real') for kind in KINDS
              if kind not in ('gradient','custom','average-TE','average-TM','average-HE21','radial-thg')]


@pytest.mark.parametrize('name',NATIVE_CASES)
def test_native_points_independent_julia(name):
    root = oracle_root("MODAL_CAPILLARY")/name
    args, kw, cfg = setup(root)
    projection = 'python' if cfg['full'] else 'rust'
    metrics = {}
    if not cfg['default_controls']:
        # The default and radial cases have identical nodes and dense inputs.
        # test_independent_modal verifies their exported data on both grids.
        model = _ModalCapillary(*args, **kw)
        assert model.native_points is not None
        assert (model.radial_projection is None) == cfg['full']
        initial = readfield(root/'initial.txt', cfg['field_shape'])
        assert relative(model.initial, initial) < 1e-13
        geometry = model.space.at(0.)
        points = np.array([[.13*125e-6,.2], [.51*125e-6,.73], [.87*125e-6,2.1]])
        actual = model.point_response(geometry.synthesize(initial, points), points)
        errors = [relative(actual[i], readfield(root/f'point-spectrum-1-{i+1}.txt', (model.n, model.npol)))
                  for i in range(3)]
        metrics['nodes'] = max(errors)
        assert metrics['nodes'] < 1e-13
        assert bool(np.any(actual)) == cfg['kerr']
        reference = _ModalCapillary(*args, **kw, backend='python')
        assert reference.native_points is None and reference.radial_projection is None
        metrics['rhs'] = relative(model.rhs(0., initial), reference.rhs(0., initial))
        assert metrics['rhs'] < 1e-13
        assert 0 <= model.last_integral.error_norm <= model.last_integral.tolerance
        metrics['dense'] = check_interval(root, model, initial, fifth=kw['locextrap'])
    result = prop_capillary(*args, **kw, **solver_options(root, 'adaptive'))
    assert result.metadata['requested_backend'] == 'auto'
    metrics['trajectory'] = check_trajectory(root, result, 'adaptive', points='rust', projection=projection)
    print('native points', name, metrics, flush=True)


def test_auto_bypasses_python_temporal_response(monkeypatch):
    def forbidden(*args,**kwargs):raise AssertionError('Python temporal response called')
    monkeypatch.setattr(_ModalCapillary,'polarization',forbidden)
    result=prop_capillary(125e-6,LENGTH,'Ar',2.,**BASE,modes=2)
    assert result.metadata['backend']=='python' and result.metadata['point_evaluator']=='rust'
    assert result.metadata['point_fft']=='rustfft/realfft'
    assert result.metadata['modal_projection'] == 'rust'
    assert result.metadata['quadrature'] == 'gk21-scipy' and result.metadata['quadrature_rhs_calls'] > 0
    assert np.any(result.field[:, 1, -1])
    with pytest.raises(AssertionError,match='Python temporal'):
        prop_capillary(125e-6,LENGTH,'Ar',2.,**BASE,modes=2,backend='python')


@pytest.mark.parametrize('options', [
    dict(responses=lambda f, c: f*0), dict(plasma='ADK'), dict(thg=False),
    dict(envelope=True, thg=True),
], ids=['custom-response', 'adk', 'carrier-no-thg', 'envelope-thg'])
def test_unsupported_point_cases_keep_python(options):
    model=_ModalCapillary(125e-6,LENGTH,'Ar',2.,**(BASE|dict(modes=2)|options))
    assert model.native_points is None and model.radial_projection is None
    assert model.execution_metadata()['point_evaluator'] == 'python'
    assert np.any(model.rhs(0., model.initial))
    with pytest.raises(NotImplementedError, match='quadrature'):
        prop_capillary(125e-6,LENGTH,'Ar',2.,**(BASE|dict(modes=2)|options),backend='native')


def point_options():
    return dict(n_time=16,components=1,is_real=False,time_window=[1.]*32,prefactor=[-1j]*16,kerr=.1,dt=.2)


@pytest.mark.parametrize('overrides', [
    dict(n_time=17), dict(n_time=2**63), dict(components=3), dict(components=0),
    dict(time_window=[1.]*12), dict(time_window=[1.]*31), dict(time_window=[np.nan]*32),
    dict(prefactor=[1j]*15), dict(prefactor=[complex(1., np.inf)]*16), dict(kerr=np.inf),
    dict(dt=0), dict(dt=np.nan), dict(is_real=True),
    dict(raman=[1.]*16), dict(raman=[np.nan]*32), dict(components=2, raman=[1.]*32),
], ids=['odd-time', 'oversize', 'three-components', 'zero-components', 'short-window',
        'odd-window', 'nan-window', 'short-prefactor', 'infinite-prefactor', 'infinite-kerr',
        'zero-step', 'nan-step', 'wrong-real-spectrum', 'short-raman', 'nan-raman', 'vector-raman'])
def test_invalid_point_configuration(overrides):
    reason = 'Raman' if 'raman' in overrides else 'configuration'
    with pytest.raises(ValueError, match=reason):
        _native.ModalPoints(**(point_options() | overrides))


def test_invalid_point_batches_and_result_overflow():
    native = _native.ModalPoints(**point_options())
    field = np.ones(16, complex)
    reference = native.evaluate(field, 1)
    assert np.any(reference)
    for fields, count in [([], 1), ([0j]*15, 1), ([0j]*16, 0), ([complex(np.nan, 0)]*16, 1),
                          ([complex(1., np.inf)]*16, 1), ([], 2**63)]:
        reason = 'overflow' if count == 2**63 else 'shape or values'
        with pytest.raises(ValueError, match=reason):
            native.evaluate(np.asarray(fields, dtype=complex), count)
    with pytest.raises(ValueError, match='nonfinite'):
        native.evaluate(np.full(16, 1e200, dtype=complex), 1)
    np.testing.assert_array_equal(native.evaluate(np.zeros(16, complex), 1), np.zeros(16, complex))
    np.testing.assert_array_equal(native.evaluate(field, 1), reference)


def test_numpy_boundary_strides_dtype_readonly_and_lifetime():
    native=_native.ModalPoints(**point_options())
    field=np.linspace(.1,1.,16).astype(complex);field.setflags(write=False)
    original = field.copy()
    result = native.evaluate(field, 1)
    before = result.copy()
    assert result.dtype == np.complex128 and result.shape == (16,)
    assert np.any(result) and not np.shares_memory(field, result)
    with pytest.raises(ValueError,match='contiguous'):native.evaluate(np.zeros(32,complex)[::2],1)
    with pytest.raises(TypeError):native.evaluate(np.zeros(16),1)
    with pytest.raises(TypeError):native.evaluate(np.zeros((4,4),complex),1)
    native.evaluate(np.zeros(16,complex),1)
    del native;gc.collect()
    assert np.array_equal(result,before) and not field.flags.writeable
    np.testing.assert_array_equal(field, original)


@pytest.mark.parametrize('envelope,polarisation,rule', [
    (True,'circular','gk21'), (False,'linear','gk15')])
def test_radial_projection_reuses_only_geometry(envelope,polarisation,rule):
    options = BASE | dict(modes=2, envelope=envelope, polarisation=polarisation, modal_rule=rule)
    args = (125e-6, LENGTH, 'Ar', 2.)
    model = _ModalCapillary(*args, **options)
    reference = _ModalCapillary(*args, **options, backend='python')
    assert model.execution_metadata()['modal_projection'] == 'rust'
    assert model.execution_metadata()['quadrature'] == ('gk21-scipy' if rule == 'gk21' else 'scipy')
    assert reference.radial_projection is None
    assert _ModalCapillary(*args, **options, modal_full=True).radial_projection is None
    for scale in (1., 0., .4):
        field = model.initial * scale
        expected = reference.rhs(0.,field)
        actual = model.rhs(0.,field)
        assert relative(actual,expected) < 1e-13
        assert model.last_integral.error_norm <= model.last_integral.tolerance
        assert model.last_integral.evaluations == reference.last_integral.evaluations
    assert 0 < len(model.radial_projection.batches) <= 12
    for bad in (model.initial[:, 0], model.initial[:, :1], model.initial*np.nan):
        with pytest.raises(ValueError, match='modal field'):
            model.radial_projection(bad)
    model.quadrature.update(maxevals=1)
    with pytest.raises(RuntimeError,match='maxevals'):
        model.rhs(0.,model.initial)


def test_radial_projection_rejects_invalid_batches():
    native = _native.ModalPoints(**point_options())
    field = np.ones((16,2),complex)
    matrix = np.ones((3,2,1))
    weights = np.ones(3)
    for args in [(field[:-1],matrix,weights), (field,matrix[:,:1],weights),
                 (field,matrix,weights[:-1]), (field,matrix*np.nan,weights),
                 (field,matrix,weights*np.inf), (field,np.ones((3,2,2)),weights),
                 (field[:,:0],matrix[:,:0],weights), (field,matrix[:0],weights[:0]),
                 (field,np.ones((33,2,1)),np.ones(33))]:
        with pytest.raises(ValueError,match='projection'):
            native.project_radial(*args)
    one = native.project_radial(field, matrix[:1], weights[:1])
    maximum = native.project_radial(field, np.ones((32, 2, 1)), np.ones(32))
    assert np.any(one)
    np.testing.assert_array_equal(maximum, np.tile(one, 32))


@pytest.mark.parametrize('components', [1, 2])
def test_radial_batch_exact_duplicates_and_strided_inputs(components):
    native = _native.ModalPoints(**(point_options() | dict(components=components)))
    rng = np.random.default_rng(81)
    field = (rng.normal(size=(3,16)) + 1j*rng.normal(size=(3,16))).T
    matrix = rng.normal(size=(8,3,components))[:, ::-1, :]
    scale = np.linspace(1., 2., 16)[::2]
    # Interleave duplicates, a different matrix at the same radius, and
    # a distinct radius separated by one representable step.
    for p in (2, 4, 6, 7):
        matrix[p] = matrix[0]
        scale[p] = scale[0]
    scale[3] = scale[0]
    scale[4] = np.nextafter(scale[0], np.inf)
    matrix[6, 0, 0] += 1e-12
    for array in (matrix, scale, field):
        array.setflags(write=False)

    for sample in (field, field[::-1]):
        result = native.project_radial(sample, matrix, scale).reshape(8,16,3)
        independent = np.stack([
            native.project_radial(sample, matrix[i:i+1], scale[i:i+1]).reshape(16,3)
            for i in range(8)
        ])
        np.testing.assert_array_equal(result, independent)
        for p in (2, 7):
            np.testing.assert_array_equal(result[0], result[p])
        for p in (3, 4, 6):
            assert not np.array_equal(result[0], result[p])
        physical = (sample @ matrix).transpose(0,2,1).ravel()
        response = native.evaluate(physical, 8).reshape(8,components,16).transpose(0,2,1)
        expected = (response @ matrix.transpose(0,2,1)) * scale[:,None,None]
        assert relative(result, expected) < 1e-13


@pytest.mark.parametrize('components', [1, 2])
def test_radial_gk21_matches_ordered_numpy_sums(components):
    from amalthea_native.quadrature import _RadialGK21
    native = _native.ModalPoints(**(point_options() | dict(components=components)))
    rng = np.random.default_rng(64)
    field = (rng.normal(size=(3,16)) + 1j*rng.normal(size=(3,16))).T
    for nodes, signed in _RadialGK21(0., 1.).regions:
        # Same radius occurs with different signs in the two nested rules.
        matrix = np.cos(nodes[:, :, None] * np.arange(1, 3*components+1).reshape(3,components))
        weights = np.repeat(signed, 2)[::2]
        args = field, matrix, nodes[:,0]
        raw = native.project_radial(*args).view(float).reshape(31,16,3,2)
        weighted = raw * signed[:,None,None,None]
        reduced = native.project_radial(*args, weights).view(float).reshape(2,16,3,2)
        np.testing.assert_array_equal(reduced[0], weighted[:21].sum(axis=0))
        np.testing.assert_array_equal(reduced[1], np.abs(weighted.sum(axis=0)))


def test_radial_gk21_rejects_invalid_weights_and_overflow():
    native = _native.ModalPoints(**point_options())
    args = np.ones((16,1),complex), np.ones((31,1,1)), np.ones(31)
    for weights in (np.ones(30), np.full(31,np.nan)):
        with pytest.raises(ValueError, match='GK21 weights'):
            native.project_radial(*args, weights)
    with pytest.raises(ValueError, match='GK21 weights'):
        native.project_radial(args[0], args[1][:2], args[2][:2], np.ones(2))
    with pytest.raises(ValueError, match='nonfinite'):
        native.project_radial(args[0]*1e5, *args[1:], np.full(31,1e308))


@pytest.mark.parametrize('components', [1, 2])
def test_radial_overflow_rejected_and_reusable(components):
    native = _native.ModalPoints(**(point_options() | dict(components=components)))
    field = np.ones((16, 1), complex)
    scale = np.ones(31)

    def project(nodes, amplitude):
        matrix = np.full((len(nodes), 1, components), amplitude)
        return native.project_radial(field, matrix, scale[:len(nodes)]).reshape(len(nodes), 16)

    expected = project(scale[:1], 1.)[0]
    assert np.any(expected) and np.isfinite(expected).all()
    for count in (1, 31):
        with pytest.raises(ValueError, match='nonfinite radial projection'):
            project(scale[:count], 1e80)
        np.testing.assert_array_equal(project(scale[:count], 1.), np.tile(expected, (count, 1)))
    # A non-native integrand can still overflow, so exercise the independent
    # consumer check even when the binding catches its own nonfinite results.
    with pytest.raises(ValueError, match='nonfinite'):
        quadrature.integrate(lambda p: np.full((len(p), 16), np.inf), [0.], [1.])
    with pytest.raises(ValueError, match='nonfinite'):
        native.project_radial(field, np.full((31, 1, components), 1e80), scale, scale)
    actual = quadrature.integrate(lambda p: project(p, 1.), [0.], [1.])
    assert relative(actual.value, expected) < 1e-13


def test_native_gk21_adaptive_retry_and_budget(monkeypatch):
    model = _ModalCapillary(125e-6, LENGTH, 'Ar', 2., **BASE, envelope=True, modes=['HE11','HE14'])
    field = model.initial[:,::-1]  # excite HE14 so the pilot needs refinement
    handle = model.radial_projection.handle
    weighted = []

    class Record:
        def project_radial(self, *args):
            if len(args) == 4:
                weighted.append(len(args[-1]))
            return handle.project_radial(*args)

    monkeypatch.setattr(model.radial_projection, 'handle', Record())
    reference = model.radial_projection(field, rtol=1e-5, batch_size=21)
    assert not weighted
    assert reference.evaluations > 156
    original = quadrature.cubature
    retries = []

    def record(*args, **kwargs):
        retries.append(kwargs['max_subdivisions'])
        return original(*args, **kwargs)

    monkeypatch.setattr(quadrature, 'cubature', record)
    result = model.radial_projection(field, rtol=1e-5, maxevals=reference.evaluations)
    assert weighted == [31, 31, 31]
    assert retries and min(retries) > 0
    assert result.error_norm <= result.tolerance and result.evaluations <= 100_000
    assert result.evaluations == reference.evaluations
    np.testing.assert_array_equal(result.value, reference.value)
    np.testing.assert_array_equal(result.error, reference.error)
    with pytest.raises(RuntimeError, match='maxevals'):
        model.radial_projection(field, rtol=1e-5, maxevals=reference.evaluations-1)
