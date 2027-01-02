"""Independent modal geometry oracle, analytic integrals and callback contracts."""
import gc
import json
import math
import threading
import tomllib
import weakref
from types import SimpleNamespace

import numpy as np
import pytest

from _checks import oracle_root, readfield, relative
from amalthea_native import Mode, MarcatiliMode
from amalthea_native import quadrature
from amalthea_native.spatial import _ModeSpace, _POWER_FACTOR

A = 125e-6
# Independent expected geometry and modal count for each exported branch.
CASES = {
    'radial': ('y', False, 2), 'radial-full': ('y', True, 2),
    'polarized': ('xy', False, 3), 'mixed': ('xy', True, 4),
    'x-only': ('x', True, 2), 'cartesian': ('xy', True, 2),
    'cartesian-reduced': ('xy', False, 2),
}


def radius(z):
    return A * (1 + .1*np.sin(3*z) + .05*z*z)


class CartesianMode(Mode):
    def __init__(self, index=1, tapered=False):
        self.index, self.tapered = index, tapered

    def dimlimits(self, *, z=0.):
        a = radius(z)
        return 'cartesian', (-a, -a/2), (a, a/2)

    def field(self, xy, *, z=0.):
        x, y = np.asarray(xy[0])/radius(z), np.asarray(xy[1])/(radius(z)/2)
        out = np.array([1+x, .2*(1-y*y)] if self.index == 1 else [.3*(1-x*x), y])
        return out*(1-x*x) if self.tapered else out

    def neff(self, omega, *, z=0.):
        return 1.0001 + 1e-7j + (self.index-1)*2e-6 + z*1e-5


class EquivalentMode(Mode):
    def __init__(self, wrapped):
        self.wrapped = wrapped

    def neff(self, omega, *, z=0.):
        return self.wrapped.neff(omega, z=z)

    def dimlimits(self, *, z=0.):
        return self.wrapped.dimlimits(z=z)

    def field(self, xy, *, z=0.):
        return self.wrapped.field(xy, z=z)


def _check_budget(result, rtol):
    assert 0 < result.evaluations <= 100_000
    assert np.isfinite(result.error).all() and np.all(result.error >= 0)
    assert result.error.shape == (*result.value.shape, 2)
    assert relative(result.error_norm, np.linalg.norm(result.error)) < 1e-13
    assert relative(result.tolerance, rtol*np.linalg.norm(result.value)) < 1e-13
    assert 0 <= result.error_norm <= result.tolerance


@pytest.mark.parametrize('name', CASES)
def test_independent_spatial_oracle(name):
    root = oracle_root("SPATIAL") / name
    spec = tomllib.loads((root/'parameters.toml').read_text())
    components, full, count = CASES[name]
    assert spec['components'] == components and spec['full'] is full
    assert spec['tapered'] is (name == 'cartesian-reduced')
    assert bool(spec['modes']) is (not name.startswith('cartesian'))
    if name == 'mixed':
        assert [m['kind'] for m in spec['modes']] == ['HE', 'HE', 'TE', 'TM']
    if name == 'polarized':
        assert spec['modes'][1]['phi'] == math.pi/2
    modes = ([MarcatiliMode(radius, 'Ar', 2., **item) for item in spec['modes']]
             if spec['modes'] else [CartesianMode(1, spec['tapered']), CartesianMode(2, spec['tapered'])])
    assert len(modes) == count
    space = _ModeSpace(modes, components=components, full=full)
    field = readfield(root/'field.txt', (5, len(modes)))
    shape = field.shape
    assert np.all(np.abs(field) > 0)
    records = []
    for zi, z in enumerate((0., .137), 1):
        geometry = space.at(z)
        points = np.loadtxt(root/f'points-{zi}.txt')
        assert points.shape == (5, 2) and np.isfinite(points).all()
        if geometry.kind == 'cartesian':
            assert points[-1, 1] == radius(z)/2
        else:
            assert points[-1, 0] == radius(z)
        expected = readfield(root/f'synthesis-{zi}.txt', (5, len(space.indices), len(points)))
        synthesis = geometry.synthesize(field, points)
        assert np.any(synthesis) and not np.any(synthesis[-1])
        synthesis_error = relative(synthesis, expected.transpose(2, 0, 1))
        assert synthesis_error < 1e-13
        nodes = (synthesis*np.sum(np.abs(synthesis)**2, axis=2, keepdims=True)) @ geometry.matrix(points).transpose(0,2,1)
        expected_nodes = readfield(root/f'nodes-{zi}.txt', (*field.shape, len(points))).transpose(2,0,1)
        node_error = relative(nodes, expected_nodes)
        assert node_error < 1e-13
        norm_error = relative(geometry.scales**2, np.loadtxt(root/f'normalization-{zi}.txt'))
        assert norm_error < 1e-13

        def response(physical, points):
            return physical*np.sum(np.abs(physical)**2, axis=2, keepdims=True)

        wanted = readfield(root/f'projection-{zi}-refined.txt', shape)
        assert np.any(wanted)
        records_z = []
        for tag, tol, limit in (('coarse', 1e-4, 1e-4), ('fine', 1e-10, 1e-9), ('refined', 1e-12, 1e-11)):
            julia = wanted if tag == 'refined' else readfield(root/f'projection-{zi}-{tag}.txt', shape)
            err, budget = np.loadtxt(root/f'error-{zi}-{tag}.txt')
            assert 0 <= err <= budget
            assert relative(budget, tol*np.linalg.norm(julia)) < 1e-13
            result = geometry.project(field, response, rtol=tol)
            _check_budget(result, tol)
            comparison, refinement = relative(result.value, wanted), relative(julia, wanted)
            assert comparison < limit and refinement < limit, (tag, comparison, refinement)
            records_z.append(dict(tag=tag, error=comparison, julia_refinement=refinement,
                                  ratio=result.error_norm/result.tolerance,
                                  evaluations=result.evaluations))
        records.append(dict(z=z, normalization=norm_error, synthesis=synthesis_error,
                            node_error=node_error, integrals=records_z))
    print('spatial', name, json.dumps(records))


@pytest.mark.parametrize('kind,n,m', [('HE',1,1), ('HE',2,2), ('TE',0,1), ('TM',0,2)])
def test_generic_normalization_matches_analytic_marcatili(kind, n, m):
    mode = MarcatiliMode(radius, 'Ar', 2., kind=kind, n=n, m=m, phi=.17)
    custom = EquivalentMode(mode)
    for z in (0., .237):
        assert abs(custom.N(z=z)/mode.N(z=z)-1) < 1e-13
        omega = np.array([1.3e15, 2.1e15, 3.7e15])
        assert relative(custom.beta(omega,z=z), mode.beta(omega,z=z)) < 1e-15
        assert relative(custom.alpha(omega,z=z), mode.alpha(omega,z=z)) < 1e-15
        assert custom.dispersion(1,2.1e15,z=z) == mode.dispersion(1,2.1e15,z=z)


@pytest.mark.parametrize('index', [1, 2])
def test_cartesian_normalization_analytic(index):
    mode = CartesianMode(index)
    integral = 16/3+.04*32/15 if index == 1 else .09*32/15+4/3
    for z in (0., .71):
        actual = _POWER_FACTOR*(radius(z)**2/2)*integral
        assert abs(mode.N(z=z)/actual-1) < 1e-14


@pytest.mark.parametrize('full', [False, True])
def test_orthogonality_and_nonzero_mode_transfer(full):
    modes = [MarcatiliMode(A, 'Ar', 2., m=m) for m in (1,2,3)]
    geometry = _ModeSpace(modes, components='y', full=full).at(.0)
    identity = np.eye(3, dtype=complex)
    overlap = geometry.project(identity, lambda f,p:f, rtol=1e-12).value*_POWER_FACTOR
    assert np.linalg.norm(overlap-identity) < 1e-13
    cubic = geometry.project(identity[:1],lambda f,p:f*np.abs(f)**2,rtol=1e-12).value
    transfer = abs(cubic[0,1]/cubic[0,0])
    assert transfer > .1
    print('spatial transfer',full,transfer)


def test_full_and_radial_agree_and_polarization_changes_coupling():
    modes = [MarcatiliMode(A, 'Ar', 2., m=1),MarcatiliMode(A, 'Ar', 2., m=2)]
    field = np.array([[1.+.3j,.5-.2j], [.2-.4j,.6+.1j]])
    response = lambda f,p:f*np.sum(abs(f)**2,axis=2,keepdims=True)
    radial = _ModeSpace(modes, components='xy', full=False).at(0.).project(field,response,rtol=1e-12)
    full = _ModeSpace(modes, components='xy', full=True).at(0.).project(field,response,rtol=1e-12)
    assert relative(radial.value,full.value)<1e-13
    modes[1] = MarcatiliMode(A,'Ar',2.,m=2,phi=math.pi/2)
    polarized = _ModeSpace(modes,components='xy',full=False).at(0.).project(field,response,rtol=1e-12)
    assert relative(polarized.value,radial.value)>.1


@pytest.mark.parametrize('rule', ['gk21', 'genz-malik'])
def test_independent_quadrature_rule_and_analytic_complex_array(rule):
    coeff = (np.arange(12).reshape(3,4)+1)*(1+.3j)
    exact = coeff*(math.e-1)*(1-math.cos(1.))
    value = quadrature.integrate(lambda p:np.exp(p[:,0,None,None])*np.sin(p[:,1,None,None])*coeff,
                                [0.,0.],[1.,1.],rtol=1e-10,rule=rule)
    assert relative(value.value,exact)<1e-10
    _check_budget(value, 1e-10)


def test_global_norm_not_component_tolerance(monkeypatch):
    # Each component is below atol=.1; their joint L2 error exceeds it.
    fake = SimpleNamespace(estimate=np.zeros((4,4,2)),error=np.full((4,4,2),.05),status='converged')
    calls = []

    def misreported(*args, **kwargs):
        assert kwargs['workers'] == 1
        calls.append(kwargs['max_subdivisions'])
        return fake

    monkeypatch.setattr(quadrature, 'cubature', misreported)
    with pytest.raises(RuntimeError,match='global L2'):
        quadrature.integrate(lambda p:p,[0.],[1.],rtol=0.,atol=.1)
    assert calls == [0, 4, 16, 64, 256, 1024, 4096, 16384]


def test_scaled_norm_avoids_overflow_and_underflow():
    for scale in (1e-280,1e280):
        assert abs(quadrature._norm(np.array([3,4])*scale)/scale-5.) < 2e-15


def test_global_acceptance_after_bounded_subdivision(monkeypatch):
    calls=[]
    def partial(*args,**kwargs):
        calls.append(kwargs['max_subdivisions'])
        error=2. if len(calls)==1 else .4
        return SimpleNamespace(estimate=np.zeros((2,2)),error=np.full((2,2),error),status='not_converged')
    monkeypatch.setattr(quadrature,'cubature',partial)
    result=quadrature.integrate(lambda p:p,[0.],[1.],rtol=0.,atol=1.)
    assert calls == [0,4] and result.error_norm == .8 and result.tolerance == 1.
    assert not np.any(result.value)


@pytest.mark.parametrize('error,accepted', [(1e306,False),(1e292,True),(1e308,False)])
def test_extreme_finite_global_error_budget(monkeypatch,error,accepted):
    fake=SimpleNamespace(estimate=np.full((4,4,2),1e308),error=np.full((4,4,2),error))
    monkeypatch.setattr(quadrature,'cubature',lambda *a,**kw:fake)
    if accepted:
        result=quadrature.integrate(lambda p:p,[0.],[1.],rtol=1e-3)
        assert math.isfinite(result.tolerance) and result.error_norm<result.tolerance
        assert abs(result.tolerance/1e305-math.sqrt(32))<2e-15
    else:
        with pytest.raises(RuntimeError,match='global'):
            quadrature.integrate(lambda p:p,[0.],[1.],rtol=1e-3)


def test_serial_callbacks_ownership_and_fresh_position():
    positions, retained, threads = [], [], []
    class Recorded(CartesianMode):
        def N(self, *, z=0.):
            positions.append(z)
            return super().N(z=z)
    mode=Recorded();space=_ModeSpace([mode],components='xy',full=True)
    field=np.array([[1.+.2j]])
    before=field.copy()
    def response(physical,points):
        threads.append(threading.get_ident())
        retained.append((physical.copy(), physical, points.copy(), points))
        return physical
    first=space.at(.137).project(field,response,rtol=1e-10)
    second=space.at(.271).project(field,response,rtol=1e-10)
    assert positions==[.137,.271]
    assert set(threads) == {threading.get_ident()}
    assert np.array_equal(field,before)
    assert relative(first.value,second.value)<1e-13  # normalized power integral
    assert relative(first.value*_POWER_FACTOR, field) < 1e-13
    # Mutating earlier callback arguments must leave later ones untouched.
    for expected, actual, locations, points in retained:
        np.testing.assert_array_equal(actual, expected)
        np.testing.assert_array_equal(points, locations)
        actual.fill(np.nan)
        points.fill(np.nan)
    first.value[:] = 0
    assert relative(second.value*_POWER_FACTOR, before) < 1e-13
    np.testing.assert_array_equal(field, before)


def test_callback_original_exception_and_invalid_response():
    geometry=_ModeSpace([CartesianMode()]).at(0.)
    failure=LookupError('custom spatial error')
    def broken(*args):raise failure
    with pytest.raises(LookupError) as caught:geometry.project(np.ones((2,1)),broken)
    assert caught.value is failure
    for callback,match in [(lambda f,p: f[:,:,:1], 'shape'),(lambda f,p: f*np.nan,'nonfinite')]:
        with pytest.raises(ValueError,match=match):geometry.project(np.ones((2,1)),callback)


@pytest.mark.parametrize('fault', ['shape','complex','nan','normalization','domain','neff'])
def test_custom_mode_rejects_invalid_outputs(fault):
    class Bad(CartesianMode):
        def field(self,xy,*,z=0.):
            value=super().field(xy,z=z)
            return {'shape':lambda:value[0], 'complex':lambda:value+1j, 'nan':lambda:value*np.nan}.get(fault,lambda:value)()
        def N(self,*,z=0.):
            return -1. if fault=='normalization' else super().N(z=z)
        def dimlimits(self,*,z=0.):
            return ('polar',(0.,0.),(-1.,1.)) if fault=='domain' else super().dimlimits(z=z)
        def neff(self,omega,*,z=0.):return np.ones((2,2)) if fault=='neff' else super().neff(omega,z=z)
    reason = {'shape': 'x/y components', 'complex': 'must be real', 'nan': 'nonfinite',
              'normalization': 'normalization', 'domain': 'increasing', 'neff': 'neff'}
    with pytest.raises(ValueError, match=reason[fault]):
        if fault == 'neff':
            Bad().beta(np.array([1e15, 2e15]))
        else:
            _ModeSpace([Bad()]).at(0.)


def test_domain_boundaries_and_domain_mismatch():
    mode=MarcatiliMode(A,'Ar',2.)
    geometry=_ModeSpace([mode]).at(0.)
    assert np.all(geometry.matrix([[A,0.],[2*A,0.]])==0)
    assert np.any(geometry.matrix([[0.,0.]]))
    with pytest.raises(ValueError,match='negative'):geometry.matrix([[-1.,0.]])
    with pytest.raises(ValueError,match='same integration domain'):
        _ModeSpace([mode,MarcatiliMode(A*2,'Ar',2.)]).at(0.)
    geometry=_ModeSpace([CartesianMode()]).at(0.)
    assert not np.any(geometry.matrix([[A,0.],[0.,A/2],[-A,0.],[0.,-A/2],[2*A,0.]]))
    assert np.any(geometry.matrix([[np.nextafter(A, 0.), 0.]]))
    for points in ([[1.]], [[0., 1j]], [[0., np.nan]]):
        with pytest.raises(ValueError, match='spatial points'):
            geometry.matrix(points)
    for field in (np.ones(1), np.ones((2, 2)), np.array([[np.inf]])):
        with pytest.raises(ValueError, match='modal field'):
            geometry.synthesize(field, [[0., 0.]])
        with pytest.raises(ValueError, match='modal field'):
            geometry.project(field, lambda f, p: f)


@pytest.mark.parametrize('options,reason', [
    (dict(rtol=-1), 'tolerances'), (dict(atol=-1), 'tolerances'),
    (dict(rtol=0, atol=0), 'tolerances'), (dict(rtol=np.nan), 'tolerances'),
    (dict(maxevals=0), 'limits'), (dict(batch_size=0), 'limits'),
    (dict(rule='wrong'), 'rule'), (dict(rule='genz-malik'), 'dimension'),
])
def test_invalid_quadrature_controls(options, reason):
    with pytest.raises(ValueError, match=reason):
        quadrature.integrate(lambda p: pytest.fail('called invalid rule'), [0.], [1.], **options)


def test_quadrature_budget_and_invalid_arrays():
    for lower, upper in (([0.], [1., 2.]), ([1.], [1.]), ([0.], [np.inf]), ([0j], [1.])):
        with pytest.raises(ValueError, match='integration limits'):
            quadrature.integrate(lambda p: p, lower, upper)
    batches = []

    def wave(points):
        batches.append(len(points))
        return np.sin(100*points)

    with pytest.raises(RuntimeError, match='maxevals=10'):
        quadrature.integrate(wave, [0.], [1.], maxevals=10, batch_size=4)
    assert batches == [4, 4]
    for fun, reason in ((lambda p: np.ones(2), 'integrand must return'),
                        (lambda p: np.full_like(p, np.nan), 'nonfinite')):
        with pytest.raises(ValueError, match=reason):
            quadrature.integrate(fun, [0.], [1.])

    calls = []
    def changes_shape(p):
        calls.append(len(p))
        return np.ones((len(p), len(calls)))

    with pytest.raises(ValueError, match='changed its field shape'):
        quadrature.integrate(changes_shape, [0.], [1.], batch_size=3)
    assert calls == [3, 3]


@pytest.mark.parametrize('estimate,error', [(np.inf, 0.), (0., np.nan), (1., -1.)])
def test_invalid_quadrature_results(monkeypatch, estimate, error):
    fake = SimpleNamespace(estimate=np.array([[estimate, 0.]]), error=np.full((1, 2), error))
    monkeypatch.setattr(quadrature, 'cubature', lambda *args, **kw: fake)
    with pytest.raises(RuntimeError, match='invalid estimate or error'):
        quadrature.integrate(lambda p: p, [0.], [1.])


def test_repeated_geometry_destruction():
    references = []
    for i in range(12):
        mode = CartesianMode()
        geometry = _ModeSpace([mode]).at(i/100.)
        value = geometry.project(np.ones((3, 1)), lambda f, p: f, rtol=1e-10)
        assert relative(value.value*_POWER_FACTOR, np.ones((3, 1))) < 1e-13
        references.extend((weakref.ref(geometry), weakref.ref(mode)))
    del geometry, mode
    gc.collect()
    assert all(ref() is None for ref in references)


@pytest.mark.parametrize('method', ['field', 'N', 'dimlimits'])
def test_mode_exception_identity(method):
    failure=LookupError('mode evaluation failure')
    def broken(*args,**kwargs):raise failure
    mode=CartesianMode()
    setattr(mode,method,broken)
    with pytest.raises(LookupError) as caught:_ModeSpace([mode]).at(.123)
    assert caught.value is failure


def test_polar_annular_normalization():
    class Annular(Mode):
        def dimlimits(self,*,z=0.):return 'polar',(.2,0.),(.7,2*math.pi)
        def field(self,xy,*,z=0.):return np.array([np.zeros_like(xy[0]),np.ones_like(xy[0])])
    mode=Annular()
    exact=_POWER_FACTOR*math.pi*(.7**2-.2**2)
    assert abs(mode.N()/exact-1)<1e-14
    value=_ModeSpace([mode],components='y',full=False).at(0.).project(np.ones((1,1)),lambda f,p:f,rtol=1e-12)
    assert abs(value.value[0,0]*_POWER_FACTOR-1)<1e-14


@pytest.mark.parametrize('frequency', [1., 12., 42.])
def test_radial_pilot_matches_scipy_and_budget(frequency, monkeypatch):
    # Exercise one interval, the initial split and further adaptive retries.
    def wave(nodes):
        return np.exp(1j * frequency * nodes) * np.array([1., 1j])

    options = dict(rtol=1e-8)
    reference = quadrature.integrate(wave, [0.], [1.], **options)
    calls = []
    original = quadrature.cubature

    def record(*args, **kwargs):
        calls.append(kwargs['max_subdivisions'])
        return original(*args, **kwargs)

    monkeypatch.setattr(quadrature, 'cubature', record)
    options['_pilot'] = quadrature._RadialGK21(0., 1.)
    result = quadrature.integrate(wave, [0.], [1.], **options)
    exact = np.expm1(1j * frequency)/(1j * frequency) * np.array([1., 1j])
    assert relative(result.value, exact) < 1e-11
    assert bool(calls) == (frequency == 42.)
    if frequency != 42.:
        assert result.evaluations == (52 if frequency == 1. else 156)
    assert all(limit > 0 for limit in calls)
    assert result.evaluations == reference.evaluations
    assert result.error_norm <= result.tolerance
    np.testing.assert_allclose(result.value, reference.value, rtol=1e-13, atol=1e-15)
    np.testing.assert_allclose(result.error, reference.error, rtol=1e-13, atol=1e-15)
    with pytest.raises(RuntimeError, match='maxevals'):
        quadrature.integrate(wave, [0.], [1.], maxevals=result.evaluations-1, **options)


def test_radial_pilot_nonfinite_and_other_rule():
    pilot = quadrature._RadialGK21(0., 1.)
    with pytest.raises(ValueError, match='nonfinite'):
        quadrature.integrate(lambda nodes: nodes.astype(complex)*np.nan, [0.], [1.], _pilot=pilot)
    result = quadrature.integrate(lambda nodes: nodes, [0.], [1.], rule='gk15', _pilot=pilot)
    reference = quadrature.integrate(lambda nodes: nodes, [0.], [1.], rule='gk15')
    assert result.evaluations == reference.evaluations
    np.testing.assert_array_equal(result.value, reference.value)
    assert abs(result.value[0] - .5) < 1e-14
