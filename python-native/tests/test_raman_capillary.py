import json
import numpy as np
import pytest
from _capillary import check_case
from _checks import check_scalar_backend, complex_field, oracle_root, relative
from amalthea_native import prop_capillary
from amalthea_native.capillary import _Capillary

BASE=dict(lambda0=800e-9,lambda_lims=(200e-9,1700e-9),trange=300e-15,
          tau_fwhm=20e-15,energy=500e-6,plasma=False,saveN=7)
NAMES=[f'{gas}-{grid}' for gas in ('N2','H2','D2','N2O','CH4','SF6') for grid in ('env','real')]
NAMES += [f'N2-real-{name}' for name in ('off','rotation','vibration','no-kerr','hot','fourth','fine')]
NAMES += ['N2-env-off','N2-env-thg','N2-real-no-thg','N2-real-plasma','H2-real-plasma']
STEP=1e-5

@pytest.fixture
def oracle():
    return oracle_root("RAMAN_CAPILLARY")

@pytest.mark.parametrize('name,backend',[(name,backend) for name in NAMES
    for backend in (['python'] if name in ('N2-env-thg','N2-real-no-thg') else ['native','python'])])
def test_independent_raman_capillary(oracle,name,backend,ppt_cache):
    public = {'N2-env', 'N2-real', 'N2-real-plasma', 'H2-real-plasma', 'N2-env-thg'}
    plasma = {'N2-real-plasma': 'PPT', 'H2-real-plasma': 'ADK'}
    check_case(oracle / name, backend, step=STEP, envelope='-env' in name,
               entrypoint=name in public, raman=not name.endswith('-off'),
               plasma=plasma.get(name, False), ppt_cache=ppt_cache)


def test_raman_capillary_effects(oracle):
    for base,control in [('N2-real','N2-real-off'),('N2-env','N2-env-off'),
                         ('N2-real','N2-real-rotation'),('N2-real','N2-real-vibration'),
                         ('N2-real','N2-real-hot'),('N2-real','N2-real-no-kerr'),
                         ('N2-real','N2-real-no-thg'),('N2-env','N2-env-thg'),
                         ('N2-real','N2-real-plasma'),('H2-real','H2-real-plasma')]:
        a=complex_field(oracle/base/'adaptive.txt');b=complex_field(oracle/control/'adaptive.txt')
        effect=relative(b,a);print(base,control,'oracle effect',effect);assert effect>1e-5


@pytest.mark.parametrize('envelope',[False,True])
def test_raman_native_callback_avoidance(monkeypatch,envelope,tmp_path):
    kw=BASE|dict(envelope=envelope)
    expected=prop_capillary(125e-6,.0002,'N2',2.,**kw,backend='python')
    def fail(*args):raise AssertionError('Python Raman callback on native path')
    monkeypatch.setattr(_Capillary,'rhs',fail);monkeypatch.setattr(_Capillary,'polarization',fail)
    monkeypatch.setattr(_Capillary,'window',fail)
    for backend in ('native','auto'):
        actual=prop_capillary(125e-6,.0002,'N2',2.,**kw,backend=backend)
        assert relative(actual.field,expected.field)<1e-13
        check_scalar_backend(actual, 'native', requested=backend)
    actual.save_npz(tmp_path/'raman.npz')
    with np.load(tmp_path/'raman.npz',allow_pickle=False) as data:
        np.testing.assert_array_equal(data['Eomega'],actual.field)
        assert json.loads(str(data['parameters']))['gas']=='N2'


def test_raman_thg_fallback_and_empty_components():
    for envelope,kerr in [(True,True),(False,True),(False,False)]:
        kw=BASE|dict(envelope=envelope,thg=envelope,kerr=kerr)
        actual=prop_capillary(125e-6,.0002,'N2',2.,**kw)
        expected=prop_capillary(125e-6,.0002,'N2',2.,**kw,backend='python')
        check_scalar_backend(actual, 'python', requested='auto')
        assert relative(actual.field,expected.field)<1e-13
        reason = 'envelope THG Kerr' if envelope else 'carrier Raman with thg=False'
        assert reason in actual.metadata['backend_reason']
        with pytest.raises(NotImplementedError, match=reason):
            prop_capillary(125e-6,.0002,'N2',2.,**kw,backend='native')
    kw=BASE|dict(envelope=True,kerr=False,thg=True)
    native = prop_capillary(125e-6, .0002, 'N2', 2., **kw, backend='native')
    check_scalar_backend(native, 'native')
    callback = prop_capillary(125e-6, .0002, 'N2', 2., **kw, backend='python')
    assert relative(native.field, callback.field) < 1e-13
    for envelope in (False,True):
        empty=prop_capillary(125e-6,.0002,'H2',2.,**BASE,envelope=envelope,rotation=False,vibration=False)
        off=prop_capillary(125e-6,.0002,'H2',2.,**BASE,envelope=envelope,raman=False)
        active = prop_capillary(125e-6, .0002, 'H2', 2., **BASE, envelope=envelope)
        assert relative(active.field, off.field) > 1e-5
        assert relative(empty.field,off.field)<1e-13


def test_raman_invalid_and_undefined_oracle_combinations():
    with pytest.raises(NotImplementedError,match='Julia oracle'):
        prop_capillary(125e-6,.0002,'O2',2.,**BASE,raman=True)
    with pytest.raises(ValueError,match='zero-density'):
        prop_capillary(125e-6,.0002,'H2',0.,**BASE)
    for key in ('rotation','vibration'):
        with pytest.raises(TypeError):prop_capillary(125e-6,.0002,'N2',2.,**BASE,**{key:1})
    vacuum=prop_capillary(125e-6,.0002,'H2',0.,**BASE,vibration=False)
    off = prop_capillary(125e-6, .0002, 'H2', 0., **BASE, raman=False)
    assert np.any(vacuum.field) and relative(vacuum.field, off.field) < 1e-13
