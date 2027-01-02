import json

import numpy as np
import pytest

from _capillary import check_case
from _checks import check_scalar_backend, complex_field, oracle_root, relative
from amalthea_native import prop_capillary, GaussPulse
from amalthea_native.capillary import _Capillary

BASE=dict(lambda0=800e-9,lambda_lims=(200e-9,1700e-9),trange=300e-15,
          tau_fwhm=20e-15,energy=10e-6,envelope=False,plasma=False,saveN=7)


@pytest.fixture
def oracle():
    return oracle_root("REAL_CAPILLARY")


@pytest.mark.parametrize('name,backend',[(name,backend) for name in
    ['base','reduced','no-loss','no-kerr','he12','fine','no-thg','fourth']
    for backend in (['python'] if name=='no-thg' else ['native','python'])])
def test_independent_julia_capillary(oracle,name,backend):
    check_case(oracle / name, backend, step=.001, envelope=False, material=True,
               entrypoint=name == 'base')


def test_oracle_capillary_effects(oracle):
    base=complex_field(oracle/'base/adaptive.txt')
    for name in ('no-kerr','no-loss','he12','no-thg'):
        effect=relative(complex_field(oracle/name/'adaptive.txt'),base)
        print('Julia capillary',name,'effect',effect)
        assert effect>1e-5  # At least ten times the complete-trajectory tolerance.


def test_real_capillary_native_output_and_inputs(monkeypatch,tmp_path):
    expected=prop_capillary(125e-6,.02,'Ar',2.,**BASE,backend='python')
    check_scalar_backend(expected, 'python')
    def forbidden(*args): raise AssertionError('Python stage on native path')
    monkeypatch.setattr(_Capillary,'rhs',forbidden)
    monkeypatch.setattr(_Capillary,'window',forbidden)
    aliases=BASE.copy()
    for ascii,unicode in [('lambda0','λ0'),('lambda_lims','λlims'),('tau_fwhm','τfwhm')]:
        aliases[unicode]=aliases.pop(ascii)
    for backend in ['native','auto']:
        actual=prop_capillary(125e-6,.02,'Ar',2.,**aliases,backend=backend)
        assert relative(actual.field,expected.field)<1e-13
        check_scalar_backend(actual, 'native', requested=backend)
        assert actual.field.flags.owndata
    time=actual.temporal_field()
    assert time.shape==(actual.grid.t.size,BASE['saveN']) and not np.iscomplexobj(time)
    for domain,pulse in [('time',time[:,0]),('frequency',actual.field[:,0])]:
        before=pulse.copy()
        result=prop_capillary(125e-6,.02,'Ar',2.,**(BASE|dict(pulse=pulse,pulse_domain=domain,
                                                        energy=None,tau_fwhm=None)))
        np.testing.assert_array_equal(pulse,before)
        assert relative(result.field,expected.field)<1e-13
    rich=prop_capillary(125e-6,.02,'Ar',2.,**(BASE|dict(pulses=[
        GaussPulse(lambda0=800e-9,tau_fwhm=20e-15,energy=10e-6)])))
    assert relative(rich.field,expected.field)<1e-13
    path=tmp_path/'carrier.npz';actual.save_npz(path)
    with np.load(path,allow_pickle=False) as saved:
        np.testing.assert_array_equal(saved['Eomega'],actual.field)
        assert json.loads(str(saved['parameters']))['envelope'] is False
        assert len(saved['omega'])==len(saved['t'])//2+1


def test_real_capillary_thg_selection():
    expected=prop_capillary(125e-6,.02,'Ar',2.,**BASE,backend='python',thg=False)
    automatic=prop_capillary(125e-6,.02,'Ar',2.,**BASE,thg=False)
    assert relative(automatic.field,expected.field)<1e-13
    check_scalar_backend(automatic, 'python', requested='auto')
    assert 'thg=False' in automatic.metadata['backend_reason']
    with pytest.raises(NotImplementedError,match='thg=False'):
        prop_capillary(125e-6,.02,'Ar',2.,**BASE,thg=False,backend='native')
    plain=prop_capillary(125e-6,.02,'Ar',2.,**BASE,thg=False,kerr=False,backend='native')
    check_scalar_backend(plain, 'native')
    linear = prop_capillary(125e-6, .02, 'Ar', 2., **BASE, thg=False, kerr=False, backend='python')
    assert relative(plain.field, linear.field) < 1e-13
    assert relative(plain.field, expected.field) > 1e-5
