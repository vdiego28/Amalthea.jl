import json

import numpy as np
import pytest

from _capillary import check_case
from _checks import check_scalar_backend, complex_field, oracle_root, relative
from amalthea_native import prop_capillary, GaussPulse
from amalthea_native.capillary import _Capillary

BASE=dict(lambda0=800e-9,lambda_lims=(400e-9,1700e-9),trange=300e-15,
          tau_fwhm=20e-15,energy=10e-6,envelope=True,saveN=7)


@pytest.fixture
def oracle():
    return oracle_root("CAPILLARY")


@pytest.mark.parametrize('name',['base','reduced','no-loss','no-kerr','he12','fine','molecular-kerr'])
@pytest.mark.parametrize('backend',['native','python'])
def test_independent_julia_capillary(oracle,name,backend):
    check_case(oracle / name, backend, step=.001, envelope=True, material=True,
               entrypoint=name == 'base')


def test_oracle_capillary_effects(oracle):
    base=complex_field(oracle/'base/adaptive.txt')
    for name in ('no-kerr','no-loss','he12','molecular-kerr'):
        effect=relative(complex_field(oracle/name/'adaptive.txt'),base)
        print('Julia capillary',name,'effect',effect)
        assert effect>1e-5  # At least ten times the complete-trajectory tolerance.


def test_capillary_native_path_aliases_pulses_and_output(monkeypatch,tmp_path):
    reference=prop_capillary(125e-6,.02,'Ar',2.,**BASE,backend='python')
    check_scalar_backend(reference, 'python')
    def fail(*args,**kwargs): raise AssertionError('Python stage called on native path')
    monkeypatch.setattr(_Capillary,'rhs',fail)
    monkeypatch.setattr(_Capillary,'window',fail)
    alias=BASE.copy()
    for ascii,unicode in [('lambda0','λ0'),('lambda_lims','λlims'),('tau_fwhm','τfwhm')]:
        alias[unicode]=alias.pop(ascii)
    for backend in ('auto','native'):
        result=prop_capillary(125e-6,.02,'Ar',2.,**alias,backend=backend)
        assert relative(result.field,reference.field)<1e-13
        check_scalar_backend(result, 'native', requested=backend)
        assert result.field.flags.owndata
    pulse=GaussPulse(lambda0=800e-9,tau_fwhm=20e-15,energy=10e-6)
    rich=prop_capillary(125e-6,.02,'Ar',2.,**(BASE|dict(pulses=[pulse])))
    check_scalar_backend(rich, 'native', requested='auto')
    assert relative(rich.field,reference.field)<1e-13
    supplied=reference.field[:,0].copy(); before=supplied.copy()
    result=prop_capillary(125e-6,.02,'Ar',2.,**(BASE|dict(pulse=supplied,pulse_domain='frequency',
                                                       energy=None,tau_fwhm=None)))
    np.testing.assert_array_equal(supplied,before)
    assert relative(result.field,reference.field)<1e-13
    out=tmp_path/'capillary.npz'; result.save_npz(out)
    with np.load(out,allow_pickle=False) as saved:
        np.testing.assert_array_equal(saved['Eomega'],result.field)
        assert json.loads(str(saved['parameters']))['gas']=='Ar'
    np.testing.assert_allclose(result.temporal_field(),np.fft.ifft(result.field,axis=0),rtol=1e-15)


@pytest.mark.parametrize('change,exception',[
    ({'backend':'bad'},ValueError),({'shotnoise':True},NotImplementedError),
    ({'plasma':True},NotImplementedError),
    ({'raman':True},ValueError),
    ({'modes':[]},ValueError),({'modes':'TE11'},ValueError),
    ({'polarisation':'unknown'},ValueError),({'loss':1},TypeError),
    ({'raman':'false'},TypeError),({'λ0':800e-9},TypeError),({'unknown':1},TypeError),
])
def test_capillary_explicit_rejections(change,exception):
    with pytest.raises(exception): prop_capillary(125e-6,.02,'Ar',2.,**(BASE|change))


def test_capillary_profile_errors_and_molecular_default():
    error = RuntimeError('profile failed')
    def fail(z):
        raise error
    for args in [(fail,.02,'Ar',2.),(125e-6,.02,'Ar',fail)]:
        with pytest.raises(RuntimeError) as caught:
            prop_capillary(*args,**BASE)
        assert caught.value is error
        with pytest.raises(NotImplementedError,match='profiles'):
            prop_capillary(*args,**BASE,backend='native')
    raman=prop_capillary(125e-6,.02,'N2',2.,**BASE)
    result=prop_capillary(125e-6,.02,'N2',2.,**BASE,raman=False)
    explicit = prop_capillary(125e-6, .02, 'N2', 2., **BASE, raman=True)
    assert relative(raman.field, explicit.field) < 1e-13
    assert relative(raman.field,result.field)>1e-5
