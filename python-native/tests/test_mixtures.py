import gc
import json
import math
import threading
import tomllib
import weakref

import numpy as np
import pytest

from _checks import check_scalar_backend, complex_field, oracle_root, relative
from _profiles import check_interval, check_setup
from amalthea_native import prop_capillary, IonRateADK, IonRatePPTAccel
from amalthea_native.capillary import _Capillary
from amalthea_native import materials

LENGTH=.0002
STEP=.00001
BASE=dict(lambda0=800e-9,lambda_lims=(200e-9,1700e-9),trange=300e-15,
          tau_fwhm=20e-15,energy=500e-6,plasma=False,saveN=7)
KINDS=['ArNe','ArNe-no-Ne','ArNe-no-kerr','Ar-single','Ar-split','ArNe-fourth',
       'ArNe-reduced','ArNe-thg','ArNe-gradient','ArNe-callable','N2H2','N2H2-no-raman',
       'N2H2-no-kerr','N2H2-components','N2H2-hot','N2H2-gradient','molecular-three']
NAMES=[f'{kind}-{grid}' for grid in ('env','real') for kind in KINDS]
NAMES += [f'N2H2-{kind}-real' for kind in ('plasma','plasma-preion','plasma-N2','plasma-H2',
                                         'plasma-gradient','plasma-nothg','fine')]
NATIVE={'ArNe','ArNe-no-Ne','ArNe-no-kerr','Ar-single','Ar-split','ArNe-fourth','ArNe-reduced','N2H2-no-raman'}


def pressure(name):
    if name == 'half-Ar':
        return materials.pressure('Ar', materials.density('Ar', 2.) / 2)
    return dict(zero=0.,one=1.,two=2.,
                rise=(2.,4.),multi=([0.,.00007,LENGTH],[1.,2.,1.5]),
                callable=lambda z:1.+.3*math.sin(math.pi*z/LENGTH)+.1*(z/LENGTH)**2)[name]


def setup(root):
    kw=tomllib.loads((root/'parameters.toml').read_text())
    rname=kw.pop('radius_profile');ps=tuple(pressure(p) for p in kw.pop('pressure_profiles'))
    assert rname in ('constant', 'curved')
    radius=125e-6 if rname=='constant' else lambda z:125e-6*(1+.1*math.sin(math.pi*z/LENGTH)+.05*(z/LENGTH)**2)
    return (radius,LENGTH,kw.pop('gases'),ps),kw


@pytest.fixture
def oracle():
    return oracle_root("MIXTURE_CAPILLARY")


def check_trajectory(root, result, suffix, backend, step):
    controls = tomllib.loads((root / f'{suffix}-controls.toml').read_text())
    endpoints = np.loadtxt(root / f'{suffix}-accepted.txt')
    assert controls['dt'] == step and controls.get('max_dt', step) == step
    assert controls['rtol'] == (1e-6 if suffix == 'default' else 1e-9)
    assert controls.get('atol', 1e-12) == (1e-10 if suffix == 'default' else 1e-12)
    assert endpoints.shape == (controls['accepted'],) and controls['rejected'] >= 0
    assert np.isfinite(endpoints).all() and 0 < endpoints[0] <= step
    assert endpoints[-2] <= LENGTH < endpoints[-1]
    assert np.all(np.diff(endpoints) > 0)
    check_scalar_backend(result, backend, requested='auto' if suffix == 'default' else backend)
    assert result.metadata['locextrap'] == ('fourth' not in root.name)
    np.testing.assert_array_equal(result.z, np.loadtxt(root / f'{suffix}-z.txt'))
    if suffix == 'fixed':
        assert result.metadata['rejected_steps'] == controls['rejected'] == 0
        np.testing.assert_array_equal(result.metadata['accepted_positions'], endpoints)
    error = relative(result.field, complex_field(root / f'{suffix}.txt'))
    print(root.name, backend, suffix, 'error', error, 'Python steps',
          result.metadata['accepted_steps'], result.metadata['rejected_steps'],
          'Julia steps', controls['accepted'], controls['rejected'])
    return error


@pytest.mark.parametrize('name,backend',[(name,backend) for name in NAMES
    for backend in (('python','native') if name.rsplit('-',1)[0] in NATIVE else ('python',))])
def test_independent_mixture(oracle, name, backend, monkeypatch, ppt_cache):
    monkeypatch.setenv('XDG_CACHE_HOME', ppt_cache)
    root = oracle / name
    args, kw = setup(root)
    model = _Capillary(*args, **kw, backend=backend)
    assert model.is_mixture
    assert model.grid.is_real == name.endswith('-real')
    assert kw['locextrap'] == ('fourth' not in name)
    assert model.variable == ('gradient' in name or 'callable' in name)
    assert model.native_eligible == (name.rsplit('-', 1)[0] in NATIVE)
    active = name.startswith(('N2H2', 'molecular-three')) and 'no-raman' not in name
    raman = [active] * len(args[2])
    if 'plasma' in name:
        nitrogen, hydrogen = model.responses
        assert (nitrogen.plasma is not None) == ('plasma-H2' not in name)
        assert (hydrogen.plasma is not None) == ('plasma-N2' not in name)
    initial = check_setup(root, model, monkeypatch, backend, raman=raman)
    short = None
    if backend == 'native':
        short = _Capillary(args[0], STEP, *args[2:], **kw, backend=backend, init_dz=STEP,
                           min_dz=STEP, max_dz=STEP, rtol=1e-9, atol=1e-12)
    check_interval(root, model, initial, STEP, kw['locextrap'], native=short)
    # The mixed-plasma gradient has its own adaptive refinement gate below.
    paths = ['fixed'] if name == 'N2H2-plasma-gradient-real' else ['fixed', 'adaptive']
    for suffix in paths:
        result = prop_capillary(*args, **kw, backend=backend, init_dz=STEP, max_dz=STEP,
                                min_dz=STEP if suffix == 'fixed' else 1e-15, rtol=1e-9, atol=1e-12)
        assert check_trajectory(root, result, suffix, backend, STEP) < 1e-6


def test_mixture_oracle_effects_and_split_equivalence(oracle):
    for grid in ('env','real'):
        for baseline,controls in [('ArNe',['ArNe-no-Ne','ArNe-no-kerr','ArNe-gradient','ArNe-callable','ArNe-thg']),
                                 ('N2H2',['N2H2-no-raman','N2H2-no-kerr','N2H2-components','N2H2-hot','N2H2-gradient'])]:
            base=complex_field(oracle/f'{baseline}-{grid}'/'adaptive.txt')
            for control in controls:
                effect=relative(complex_field(oracle/f'{control}-{grid}'/'adaptive.txt'),base)
                print(grid,baseline,control,'effect',effect);assert effect>1e-5
        error=relative(complex_field(oracle/f'Ar-split-{grid}'/'adaptive.txt'),complex_field(oracle/f'Ar-single-{grid}'/'adaptive.txt'))
        print(grid,'split-gas equivalence',error);assert error<1e-6
    for baseline,control in [('N2H2','N2H2-plasma'),('N2H2','N2H2-plasma-N2'),('N2H2','N2H2-plasma-H2'),
                             ('N2H2-plasma','N2H2-plasma-preion'),('N2H2-plasma','N2H2-plasma-gradient'),
                             ('N2H2-plasma','N2H2-plasma-nothg')]:
        effect=relative(complex_field(oracle/f'{control}-real'/'adaptive.txt'),complex_field(oracle/f'{baseline}-real'/'adaptive.txt'))
        print(baseline,control,'effect',effect);assert effect>1e-5


@pytest.mark.parametrize('envelope',[False,True])
def test_mixture_native_callbacks_and_single_species(envelope,monkeypatch):
    options=BASE|dict(envelope=envelope,raman=False,init_dz=STEP,min_dz=STEP,max_dz=STEP)
    reference=prop_capillary(125e-6,LENGTH,('Ar','Ne'),(2.,1.),**options,backend='python')
    single=prop_capillary(125e-6,LENGTH,'Ar',2.,**options,backend='python')
    def fail(*args,**kwargs):raise AssertionError('Python stage called on native path')
    for name in ('rhs','polarization','window'):monkeypatch.setattr(_Capillary,name,fail)
    for backend in ('auto','native'):
        actual=prop_capillary(125e-6,LENGTH,('Ar','Ne'),(2.,1.),**options,backend=backend)
        assert relative(actual.field,reference.field)<1e-13
        check_scalar_backend(actual, 'native', requested=backend)
        one=prop_capillary(125e-6,LENGTH,('Ar',),(2.,),**options,backend=backend)
        check_scalar_backend(one, 'native', requested=backend)
        assert relative(one.field,single.field)<1e-6
        assert relative(actual.field, one.field) > 1e-5


@pytest.mark.parametrize('envelope',[False,True])
def test_species_profiles_and_response_refresh(envelope,tmp_path):
    seen=[]
    def changing(z):
        seen.append((z,threading.get_ident()))
        return 1.+.2*math.sin(math.pi*z/LENGTH)
    ps=[(2.,4.),changing]
    opts=BASE|dict(envelope=envelope,init_dz=STEP,min_dz=STEP,max_dz=STEP)
    model=_Capillary(125e-6,LENGTH,('N2','H2'),ps,**opts)
    h0=model.responses[1].h.copy()
    for z in (.000037,.000137,.00024):
        model.rhs(z,model.initial)
        assert model.density[1]==materials.density('H2',changing(z))
        assert relative(model.responses[1].h,model.density[1]*model.responses[1].raman_response(model.density[1]))<1e-13
    assert relative(model.responses[1].h,h0)>1e-5
    seen.clear()
    result=prop_capillary(125e-6,LENGTH,('N2','H2'),ps,**opts)
    check_scalar_backend(result, 'python', requested='auto')
    assert 'profiles' in result.metadata['backend_reason']
    assert any(0<z<STEP for z,_ in seen) and any(z>LENGTH for z,_ in seen)
    assert all(thread==threading.get_ident() for _,thread in seen)
    count=len(seen)
    with pytest.raises(NotImplementedError, match='mixtures'):
        prop_capillary(125e-6,LENGTH,('N2','H2'),ps,**opts,backend='native')
    assert len(seen)==count
    ps[0]=(50.,60.)
    result.save_npz(tmp_path/'mixture.npz')
    with np.load(tmp_path/'mixture.npz',allow_pickle=False) as archive:
        parameters=json.loads(str(archive['parameters']))
        assert parameters['gas']==['N2','H2'] and parameters['pressure'][0]==[2.,4.]
        assert 'callable' in parameters['pressure'][1]
        np.testing.assert_array_equal(archive['Eomega'],result.field)


def test_species_default_models_and_override_ownership(tmp_path):
    overrides=[{'PPT_options':{'cachedir':tmp_path}},{}]
    model=_Capillary(125e-6,LENGTH,('N2','H2'),(2.,1.),**(BASE|dict(plasma=True,species_options=overrides)))
    assert isinstance(model.responses[0].plasma.ratefunc,IonRatePPTAccel)
    assert isinstance(model.responses[1].plasma.ratefunc,IonRateADK)
    assert not model.native_eligible
    assert model.responses[0].plasma.ionpot!=model.responses[1].plasma.ionpot
    overrides[0]['PPT_options']['cachedir']='changed'
    assert model.parameters['species_options'][0]['PPT_options']['cachedir']==str(tmp_path)
    custom=IonRateADK('H2',threshold=False)
    model=_Capillary(125e-6,LENGTH,('N2','H2'),(2.,1.),**BASE,
                       species_options=[{},dict(plasma=custom,preionfrac=.003)])
    assert model.responses[0].plasma is None and model.responses[1].plasma.ratefunc is custom
    assert model.responses[1].plasma.preionfrac==.003


@pytest.mark.parametrize('bad',[(),('Ar','bad'),np.array('Ar'),3])
def test_invalid_gas_collection(bad):
    with pytest.raises(ValueError):prop_capillary(125e-6,LENGTH,bad,(2.,1.),**BASE)


@pytest.mark.parametrize('bad',[2.,(),(2.,),[2.,1.,3.],lambda z:[2.,1.],np.array(2.)])
def test_invalid_mixture_pressure_count(bad):
    with pytest.raises(ValueError, match='mixture'):
        prop_capillary(125e-6,LENGTH,('Ar','Ne'),bad,**BASE)


@pytest.mark.parametrize('bad,exception',[
    ([{}],ValueError),({},ValueError),([{},3],ValueError),([{},dict(unknown=1)],TypeError),
    ([{},dict(plasma='unknown')],ValueError),([{},dict(kerr='false')],TypeError),
    ([{},dict(raman='false')],TypeError),([{},dict(preionfrac=np.nan)],ValueError),
    ([{},dict(PPT_options={'cachedir':'unused'})],ValueError),
    ([{},dict(ppt_options={},PPT_options={})],TypeError)])
def test_invalid_species_options(bad,exception):
    with pytest.raises(exception):
        prop_capillary(125e-6,LENGTH,('Ar','Ne'),(2.,1.),**BASE,species_options=bad)


@pytest.mark.parametrize('bad',[[1.],complex(1),np.nan,np.inf,-1.])
def test_mixture_profile_invalid_result(bad):
    with pytest.raises(ValueError, match='pressure'):
        prop_capillary(125e-6,LENGTH,('Ar','Ne'),(2.,lambda z:bad),**BASE)


def test_mixture_exceptions_and_teardown():
    marker=LookupError('original species exception')
    class Pressure:
        def __call__(self,z):
            if z>0:raise marker
            return 1.
    for _ in range(4):
        callback=Pressure();reference=weakref.ref(callback)
        with pytest.raises(LookupError) as caught:
            prop_capillary(125e-6,LENGTH,('Ar','Ne'),(2.,callback),**BASE)
        assert caught.value is marker
        # Release traceback references as well as the original callback.
        marker.__traceback__=None
        del caught,callback
        gc.collect();assert reference() is None
    with pytest.raises(NotImplementedError,match='envelope plasma'):
        prop_capillary(125e-6,LENGTH,('Ar','H2'),(2.,1.),**BASE,envelope=True,
                       species_options=[{},dict(plasma=True)])
    with pytest.raises(NotImplementedError,match='lifetime'):
        prop_capillary(125e-6,LENGTH,('Ar','O2'),(2.,1.),**BASE,species_options=[{},dict(raman=True)])
    with pytest.raises(ValueError,match='zero-density'):
        prop_capillary(125e-6,LENGTH,('Ar','H2'),(2.,0.),**BASE)


def test_mixed_plasma_gradient_adaptive_refinement(oracle, monkeypatch, ppt_cache):
    monkeypatch.setenv('XDG_CACHE_HOME', ppt_cache)
    root = oracle / 'N2H2-plasma-gradient-real'
    args, kw = setup(root)
    errors = []
    for suffix, dz in [('adaptive', 1e-5), ('adaptive-refined', 2.5e-6), ('adaptive-fine', 1e-6)]:
        result = prop_capillary(*args, **kw, backend='python', init_dz=dz, max_dz=dz,
                                rtol=1e-9, atol=1e-12)
        errors.append(check_trajectory(root, result, suffix, 'python', dz))
        assert result.metadata['rejected_steps'] > 0
    # Adaptive step histories can differ. The fine run is the acceptance case.
    assert errors[-1] < 1e-6
    default = prop_capillary(*args, **kw)
    assert check_trajectory(root, default, 'default', 'python', 1e-4) < 1e-6
