import json
import numpy as np
import pytest
from _capillary import check_case, inputs
from _checks import check_scalar_backend, complex_field, oracle_root, relative
from amalthea_native import prop_capillary, IonRateADK, IonRatePPTAccel, IonRatePPT
from amalthea_native.capillary import _Capillary
from amalthea_native.plasma import _PlasmaResponse, _cumtrapz
from amalthea_native.ionisation import ELECTRON,M_E

BASE=dict(lambda0=800e-9,lambda_lims=(200e-9,1700e-9),trange=300e-15,
          tau_fwhm=20e-15,energy=500e-6,raman=False,saveN=7)
STEP=1e-5

@pytest.fixture
def oracle():
    return oracle_root("PLASMA")

@pytest.mark.parametrize('name,backend',[(name,backend) for name in
    ['adk','ppt','no-plasma','no-kerr','no-thg','preion','fine','fourth']
    for backend in (['python'] if name=='no-thg' else ['python','native'])])
def test_independent_plasma_capillary(oracle,name,backend,ppt_cache):
    plasma = {'no-plasma': False, 'ppt': 'PPT'}.get(name, 'ADK')
    check_case(oracle / name, backend, step=STEP, envelope=False,
               entrypoint=name in ('adk', 'ppt'), plasma=plasma, ppt_cache=ppt_cache)


@pytest.mark.parametrize('name', ['adk', 'ppt', 'preion', 'fine'])
def test_plasma_components_against_julia(oracle, name, ppt_cache):
    root = oracle / name
    args, kw = inputs(root, ppt_cache)
    model = _Capillary(*args, **kw)
    errors = {}
    components=np.loadtxt(root/'plasma.txt')
    parts=model.plasma.components(components[:,0])
    assert components.shape == (model.no, 5)
    assert np.all(np.any(components != 0, axis=0))
    if name == 'adk':
        # These controls change propagation but keep the isolated plasma drive.
        for variant in ('no-kerr', 'no-thg', 'fourth'):
            control_args, control_kw = inputs(oracle / variant, ppt_cache)
            control = _Capillary(*control_args, **control_kw)
            np.testing.assert_array_equal(np.loadtxt(oracle / variant / 'plasma.txt'), components)
            control_parts = control.plasma.components(components[:, 0])
            np.testing.assert_array_equal(control_parts, parts)
    for key,actual,expected in zip(('rate','fraction','current'),parts[:3],components[:,1:4].T):
        errors[key]=relative(actual,expected)
    dt=model.plasma.dt
    isolated=_cumtrapz(components[:,3],dt)
    errors['same-current polarization']=relative(isolated,components[:,4])
    current=_cumtrapz(components[:,2]*(ELECTRON**2/M_E)*components[:,0],dt)
    selected=components[:,0]!=0
    current[selected]+=model.plasma.ionpot*components[selected,1]*(1-components[selected,2])/components[selected,0]
    errors['same-fraction current']=relative(current,components[:,3])
    discrepancy=relative(parts[3],components[:,4])
    eps=np.finfo(float).eps;n=len(current);gamma=4*n*eps/(1-4*n*eps)
    bound=_cumtrapz(abs(parts[2]-components[:,3]),dt)+gamma*_cumtrapz(abs(parts[2])+abs(components[:,3]),dt)
    relative_bound=np.linalg.norm(bound)/np.linalg.norm(components[:,4])
    print(name,'conditioned polarization',discrepancy,'bound',relative_bound)
    assert discrepancy<=relative_bound<1e-6
    if name=='adk':
        from decimal import Decimal,localcontext
        with localcontext() as ctx:
            ctx.prec=100;step=Decimal(float(dt));values=[Decimal(float(x)) for x in components[:,3]]
            total=Decimal(0);refined=[0.]
            for left,right in zip(values[:-1],values[1:]):
                total+=(left+right)*step/2;refined.append(float(total))
        error=relative(isolated,np.array(refined));print('Decimal polarization',error)
        assert error<1e-13
    print(name, 'plasma components', errors)
    assert all(error < 1e-13 for error in errors.values())


def test_plasma_oracle_effects(oracle):
    adk=complex_field(oracle/'adk/adaptive.txt');ppt=complex_field(oracle/'ppt/adaptive.txt')
    for name,reference in [('no-plasma',adk),('no-kerr',adk),('no-thg',adk),('preion',adk),('no-plasma',ppt)]:
        effect=relative(complex_field(oracle/name/'adaptive.txt'),reference)
        print('plasma effect',name,effect);assert effect>1e-5
    difference=relative(adk,ppt);print('ADK/PPT difference',difference);assert difference>1e-5


def test_plasma_selection_models_and_output(tmp_path):
    options={'cachedir':tmp_path}
    expected=prop_capillary(125e-6,.0002,'Ar',2.,**BASE,plasma='PPT',PPT_options=options)
    check_scalar_backend(expected, 'native', requested='auto')
    expected.save_npz(tmp_path/'ppt.npz')
    with np.load(tmp_path / 'ppt.npz', allow_pickle=False) as saved:
        np.testing.assert_array_equal(saved['Eomega'], expected.field)
        assert json.loads(str(saved['parameters']))['plasma'] == 'PPT'
    default = prop_capillary(125e-6, .0002, 'Ar', 2., **BASE, PPT_options=options)
    check_scalar_backend(default, 'native', requested='auto')
    assert relative(default.field, expected.field) < 1e-13
    for selection in (None,True,IonRatePPTAccel('Ar',800e-9,**options)):
        kw={} if callable(selection) else dict(ppt_options=options)
        result=prop_capillary(125e-6,.0002,'Ar',2.,**BASE,plasma=selection,**kw)
        assert relative(result.field,expected.field)<1e-13
    adk=prop_capillary(125e-6,.0002,'Ar',2.,**BASE,plasma='ADK')
    constructed=prop_capillary(125e-6,.0002,'Ar',2.,**BASE,plasma=IonRateADK('Ar'))
    assert relative(adk.field,constructed.field)<1e-13
    assert relative(adk.field, expected.field) > 1e-5
    constructed.save_npz(tmp_path/'plasma.npz')
    with np.load(tmp_path/'plasma.npz',allow_pickle=False) as out:
        assert json.loads(str(out['parameters']))['plasma']['callable']=='IonRateADK'
        np.testing.assert_array_equal(out['Eomega'],constructed.field)
    for gas in ('H2','D2','N2O','CH4','SF6'):
        model=_Capillary(125e-6,.0002,gas,2.,**BASE)
        assert isinstance(model.plasma.ratefunc,IonRateADK)
    custom=IonRatePPT('Ar',800e-9,sum_integral=True)
    model=_Capillary(125e-6,.0002,'Ar',2.,**BASE,plasma=custom)
    assert model.plasma.ratefunc is custom
    table=IonRatePPTAccel.from_samples([1,2,3,4],[1,2,3,4])
    assert _Capillary(125e-6,.0002,'Ar',2.,**BASE,plasma=table).plasma.ionpot==IonRateADK('Ar').ionpot


@pytest.mark.parametrize('change,exception',[
    ({'plasma':'bad'},ValueError),({'plasma':1},TypeError),
    ({'plasma':'PPT','envelope':True},NotImplementedError),
    ({'PPT_options':[]},TypeError),({'plasma':'ADK','PPT_options':{'N':8}},ValueError),
    ({'preionfrac':-.1},ValueError),({'preionfrac':1.1},ValueError),({'preionfrac':float('nan')},ValueError),
    ({'PPT_options':{},'ppt_options':{}},TypeError)])
def test_invalid_plasma_configuration(change,exception):
    with pytest.raises(exception):_Capillary(125e-6,.0002,'Ar',2.,**BASE,**change)


def test_plasma_components_callbacks_and_ownership():
    field=np.array([0.,2e10,-3e10,0.,1e10]);before=field.copy();rate=np.ones(5)*1e13
    calls=[]
    def response(values):
        calls.append(values.copy());values[:]=0;return rate
    plasma=_PlasmaResponse(1e-15,response,2e-18,.01)
    parts=plasma.components(field)
    np.testing.assert_array_equal(field,before);np.testing.assert_array_equal(calls[0],field)
    assert len(calls) == 1 and len(parts) == 4
    assert all(x.flags.owndata and x.shape == field.shape for x in parts)
    expected = .01 - np.expm1(-1e13 * 1e-15 * np.arange(field.size))
    np.testing.assert_allclose(parts[1], expected, rtol=1e-13, atol=0)
    assert np.all(np.isfinite(parts[2])) and parts[2][0] == parts[3][0] == 0
    rate[:] = 0
    np.testing.assert_array_equal(parts[0], np.full(field.size, 1e13))
    for bad in (np.ones(4),np.ones((5,1)),np.ones(5)*np.nan,np.ones(5)*-1,np.ones(5)*1j):
        with pytest.raises(ValueError):_PlasmaResponse(1e-15,lambda x:bad,2e-18)(field)
    exception=RuntimeError('rate callback failed')
    def fail(x):raise exception
    with pytest.raises(RuntimeError) as caught:_PlasmaResponse(1e-15,fail,2e-18)(field)
    assert caught.value is exception
    for bad in ([1,np.nan],[1j,0],[[1,2]],[1]):
        with pytest.raises(ValueError):plasma(bad)
    # Exact zero contributes no division term, while a zero rate retains preionisation.
    zero=_PlasmaResponse(1e-15,lambda x:np.zeros(x.shape),2e-18,1.)
    parts=zero.components(field);np.testing.assert_array_equal(parts[1],np.ones(5))
    acceleration = (ELECTRON ** 2 / M_E) * field
    current = np.array([np.trapezoid(acceleration[:i+1], dx=1e-15) for i in range(field.size)])
    expected = np.array([np.trapezoid(current[:i+1], dx=1e-15) for i in range(field.size)])
    assert np.any(expected) and relative(parts[-1], expected) < 1e-13


@pytest.mark.parametrize('backend',['native','python'])
def test_plasma_rejected_trials(oracle,backend,ppt_cache):
    root = oracle / 'ppt'
    args, kw = inputs(root, ppt_cache)
    result=prop_capillary(*args,**kw,init_dz=args[1],max_dz=args[1],rtol=1e-12,atol=1e-14,backend=backend)
    np.testing.assert_array_equal(result.z,np.loadtxt(root/'rejections-z.txt'))
    error=relative(result.field,complex_field(root/'rejections.txt'))
    print(backend,'plasma rejected trials',result.metadata['rejected_steps'],'accepted',result.metadata['accepted_steps'],'matched trajectory',error)
    counts=np.loadtxt(root/'rejections-counts.txt')
    print('Julia accepted/rejected',counts)
    check_scalar_backend(result, backend)
    assert counts.shape == (2,) and np.all(counts > 0) and np.all(counts == np.floor(counts))
    assert result.metadata['accepted_steps'] > 2 and result.metadata['rejected_steps'] > 0
    assert error < 1e-6
