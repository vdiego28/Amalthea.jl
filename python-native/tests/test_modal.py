"""Independent modal setup, complete point arrays, dense intervals and solves."""
import gc
import json
import threading
import tomllib
import weakref

import numpy as np
import pytest

from _checks import check_scalar_backend, oracle_root, readfield, relative
from _modal import (BASE, LENGTH, STEP, NAMES, EquivalentMode, check_interval,
                    check_trajectory, read_shape, setup, solver_options)
from amalthea_native import (MarcatiliMode, GaussPulse, DataPulse,
                             PropagatedPulse, prop_capillary, _native)
from amalthea_native.capillary import _Capillary
from amalthea_native.modal import _ModalCapillary
from amalthea_native.plasma import _PlasmaResponse, _cumtrapz
from amalthea_native.ionisation import ELECTRON, M_E
from amalthea_native.pulses import energy_t

@pytest.fixture
def oracle():
    return oracle_root("MODAL_CAPILLARY")


def spectrum_from_polarization(model,polarization):
    scale=len(model.grid.t)/model.no
    if model.grid.is_real:transformed=np.fft.rfft(polarization.real,axis=0)[:model.n]
    else:
        transformed=np.fft.fft(polarization,axis=0);half=model.n//2
        transformed=np.concatenate((transformed[:half],transformed[-half:]),axis=0)
    return transformed*scale*model.pre[:,None]


def check_plasma_point(model,root,zi,pi,time,expected_time,expected_p):
    """Isolate the cancellation-prone integration, with a forward-error bound."""
    bound=np.zeros_like(time);isolated=np.zeros_like(time);nonplasma=np.zeros_like(time)
    errors=[]
    for si,response in enumerate(model.responses,1):
        plasma=response.plasma
        try:
            response.plasma=None
            if model.npol==1:
                response.accumulate(isolated[:,0],expected_time[:,0])
                response.accumulate(nonplasma[:,0],time[:,0])
            else:
                response.accumulate(isolated,expected_time)
                response.accumulate(nonplasma,time)
        finally:response.plasma=plasma
        if plasma is None:continue
        rate,fraction=np.loadtxt(root/f'plasma-rate-{zi}-{pi}-{si}.txt').T
        current=np.loadtxt(root/f'plasma-current-{zi}-{pi}-{si}.txt',ndmin=2)
        polarization=np.loadtxt(root/f'plasma-polarization-{zi}-{pi}-{si}.txt',ndmin=2)
        assert rate.shape == fraction.shape == (model.no,)
        assert np.all(rate >= 0) and np.all(np.diff(fraction) >= 0)
        assert abs(fraction[0] - plasma.preionfrac) < 5e-16
        assert current.shape == polarization.shape == (model.no, model.npol)
        assert not np.any(polarization[0])
        field=time[:,0] if model.npol==1 else time
        parts=plasma.components(field) if model.npol==1 else plasma.vector_components(field)
        reference_field=expected_time[:,0] if model.npol==1 else expected_time
        same_input=plasma.components(reference_field) if model.npol==1 else plasma.vector_components(reference_field)
        actual_current=parts[2].reshape(current.shape)
        errors.append(relative(same_input[0],rate))
        same_current=_cumtrapz(current,plasma.dt)
        errors.append(relative(same_current,polarization))
        if root.name=='vector-ADK-real' and zi==1 and pi==1:
            from decimal import Decimal,localcontext
            with localcontext() as context:
                context.prec=100;step=Decimal(float(plasma.dt));refined=np.zeros_like(current)
                for column in range(model.npol):
                    total=Decimal(0)
                    for row in range(1,model.no):
                        total+=(Decimal(float(current[row-1,column]))+Decimal(float(current[row,column])))*step/2
                        refined[row,column]=float(total)
            errors.append(relative(same_current,refined))
            print('vector plasma Decimal refinement',errors[-1],flush=True)
        same_fraction=_cumtrapz(fraction[:,None]*(ELECTRON**2/M_E)*expected_time,plasma.dt)
        magnitude=np.abs(expected_time[:,0]) if model.npol==1 else np.hypot(*expected_time.T)
        selected=magnitude!=0
        prefactor=plasma.ionpot*rate[selected]*(1-fraction[selected])/magnitude[selected]**2
        same_fraction[selected]+=prefactor[:,None]*expected_time[selected]
        errors.append(relative(same_fraction,current))
        eps=np.finfo(float).eps;gamma=4*model.no*eps/(1-4*model.no*eps)
        integrated=_cumtrapz(parts[0],plasma.dt);reference_integral=_cumtrapz(rate,plasma.dt)
        fraction_bound=np.abs(integrated-reference_integral)+gamma*(integrated+reference_integral)+4*eps
        assert np.all(np.abs(parts[1]-fraction)<=fraction_bound)
        phase=parts[1][:,None]*(ELECTRON**2/M_E)*time
        reference_phase=fraction[:,None]*(ELECTRON**2/M_E)*expected_time
        def loss(values,rates,fractions):
            magnitude=np.abs(values[:,0]) if model.npol==1 else np.hypot(*values.T)
            selected=magnitude!=0;out=np.zeros_like(values)
            out[selected]=(plasma.ionpot*rates[selected]*(1-fractions[selected])/magnitude[selected]**2)[:,None]*values[selected]
            return out
        losses=loss(time,parts[0],parts[1]);reference_losses=loss(expected_time,rate,fraction)
        current_bound=_cumtrapz(np.abs(phase-reference_phase),plasma.dt)+np.abs(losses-reference_losses)
        current_bound+=gamma*(_cumtrapz(np.abs(phase)+np.abs(reference_phase),plasma.dt)+np.abs(losses)+np.abs(reference_losses))
        assert np.all(np.abs(actual_current-current)<=current_bound+np.finfo(float).tiny)
        forward=_cumtrapz(np.abs(actual_current-current),plasma.dt)
        forward+=gamma*_cumtrapz(np.abs(actual_current)+np.abs(current),plasma.dt)
        assert np.all(np.abs(parts[3].reshape(current.shape)-polarization)<=forward+np.finfo(float).tiny)
        bound+=response.density*forward
        isolated+=response.density*polarization
    isolated*=model.grid.towin[:,None]
    errors.append(relative(isolated,expected_p))
    assert max(errors)<1e-13
    # Bound differences in the ordinary response from the two FFT-prepared inputs.
    for response in model.responses:
        plasma=response.plasma
        try:
            response.plasma=None
            if model.npol==1:response.accumulate(nonplasma[:,0],-expected_time[:,0])
            else:response.accumulate(nonplasma,-expected_time)
        finally:response.plasma=plasma
    bound=(bound+np.abs(nonplasma))*model.grid.towin[:,None]
    bound_norm=np.linalg.norm(bound)+1e-13*np.linalg.norm(expected_p)
    assert bound_norm/max(np.linalg.norm(expected_p),1e-300)<1e-6
    return max(errors),bound_norm


@pytest.mark.parametrize('name,backend',[(name,backend) for name in NAMES
    for backend in (('python','native') if name.startswith('average-') else ('python',))])
def test_independent_modal(oracle,name,backend,tmp_path,monkeypatch):
    monkeypatch.setenv('XDG_CACHE_HOME',str(tmp_path))
    root=oracle/name;args,kw,cfg=setup(root)
    shape=tuple(cfg['field_shape'])
    constructor=_Capillary if cfg['average'] else _ModalCapillary
    model = constructor(*args, **kw, backend=backend)
    initial = readfield(root/'initial.txt', shape)
    assert np.any(initial) and model.grid.is_real == name.endswith('-real')
    if not cfg['average']:
        assert model.native_points is None and model.space.full is cfg['full']
        assert model.parameters['modal_components'] == cfg['components']
        assert model.variable == (cfg['custom'] or cfg['gradient'])
    for response in model.responses:
        assert (response.plasma is not None) == bool(cfg['plasma'])
        assert (response.h is not None) == cfg['raman']
        assert (response.kerr != 0) == cfg['kerr']
    metrics = dict(initial=relative(model.initial, initial), linear=[], rhs=[], points=[])
    assert metrics['initial'] < 1e-13
    if cfg['default_controls']:
        # Only adaptive controls change. Verify that the radial case really
        # covers the other references before omitting duplicate solves.
        radial = root.with_name(name.replace('default-', 'radial-'))
        copy = tomllib.loads((radial/'parameters.toml').read_text())
        assert cfg == copy | {'default_controls': True}
        for file in radial.glob('*.txt'):
            if not file.name.startswith('adaptive'):
                assert relative(np.loadtxt(root/file.name), np.loadtxt(file)) < 1e-13, file.name
        default_options = kw.copy()
        del default_options['radial_integral_rtol']
        result = prop_capillary(*args, **default_options, backend=backend,
                                **solver_options(root, 'adaptive'))
        assert result.parameters['radial_integral_rtol'] == 1e-3
        assert result.metadata['requested_backend'] == backend
        error = check_trajectory(root, result, 'adaptive')
        print('modal', name, backend, json.dumps(dict(initial=metrics['initial'], adaptive=error)), flush=True)
        return
    for zi, position in enumerate((0., .37*LENGTH, 1.2*LENGTH), 1):
        z, *densities = np.loadtxt(root/f'density-{zi}.txt')
        assert z == position
        expected_linear=readfield(root/f'linear-{zi}.txt',shape)
        actual_linear=model.linop(z) if callable(model.linop) else model.linop
        linear_error=relative(actual_linear,expected_linear);metrics['linear'].append(linear_error)
        assert linear_error<1e-9  # independent finite-difference frame cancellation; exact L below
        if backend == 'native':
            assert cfg['average'] and model.native_eligible
            kernel = _native.real_rhs if model.grid.is_real else _native.envelope_rhs
            actual = kernel(expected_linear.tolist(), initial.tolist(), model.native_config())
        else:
            actual = model.rhs(z, initial.copy())
        wanted = readfield(root/f'rhs-{zi}.txt', shape)
        linear = name.startswith(('radial-linear-', 'full-linear-'))
        assert bool(np.any(wanted)) != linear
        error = relative(actual, wanted)
        metrics['rhs'].append(error)
        assert error < (1e-13 if cfg['average'] else 3e-7)
        actual_densities=[r.density for r in model.responses]
        assert relative(actual_densities,densities)<1e-13
        if cfg['average']:continue
        estimate, budget, calls = np.loadtxt(root/f'quadrature-{zi}.txt')
        assert 0 <= estimate <= budget and 0 < calls <= kw['modal_maxevals']
        assert relative(budget, cfg['radial_integral_rtol']*np.linalg.norm(wanted)) < 1e-13
        integral = model.last_integral
        assert 0 < integral.evaluations <= kw['modal_maxevals']
        assert 0 <= integral.error_norm <= integral.tolerance
        geometry=model.space.at(z);radius=geometry.upper[0]
        points=np.array([[.13*radius,.2],[.51*radius,.73],[.87*radius,2.1]])
        spectrum=geometry.synthesize(initial,points)
        time=model.to_time(spectrum)
        polarization=model.polarization(time)*model.grid.towin[None,:,None]
        response = model.point_response(spectrum, points, z=z, coordinate_system=geometry.kind)
        projected=response@geometry.matrix(points).transpose(0,2,1)
        errors=[];conditioned=[]
        for pi in range(1,4):
            expected_time=readfield(root/f'point-time-{zi}-{pi}.txt',(model.no,model.npol))
            expected_p=readfield(root/f'point-polarization-{zi}-{pi}.txt',(model.no,model.npol))
            expected_s=readfield(root/f'point-spectrum-{zi}-{pi}.txt',(model.n,model.npol))
            expected_projection=readfield(root/f'point-projection-{zi}-{pi}.txt',shape)
            errors.append(relative(time[pi-1],expected_time))
            if any(item.plasma is not None for item in model.responses):
                assert not np.any(expected_time.imag) and not np.any(expected_p.imag)
                kernel,bound=check_plasma_point(model,root,zi,pi,time[pi-1],expected_time.real,expected_p.real)
                difference=np.linalg.norm(polarization[pi-1]-expected_p)
                assert difference<=bound
                spectral_bound=bound*np.sqrt(model.no)*(len(model.grid.t)/model.no)*max(abs(model.pre))
                assert np.linalg.norm(response[pi-1]-expected_s)<=spectral_bound+1e-13*np.linalg.norm(expected_s)
                isolated_s=spectrum_from_polarization(model,expected_p)
                isolated_projection=expected_s@geometry.matrix(points)[pi-1].T
                errors.extend([kernel,relative(isolated_s,expected_s),relative(isolated_projection,expected_projection)])
                conditioned.append(dict(error=difference/max(np.linalg.norm(expected_p),1e-300),
                                         bound=bound/max(np.linalg.norm(expected_p),1e-300)))
            else:
                errors.extend([relative(polarization[pi-1],expected_p),relative(response[pi-1],expected_s),
                               relative(projected[pi-1],expected_projection)])
        metrics['points'].append(max(errors));assert max(errors)<1e-13
        if conditioned:print('conditioned modal point',name,zi,json.dumps(conditioned),flush=True)
    short = None
    if backend == 'native':
        short = _Capillary(args[0], STEP, *args[2:], **kw, backend='native', **solver_options(root, 'fixed'))
    metrics['interval'] = check_interval(root, model, initial, fifth=kw['locextrap'], native=short)
    for suffix in ('fixed', 'adaptive'):
        # The public spatial default must agree with Julia's refined reference.
        run_options = kw.copy()
        if not cfg['average']:
            del run_options['radial_integral_rtol']
        actual = prop_capillary(*args, **run_options, backend=backend, **solver_options(root, suffix))
        assert actual.metadata['requested_backend'] == backend
        if cfg['average']:
            check_scalar_backend(actual, backend)
        else:
            assert actual.parameters['radial_integral_rtol'] == 1e-3
            assert actual.metadata['linear_operator'] == ('python' if model.variable else 'constant')
        metrics[suffix] = check_trajectory(root, actual, suffix, average=cfg['average'])
        if name == 'full-plasma-real' and suffix == 'fixed':
            # Plasma disables Rust point evaluation. Reuse this Python solve
            # as the default-tolerance control for the automatic refinement.
            _compare_refinement(root, args, kw, initial, default_run=actual)
    print('modal',name,backend,json.dumps(metrics),flush=True)


def test_oracle_physics_effects(oracle):
    def field(name):
        root = oracle/name
        return readfield(root/'adaptive.txt', (*read_shape(root), 7))
    for grid in ('env','real'):
        for base,control in [('radial','radial-linear'),('radial','radial-thg'),('full','full-linear'),
                             ('raman','raman-off'),('raman','gradient'),('circular','elliptic')]:
            if grid=='env' and control=='radial-thg':
                reference=field('radial-thg-env')
                effect=relative(readfield(oracle/'radial-thg-env/thg-control.txt',reference.shape),reference)
            else:effect=relative(field(f'{control}-{grid}'),field(f'{base}-{grid}'))
            print('modal effect',grid,base,control,effect);assert effect>1e-5
    for base,control in [('circular','vector-ADK'),('circular','vector-PPT'),('vector-ADK','vector-preion'),
                         ('vector-ADK','vector-gradient'),('full','full-plasma'),('mixture','mixture-plasma')]:
        if control=='mixture-plasma':
            reference=field('mixture-plasma-real')
            effect=relative(reference,readfield(oracle/'mixture-plasma-real/plasma-control.txt',reference.shape))
        else:effect=relative(field(f'{control}-real'),field(f'{base}-real'))
        print('modal effect',base,control,effect);assert effect>1e-5


@pytest.mark.parametrize('envelope',[True,False])
def test_modal_array_inputs_output_and_ownership(envelope,tmp_path):
    kw=BASE|dict(envelope=envelope,modes=2,init_dz=STEP,max_dz=STEP)
    reference=prop_capillary(125e-6,LENGTH,'Ar',2.,**kw)
    array=reference.field[:,:,0].copy();before=array.copy()
    supplied=prop_capillary(125e-6,LENGTH,'Ar',2.,**(kw|dict(pulse=array,pulse_domain='frequency',tau_fwhm=None,energy=None)))
    assert relative(supplied.field,reference.field)<1e-13 and np.array_equal(array,before)
    assert supplied.field.shape == (supplied.grid.omega.size, 2, 7)
    assert np.any(supplied.field[:, 1, -1]) and not np.shares_memory(array, supplied.field)
    assert supplied.temporal_field().shape == (len(supplied.grid.t), 2, 7)
    assert supplied.metadata['point_evaluator'] == 'rust'
    array[:] = np.nan
    assert relative(supplied.field, reference.field) < 1e-13
    target=tmp_path/'modal.npz';supplied.save_npz(target)
    with np.load(target,allow_pickle=False) as data:
        assert np.array_equal(data['Eomega'],supplied.field)
        assert len(json.loads(str(data['parameters']))['modes'])==2
    # Change the incoming energy so bypassing renormalization cannot pass.
    time = reference.temporal_field()[:, :, 0] * .5
    original = time.copy()
    scaled=prop_capillary(125e-6,LENGTH,'Ar',2.,**(kw|dict(pulse=time,pulse_domain='time',tau_fwhm=None,energy=500e-6)))
    np.testing.assert_array_equal(original, time)
    assert relative(scaled.field,reference.field)<1e-13


@pytest.mark.parametrize('envelope',[True,False])
def test_custom_mode_equivalence_and_actual_positions(envelope):
    calls=[]
    class Custom(EquivalentMode):
        def neff(self,omega,*,z=0.):calls.append(z);return super().neff(omega,z=z)
    wrapped=[Custom(MarcatiliMode(125e-6,'Ar',2.,m=m)) for m in (1,2)]
    kw=BASE|dict(envelope=envelope,init_dz=STEP,max_dz=STEP,modal_full=False,modal_components='y')
    # Callable constant radius selects Julia's variable, masked operator too.
    reference=prop_capillary(lambda z:125e-6,LENGTH,'Ar',2.,**kw,modes=2)
    custom=prop_capillary(125e-6,LENGTH,'Ar',2.,**kw,modes=wrapped)
    assert relative(custom.field,reference.field)<1e-6
    assert any(0<z<LENGTH for z in calls) and max(calls)>LENGTH
    assert custom.metadata['linear_operator'] == 'python'
    assert custom.metadata['point_evaluator'] == 'python'
    assert custom.metadata['modal_projection'] == 'python'
    assert len(custom.parameters['modes']) == 2
    assert all(isinstance(m,dict) for m in custom.parameters['modes'])


@pytest.mark.parametrize('pol',['x','y',0.,.6,-.6,'circular'])
def test_polarization_energy_and_phase(pol):
    kw=BASE|dict(envelope=True,modes=1,polarisation=pol)
    model=_ModalCapillary(125e-6,LENGTH,'Ar',2.,**kw)
    assert model.initial.shape[1]==2
    temporal = np.fft.ifft(model.initial, axis=0)
    assert abs(sum(energy_t(model.grid, field) for field in temporal.T)/kw['energy'] - 1) < 1e-13
    norm=np.sum(np.abs(model.initial)**2,axis=0)
    if pol=='x':assert norm[0]>0 and norm[1]==0
    elif pol=='y':assert norm[1]>0 and norm[0]==0
    else:
        eps=1. if pol=='circular' else pol
        assert abs(norm[1]/norm[0]-eps**2)<1e-14
        if eps:
            assert relative(model.initial[:,1],-1j*eps*model.initial[:,0])<1e-13


def test_modal_callbacks_and_native_rejection():
    failure=LookupError('custom modal dispersion')
    calls = []
    class Broken(EquivalentMode):
        def neff(self, *args, **kwargs):
            calls.append(kwargs['z'])
            raise failure
    modes=[Broken(MarcatiliMode(125e-6,'Ar',2.))]
    with pytest.raises(NotImplementedError,match='quadrature'):
        prop_capillary(125e-6,LENGTH,'Ar',2.,**BASE,modes=modes,backend='native')
    assert not calls
    with pytest.raises(LookupError) as caught:
        prop_capillary(125e-6,LENGTH,'Ar',2.,**BASE,modes=modes,modal_components='y')
    assert caught.value is failure and calls == [0.]


@pytest.mark.parametrize('change,exception,reason', [
    (dict(modes=[]), ValueError, 'must not be empty'),
    (dict(modes=0), ValueError, 'count must be positive'),
    (dict(modes=True), TypeError, 'constructed modes'),
    (dict(modes=['HE11', 'HE11']), ValueError, 'orthonormal'),
    (dict(modes=['HE11', 'HE12'], modal_components='bad'), ValueError, 'components'),
    (dict(modes=2, polarisation=1.1), ValueError, 'ellipticity'),
    (dict(modes=2, polarisation=[0.]), ValueError, 'polarisation'),
    (dict(modes=2, modal_maxevals=1), RuntimeError, 'maxevals'),
    (dict(modes=2, polarisation='circular', raman=True), NotImplementedError, 'vector Raman'),
    (dict(modes=2, polarisation='circular', thg=False), NotImplementedError, 'vector Kerr'),
    (dict(modes=2, envelope=True, plasma=True), NotImplementedError, 'envelope plasma'),
    (dict(modes=2, shotnoise=True), NotImplementedError, 'noise'),
])
def test_explicit_modal_errors(change, exception, reason):
    with pytest.raises(exception, match=reason):
        prop_capillary(125e-6, LENGTH, 'Ar', 2., **(BASE | change))


def test_vector_plasma_scalar_limit_and_original_rate_exception():
    dt=1e-17;axis=np.arange(128)*dt
    x=3e10*np.sin(2.3e15*axis);rate=lambda e:1e12*np.abs(e/3e10)**4
    model=_PlasmaResponse(dt,rate,2e-18,.003)
    vector=model.vector_components(np.column_stack((x,np.zeros_like(x))))
    scalar=model.components(x)
    assert all(np.any(part) for part in scalar)
    assert abs(vector[1][0] - .003) < 5e-16 and vector[1][-1] > vector[1][0]
    for actual,expected in zip(vector[:2],scalar[:2]):assert relative(actual,expected)<1e-13
    for actual,expected in zip(vector[2:],scalar[2:]):
        assert relative(actual[:,0],expected)<1e-13 and np.all(actual[:,1]==0)
    failure=RuntimeError('rate failed')
    def broken(field):raise failure
    with pytest.raises(RuntimeError) as caught:_PlasmaResponse(dt,broken,2e-18).vector(np.ones((128,2)))
    assert caught.value is failure


def test_vector_plasma_rejects_invalid_fields_and_rates():
    model = _PlasmaResponse(1e-17, lambda x: x**2, 2e-18)
    for invalid in (np.ones((3, 2), complex), np.ones((3, 1)), np.ones((1, 2)),
                    np.ones(3), np.full((3, 2), np.nan)):
        with pytest.raises(ValueError, match='vector plasma'):
            model.vector(invalid)
    for rate in (lambda x: x[:, None], lambda x: -x, lambda x: x*1j, lambda x: x*np.inf):
        model = _PlasmaResponse(1e-17, rate, 2e-18)
        with pytest.raises(ValueError, match='plasma rate'):
            model.vector(np.ones((8, 2)))


def test_modal_input_propagator_is_serial_and_owned():
    retained=[];threads=[]
    def propagator(field,grid):
        retained.append((field,field.copy()));threads.append(threading.get_ident())
        field*=np.exp(-1j*.2)
    pulse=GaussPulse(lambda0=800e-9,tau_fwhm=20e-15,energy=500e-6,polarisation='circular',propagator=propagator)
    result=prop_capillary(125e-6,LENGTH,'Ar',2.,**(BASE|dict(envelope=True,modes=1,pulses=pulse)))
    assert len(retained) == 2 and threads == [threading.get_ident()]*2
    assert result.field.shape[1] == 2
    for i, (field, before) in enumerate(retained):
        assert np.any(before)
        np.testing.assert_array_equal(field, before*np.exp(-1j*.2))
        assert relative(result.field[:, i, 0], field) < 1e-13
        field.fill(np.nan)
    assert np.isfinite(result.field).all()


def test_repeated_modal_construction_and_callback_release():
    for _ in range(5):
        mode=EquivalentMode(MarcatiliMode(125e-6,'Ar',2.));reference=weakref.ref(mode)
        result=prop_capillary(125e-6,LENGTH,'Ar',2.,**(BASE|dict(envelope=True,modes=[mode],modal_components='y',modal_full=False)))
        del mode
        gc.collect()
        assert reference() is None
        assert np.isfinite(result.field).all() and np.any(result.field[:, 0, -1])
        assert result.metadata['point_evaluator'] == 'python'


@pytest.mark.parametrize('envelope',[False,True])
def test_generic_custom_normalization_and_dispersion(envelope):
    # Duck-typed mode deliberately supplies none of the optional defaults.
    class Custom:
        wrapped=MarcatiliMode(125e-6,'Ar',2.)
        def neff(self,w,*,z=0.):return self.wrapped.neff(w,z=z)
        def field(self,xy,*,z=0.):return self.wrapped.field(xy,z=z)
        def dimlimits(self,*,z=0.):return self.wrapped.dimlimits(z=z)
    kw=BASE|dict(envelope=envelope,modal_full=False,modal_components='y')
    builtin=prop_capillary(lambda z:125e-6,LENGTH,'Ar',2.,**kw,modes=1)
    custom=prop_capillary(125e-6,LENGTH,'Ar',2.,**kw,modes=[Custom()])
    assert relative(custom.field,builtin.field)<1e-13
    assert custom.metadata['point_evaluator'] == 'python'
    assert np.any(custom.field[..., -1])


@pytest.mark.parametrize('envelope',[False,True])
def test_modal_data_and_wrapped_pulse_assignment(envelope):
    omega=np.linspace(1e15,4e15,300)
    data=DataPulse(omega,np.exp(-((omega-2.35e15)/2e14)**2),energy=300e-6,mode='HE12')
    called=[]
    def phase(field,grid):called.append(field.copy());return field*np.exp(-.3j)
    wrapped=PropagatedPulse(data,phase)
    model=_ModalCapillary(125e-6,LENGTH,'Ar',2.,**(BASE|dict(envelope=envelope,modes=2,pulses=wrapped)))
    assert len(called)==1 and np.all(model.initial[:,0]==0)
    assert relative(model.initial[:,1],data.spectrum(model.grid)*np.exp(-.3j))<1e-13
    actual=prop_capillary(125e-6,LENGTH,'Ar',2.,**(BASE|dict(envelope=envelope,modes=2,pulses=wrapped)))
    supplied=prop_capillary(125e-6,LENGTH,'Ar',2.,**(BASE|dict(envelope=envelope,modes=2,
        pulse=model.initial,pulse_domain='frequency',tau_fwhm=None,energy=None)))
    assert relative(actual.field,supplied.field)<1e-13
    assert len(called) == 2 and np.any(called[0])
    np.testing.assert_array_equal(called[0], called[1])


def test_complete_modal_array_propagator():
    model=_ModalCapillary(125e-6,LENGTH,'Ar',2.,**(BASE|dict(envelope=True,modes=2)))
    before=model.initial.copy();seen=[]
    def swap(field,grid):
        seen.append(field.shape);field[:]=field[:,::-1].copy();grid.omega[:]=1.
    result=prop_capillary(125e-6,LENGTH,'Ar',2.,**(BASE|dict(envelope=True,modes=2,
        pulse=before,pulse_domain='frequency',tau_fwhm=None,energy=None,propagator=swap)))
    assert seen==[before.shape] and np.array_equal(before,model.initial)
    assert relative(result.field[:,:,0],before[:,::-1])<1e-13
    assert np.array_equal(result.grid.omega,model.grid.omega)


@pytest.mark.parametrize('propagator',[lambda f,g:np.ones(3),lambda f,g:f*np.nan])
def test_invalid_complete_modal_array_propagator(propagator):
    model=_ModalCapillary(125e-6,LENGTH,'Ar',2.,**(BASE|dict(envelope=True,modes=2)))
    with pytest.raises(ValueError, match='modal propagator|nonfinite modal input'):
        prop_capillary(125e-6,LENGTH,'Ar',2.,**(BASE|dict(envelope=True,modes=2,
            pulse=model.initial,pulse_domain='frequency',tau_fwhm=None,energy=None,propagator=propagator)))


@pytest.mark.parametrize('method', ['neff','field','N','dimlimits'])
def test_invalid_custom_mode_methods(method):
    class Invalid(EquivalentMode):pass
    bad={'neff':lambda *a,**k:np.nan,'field':lambda *a,**k:np.ones((3,)),
         'N':lambda *a,**k:-1.,'dimlimits':lambda *a,**k:('polar',(0,0),(0,1))}
    setattr(Invalid,method,bad[method])
    reasons = {'field': 'x/y components', 'N': 'normalization', 'dimlimits': 'increasing', 'neff': 'neff|spectral method'}
    with pytest.raises(ValueError, match=reasons[method]):
        prop_capillary(125e-6,LENGTH,'Ar',2.,**(BASE|dict(modes=[Invalid(MarcatiliMode(125e-6,'Ar',2.))],
                                                                       modal_components='y',modal_full=False)))


def test_scalar_pulse_selection_and_polarisation_precedence():
    pulse=GaussPulse(lambda0=800e-9,tau_fwhm=20e-15,energy=500e-6,mode='HE12')
    with pytest.raises(ValueError,match='mode'):
        prop_capillary(125e-6,LENGTH,'Ar',2.,**BASE,pulses=pulse)
    actual=prop_capillary(125e-6,LENGTH,'Ar',2.,**BASE,pulses=pulse,modes='HE12',polarisation='circular')
    expected=prop_capillary(125e-6,LENGTH,'Ar',2.,**BASE,pulses=pulse,modes='HE12')
    assert relative(actual.field,expected.field)<1e-13 and actual.field.ndim==2


def test_mode_mapping_large_index_and_alias():
    pulse=GaussPulse(lambda0=800e-9,tau_fwhm=20e-15,energy=500e-6,
                    mode={'kind':'HE','n':1,'m':10},polarization='linear')
    result=prop_capillary(125e-6,LENGTH,'Ar',2.,**(BASE|dict(envelope=True,pulses=pulse,
                                          modes=[dict(kind='HE',n=1,m=10,ϕ=0.)])))
    assert result.field.shape[1] == 1 and np.any(result.field[:, 0, 0])
    assert result.parameters['modes'][0]['m'] == 10
    with pytest.raises(ValueError, match='single-digit'):
        prop_capillary(125e-6, LENGTH, 'Ar', 2., **BASE, modes=['HE110'])
    with pytest.raises(TypeError, match='duplicate mode'):
        prop_capillary(125e-6, LENGTH, 'Ar', 2., **BASE, modes=[dict(kind='HE', n=1, m=10, ϕ=0., phi=1.)])


@pytest.mark.parametrize('name', ['full-env', 'raman-real'])
def test_modal_quadrature_refinement(oracle, name):
    root = oracle/name
    args, kw, cfg = setup(root)
    _compare_refinement(root, args, kw, readfield(root/'initial.txt', cfg['field_shape']))


def _compare_refinement(root, args, kw, initial, *, default_run=None):
    expected = readfield(root/'rhs-2.txt', initial.shape)
    model = _ModalCapillary(*args, **(kw | dict(radial_integral_rtol=1e-3)))
    plasma = root.name == 'full-plasma-real'
    assert (model.native_points is None) == plasma
    assert (default_run is not None) == plasma
    values, evaluations = [], []
    for rule, tolerance in [('gk21', 1e-3), ('gk21', 1e-8), ('gk15', 1e-10)]:
        model.quadrature.update(rule=rule, rtol=tolerance, maxevals=500_000 if rule == 'gk15' else 2_000_000)
        values.append(model.rhs(.37*LENGTH, initial))
        integral = model.last_integral
        assert 0 <= integral.error_norm <= integral.tolerance
        assert 0 < integral.evaluations <= model.quadrature['maxevals']
        evaluations.append(integral.evaluations)
    errors = [relative(value, expected) for value in values]
    assert relative(values[1], values[2]) < 1e-8 and errors[2] < 3e-8
    assert errors[2] <= max(errors[0], 1e-13)

    runs, trajectories = [], []
    for tolerance in (1e-3, 1e-8):
        run = default_run if tolerance == 1e-3 else None
        if run is None:
            options = kw | solver_options(root, 'fixed') | dict(radial_integral_rtol=tolerance)
            run = prop_capillary(*args, **options)
            assert run.metadata['requested_backend'] == 'auto'
        assert run.parameters['radial_integral_rtol'] == tolerance
        trajectories.append(check_trajectory(
            root, run, 'fixed', points='python' if plasma else 'rust',
            projection='rust' if root.name == 'raman-real' else 'python'))
        runs.append(run)
    assert relative(runs[0].field, runs[1].field) < 1e-6
    print('modal refinement', root.name, json.dumps(dict(
        rhs=errors, evaluations=evaluations, trajectories=trajectories)), flush=True)


@pytest.mark.parametrize('envelope,polarisation,gas,pressure', [
    (True, 'circular', 'Ar', 2.), (False, 'linear', ('Ar', 'Ne'), (1., 1.))])
def test_constant_he1_setup_matches_full_overlap_and_scalar_frame(
        envelope, polarisation, gas, pressure, monkeypatch):
    from amalthea_native.spatial import _SpatialSlice, _ModeSpace, _POWER_FACTOR

    original = _SpatialSlice.project
    checks = []

    def record(geometry, *args, **kwargs):
        result = original(geometry, *args, **kwargs)
        checks.append((geometry.space.full, geometry.space.indices, result.value))
        return result

    monkeypatch.setattr(_SpatialSlice, 'project', record)
    model = _ModalCapillary(125e-6, LENGTH, gas, pressure, **BASE, modes=2,
                            envelope=envelope, polarisation=polarisation, modal_full=True)
    assert model.space.full  # propagation still follows the user's choice
    [(full, components, radial)] = checks
    assert not full and components == [0, 1]
    identity = np.eye(len(model.modes), dtype=complex)
    geometry = _ModeSpace(model.modes, components='xy', full=True).at(0.)
    reference = original(geometry, identity, lambda f,p: f, rtol=1e-10).value
    assert np.linalg.norm((radial-reference)*_POWER_FACTOR) < 1e-13
    assert np.linalg.norm(radial*_POWER_FACTOR-identity) < 1e-13
    assert model.modes[0]._batch_dispersion
    assert not any(mode._batch_dispersion for mode in model.modes[1:])
    model.modes[0]._batch_dispersion = False
    assert relative(model.linop, model.constant_linear_operator()) < 1e-13


def test_he1_setup_rejects_nonorthogonal_orientations():
    modes = [dict(kind='HE', n=1, m=1, phi=angle) for angle in (.17, .17 + np.pi/2 + 1e-5)]
    with pytest.raises(ValueError, match='power-orthonormal'):
        _ModalCapillary(125e-6, LENGTH, 'Ar', 2., **BASE, modes=modes)


def test_modal_setup_retains_full_validation_for_other_modes(monkeypatch):
    from amalthea_native.spatial import _SpatialSlice

    original = _SpatialSlice.project
    checks = []

    def record(geometry, *args, **kwargs):
        checks.append(geometry.space.full)
        return original(geometry, *args, **kwargs)

    monkeypatch.setattr(_SpatialSlice, 'project', record)
    supplied = [MarcatiliMode(125e-6, 'Ar', 2., m=m) for m in (1, 2)]
    for modes, pressure in [(supplied, 2.), (2, (1., 2.)), (['HE11', 'HE21'], 2.)]:
        model = _ModalCapillary(125e-6, LENGTH, 'Ar', pressure, **BASE, modes=modes)
        assert not model.modes[0]._batch_dispersion
        assert model.radial_projection is None
    assert checks == [True, True, True]
