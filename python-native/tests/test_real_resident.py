"""Carrier resident lifecycle, including independently solvable cubic dynamics."""
from functools import partial

import numpy as np
import pytest

from _checks import relative
from _resident import check_adaptive, check_config, run
from amalthea_native import _native, solve_precon


def setup(windows=False):
    n=16
    time=.5+.1*np.cos(2*np.pi*np.arange(n)/n)
    initial=np.fft.rfft(time)
    linop=np.full(initial.size,-.08,dtype=complex)
    twin=np.linspace(.94,1.,n) if windows else np.ones(n)
    owin=np.linspace(1.,.97,initial.size) if windows else np.ones(initial.size)
    config=([1+0j]*initial.size,np.ones(n).tolist(),twin.tolist(),owin.tolist(),1.,1.,None,.1)
    def rhs(z,field): return np.fft.rfft(np.fft.irfft(field,n=n)**3)
    def window(z,field): return np.fft.rfft(twin*np.fft.irfft(owin*field,n=n))
    return initial,linop,config,rhs,window


native_run = partial(run, _native.solve_real)


@pytest.mark.parametrize('fifth',[False,True])
@pytest.mark.parametrize('windows',[False,True])
def test_real_resident_lifecycle(fifth,windows):
    initial,linop,config,rhs,window=setup(windows)
    expected=solve_precon(rhs,linop,initial,.3,dt=.01,min_dt=.01,max_dt=.01,
                         saveN=37,locextrap=fifth,step_filter=window)
    actual,accepted,rejected,endpoints=native_run(initial,linop,config,expected.z,
                                                 fifth=fifth,min_dt=.01,max_dt=.01)
    error=relative(actual,expected.field)
    print('carrier fixed',fifth,windows,error)
    assert error<1e-13
    np.testing.assert_array_equal(endpoints,expected.metadata['accepted_positions'])
    assert accepted==expected.metadata['accepted_steps'] and rejected==0
    if windows:
        plain=native_run(initial,linop,setup()[2],expected.z,fifth=fifth,min_dt=.01,max_dt=.01)[0]
        assert relative(actual,plain)>1e-2


@pytest.mark.parametrize('fifth',[False,True])
def test_real_resident_rejection_restart_stopping(fifth):
    initial,linop,config,rhs,window=setup()
    expected=solve_precon(rhs,linop,initial,.3,dt=.3,max_dt=.3,saveN=19,
                         rtol=1e-10,atol=1e-12,locextrap=fifth,step_filter=window)
    check_adaptive(native_run, initial, linop, config, expected, fifth)


@pytest.mark.parametrize('fifth,min_ratio',[(False,20),(True,35)])
def test_real_resident_analytic_dense(fifth,min_ratio):
    initial,linop,config,_,_=setup()
    time=np.fft.irfft(initial,n=16); a=linop[0].real
    errors=[]
    for h in [.4,.2,.1]:
        positions=np.array([0.,.37*h,.999999*h,h])
        actual=native_run(initial,linop,config,positions,fifth=fifth,dt=h,min_dt=h,max_dt=h)[0]
        exact=time[:,None]*np.exp(a*positions)/np.sqrt(1-time[:,None]**2*np.expm1(2*a*positions)/a)
        reference=np.fft.rfft(exact,axis=0)
        errors.append(relative(actual,reference))
        assert relative(reference,initial[:,None]*np.exp(a*positions))>1e-3
    ratios=np.array(errors[:-1])/errors[1:]
    print('carrier analytic dense',fifth,'errors',errors,'ratios',ratios)
    assert errors[0] > errors[1] > errors[2] > 0
    assert errors[-1] < (1e-10 if fifth else 3e-9)
    assert np.all(ratios > min_ratio)


def test_real_resident_invalid_configs_and_ownership():
    initial,linop,config,_,_=setup()
    check_config(native_run, initial, linop, config, extra=[(1, [1.] * 17), (2, [1.] * 15)])
