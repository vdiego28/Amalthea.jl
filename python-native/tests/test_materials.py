import tomllib

import CoolProp
import numpy as np
import pytest

from _checks import oracle_root, relative
from amalthea_native import materials as m

GASES = ['Air','He','HeJ','HeB','Ne','Ar','ArB','Kr','Xe','N2','H2','O2','CH4','SF6','N2O','D2']


@pytest.mark.parametrize('gas',GASES)
def test_julia_material_setup(gas):
    root = oracle_root("MATERIAL")
    meta = tomllib.loads((root/'metadata.toml').read_text())
    # The Julia reference and Python runtime use independently validated pins.
    assert meta['coolprop'] == '7.2.0', 'unsupported Julia oracle CoolProp version'
    assert CoolProp.__version__ == '8.0.0', 'unsupported Python runtime CoolProp version'
    assert meta['N_A'] == m.N_A and meta['roomtemp'] == m.ROOMTEMP
    assert abs(meta['epsilon0']/m.EPS0-1) < 1e-15
    assert {p.name for p in root.iterdir() if p.is_dir()} == set(GASES)
    data = np.loadtxt(root/gas/'thermo.txt')
    states = [(p, t) for t in (273.15, 293.15, 330.) for p in (0., .1, 1., 10., 50.)]
    np.testing.assert_array_equal(data[:, :2], states)
    rho = m.density(gas,data[:,0],data[:,1])
    inverse = m.pressure(gas,data[:,2],data[:,1])
    optics = np.loadtxt(root/gas/'optical.txt')
    np.testing.assert_array_equal(optics[:, 0],
                                  [200e-9, 300e-9, 400e-9, 800e-9, 1030e-9, 1600e-9, 3e-6])
    polar = m.polarizability(gas,optics[:,0])
    index = m.refractive_index(gas,optics[:,0],1.7,305.)
    errors = []
    for value, reference in [(rho, data[:, 2]), (inverse, data[:, 3]),
                             (polar, optics[:, 1] + 1j * optics[:, 2]),
                             (index, optics[:, 3] + 1j * optics[:, 4])]:
        assert value.flags.owndata
        errors.append(relative(value, reference))
        np.testing.assert_allclose(value, reference, rtol=1e-13, atol=0)
    assert np.all(rho[data[:, 0] == 0] == 0) and np.all(rho[data[:, 0] > 0] > 0)
    if gas != 'Air':
        gamma = np.loadtxt(root/gas/'gamma3.txt')
        errors.append(abs(m.gamma3(gas)/(gamma[0]+1j*gamma[1])-1))
    print(f'{gas} density/pressure/polarizability/index/gamma3: {errors}')
    assert all(error < 1e-13 for error in errors)
    np.testing.assert_allclose(inverse, data[:, 0], rtol=1e-10, atol=0)


def test_gas_states_broadcast_and_sensitivity():
    pressures=np.array([0.,1.,4.])[:,None]
    temperatures=np.array([280.,310.])[None,:]
    rho=m.density('Ar',pressures,temperatures)
    assert rho.shape==(3,2) and rho.flags.owndata
    np.testing.assert_array_equal(rho[0],0.)
    np.testing.assert_allclose(m.pressure('Ar',rho,temperatures),np.broadcast_to(pressures,rho.shape),rtol=1e-10,atol=0.)
    assert rho[1,0]/rho[1,1]>1.05
    assert rho[2,0]/rho[1,0]>3.5
    index1=m.refractive_index('Ar',800e-9,1.)
    index4=m.refractive_index('Ar',800e-9,4.)
    assert abs(index4-index1)>1e-4
    assert m.density('He')==m.density('HeJ')==m.density('HeB')
    assert m.polarizability('He',800e-9)==m.polarizability('HeJ',800e-9)
    assert m.polarizability('HeB',800e-9)!=m.polarizability('He',800e-9)
    assert m.gamma3('Ar')==m.gamma3('ArB')
    wavelengths = np.array([400e-9, 800e-9])
    vacuum = m.refractive_index('N2', wavelengths, 0.)
    assert vacuum.flags.owndata
    np.testing.assert_array_equal(vacuum, np.ones(2))
    vacuum[:] = np.nan
    np.testing.assert_array_equal(m.refractive_index('N2', wavelengths, 0.), np.ones(2))
    np.testing.assert_array_equal(wavelengths, [400e-9, 800e-9])
    with pytest.raises(ValueError,match='no default gamma3'):
        m.gamma3('Air')


def test_material_validation_and_zero_pressure():
    for gas in GASES:
        assert m.density(gas,0.)==m.pressure(gas,0.)==0.
    for gas in ['unknown',None]:
        for fn in [lambda:m.density(gas),lambda:m.polarizability(gas,800e-9),lambda:m.gamma3(gas)]:
            with pytest.raises(ValueError): fn()
    for value in [-1.,float('inf'),float('nan')]:
        with pytest.raises(ValueError): m.density('Ar',value)
        with pytest.raises(ValueError): m.pressure('Ar',value)
        with pytest.raises(ValueError): m.refractive_index('Ar',value)
    for value in [0.,-1.,float('nan')]:
        with pytest.raises(ValueError): m.density('Ar',0.,value)
        with pytest.raises(ValueError): m.polarizability('Ar',value)


@pytest.mark.parametrize('gas,refractivity', [
    ('CH4',4.161530433349878e-4),
    ('N2O',4.730584716366409e-4),
    ('SF6',7.230228780000065e-4),
])
def test_quanfuhe_reference_refractivity(gas, refractivity):
    # Independent published-fit reference state; parity alone missed n/rho.
    index = m.refractive_index(gas,800e-9,1.01325,288.15)
    assert float(index.real)-1 == pytest.approx(refractivity, rel=1e-6, abs=0)
    assert index.imag == 0
    assert 1 < m.refractive_index(gas,800e-9).real < 1.001
    assert m.refractive_index(gas,800e-9,0.) == 1
