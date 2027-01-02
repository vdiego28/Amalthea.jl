"""Independent readers verify result files without changing physical arrays."""
import json
import subprocess
import sys

import numpy as np
import pytest

from _checks import relative
from amalthea_native import prop_capillary, prop_gnlse


def response(field, context):
    return 2e-40 * field * np.abs(field)**2


@pytest.fixture(scope='module', params=['gnlse', 'carrier', 'modal'])
def result(request):
    common = dict(lambda0=800e-9, lambda_lims=(600e-9, 1200e-9),
                  trange=100e-15, tau_fwhm=20e-15, saveN=3)
    if request.param == 'gnlse':
        return prop_gnlse(.01, .001, [0, 0, -20e-27], power=2000., **common)
    extra = dict(envelope=True, modes=2, responses=response) if request.param == 'modal' else {}
    return prop_capillary(125e-6, 1e-5, 'Ar', 2., energy=100e-6,
                          plasma=False, raman=False, init_dz=5e-6, max_dz=5e-6,
                          **common, **extra)


FORMATS = [('save_npz', 'npz'), ('save_hdf5', 'h5')]


def read_payload(path):
    if path.suffix == '.npz':
        with np.load(path, allow_pickle=False) as archive:
            payload = dict(archive)
        for name in ('grid', 'parameters', 'metadata'):
            assert payload[name].dtype.kind == 'U'
            payload[name] = json.loads(str(payload[name]))
        return payload

    import h5py
    with h5py.File(path, 'r') as hdf:
        payload = {}
        for name, dataset in hdf.items():
            if name in ('grid', 'parameters', 'metadata'):
                payload[name] = json.loads(dataset.asstr()[()])
            else:
                if dataset.ndim:
                    assert dataset.compression == 'gzip'
                payload[name] = dataset[()]
        return payload


@pytest.mark.parametrize('method,extension', FORMATS)
def test_exact_roundtrip_and_independent_reconstruction(result, tmp_path, monkeypatch, method, extension):
    if extension == 'h5':
        pytest.importorskip('h5py')
    nested = dict(label='λ · 氩', values=np.array([1., 2.]),
                  enabled=np.bool_(True), count=np.int64(7))
    monkeypatch.setitem(result.metadata, 'user', nested)
    path = tmp_path / f'result.{extension}'
    save = getattr(result, method)
    arrays = dict(Eomega=result.field.copy(), z=result.z.copy())
    grid = result.grid
    arrays.update({key: getattr(grid, key).copy() for key in
                   ('t', 'omega', 'to', 'omega_over', 'twin', 'towin', 'omega_win', 'sidx')})
    description = dict(
        type='RealGrid' if grid.is_real else 'EnvGrid', is_real=grid.is_real,
        reference_lambda=800e-9, reference_omega=2 * np.pi * 299792458 / 800e-9,
        lambda_lims=[600e-9, 1200e-9], zmax=result.z[-1], trange=100e-15,
        field_axes=['frequency', 'mode', 'saved_position'] if result.field.ndim == 3
        else ['frequency', 'saved_position'])
    # Compare both readers to the same pre-write snapshot. Each case can run alone.
    expected = json.loads(json.dumps(dict(parameters=result.parameters, metadata=result.metadata),
                                     default=lambda value: value.tolist(), allow_nan=False))
    save(path)
    payload = read_payload(path)
    assert set(payload) == set(arrays) | {'grid', 'metadata', 'parameters', 'format_version'}
    assert payload['format_version'] == 1
    assert payload['grid'] == description
    assert payload['parameters'] == expected['parameters']
    assert payload['metadata'] == expected['metadata']
    assert payload['metadata']['user'] == dict(label='λ · 氩', values=[1., 2.], enabled=True, count=7)
    for key, original in arrays.items():
        np.testing.assert_array_equal(payload[key], original, strict=True)
    field = payload['Eomega']
    if payload['grid']['is_real']:
        reconstructed = np.fft.irfft(field, n=payload['t'].size, axis=0)
    else:
        reconstructed = np.fft.ifft(field, axis=0)
    assert np.any(field)
    fft_error = relative(reconstructed, result.temporal_field())
    print(f'full-array FFT reconstruction relative error={fft_error:.6g}')
    assert fft_error < 1e-13
    field[...] = 0
    np.testing.assert_array_equal(result.field, arrays['Eomega'])
    np.testing.assert_array_equal(read_payload(path)['Eomega'], arrays['Eomega'])
    if result.field.ndim == 3:
        assert payload['parameters']['responses']
        assert payload['metadata']['custom_response_calls'] > 0
    monkeypatch.setitem(result.metadata, 'user', 'replacement')
    save(path)
    replaced = read_payload(path)
    assert replaced['metadata']['user'] == 'replacement'
    np.testing.assert_array_equal(replaced['Eomega'], arrays['Eomega'], strict=True)


@pytest.mark.parametrize('method,extension', FORMATS)
@pytest.mark.parametrize('invalid,error', [(lambda: None, TypeError), (1+2j, TypeError),
                                           (np.nan, ValueError), (np.array([np.inf]), ValueError)])
def test_invalid_metadata_preserves_previous_file(tmp_path, monkeypatch, method, extension, invalid, error):
    if extension == 'h5':
        pytest.importorskip('h5py')
    from amalthea_native import EnvGrid, PropagationResult
    grid = EnvGrid(1., 800e-9, (600e-9, 1200e-9), 100e-15)
    result = PropagationResult(np.zeros((grid.omega.size, 2), complex), np.array([0., 1.]), grid, {}, {})
    monkeypatch.setitem(result.metadata, 'nested', {'invalid': invalid})
    destination = tmp_path/f'existing.{extension}'
    destination.write_bytes(b'previous result')
    with pytest.raises(error, match='JSON'):
        getattr(result, method)(destination)
    assert destination.read_bytes() == b'previous result'


def test_optional_dependency_is_lazy_and_base_simulation_works(tmp_path):
    code = r'''
import importlib.abc, pathlib, sys
import numpy as np
missing = 'h5py'
class NoHdf5(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path, target=None):
        if fullname == 'h5py' or fullname.startswith('h5py.'):
            raise ModuleNotFoundError('optional h5py unavailable', name=missing)
sys.meta_path.insert(0, NoHdf5())
import amalthea_native as an
assert 'h5py' not in sys.modules
result = an.prop_gnlse(.01, .001, [0, 0, -20e-27], lambda0=800e-9,
    lambda_lims=(600e-9, 1200e-9), trange=100e-15, tau_fwhm=20e-15,
    power=2000., saveN=3)
root = pathlib.Path(sys.argv[1])
result.save_npz(root/'base.npz')
with np.load(root/'base.npz', allow_pickle=False) as saved:
    np.testing.assert_array_equal(saved['Eomega'], result.field)
assert 'h5py' not in sys.modules
try:
    result.save_hdf5(root/'missing.h5')
except ModuleNotFoundError as error:
    assert "pip install 'amalthea-native[hdf5]'" in str(error)
else:
    raise AssertionError('missing extra did not reject HDF5 output')
assert not (root/'missing.h5').exists()
missing = 'transitive_dependency'
try:
    result.save_hdf5(root/'broken.h5')
except ModuleNotFoundError as error:
    assert error.name == missing
else:
    raise AssertionError('h5py import error was lost')
assert not (root/'broken.h5').exists()
'''
    completed = subprocess.run([sys.executable, '-I', '-c', code, str(tmp_path)],
                               capture_output=True, text=True, timeout=90)
    assert completed.returncode == 0, completed.stdout + completed.stderr
