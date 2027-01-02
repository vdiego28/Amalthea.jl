"""Shared readers and independent checks for Julia modal reference runs."""
import math
import tomllib

import numpy as np

from _checks import readfield, relative
from amalthea_native import GaussPulse, MarcatiliMode, Mode, SechPulse, solve_precon
from amalthea_native.capillary import _Capillary


LENGTH = 1e-5
STEP = 2.5e-6
BASE = dict(lambda0=800e-9, lambda_lims=(200e-9, 1700e-9), trange=100e-15,
            tau_fwhm=20e-15, energy=500e-6, plasma=False, raman=False, saveN=7)
KINDS = ('radial', 'radial-linear', 'radial-fourth', 'radial-reduced', 'radial-thg',
         'circular', 'elliptic', 'full', 'full-linear', 'full-x', 'raman', 'raman-off',
         'gradient', 'mixture', 'custom', 'default', 'average-TE', 'average-TM', 'average-HE21')
PLASMA = ('vector-ADK', 'vector-PPT', 'vector-preion', 'vector-gradient',
          'vector-plasma-only', 'full-plasma', 'mixture-plasma')
NAMES = [f'{kind}-{grid}' for grid in ('env', 'real') for kind in KINDS]
NAMES += [f'{kind}-real' for kind in PLASMA]


class EquivalentMode(Mode):
    """Delegate the analytical norm. Generic normalization is exercised separately."""
    def __init__(self, wrapped):
        self.wrapped = wrapped

    def neff(self, omega, *, z=0.):
        return self.wrapped.neff(omega, z=z)

    def field(self, xy, *, z=0.):
        return self.wrapped.field(xy, z=z)

    def dimlimits(self, *, z=0.):
        return self.wrapped.dimlimits(z=z)

    def N(self, *, z=0.):
        return self.wrapped.N(z=z)


def _check_variant(name, cfg):
    """A duplicated or mislabelled export must not silently replace a physical case."""
    assert name in NAMES
    kind, grid = name.rsplit('-', 1)
    assert cfg['envelope'] is (grid == 'env')
    assert cfg['average'] is kind.startswith('average-')
    assert cfg['default_controls'] is (kind == 'default')
    assert cfg['locextrap'] is (kind != 'radial-fourth')
    assert cfg['gradient'] is (kind in ('gradient', 'vector-gradient'))
    assert cfg['custom'] is (kind == 'custom')
    assert cfg['model'] == ('reduced' if kind == 'radial-reduced' else 'full')
    assert cfg['loss'] is (kind != 'radial-reduced')
    assert cfg['raman'] is (kind in ('gradient', 'raman', 'mixture', 'mixture-plasma'))
    assert cfg['kerr'] is (kind not in ('radial-linear', 'full-linear', 'vector-plasma-only'))
    assert cfg['thg'] is ((grid == 'real') != (kind in ('radial-thg', 'vector-plasma-only')))
    assert cfg['preionfrac'] == (.002 if kind == 'vector-preion' else 0.)
    plasma = {'vector-PPT': 'PPT', 'mixture-plasma': True}.get(kind, 'ADK' if kind in PLASMA else False)
    assert cfg['plasma'] == plasma
    assert cfg['energy_scale'] == (.2 if kind == 'mixture-plasma' else 1.)
    if kind.startswith('mixture'):
        assert cfg['gas'] == ['N2', 'H2'] and cfg['pressure'] == [2., 1.]
    else:
        assert cfg['gas'] == ('N2' if kind in ('raman', 'raman-off', 'gradient') else 'Ar')
        assert cfg['pressure'] == 2.
    if cfg['average']:
        assert cfg['modes'] == {'average-TE': 'TE01', 'average-TM': 'TM01', 'average-HE21': 'HE21'}[kind]
    elif kind.startswith('full'):
        assert cfg['modes'] == (['HE21', 'HE22'] if kind == 'full-x' else ['HE21', 'TE01', 'TM01'])
    else:
        assert cfg['modes'] == 2
    vector = kind.startswith('vector-') or kind in ('circular', 'elliptic')
    assert cfg['polarisation'] == (-.6 if kind == 'elliptic' else 'circular' if vector else 'linear')
    assert cfg['full'] is (kind.startswith('full') or cfg['average'])
    assert cfg['components'] == ('x' if kind == 'full-x' else 'xy' if vector or cfg['full'] else 'y')
    variant = 'full' if kind.startswith('full') else 'one' if vector or cfg['average'] else 'two'
    assert cfg['pulse_variant'] == variant
    assert cfg['checked_quadrature'] and cfg['radial_integral_rtol'] == 1e-8


def setup(root):
    cfg = tomllib.loads((root / 'parameters.toml').read_text())
    _check_variant(root.name, cfg)
    radius = 125e-6
    pressure = cfg['pressure']
    if cfg['gradient']:
        def radius(z):
            return 125e-6 * (1 + .08*math.sin(math.pi*z/LENGTH) + .03*(z/LENGTH)**2)
        pressure = (2., 4.)
    gas = cfg['gas']
    kw = BASE | {key: cfg[key] for key in ('modes', 'polarisation', 'envelope', 'thg', 'raman', 'kerr',
                                         'plasma', 'preionfrac', 'model', 'loss', 'locextrap', 'radial_integral_rtol')}
    kw['modal_maxevals'] = 2_000_000  # Match Julia's spatial refinement budget.
    for key in ('modal_components', 'modal_full'):
        if key in cfg:
            kw[key] = cfg[key]
    scale = cfg['energy_scale']
    if cfg['pulse_variant'] == 'one':
        kw['pulses'] = GaussPulse(lambda0=800e-9, tau_fwhm=20e-15, energy=500e-6*scale,
                                  polarisation=cfg['polarisation'])
    elif cfg['pulse_variant'] == 'two':
        kw['pulses'] = [
            GaussPulse(lambda0=800e-9, tau_fwhm=20e-15, energy=400e-6*scale, mode='HE11'),
            SechPulse(lambda0=790e-9, tau_fwhm=17e-15, energy=100e-6*scale, mode='HE12', phi=[.2, 12e-15]),
        ]
    else:
        kw['pulses'] = [GaussPulse(lambda0=800e-9, tau_fwhm=20e-15, energy=500e-6/len(cfg['modes'])*scale,
                                   mode=mode, phi=[.1*(i+1), i*5e-15]) for i, mode in enumerate(cfg['modes'])]
    if cfg['custom']:
        kw['modes'] = [EquivalentMode(MarcatiliMode(radius, gas, pressure, m=m))
                       for m in range(1, cfg['modes']+1)]
        for i, pulse in enumerate(kw['pulses'], 1):
            pulse.options['mode'] = i  # Generic modes use one-based indices.
    return (radius, LENGTH, gas, pressure), kw, cfg


def _fixed_nodes(model, root):
    if isinstance(model, _Capillary):
        return model.rhs
    ndim = 2 if model.space.full else 1
    rule = np.loadtxt(root / 'rule.txt', ndmin=2)
    assert rule.shape == (12**ndim, ndim + 1)
    assert np.all(abs(rule[:, :-1]) < 1) and np.all(rule[:, -1] > 0)
    assert abs(rule[:, -1].sum() - 2**ndim) < 1e-13

    def rhs(z, field):
        model._refresh(z)
        geometry = model.space.at(z)
        half = (geometry.upper[:ndim] - geometry.lower[:ndim])/2
        mid = (geometry.upper[:ndim] + geometry.lower[:ndim])/2
        points = rule[:, :ndim]*half + mid
        if ndim == 1:
            points = np.column_stack((points[:, 0], np.zeros(len(points))))
        matrix = geometry.matrix(points)
        physical = field[None, :, :] @ matrix
        polarized = model.point_response(physical, points, z=z, coordinate_system=geometry.kind)
        projected = polarized @ matrix.transpose(0, 2, 1)
        weight = rule[:, -1]*np.prod(half)
        if geometry.kind == 'polar':
            weight *= points[:, 0] * (1 if model.space.full else 2*math.pi)
        return np.sum(projected*weight[:, None, None], axis=0)

    return rhs


def check_interval(root, model, initial, *, fifth=True, native=None):
    """Replay the linear samples in call order, including repeated dense-output stages."""
    positions = np.loadtxt(root / 'linear-positions.txt')
    assert positions.shape == ((22,) if fifth else (17,))
    assert positions[0] == 0 and positions[-1] == 2*STEP
    samples = readfield(root / 'linear-samples.txt', (initial.size, positions.size))
    if native is not None:
        assert native.native_eligible and not native.variable
        np.testing.assert_array_equal(samples, np.broadcast_to(samples[:, :1], samples.shape))
        native.initial, native.linop = initial.copy(), samples[:, 0].copy()
        interval = native.solve_native(STEP)
    else:
        calls = []

        def recorded(z):
            i = len(calls)
            assert i < positions.size and positions[i] == z, (i, z)
            calls.append(z)
            return samples[:, i].reshape(initial.shape, order='F')

        interval = solve_precon(_fixed_nodes(model, root), recorded, initial, STEP,
                                dt=STEP, min_dt=STEP, max_dt=STEP, rtol=1e-9, atol=1e-12,
                                saveN=7, step_filter=model.window, locextrap=fifth)
        np.testing.assert_array_equal(calls, positions)
    assert interval.metadata['locextrap'] is fifth
    np.testing.assert_array_equal(interval.metadata['accepted_positions'], [STEP, 2*STEP])
    np.testing.assert_allclose(interval.z, np.linspace(0., STEP, 7), rtol=4*np.finfo(float).eps, atol=0)
    if not root.name.startswith('cartesian-'):
        # The Cartesian exporter records only the field for this interval.
        np.testing.assert_array_equal(interval.z, np.loadtxt(root / 'interval-z.txt'))
    error = relative(interval.field, readfield(root / 'interval.txt', (*initial.shape, 7)))
    assert error < 1e-13, (root.name, error)
    return error


def solver_options(root, suffix):
    """Check the Julia schedule and omit explicit solver controls in the default run."""
    controls = tomllib.loads((root / f'{suffix}-controls.toml').read_text())
    default = root.name.startswith('default-') and suffix == 'adaptive'
    settings = tuple(controls[k] for k in ('dt', 'max_dt', 'rtol', 'atol'))
    assert settings == ((1e-4, LENGTH/2, 1e-6, 1e-10) if default else (STEP, STEP, 1e-9, 1e-12))
    if default:
        return {}
    return dict(init_dz=STEP, max_dz=STEP, min_dz=STEP if suffix == 'fixed' else 1e-15,
                rtol=1e-9, atol=1e-12)


def check_trajectory(root, result, suffix, *, average=False, points='python', projection='python'):
    meta = result.metadata
    np.testing.assert_array_equal(result.z, np.loadtxt(root / f'{suffix}-z.txt'))
    assert result.z[0] == 0 and result.z[-1] == LENGTH and np.all(np.diff(result.z) > 0)
    assert result.field.shape == (*read_shape(root), 7)
    assert np.any(result.field[..., -1])
    assert meta['locextrap'] is (not root.name.startswith('radial-fourth-'))
    accepted = meta['accepted_positions']
    assert accepted.shape == (meta['accepted_steps'],) and meta['rejected_steps'] >= 0
    assert np.all(np.isfinite(accepted)) and np.all(np.diff(accepted) > 0)
    assert 0 < accepted[0] and accepted[-1] > LENGTH
    if not root.name.startswith('cartesian-'):
        endpoints = np.loadtxt(root / f'{suffix}-accepted.txt', ndmin=1)
        controls = tomllib.loads((root / f'{suffix}-controls.toml').read_text())
        assert endpoints.shape == (controls['accepted'],) and controls['rejected'] >= 0
        assert 0 < endpoints[0] and np.all(np.diff(endpoints) > 0)
        assert np.isfinite(endpoints[-1]) and endpoints[-1] > LENGTH
        if suffix == 'fixed' or root.name.startswith('default-'):
            np.testing.assert_array_equal(accepted, endpoints)
            assert meta['rejected_steps'] == controls['rejected'] == 0
    if not average:
        assert meta['backend'] == 'python' and meta['stepper'] == 'rust-precon'
        assert meta['rhs'] == 'python' and meta['fft'] == 'numpy'
        assert meta['point_evaluator'] == points and meta['modal_projection'] == projection
        assert meta['point_fft'] == ('rustfft/realfft' if points == 'rust' else 'numpy')
        assert meta['quadrature'] == ('gk21-scipy' if projection == 'rust' else 'scipy')
        assert meta['quadrature_error_norm'] == 'global-l2'
        assert meta['quadrature_evaluations'] >= meta['quadrature_rhs_calls'] > 0
        assert 0 <= meta['max_quadrature_error_ratio'] <= 1.
    error = relative(result.field, readfield(root / f'{suffix}.txt', result.field.shape))
    assert error < 1e-6, (root.name, suffix, error)
    return error


def read_shape(root):
    return tuple(tomllib.loads((root / 'parameters.toml').read_text())['field_shape'])
