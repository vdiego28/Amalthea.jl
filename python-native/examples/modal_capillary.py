"""Two-mode transfer and a circularly polarized carrier pulse."""
import numpy as np

from amalthea_native import GaussPulse, SechPulse, prop_capillary


options = dict(lambda0=800e-9, lambda_lims=(200e-9, 1700e-9), trange=100e-15,
               plasma=False, raman=False, saveN=7, init_dz=2.5e-6, max_dz=2.5e-6)
args = (125e-6, 1e-5, 'Ar', 2.)
pulses = [GaussPulse(lambda0=800e-9, tau_fwhm=20e-15, energy=400e-6, mode='HE11'),
          SechPulse(lambda0=790e-9, tau_fwhm=17e-15, energy=100e-6,
                    mode='HE12', phi=[.2, 12e-15])]
result = prop_capillary(*args, modes=2, pulses=pulses, envelope=True, **options)
assert result.field.shape == (result.grid.omega.size, 2, 7)
assert result.metadata['modal_projection'] == 'rust'
initial = result.field[:, :, 0]
assert np.all(np.linalg.norm(initial, axis=0) > 0)
assert np.linalg.norm(result.field[:, :, -1] - initial) / np.linalg.norm(initial) > 1e-5

# Launch only HE11 so any signal in HE12 must have crossed modes.
single = options | dict(modes=2, pulses=pulses[:1], envelope=True)
linear = prop_capillary(*args, **single, kerr=False)
coupled = prop_capillary(*args, **single)
assert not np.any(linear.field[:, 1, :]) and not np.any(coupled.field[:, 1, 0])
transfer = np.linalg.norm(coupled.field[:, 1, -1]) / np.linalg.norm(coupled.field[:, 0, 0])
assert transfer > 1e-5
print(f'Two-mode envelope {result.field.shape}, relative HE12 amplitude {transfer:.3e}')

polarized = prop_capillary(*args, modes='HE11', envelope=False, polarisation='circular',
                           tau_fwhm=20e-15, energy=100e-6, **options)
assert polarized.temporal_field().shape == (polarized.grid.t.size, 2, 7)
assert np.all(np.isfinite(polarized.field))
x, y = polarized.field[:, :, 0].T
# Finite carrier pulses have a small negative-frequency tail.
assert np.linalg.norm(y + 1j*x) / np.linalg.norm(x) < 1e-6
print('Circular carrier', polarized.field.shape, polarized.metadata['backend_reason'])
