# Hollow-core capillary self-compression -- same parameters as the
# Amalthea Python README quickstart, run through the amalthea package.
#
# 75 um capillary radius, 1 mm fibre length, Ne at 1.5 bar,
# 800 nm / 6 fs / 100 uJ input pulse, 5 saved propagation steps.

import numpy as np

import amalthea

out = amalthea.prop_capillary(
    75e-6, 0.001, "Ne", 1.5,
    trange=1e-12, lambda_lims=(150e-9, 4e-6),
    lambda0=800e-9, tfwhm=6e-15, energy=100e-6,
    saveN=5, shotnoise=False,
)

field, z = out["Eω"], out["z"]
np.testing.assert_allclose(z, np.linspace(0, 0.001, 5), rtol=0, atol=1e-12)
assert field.ndim == 2 and field.shape[1] == len(z)
assert np.iscomplexobj(field) and np.isfinite(field).all()
initial_norm = np.linalg.norm(field[:, 0])
assert initial_norm > 0 and np.linalg.norm(field[:, -1] - field[:, 0]) > 1e-6 * initial_norm

print("keys:", out.keys())
print("Eω shape/dtype:", field.shape, field.dtype)
print("z:", z)

# amalthea can't plot through the Python bridge (see python/README.md's
# "Known limitation" section) -- save the arrays instead and plot with
# matplotlib/whatever you like on the Python side.
np.savez("capillary_selfcompression.npz", Eω=field, z=z)
print("Saved capillary_selfcompression.npz")
