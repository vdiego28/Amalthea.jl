"""Numerical comparisons and independent references for installed-wheel tests."""
import os
from pathlib import Path

import numpy as np
import pytest


def oracle_root(family):
    """Skip an unconfigured local reference, fail an invalid supplied one."""
    key = f"AMALTHEA_{family}_ORACLE"
    location = os.environ.get(key)
    if location is None:
        pytest.skip(f"Set {key} to the exported Julia {family} fixtures")
    root = Path(location)
    if not location.strip() or not root.is_dir() or not any(root.iterdir()):
        pytest.fail(f"{key} must point to a nonempty directory, got {location!r}")
    return root


def relative(actual, reference):
    """L2 relative error, with exact agreement required for a zero reference."""
    a, b = np.asarray(actual), np.asarray(reference)
    assert a.shape == b.shape, f"shape mismatch {a.shape} vs {b.shape}"
    assert a.size, "empty comparison"
    assert np.isfinite(a).all() and np.isfinite(b).all(), "nonfinite comparison"
    # Scaling first prevents squaring large or tiny fields in the norm.
    scale = max(np.max(np.abs(b.real)), np.max(np.abs(b.imag)))
    if scale == 0:
        assert not np.any(a), "nonzero result against zero reference"
        return 0.0
    error = np.linalg.norm((a - b) / scale) / np.linalg.norm(b / scale)
    assert np.isfinite(error), "nonfinite relative error"
    return float(error)


def complex_field(path):
    """Read the Julia hcat(real.(field), imag.(field)) representation."""
    data = np.loadtxt(path, ndmin=2)
    assert data.size and data.shape[1] % 2 == 0, f"invalid field columns in {path}"
    assert np.isfinite(data).all(), f"nonfinite field in {path}"
    real, imag = np.hsplit(data, 2)
    return real + 1j * imag


def readfield(path, shape):
    """Read Julia hcat(real.(vec(field)), imag.(vec(field))) in column order."""
    data = np.loadtxt(path, ndmin=2)
    assert data.shape == (np.prod(shape), 2), f"unexpected field dimensions in {path}"
    assert np.isfinite(data).all() and data.size, f"invalid field in {path}"
    return (data[:, 0] + 1j * data[:, 1]).reshape(shape, order='F')


def gnlse_inputs():
    """Give each module its own mutable keyword and dispersion inputs."""
    return (dict(lambda0=800e-9, lambda_lims=(550e-9, 1700e-9), trange=400e-15,
                 tau_fwhm=20e-15, power=2000., saveN=7),
            [0., 0., -20e-27, 50e-42])


def check_scalar_backend(result, backend, *, requested=None):
    """Verify the constant mode-average dispatch and complete save sequence."""
    meta = result.metadata
    assert meta['requested_backend'] == (requested or backend)
    assert meta['backend'] == backend
    paths = {'native': ('rust-resident', 'rust', 'rustfft/realfft'),
             'python': ('rust-precon', 'python', 'numpy')}
    assert (meta['stepper'], meta['rhs'], meta['fft']) == paths[backend]
    assert result.field.shape == (result.grid.omega.size, result.z.size)
    assert result.z[0] == 0 and np.all(np.diff(result.z) > 0)
    assert result.z[-1] == result.grid.zmax
    accepted = meta['accepted_positions']
    assert accepted.shape == (meta['accepted_steps'],)
    assert np.isfinite(accepted).all() and np.all(np.diff(accepted) > 0)
    assert accepted[0] > 0 and accepted[-1] > result.z[-1]
    assert meta['rejected_steps'] >= 0
