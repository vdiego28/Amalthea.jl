"""Real (non-mocked) integration tests for the amalthea Python bindings.

These tests boot real Julia via juliacall, load the actual Amalthea
package, and call into the real Rust-accelerated backend -- unlike the
unit tests, which replace the Julia boundary (see conftest.py).

They are skip-guarded, not hard failures, when the prerequisites aren't
available: `cargo build --release` in amalthea/ has not been run, or
Julia/Amalthea can't be loaded (e.g. no Julia on PATH). Run with:

    pytest python/tests/                          # everything, incl. these
    pytest -m "not integration" python/tests/      # fast loop, skips these
    pytest -m integration python/tests/            # only these

Set `AMALTHEA_REQUIRE_INTEGRATION=1` (the CI job does) to turn those skips
into failures — see `_unavailable`.
"""
import os
import sys

import numpy as np
import pytest

pytestmark = pytest.mark.integration

_REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def _rust_lib_path():
    if sys.platform == "darwin":
        name = "libamalthea.dylib"
    elif os.name == "nt":
        name = "amalthea.dll"
    else:
        name = "libamalthea.so"
    return os.path.join(_REPO_ROOT, "amalthea", "target", "release", name)


def _unavailable(reason):
    """Skip because a prerequisite is missing — unless it isn't allowed to be.

    A bare `pytest.skip` here is a silent-green hazard: these are the only
    tests that load the real backend, so *any* reason they can't (including
    "the library loads but its FFI symbols don't match this source tree") gets
    reported as a skip and the suite passes. That is not hypothetical — on
    2026-07-25 the python-test CI job spent 263 s booting Julia, hit
    `undefined symbol: native_compute_extra_stages` from a stale prebuilt
    library, skipped all four tests and reported success while every other CI
    job failed on that exact error.

    So: an environment that promises a working backend (CI builds the Rust
    library and installs Julia before invoking pytest) sets
    `AMALTHEA_REQUIRE_INTEGRATION=1`, and there an unavailable backend is a
    failure. A local `pytest python/tests/` without Julia still skips.
    """
    if os.environ.get("AMALTHEA_REQUIRE_INTEGRATION", "") == "1":
        pytest.fail(
            f"{reason}\n\nThis is a failure rather than a skip because "
            "AMALTHEA_REQUIRE_INTEGRATION=1: this environment is supposed to "
            "provide a working Julia + Rust backend, so 'unavailable' means "
            "something is broken, not absent."
        )
    pytest.skip(reason)


@pytest.fixture(scope="module")
def real_amalthea():
    if not os.path.isfile(_rust_lib_path()):
        _unavailable(
            "Rust shared library not built; run `cargo build --release` "
            "in amalthea/ first."
        )
    try:
        import amalthea
        jl, _ = amalthea.get_julia()
    except Exception as e:
        _unavailable(
            f"Could not boot Julia/Amalthea: {e!r}. See python/README.md's "
            "Install section."
        )
    assert os.path.samefile(jl.seval("pathof(Amalthea)"), os.path.join(_REPO_ROOT, "src", "Amalthea.jl"))
    assert os.path.samefile(jl.seval("Amalthea.RK45._LIBAMALTHEA_RK45"), _rust_lib_path())
    return amalthea


@pytest.fixture(autouse=True)
def native_backend(real_amalthea, monkeypatch):
    monkeypatch.setenv("AMALTHEA_USE_RUST_NATIVE", "1")
    monkeypatch.setenv("AMALTHEA_NATIVE_GPU", "off")
    jl, _ = real_amalthea.get_julia()
    jl.seval("Amalthea.RK45._LAST_STEPPER_TYPE[] = nothing")


def assert_trajectory(api, out):
    jl, _ = api.get_julia()
    assert jl.seval("Amalthea.RK45._LAST_STEPPER_TYPE[] <: Amalthea.RK45.RustNativeStepper")
    assert "Eω" in out
    field = out["Eω"]
    assert isinstance(field, np.ndarray)
    assert field.ndim == 2 and field.shape[1] == 5
    assert field.dtype == np.complex128
    assert np.isfinite(field).all()
    initial = np.linalg.norm(field[:, 0])
    assert initial > 0
    assert np.linalg.norm(field[:, -1] - field[:, 0]) > 1e-8 * initial
    np.testing.assert_allclose(out["z"], np.linspace(0, 0.001, 5), rtol=0, atol=1e-12)
    return field


def capillary(api, **kwargs):
    return api.prop_capillary(
        75e-6, 0.001, "Ne", 1.5,
        trange=1e-12, lambda_lims=(150e-9, 4e-6),
        lambda0=800e-9, tfwhm=6e-15, energy=100e-6,
        shotnoise=False, saveN=5, **kwargs,
    )


def test_prop_capillary_real(real_amalthea):
    out = capillary(real_amalthea)
    expected_keys = {
        "simulation_type", "meta", "Eω", "prop_capillary_args", "grid",
        "stats", "z",
    }
    assert expected_keys <= set(out.keys())

    field = assert_trajectory(real_amalthea, out)
    assert field.shape == (4097, 5)
    meta = out["meta"]
    assert "git_commit" in meta.keys()


def test_prop_gnlse_real(real_amalthea):
    gamma = 0.1
    flength = 0.001
    betas = (0.0, 0.0, -1e-26)
    out = real_amalthea.prop_gnlse(
        gamma, flength, betas,
        lambda0=835e-9, tau_fwhm=100e-15, energy=1e-12,
        lambda_lims=(450e-9, 2000e-9), trange=4e-12,
        raman=True, shock=True, shotnoise=False, saveN=5,
    )
    assert_trajectory(real_amalthea, out)


def test_prop_capillary_invalid_gas_raises(real_amalthea):
    from juliacall import JuliaError
    with pytest.raises(JuliaError, match=r"Unknown (?:gas|material) NotARealGas"):
        real_amalthea.prop_capillary(
            75e-6, 0.001, "NotARealGas", 1.5,
            trange=1e-12, lambda_lims=(150e-9, 4e-6),
            lambda0=800e-9, tfwhm=6e-15, energy=100e-6,
        )


def test_prop_capillary_hdf5_output(real_amalthea, tmp_path):
    fpath = str(tmp_path / "out.h5")
    out = capillary(real_amalthea, filepath=fpath)
    assert os.path.isfile(fpath)
    field = assert_trajectory(real_amalthea, out)
    assert field.shape == (4097, 5)
    from juliacall import Main as jl
    reopened = real_amalthea.LunaOutput(jl.Amalthea.Output.HDF5Output(fpath))
    np.testing.assert_array_equal(reopened["Eω"], field)
    reference = capillary(real_amalthea)["Eω"]
    assert np.linalg.norm(field - reference) < 1e-6 * np.linalg.norm(reference)
    # Exercises LunaOutput.keys()'s HDF5Output branch, which re-opens the
    # file read-only -- otherwise uncovered anywhere in the test suite.
    assert "Eω" in out.keys()
