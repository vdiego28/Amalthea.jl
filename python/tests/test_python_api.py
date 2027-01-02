"""Verify the call crossing the Julia boundary for both keyword spellings."""
from unittest.mock import sentinel

import pytest

import amalthea


@pytest.mark.parametrize("entry", ["capillary", "gnlse"])
@pytest.mark.parametrize("spelling", ["ascii", "unicode"])
def test_forwarding(backend, entry, spelling):
    jl, engine = backend
    canonical = dict(λ0=800e-9, τfwhm=10e-15, λlims=(200e-9, 4e-6))
    kwargs = canonical if spelling == "unicode" else dict(
        lambda0=800e-9, tau_fwhm=10e-15, lambda_lims=(200e-9, 4e-6),
    )
    options = dict(energy=1e-12, trange=400e-15, shotnoise=False)
    if entry == "capillary":
        args = (100e-6, 0.1, "He", [0.0, 1.0])
        expected = (100e-6, 0.1, ("Symbol", "He"), (0.0, 1.0))
        simulate, called = amalthea.prop_capillary, engine.prop_capillary
    else:
        args = (0.1, 0.001, [0.0, 0.0, -1e-26])
        expected = (0.1, 0.001, (0.0, 0.0, -1e-26))
        options.update(raman=True, shock=True, saveN=11)
        simulate, called = amalthea.prop_gnlse, engine.prop_gnlse

    result = simulate(*args, **kwargs, **options)
    called.assert_called_once_with(*expected, **canonical, **options)
    assert isinstance(result, amalthea.LunaOutput)
    assert result._jl_output is called.return_value
    if entry == "capillary":
        jl.Symbol.assert_called_once_with("He")
    else:
        jl.Symbol.assert_not_called()


@pytest.mark.parametrize("entry,args", [
    ("prop_capillary", (100e-6, 0.1, sentinel.gas, 1.0)),
    ("prop_gnlse", (0.1, 0.001, sentinel.betas)),
])
def test_no_conversion(backend, entry, args):
    jl, engine = backend
    result = getattr(amalthea, entry)(*args)
    jl.Symbol.assert_not_called()
    called = getattr(engine, entry)
    called.assert_called_once_with(*args)
    assert result._jl_output is called.return_value


@pytest.mark.parametrize("entry,args", [
    ("prop_capillary", (100e-6, 0.1, "He", 1.0)),
    ("prop_gnlse", (0.1, 0.001, (0.0, 0.0, -1e-26))),
])
def test_duplicate_kwargs(backend, entry, args):
    _, engine = backend
    with pytest.raises(ValueError, match="Duplicate kwarg"):
        getattr(amalthea, entry)(*args, lambda0=800e-9, λ0=800e-9)
    getattr(engine, entry).assert_not_called()
