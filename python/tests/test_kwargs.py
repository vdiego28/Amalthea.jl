"""Exercise the real keyword translator with a distinguishable fake Symbol."""
import pytest

from amalthea._kwargs import translate_kwargs


@pytest.mark.parametrize("canonical,aliases", [
    ("λ0", ("lambda0", "lam0", "wavelength")),
    ("λlims", ("lambda_lims", "lam_lims", "wavelength_lims")),
    ("τfwhm", ("tau_fwhm", "tfwhm", "duration")),
    ("τw", ("tau_w", "tw")),
    ("ϕ", ("phi", "phase")),
    ("δt", ("delta_t", "dt")),
    ("Δλ", ("delta_lambda", "dlambda")),
])
def test_translate_kwargs_basic(backend, canonical, aliases):
    for alias in aliases:
        assert translate_kwargs({alias: 10e-15, "energy": 1.0}) == {canonical: 10e-15, "energy": 1.0}


@pytest.mark.parametrize("name", ["gas", "model", "pulseshape", "polarisation", "plasma", "ramanmodel", "modes"])
def test_translate_kwargs_symbol(backend, name):
    assert translate_kwargs({name: "He", "filename": "He"}) == {name: ("Symbol", "He"), "filename": "He"}


@pytest.mark.parametrize("modes", [["HE11", "HE12", 3], ("HE11", "HE12", 3)])
def test_translate_kwargs_modes(backend, modes):
    assert translate_kwargs({"modes": modes}) == {"modes": (("Symbol", "HE11"), ("Symbol", "HE12"), 3)}


@pytest.mark.parametrize("first,second", [("lambda0", "λ0"), ("λ0", "lambda0"), ("duration", "tau_fwhm")])
def test_translate_kwargs_duplicate(backend, first, second):
    with pytest.raises(ValueError, match="Duplicate kwarg"):
        translate_kwargs({first: 1.0, second: 2.0})
