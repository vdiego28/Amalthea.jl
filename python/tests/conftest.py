"""Unit tests opt in to a fresh Julia boundary. Integration uses the real one."""
from unittest.mock import Mock

import pytest

import amalthea


@pytest.fixture
def backend(monkeypatch):
    julia = Mock()
    julia.Symbol.side_effect = lambda name: ("Symbol", name)
    engine = Mock(spec=["prop_capillary", "prop_gnlse"])

    def get_julia():
        return julia, engine

    for module in (amalthea, amalthea._julia, amalthea._kwargs):
        monkeypatch.setattr(module, "get_julia", get_julia)
    return julia, engine
