"""Lazy bridge initialization with no Julia process or project writes."""
import os
import sys
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import pytest

from amalthea import _julia


@pytest.mark.parametrize("configured", [False, True])
def test_load_local_package_once(monkeypatch, configured):
    pkg, main = Mock(), Mock()
    monkeypatch.setitem(sys.modules, "juliapkg", pkg)
    monkeypatch.setitem(sys.modules, "juliacall", SimpleNamespace(Main=main))
    monkeypatch.setattr(_julia, "_jl", None)
    monkeypatch.setattr(_julia, "Amalthea", None)
    monkeypatch.setenv("JULIA", "fallback-julia")
    # Track the variable even when the wrapper assigns it for the first time.
    monkeypatch.setenv("PYTHON_JULIAPKG_JULIA", "selected-julia" if configured else "")

    for _ in range(2):
        assert _julia.get_julia() == (main, main.Amalthea)
    assert os.environ["PYTHON_JULIAPKG_JULIA"] == ("selected-julia" if configured else "fallback-julia")
    pkg.require_julia.assert_called_once_with("1.10")
    pkg.add.assert_called_once_with(
        "Amalthea", uuid="2a0a82e6-4dc7-4219-a2c1-d2369ab6895d", dev=True,
        path=str(Path(__file__).resolve().parents[2]),
    )
    main.seval.assert_called_once_with("using Amalthea")
