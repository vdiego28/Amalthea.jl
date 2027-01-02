"""Dispatch on Julia type sentinels without initializing Julia."""
from operator import attrgetter
from unittest.mock import MagicMock

import numpy as np
import pytest

from amalthea.output import LunaOutput


def julia_type(backend, path):
    jl, _ = backend
    target = attrgetter(path)(jl) if path else None
    jl.isa.side_effect = lambda val, typ: typ is target
    return jl


def test_luna_output_getitem_keyerror(backend):
    raw = MagicMock()
    cause = RuntimeError("Key not found in Julia")
    raw.__getitem__.side_effect = cause
    with pytest.raises(KeyError) as error:
        LunaOutput(raw)["missing"]
    assert error.value.args == ("missing",)
    assert error.value.__cause__ is cause


@pytest.mark.parametrize("type_name", [
    "Dict", "Amalthea.Output.AbstractOutput", "Amalthea.Output.HDF5.Group", "Amalthea.Output.HDF5.File",
])
def test_nested_wrapping_and_membership(backend, type_name):
    jl = julia_type(backend, type_name)
    raw = MagicMock()
    child = LunaOutput(raw)["nested"]
    assert isinstance(child, LunaOutput)
    assert child._jl_output is raw.__getitem__.return_value
    jl.haskey.side_effect = [True, False]
    assert "key" in child
    assert "missing" not in child
    jl.haskey.assert_called_with(child._jl_output, "missing")


def test_array_conversion(backend):
    julia_type(backend, "AbstractArray")
    raw = {"Eω": [[1j, 2j], [3.0, 4.0]]}
    value = LunaOutput(raw)["Eω"]
    assert isinstance(value, np.ndarray)
    np.testing.assert_array_equal(value, raw["Eω"])


@pytest.mark.parametrize("type_name", ["Dict", "Amalthea.Output.MemoryOutput", "Amalthea.Output.AbstractOutput"])
def test_keys(backend, type_name):
    julia_type(backend, type_name)
    raw = MagicMock()
    data = raw if type_name == "Dict" else raw.data
    data.keys.return_value = ["Eω", "z"]
    assert LunaOutput(raw).keys() == ["Eω", "z"]


@pytest.mark.parametrize("kind", ["Group", "File"])
def test_open_hdf5_keys_do_not_close_borrowed_handle(backend, kind):
    jl = julia_type(backend, "Amalthea.Output.HDF5." + kind)
    raw = MagicMock()
    jl.keys.return_value = ["Eω", "z"]
    assert LunaOutput(raw).keys() == ["Eω", "z"]
    jl.keys.assert_called_once_with(raw)
    jl.close.assert_not_called()


@pytest.mark.parametrize("fail", [False, True])
def test_luna_output_keys_hdf5output_branch_closes_file(backend, fail):
    jl = julia_type(backend, "Amalthea.Output.HDF5Output")
    raw = MagicMock(fpath="fake.h5")
    open_file = jl.Amalthea.Output.HDF5.h5open
    if fail:
        jl.keys.side_effect = RuntimeError("read failed")
        with pytest.raises(RuntimeError, match="read failed"):
            LunaOutput(raw).keys()
    else:
        jl.keys.return_value = ["Eω", "z"]
        assert LunaOutput(raw).keys() == ["Eω", "z"]
    open_file.assert_called_once_with("fake.h5", "r")
    jl.keys.assert_called_once_with(open_file.return_value)
    jl.close.assert_called_once_with(open_file.return_value)


def test_unrecognized_type(backend):
    jl = julia_type(backend, None)
    output = LunaOutput({"k": 42})
    assert output["k"] == 42
    assert output.keys() == []
    assert "k" not in output
    jl.haskey.assert_not_called()
