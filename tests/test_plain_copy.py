"""``deep_copy`` returns what ``copy.deepcopy`` returns, faster for JSON data."""

import copy
from collections import OrderedDict

import numpy as np

from peritheos import get_eos_record_document, get_material_document
from peritheos._plain_copy import deep_copy


def _containers(value, found=None):
    found = [] if found is None else found
    if isinstance(value, (dict, list)):
        found.append(value)
        for item in value.values() if isinstance(value, dict) else value:
            _containers(item, found)
    return found


def test_json_documents_are_equal_and_fully_independent():
    document = get_material_document("gold", format_version=None)
    copied = deep_copy(document)
    assert copied == document == copy.deepcopy(document)
    assert list(copied) == list(document)
    originals = {id(item) for item in _containers(document)}
    assert not originals & {id(item) for item in _containers(copied)}


def test_shared_and_cyclic_references_match_copy_deepcopy():
    shared = {"a": [1, 2.5, None, True]}
    value = {"x": shared, "y": [shared, shared["a"]]}
    value["self"] = value
    for result in (deep_copy(value), copy.deepcopy(value)):
        assert result["self"] is result
        assert result["x"] is result["y"][0]
        assert result["x"]["a"] is result["y"][1]
        assert result["x"] is not shared


def test_other_types_go_through_copy_deepcopy_with_the_same_memo():
    calls = []

    class Tracked:
        def __deepcopy__(self, memo):
            calls.append(memo)
            return "copied"

    inner = [1.0]
    array = np.array([1.0, 2.0])
    value = {
        "tracked": Tracked(),
        "array": array,
        "number": np.float64(3.0),
        "tuple": (inner, "s"),
        "ordered": OrderedDict(a=inner),
        "list": inner,
        3: "non-string key",
    }
    result = deep_copy(value)
    assert result["tracked"] == "copied" and len(calls) == 1
    assert isinstance(calls[0], dict)
    assert np.array_equal(result["array"], array) and result["array"] is not array
    assert type(result["number"]) is np.float64
    assert type(result["ordered"]) is OrderedDict
    # One copy of ``inner`` everywhere, as copy.deepcopy gives.
    assert result["tuple"][0] is result["list"] is result["ordered"]["a"]
    assert result["list"] is not inner
    assert result[3] == "non-string key"
    assert deep_copy("text") == "text" and deep_copy(None) is None


def test_two_callers_never_share_document_state():
    for load in (
        lambda: get_material_document("mgo"),
        lambda: get_material_document("mgo", format_version=None),
        lambda: get_material_document("mgo", format_version=4, include_audit=False),
        lambda: get_eos_record_document("mgo_b1_tange_2009_vinet"),
    ):
        first, second = load(), load()
        pristine = copy.deepcopy(second)
        for container in _containers(first):
            if isinstance(container, dict):
                container["mutated"] = True
            else:
                container.append("mutated")
        assert second == pristine == load()
