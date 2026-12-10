from __future__ import annotations

import json
import math

import numpy as np
import plotly.graph_objects as go
import plotly.io as pio

from abi_sauce.plotly_payload import trace_dict


def test_trace_dict_converts_arrays_by_content() -> None:
    trace = trace_dict(
        "scattergl",
        x=[1, 2, 3],
        y=[0.5, None, 2.25],
        hover=[0.1, 0.2],
        text=["A", "C", None],
        customdata=[[1, "a", None], [2, "b", 3.5]],
        marker={"color": ["red", "blue"], "size": 4},
        flags=[True, False],
        ragged=[[1], [1, 2]],
        empty=[],
    )

    assert trace["type"] == "scattergl"
    assert trace["x"].dtype == np.int16
    assert trace["x"].tolist() == [1, 2, 3]
    assert trace["y"].dtype == np.float32
    assert trace["y"][0] == 0.5 and math.isnan(trace["y"][1])
    assert trace["hover"].dtype == np.float64
    assert trace["text"].dtype == object
    assert trace["customdata"].shape == (2, 3)
    assert trace["marker"]["color"].tolist() == ["red", "blue"]
    assert trace["marker"]["size"] == 4
    assert trace["flags"] == [True, False]
    assert trace["ragged"] == [[1], [1, 2]]
    assert trace["empty"] == []


def test_trace_dict_widens_integers_that_do_not_fit_int16() -> None:
    assert trace_dict("bar", x=[0, 40_000])["x"].dtype == np.int32
    assert trace_dict("bar", x=[0, 2**40])["x"].dtype == np.float64


def _decoded(value):
    if isinstance(value, dict) and "bdata" in value:
        import base64

        array = np.frombuffer(base64.b64decode(value["bdata"]), dtype=value["dtype"])
        if "shape" in value:
            array = array.reshape([int(part) for part in value["shape"].split(",")])
        return _decoded(array.tolist())
    if isinstance(value, dict):
        return {key: _decoded(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_decoded(item) for item in value]
    if isinstance(value, float) and math.isnan(value):
        return None
    return value


def test_trace_dict_figure_serializes_to_the_same_values_as_plain_lists() -> None:
    properties = {
        "x": [0.5, 1.5, None, 2.5],
        "y": [10, 20, 30, 40],
        "text": ["A", "C", "G", "T"],
        "customdata": [[1, "A"], [2, "C"], [3, "G"], [4, "T"]],
        "marker": {"color": ["green", "blue", "black", "red"]},
        "mode": "markers+text",
    }
    plain = go.Figure()
    plain.add_trace(go.Scattergl(**properties))
    fast = go.Figure()
    fast.add_trace(trace_dict("scattergl", **properties))

    assert _decoded(json.loads(pio.to_json(fast))) == _decoded(
        json.loads(pio.to_json(plain))
    )
