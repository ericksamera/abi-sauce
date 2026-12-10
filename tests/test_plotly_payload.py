from __future__ import annotations

import json
import math

import numpy as np
import plotly.graph_objects as go
import plotly.io as pio

from abi_sauce.plotly_payload import background_bar_trace, trace_dict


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


def _expand(trace, unit):
    """Expand merged bars back into unit-width cells: (center, colour)."""
    cells = []
    for center, width, color in zip(
        trace["x"].tolist(),
        trace["width"].tolist(),
        trace["marker"]["color"].tolist(),
        strict=True,
    ):
        count = round(width / unit)
        left = center - width / 2.0
        cells += [(left + unit * (index + 0.5), color) for index in range(count)]
    return cells


def test_background_bar_trace_merges_touching_cells_of_one_colour() -> None:
    x_values = [0.5, 1.5, 2.5, 3.5, 4.5, 7.5, 8.5, 9.5]
    colors = ["a", "a", "b", "b", "a", "a", "a", "c"]

    trace = background_bar_trace(
        x_values=x_values,
        y_base=2.0,
        height=0.9,
        width=1.0,
        colors=colors,
        name="row background",
    )

    # runs: a[0-2) b[2-4) a[4-5) | gap | a[7-9) c[9-10)
    assert trace["x"].tolist() == [1.0, 3.0, 4.5, 8.0, 9.5]
    assert trace["width"].tolist() == [2.0, 2.0, 1.0, 2.0, 1.0]
    assert trace["marker"]["color"].tolist() == ["a", "b", "a", "a", "c"]
    assert trace["base"].tolist() == [2.0] * 5
    assert trace["y"].tolist() == [0.9] * 5
    assert _expand(trace, 1.0) == list(zip(x_values, colors, strict=True))
    assert trace["hoverinfo"] == "skip"
    assert trace["name"] == "row background"


def test_background_bar_trace_handles_fractional_cell_widths() -> None:
    width = 0.7
    x_values = [width * (index + 0.5) for index in range(6)]
    colors = ["a", "a", "a", "b", "b", "a"]

    trace = background_bar_trace(
        x_values=x_values,
        y_base=0.0,
        height=1.0,
        width=width,
        colors=colors,
        name="band",
    )

    assert trace["marker"]["color"].tolist() == ["a", "b", "a"]
    expanded = _expand(trace, width)
    assert [color for _, color in expanded] == colors
    assert all(
        abs(center - expected) < 1e-9
        for (center, _), expected in zip(expanded, x_values, strict=True)
    )
