"""Build Plotly trace payloads that skip Plotly's slow per-element validation.

Plotly validates plain Python lists element by element (recursively, and twice when
a ``go.Scatter(...)`` object is passed to ``Figure.add_trace``, which rebuilds it).
For the per-base figures in abi-sauce that means millions of validator calls per
render. NumPy arrays take Plotly's array fast path, and passing a plain dict to
``add_trace`` validates the trace once.

``trace_dict`` keeps the trace structure and values the same; only the container
types change:

* integer sequences become ``int16``/``int32`` arrays (the narrowest that fits);
* other numeric sequences (``None`` allowed) become ``float64`` arrays (``float32``
  when that is exactly lossless), with
  ``None`` as ``NaN``, which Plotly renders as a gap just like ``None``;
* text and mixed sequences become 1-D ``object`` arrays;
* sequences of equal-length rows (e.g. ``customdata``) become 2-D ``object``
  arrays;
* nested dicts (``marker``, ``line``, ``textfont``) are converted recursively.

Booleans, scalars, and ragged sequences are passed through unchanged.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from numbers import Integral, Real
from typing import Any

import numpy as np


def trace_dict(trace_type: str, **properties: Any) -> dict[str, Any]:
    """Return a Plotly trace spec of ``trace_type`` with array data as NumPy."""
    return {"type": trace_type, **_convert_mapping(properties)}


def background_bar_trace(
    *,
    x_values: Sequence[float],
    y_base: float,
    height: float,
    width: float,
    colors: Sequence[str],
    name: str,
) -> dict[str, Any]:
    """Return one hover-less bar trace that shades equal-width cells by colour.

    Adjacent cells that share a colour are drawn as one bar covering the same
    span. That draws the same shading with far fewer bars: an alignment view has
    one cell per column, mostly in long same-coloured runs. It also avoids a
    per-cell colour check in Plotly and a per-cell SVG rect in the browser.
    """
    centers, widths, run_colors = _merge_adjacent_cells(
        x_values,
        width=width,
        colors=colors,
    )
    return trace_dict(
        "bar",
        x=centers,
        y=[height] * len(centers),
        base=[y_base] * len(centers),
        width=widths,
        name=name,
        showlegend=False,
        marker={"color": run_colors, "line": {"width": 0}},
        hoverinfo="skip",
        hovertemplate=None,
    )


def _merge_adjacent_cells(
    x_values: Sequence[float],
    *,
    width: float,
    colors: Sequence[str],
) -> tuple[list[float], list[float], list[str]]:
    """Merge runs of touching, same-coloured cells centred at ``x_values``."""
    half_width = width / 2.0
    tolerance = 1e-9 * max(1.0, abs(width))
    centers: list[float] = []
    widths: list[float] = []
    run_colors: list[str] = []
    run_left = run_right = 0.0
    run_color: str | None = None

    for center, color in zip(x_values, colors, strict=True):
        left = center - half_width
        right = center + half_width
        if (
            run_color is not None
            and color == run_color
            and abs(left - run_right) <= tolerance
        ):
            run_right = right
            continue
        if run_color is not None:
            centers.append((run_left + run_right) / 2.0)
            widths.append(run_right - run_left)
            run_colors.append(run_color)
        run_left, run_right, run_color = left, right, color

    if run_color is not None:
        centers.append((run_left + run_right) / 2.0)
        widths.append(run_right - run_left)
        run_colors.append(run_color)
    return centers, widths, run_colors


def _convert_mapping(properties: Mapping[str, Any]) -> dict[str, Any]:
    return {key: _convert_value(value) for key, value in properties.items()}


def _convert_value(value: Any) -> Any:
    if isinstance(value, Mapping):
        return _convert_mapping(value)
    if isinstance(value, (list, tuple)):
        return _convert_sequence(value)
    return value


def _convert_sequence(values: Sequence[Any]) -> Any:
    if not values:
        return values
    # Classify by the distinct element types (one C-level pass) rather than
    # running isinstance checks against the numbers ABCs per element.
    element_types = set(map(type, values))
    if all(_is_integer_type(element_type) for element_type in element_types):
        return _integer_array(values)
    if all(
        element_type is _NONE_TYPE or _is_real_type(element_type)
        for element_type in element_types
    ):
        # NumPy maps None to NaN for float arrays.
        return _float_array(np.array(values, dtype=np.float64))
    if all(issubclass(element_type, (list, tuple)) for element_type in element_types):
        row_lengths = {len(value) for value in values}
        if len(row_lengths) != 1:
            return values
        rows = np.empty((len(values), row_lengths.pop()), dtype=object)
        for row_index, row in enumerate(values):
            rows[row_index, :] = row
        return rows
    if any(
        issubclass(element_type, (bool, list, tuple, Mapping))
        for element_type in element_types
    ):
        return values
    items = np.empty(len(values), dtype=object)
    items[:] = values
    return items


def _integer_array(values: Sequence[Any]) -> Any:
    """Pack integers into the narrowest dtype Plotly ships as a typed array.

    Trace signals and positions are small integers, so int16 keeps the browser
    payload smaller than the equivalent JSON text.
    """
    smallest = min(values)
    largest = max(values)
    for dtype in (np.int16, np.int32):
        limits = np.iinfo(dtype)
        if limits.min <= smallest and largest <= limits.max:
            return np.array(values, dtype=dtype)
    if -(2**53) <= smallest and largest <= 2**53:
        return np.array(values, dtype=np.float64)
    return values


def _float_array(values: np.ndarray) -> np.ndarray:
    """Use float32 only when every value survives the round trip exactly."""
    narrowed = values.astype(np.float32)
    if np.array_equal(narrowed.astype(np.float64), values, equal_nan=True):
        return narrowed
    return values


_NONE_TYPE = type(None)


def _is_integer_type(element_type: type) -> bool:
    return issubclass(element_type, Integral) and not issubclass(element_type, bool)


def _is_real_type(element_type: type) -> bool:
    return issubclass(element_type, Real) and not issubclass(element_type, bool)


__all__ = ["background_bar_trace", "trace_dict"]
