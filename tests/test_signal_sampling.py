from __future__ import annotations

import random

import pytest

from abi_sauce.signal_sampling import (
    clamp_unit,
    interpolate_signal,
    linspace,
    resample_signal_window,
)


def _reference_resample(
    signal,
    *,
    raw_left,
    raw_right,
    cell_left,
    cell_right,
    sample_count,
    signal_scale=1.0,
    clamp_to_unit=False,
):
    """The original composition of linspace + interpolate_signal, kept as an oracle."""
    x_values = linspace(cell_left, cell_right, sample_count)
    raw_positions = linspace(raw_left, raw_right, sample_count)
    scale = float(signal_scale) if signal_scale > 0 else 1.0
    sampled = tuple(
        interpolate_signal(signal, position) / scale for position in raw_positions
    )
    if clamp_to_unit:
        sampled = tuple(clamp_unit(value) for value in sampled)
    return x_values, sampled


def test_resample_signal_window_matches_reference_bit_for_bit() -> None:
    rng = random.Random(11)
    for case in range(2000):
        length = rng.choice([0, 1, 2, 3, 50, 400])
        signal: list[float] = [rng.randint(-50, 3000) for _ in range(length)]
        if case % 5 == 0:
            signal = [value / 7.0 for value in signal]
        raw_left = rng.uniform(-20.0, max(length, 1) + 5.0)
        raw_right = raw_left + rng.uniform(0.01, 40.0)
        cell_left = float(rng.randint(0, 900))
        cell_right = cell_left + rng.choice([1.0, 0.5, 2.0])
        kwargs: dict = {
            "raw_left": raw_left,
            "raw_right": raw_right,
            "cell_left": cell_left,
            "cell_right": cell_right,
            "sample_count": rng.choice([2, 3, 16, 24]),
            "signal_scale": rng.choice([1.0, 0.0, -1.0, 2900.0, 13.5]),
            "clamp_to_unit": rng.random() < 0.5,
        }

        result = resample_signal_window(signal, **kwargs)
        expected = _reference_resample(signal, **kwargs)

        assert [value.hex() for value in result[0]] == [
            value.hex() for value in expected[0]
        ]
        assert [value.hex() for value in result[1]] == [
            value.hex() for value in expected[1]
        ]


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"sample_count": 1}, "sample_count"),
        ({"cell_right": 0.0}, "cell_right"),
        ({"raw_right": 0.0}, "raw_right"),
    ],
)
def test_resample_signal_window_validates_inputs(kwargs, message) -> None:
    arguments = {
        "raw_left": 0.0,
        "raw_right": 4.0,
        "cell_left": 0.0,
        "cell_right": 1.0,
        "sample_count": 4,
        **kwargs,
    }
    with pytest.raises(ValueError, match=message):
        resample_signal_window([1, 2, 3, 4, 5], **arguments)
