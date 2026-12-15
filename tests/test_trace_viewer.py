from __future__ import annotations

import base64
import itertools
import random

import numpy as np
import pytest

from abi_sauce.chromatogram import build_chromatogram_view
from abi_sauce.models import SequenceOrientation, SequenceRecord, TraceData
from abi_sauce.orientation import orient_sequence
from abi_sauce.read_qc import ReadFlag, measure_secondary_peaks
from abi_sauce.trace_viewer import (
    MISSING_QUALITY,
    build_trace_viewer_payload,
    display_trim_windows,
    parse_history_request,
    parse_navigation_request,
    parse_trim_window_request,
    trim_config_for_display_window,
)
from abi_sauce.trimming import TrimConfig, trim_sequence_record

_DTYPES = {"i2": np.int16, "i4": np.int32, "u1": np.uint8, "f4": np.float32}


def _decode(field: dict[str, str]) -> np.ndarray:
    dtype = np.dtype(_DTYPES[field["dtype"]]).newbyteorder("<")
    return np.frombuffer(base64.b64decode(field["b64"]), dtype=dtype)


def _make_record(
    *,
    length: int = 60,
    orientation: SequenceOrientation = "forward",
    qualities: list[int] | None = None,
    seed: int = 7,
) -> SequenceRecord:
    rng = random.Random(seed)
    sequence = "".join(rng.choice("ACGT") for _ in range(length))
    spacing = 12
    positions = [8 + spacing * index for index in range(length)]
    trace_length = positions[-1] + 12
    channels = {
        data_key: [rng.randrange(0, 2000) for _ in range(trace_length)]
        for data_key in ("DATA9", "DATA10", "DATA11", "DATA12")
    }
    if qualities is None:
        # Low-quality ends, high-quality middle: Mott trimming removes both ends.
        qualities = [
            8 if index < 6 or index >= length - 9 else 40 for index in range(length)
        ]
    return SequenceRecord(
        record_id="rec_id",
        name="rec",
        description="synthetic",
        sequence=sequence,
        source_format="abi",
        orientation=orientation,
        qualities=qualities,
        trace_data=TraceData(
            channels=channels,
            base_positions=positions,
            channel_order="GATC",
        ),
    )


def _kept_display_window(record: SequenceRecord, config: TrimConfig) -> tuple[int, int]:
    windows = display_trim_windows(
        trim_sequence_record(record, config),
        orientation=record.orientation,
    )
    return windows.keep_start, windows.keep_end


@pytest.mark.parametrize("orientation", ["forward", "reverse_complement"])
def test_display_trim_windows_match_trimmed_sequence(
    orientation: SequenceOrientation,
) -> None:
    record = _make_record(orientation=orientation)
    config = TrimConfig(left_trim=3, right_trim=5, quality_trim_enabled=True)
    result = trim_sequence_record(record, config)
    windows = display_trim_windows(result, orientation=orientation)

    display_sequence = orient_sequence(record.sequence, orientation)
    kept_display = orient_sequence(result.record.sequence, orientation)
    assert display_sequence[windows.keep_start : windows.keep_end] == kept_display
    assert windows.quality_start <= windows.keep_start
    assert windows.keep_end <= windows.quality_end


def test_display_trim_windows_quality_window_is_mirrored_for_reverse_complement() -> (
    None
):
    record = _make_record(orientation="reverse_complement")
    result = trim_sequence_record(record, TrimConfig(quality_trim_enabled=True))
    windows = display_trim_windows(result, orientation="reverse_complement")

    # Raw: 6 low bases on the left, 9 on the right; display swaps the ends.
    assert result.quality_bases_removed_left == 6
    assert result.quality_bases_removed_right == 9
    assert (windows.quality_start, windows.quality_end) == (9, 60 - 6)


@pytest.mark.parametrize("orientation", ["forward", "reverse_complement"])
@pytest.mark.parametrize("quality_trim_enabled", [False, True])
def test_trim_config_for_display_window_round_trips(
    orientation: SequenceOrientation,
    quality_trim_enabled: bool,
) -> None:
    record = _make_record(orientation=orientation)
    current = TrimConfig(
        left_trim=2,
        right_trim=1,
        min_length=5,
        quality_trim_enabled=quality_trim_enabled,
    )
    result = trim_sequence_record(record, current)
    windows = display_trim_windows(result, orientation=orientation)

    for start, end in itertools.combinations(
        range(windows.quality_start, windows.quality_end + 1), 2
    ):
        submitted = trim_config_for_display_window(
            current,
            result,
            orientation=orientation,
            keep_start=start,
            keep_end=end,
        )
        assert _kept_display_window(record, submitted) == (start, end)
        assert submitted.min_length == current.min_length
        assert submitted.quality_trim_enabled == current.quality_trim_enabled


def test_trim_config_for_display_window_stacks_inside_mott_window() -> None:
    record = _make_record()
    current = TrimConfig(quality_trim_enabled=True)
    result = trim_sequence_record(record, current)

    submitted = trim_config_for_display_window(
        current, result, orientation="forward", keep_start=10, keep_end=40
    )

    # Mott already removes 6 on the left and 9 on the right of 60.
    assert (submitted.left_trim, submitted.right_trim) == (4, 11)


def test_trim_config_for_display_window_swaps_trims_for_reverse_complement() -> None:
    record = _make_record(orientation="reverse_complement")
    current = TrimConfig()
    result = trim_sequence_record(record, current)

    submitted = trim_config_for_display_window(
        current, result, orientation="reverse_complement", keep_start=5, keep_end=50
    )

    # Display left 5 is the raw right end; display right 10 is the raw left end.
    assert (submitted.left_trim, submitted.right_trim) == (10, 5)


def test_trim_config_for_display_window_clamps_to_quality_window() -> None:
    record = _make_record()
    current = TrimConfig(quality_trim_enabled=True)
    result = trim_sequence_record(record, current)

    submitted = trim_config_for_display_window(
        current, result, orientation="forward", keep_start=0, keep_end=60
    )

    assert (submitted.left_trim, submitted.right_trim) == (0, 0)
    assert _kept_display_window(record, submitted) == (6, 51)


@pytest.mark.parametrize(
    "value",
    [
        None,
        "trim",
        {},
        {"record": "a.ab1", "orientation": "forward", "keep_start": 5},
        {"record": "a.ab1", "orientation": "sideways", "keep_start": 0, "keep_end": 3},
        {"record": "a.ab1", "orientation": "forward", "keep_start": 4, "keep_end": 4},
        {"record": "a.ab1", "orientation": "forward", "keep_start": -1, "keep_end": 4},
        {"record": "a.ab1", "orientation": "forward", "keep_start": 1.5, "keep_end": 4},
        {
            "record": "a.ab1",
            "orientation": "forward",
            "keep_start": True,
            "keep_end": 4,
        },
        {"record": 3, "orientation": "forward", "keep_start": 0, "keep_end": 4},
    ],
)
def test_parse_trim_window_request_rejects_malformed_values(value: object) -> None:
    assert parse_trim_window_request(value) is None


def test_parse_trim_window_request_accepts_valid_value() -> None:
    request = parse_trim_window_request(
        {
            "record": "a.ab1",
            "orientation": "reverse_complement",
            "keep_start": 3,
            "keep_end": 40,
        }
    )

    assert request is not None
    assert (request.record, request.orientation) == ("a.ab1", "reverse_complement")
    assert (request.keep_start, request.keep_end) == (3, 40)


@pytest.mark.parametrize("orientation", ["forward", "reverse_complement"])
def test_build_trace_viewer_payload_matches_view(
    orientation: SequenceOrientation,
) -> None:
    record = _make_record(orientation=orientation)
    record.qualities = list(range(10, 70))
    config = TrimConfig(left_trim=2, right_trim=3, min_length=30)
    result = trim_sequence_record(record, config)
    view = build_chromatogram_view(record, result)

    payload = build_trace_viewer_payload(
        view,
        result,
        record_name="sample.ab1",
        orientation=orientation,
        qualities=record.qualities,
        min_length=config.min_length,
    )

    assert payload["record"] == "sample.ab1"
    assert payload["orientation"] == orientation
    assert payload["trace_length"] == view.trace_length
    assert payload["bases"] == orient_sequence(record.sequence, orientation)
    for channel, encoded in zip(view.channels, payload["channels"], strict=True):
        assert encoded["base"] == channel.base
        assert _decode(encoded).tolist() == list(channel.signal)

    assert _decode(payload["peak"]).tolist() == [
        base_call.position for base_call in view.base_calls
    ]
    assert _decode(payload["base_index"]).tolist() == list(range(60))
    spans = {span.base_index: span for span in view.base_spans}
    np.testing.assert_allclose(
        _decode(payload["span_left"]),
        [spans[index].left for index in range(60)],
    )
    np.testing.assert_allclose(
        _decode(payload["span_right"]),
        [spans[index].right for index in range(60)],
    )
    display_qualities = (
        record.qualities
        if orientation == "forward"
        else list(reversed(record.qualities))
    )
    assert _decode(payload["quality"]).tolist() == display_qualities

    trim = payload["trim"]
    display_sequence = orient_sequence(record.sequence, orientation)
    kept = orient_sequence(result.record.sequence, orientation)
    assert display_sequence[trim["keep_start"] : trim["keep_end"]] == kept
    assert (trim["quality_start"], trim["quality_end"]) == (0, 60)
    assert trim["quality_trimmed"] is False
    assert trim["min_length"] == 30
    assert trim["passed_min_length"] is True


def test_build_trace_viewer_payload_marks_missing_qualities() -> None:
    record = _make_record()
    record.qualities = None
    result = trim_sequence_record(record, TrimConfig())
    view = build_chromatogram_view(record, result)

    payload = build_trace_viewer_payload(
        view,
        result,
        record_name="sample.ab1",
        orientation="forward",
        qualities=None,
        min_length=1,
    )

    assert set(_decode(payload["quality"]).tolist()) == {MISSING_QUALITY}


def test_build_trace_viewer_payload_widens_signals_that_overflow_int16() -> None:
    record = _make_record()
    assert record.trace_data is not None
    record.trace_data.channels["DATA9"][0] = 40_000
    result = trim_sequence_record(record, TrimConfig())
    view = build_chromatogram_view(record, result)

    payload = build_trace_viewer_payload(
        view,
        result,
        record_name="sample.ab1",
        orientation="forward",
        qualities=record.qualities,
        min_length=1,
    )

    dtypes = {channel["base"]: channel["dtype"] for channel in payload["channels"]}
    assert dtypes["G"] == "i4"
    assert {dtypes[base] for base in "ATC"} == {"i2"}
    assert _decode(payload["channels"][0])[0] == 40_000


def test_build_trace_viewer_payload_rejects_unrenderable_view() -> None:
    record = _make_record()
    record.trace_data = None
    result = trim_sequence_record(record, TrimConfig())

    with pytest.raises(ValueError):
        build_trace_viewer_payload(
            build_chromatogram_view(record, result),
            result,
            record_name="sample.ab1",
            orientation="forward",
            qualities=None,
            min_length=1,
        )


@pytest.mark.parametrize("orientation", ["forward", "reverse_complement"])
def test_build_trace_viewer_payload_carries_secondary_peaks_and_flags(
    orientation: SequenceOrientation,
) -> None:
    record = _make_record(orientation=orientation)
    result = trim_sequence_record(record, TrimConfig())
    view = build_chromatogram_view(record, result)
    peaks = measure_secondary_peaks(record)

    payload = build_trace_viewer_payload(
        view,
        result,
        record_name="sample.ab1",
        display_name="Sample 1",
        orientation=orientation,
        qualities=record.qualities,
        min_length=1,
        secondary_peaks=peaks,
        flags=(
            ReadFlag("mixed_peaks", "12 mixed peaks", "warning"),
            ReadFlag("short", "Only 9 bp kept", "error"),
        ),
    )

    assert payload["name"] == "Sample 1"
    raw_ratio = peaks.ratio_percent.tolist()
    raw_mixed = [int(value) for value in peaks.is_mixed]
    expected_ratio = raw_ratio if orientation == "forward" else raw_ratio[::-1]
    expected_mixed = raw_mixed if orientation == "forward" else raw_mixed[::-1]
    assert _decode(payload["second_ratio"]).tolist() == expected_ratio
    assert _decode(payload["mixed"]).tolist() == expected_mixed
    expected_second = (
        peaks.second_base
        if orientation == "forward"
        else orient_sequence(peaks.second_base.replace(" ", "N"), orientation).replace(
            "N", " "
        )
    )
    assert payload["second_base"] == expected_second
    # Mixed peaks are recounted in the browser, so only other flags are sent.
    assert payload["qc"]["flags"] == [
        {"kind": "short", "label": "Only 9 bp kept", "severity": "error"}
    ]
    assert payload["qc"]["mixed_ratio_percent"] == 35


def test_parse_history_and_navigation_requests() -> None:
    assert parse_history_request({"action": "undo", "at": 1}) == "undo"
    assert parse_history_request({"action": "redo"}) == "redo"
    assert parse_history_request({"action": "delete"}) is None
    assert parse_history_request(None) is None
    assert parse_navigation_request({"delta": -1, "at": 1}) == -1
    assert parse_navigation_request({"delta": 1}) == 1
    assert parse_navigation_request({"delta": 5}) is None
    assert parse_navigation_request({"delta": True}) is None
    assert parse_navigation_request("next") is None
