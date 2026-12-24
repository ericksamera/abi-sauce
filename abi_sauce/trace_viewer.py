"""Data for the sample viewer's trace component (renderer-neutral, no Streamlit).

The browser component draws the chromatogram itself, so Python sends the raw
ingredients once instead of a pre-drawn figure:

* the four trace channels, already in display orientation, as little-endian
  integer arrays (base64);
* one entry per base call: called base, peak position and the base's span in
  sample coordinates (the same spans ``build_chromatogram_column_view`` uses to
  stretch each base into a fixed-width column);
* per-base PHRED qualities;
* the trim, as half-open display base-index windows: the bases kept, and the
  Mott quality window that the fixed trims are applied inside;
* per-base secondary-peak measurements and the read's flags (see ``read_qc``);
* the read's call edits, if any: which calls you changed or added, what each
  was, and the calls you removed (see ``call_editing``).

The browser stretches the trace to the current zoom, so changing height, width,
gain or scroll position never reruns the script. Only a finished trim drag comes
back, as a display window that ``trim_config_for_display_window`` turns into a
stored (raw-orientation) ``TrimConfig``, and a call edit, as a
``CallEditRequest`` in display orientation.
"""

from __future__ import annotations

import base64
from dataclasses import dataclass, replace
from typing import Any, Final

import numpy as np

from abi_sauce.call_editing import (
    CALL_LETTERS,
    CHECKED_QUALITY,
    apply_call_edits,
    base_calls_of,
    call_origins,
    can_edit_calls,
    edits_describe,
    removed_calls,
)
from abi_sauce.chromatogram import ChromatogramView
from abi_sauce.models import CallEdits, SequenceOrientation, SequenceRecord
from abi_sauce.orientation import complement_sequence
from abi_sauce.read_qc import (
    MIXED_FLAG_MIN_COUNT,
    MIXED_FLAG_MIN_FRACTION,
    MIXED_PEAK_RATIO,
    ReadFlag,
    SecondaryPeaks,
    measure_secondary_peaks,
)
from abi_sauce.trace_coordinates import display_trim_start
from abi_sauce.trimming import TrimConfig, TrimResult

TRACE_VIEWER_PAYLOAD_VERSION: Final[int] = 3
MISSING_QUALITY: Final[int] = 255


@dataclass(frozen=True, slots=True)
class TrimWindowRequest:
    """A trim drag from the browser: keep display bases ``[keep_start, keep_end)``."""

    record: str
    orientation: SequenceOrientation
    keep_start: int
    keep_end: int


def parse_trim_window_request(value: object) -> TrimWindowRequest | None:
    """Validate the component's ``trim`` trigger value; return None if malformed."""
    if not isinstance(value, dict):
        return None
    record = value.get("record")
    orientation = value.get("orientation")
    keep_start = value.get("keep_start")
    keep_end = value.get("keep_end")
    if not isinstance(record, str) or orientation not in (
        "forward",
        "reverse_complement",
    ):
        return None
    if (
        isinstance(keep_start, bool)
        or isinstance(keep_end, bool)
        or not isinstance(keep_start, int)
        or not isinstance(keep_end, int)
        or keep_start < 0
        or keep_end <= keep_start
    ):
        return None
    return TrimWindowRequest(
        record=record,
        orientation=orientation,
        keep_start=keep_start,
        keep_end=keep_end,
    )


def parse_history_request(value: object) -> str | None:
    """Validate the component's ``history`` trigger: "undo", "redo" or None."""
    if isinstance(value, dict):
        value = value.get("action")
    return value if value in ("undo", "redo") else None


def parse_navigation_request(value: object) -> int | None:
    """Validate the component's ``navigate`` trigger: -1, +1 or None."""
    if isinstance(value, dict):
        value = value.get("delta")
    if isinstance(value, bool) or not isinstance(value, int):
        return None
    return value if value in (-1, 1) else None


@dataclass(frozen=True, slots=True)
class OrientationRequest:
    """The viewer's Reverse-complement switch: show (and keep) a record this way."""

    record: str
    orientation: SequenceOrientation


def parse_orientation_request(value: object) -> OrientationRequest | None:
    """Validate the component's ``orientation`` trigger.

    Expected: ``{"record": <name>, "reverse_complement": <bool>, ...}``.
    """
    if not isinstance(value, dict):
        return None
    record = value.get("record")
    reverse_complement = value.get("reverse_complement")
    if not isinstance(record, str) or not record:
        return None
    if not isinstance(reverse_complement, bool):
        return None
    return OrientationRequest(
        record=record,
        orientation="reverse_complement" if reverse_complement else "forward",
    )


CALL_EDIT_ACTIONS: Final[frozenset[str]] = frozenset(
    {"set", "remove", "add", "restore", "restore_removed", "restore_all"}
)


@dataclass(frozen=True, slots=True)
class CallEditRequest:
    """A call edit from the viewer, in the orientation it was shown in.

    ``set``, ``remove`` and ``restore`` name a call by its display ``index``;
    ``add`` places a call at the display trace sample ``position``;
    ``restore_removed`` names a removed call by its raw ``source`` index;
    ``restore_all`` puts back all of the base caller's calls. ``base`` is the
    letter as shown, for ``set`` and ``add``.
    """

    record: str
    orientation: SequenceOrientation
    action: str
    index: int | None = None
    position: int | None = None
    base: str | None = None
    source: int | None = None


def _whole(value: object) -> int | None:
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        return None
    return value


def parse_call_request(value: object) -> CallEditRequest | None:
    """Validate the component's ``call`` trigger; return None if malformed."""
    if not isinstance(value, dict):
        return None
    record = value.get("record")
    orientation = value.get("orientation")
    action = value.get("action")
    if (
        not isinstance(record, str)
        or not record
        or orientation not in ("forward", "reverse_complement")
        or action not in CALL_EDIT_ACTIONS
    ):
        return None
    index = _whole(value.get("index"))
    position = _whole(value.get("position"))
    source = _whole(value.get("source"))
    base = value.get("base")
    if isinstance(base, str):
        base = base.upper()
    if action in ("set", "add") and (
        not isinstance(base, str) or base not in CALL_LETTERS
    ):
        return None
    if action in ("set", "remove", "restore") and index is None:
        return None
    if action == "add" and position is None:
        return None
    if action == "restore_removed" and source is None:
        return None
    return CallEditRequest(
        record=record,
        orientation=orientation,
        action=action,
        index=index,
        position=position,
        base=base if isinstance(base, str) else None,
        source=source,
    )


def build_call_edit_marks(
    record: SequenceRecord,
    *,
    trace_length: int,
) -> dict[str, Any]:
    """The read's call edits for the viewer, in display orientation.

    ``calls`` holds ``[display index, kind, was base, was quality, was second
    peak %, was second base]`` for each call you changed (kind ``changed``)
    or added (``added``, with no ``was``); ``removed`` holds ``[display
    sample, base, quality, raw source, second peak %, second base]`` for each
    call you removed, in display order. The second peaks are measured on the
    base caller's calls, to say why a call was worth editing.
    """
    editable = can_edit_calls(record) and edits_describe(record)
    marks: dict[str, Any] = {
        "editable": editable,
        "count": 0 if record.call_edits is None else record.call_edits.count,
        "checked_quality": CHECKED_QUALITY,
        "calls": [],
        "removed": [],
    }
    if record.call_edits is None or not editable:
        return marks
    forward = record.orientation == "forward"
    base = base_calls_of(record)
    origins = call_origins(record)
    length = len(origins)

    def shown(letter: str) -> str:
        return letter if forward else complement_sequence(letter)

    original = measure_secondary_peaks(apply_call_edits(record, CallEdits()))

    def second_peak(source: int) -> list[Any]:
        ratio = int(original.ratio_percent[source])
        letter = original.second_base[source]
        return [ratio, shown(letter) if ratio and letter != " " else None]

    calls: list[list[Any]] = []
    for index, origin in enumerate(origins):
        if origin.kind == "kept":
            continue
        display_index = index if forward else length - 1 - index
        if origin.kind == "changed":
            was_quality = (
                None if base.qualities is None else base.qualities[origin.source]
            )
            calls.append(
                [
                    display_index,
                    "changed",
                    shown(base.sequence[origin.source]),
                    was_quality,
                    *second_peak(origin.source),
                ]
            )
        else:
            calls.append([display_index, "added", None, None, 0, None])
    removed: list[list[Any]] = [
        [
            call.position if forward else trace_length - 1 - call.position,
            shown(call.base),
            call.quality,
            call.source,
            *second_peak(call.source),
        ]
        for call in removed_calls(record)
    ]
    calls.sort(key=lambda mark: int(mark[0]))
    removed.sort(key=lambda mark: int(mark[0]))
    marks["calls"] = calls
    marks["removed"] = removed
    return marks


@dataclass(frozen=True, slots=True)
class DisplayTrimWindows:
    """Trim windows in display base-index space (half-open ``[start, end)``)."""

    keep_start: int
    keep_end: int
    quality_start: int
    quality_end: int


def display_trim_windows(
    trim_result: TrimResult,
    *,
    orientation: SequenceOrientation,
) -> DisplayTrimWindows:
    """Return the kept window and the Mott quality window in display space."""
    length = trim_result.original_length
    keep_start = display_trim_start(trim_result, display_orientation=orientation)
    keep_end = keep_start + trim_result.trimmed_length

    raw_quality_start = trim_result.quality_bases_removed_left
    raw_quality_end = length - trim_result.quality_bases_removed_right
    if orientation == "forward":
        quality_start, quality_end = raw_quality_start, raw_quality_end
    else:
        quality_start, quality_end = (
            length - raw_quality_end,
            length - raw_quality_start,
        )

    return DisplayTrimWindows(
        keep_start=keep_start,
        keep_end=keep_end,
        quality_start=quality_start,
        quality_end=max(quality_end, quality_start),
    )


def trim_config_for_display_window(
    current_config: TrimConfig,
    trim_result: TrimResult,
    *,
    orientation: SequenceOrientation,
    keep_start: int,
    keep_end: int,
) -> TrimConfig:
    """Return the stored trim config that keeps display bases ``[keep_start, keep_end)``.

    Fixed trims are applied inside the Mott quality window (see
    ``trim_sequence_record``), so the requested window is clamped to that
    window and the fixed trims are measured from its edges. ``trim_result`` must
    be the result of ``current_config``: it supplies the quality window. Only
    ``left_trim`` and ``right_trim`` change; they are returned in raw
    orientation, the space ``TrimConfig`` is stored in.
    """
    windows = display_trim_windows(trim_result, orientation=orientation)
    start = min(max(int(keep_start), windows.quality_start), windows.quality_end)
    end = min(max(int(keep_end), start), windows.quality_end)

    display_left_trim = start - windows.quality_start
    display_right_trim = windows.quality_end - end
    if orientation == "forward":
        left_trim, right_trim = display_left_trim, display_right_trim
    else:
        left_trim, right_trim = display_right_trim, display_left_trim

    return replace(current_config, left_trim=left_trim, right_trim=right_trim)


def build_trace_viewer_payload(
    view: ChromatogramView,
    trim_result: TrimResult,
    *,
    record_name: str,
    orientation: SequenceOrientation,
    qualities: list[int] | None,
    min_length: int,
    display_name: str | None = None,
    secondary_peaks: SecondaryPeaks | None = None,
    flags: tuple[ReadFlag, ...] = (),
    call_marks: dict[str, Any] | None = None,
    run: dict[str, str | int] | None = None,
) -> dict[str, Any]:
    """Return the JSON-ready component payload for one renderable chromatogram.

    ``view`` is the display-oriented raw view (``build_chromatogram_view``);
    ``qualities`` and ``secondary_peaks`` are in raw orientation. ``flags`` are
    the read's flags other than mixed peaks, which the browser recounts as the
    trim lines move. ``call_marks`` are the read's call edits
    (``build_call_edit_marks``); without them the calls can't be edited.
    ``run`` is what the file says about its run (``read_run_details``).
    """
    if not view.is_renderable:
        raise ValueError("Chromatogram view is not renderable")

    base_calls = view.base_calls
    spans_by_index = {span.base_index: span for span in view.base_spans}
    display_qualities = _display_qualities(qualities, orientation=orientation)

    span_left = np.full(len(base_calls), np.nan, dtype=np.float32)
    span_right = np.full(len(base_calls), np.nan, dtype=np.float32)
    quality = np.full(len(base_calls), MISSING_QUALITY, dtype=np.uint8)
    second_ratio = np.zeros(len(base_calls), dtype=np.uint8)
    mixed = np.zeros(len(base_calls), dtype=np.uint8)
    second_base = [" "] * len(base_calls)
    sequence_length = trim_result.original_length
    for column, base_call in enumerate(base_calls):
        raw_index = (
            base_call.base_index
            if orientation == "forward"
            else sequence_length - 1 - base_call.base_index
        )
        if secondary_peaks is not None and 0 <= raw_index < len(
            secondary_peaks.second_base
        ):
            second_ratio[column] = secondary_peaks.ratio_percent[raw_index]
            mixed[column] = 1 if secondary_peaks.is_mixed[raw_index] else 0
            raw_second_base = secondary_peaks.second_base[raw_index]
            second_base[column] = (
                raw_second_base
                if orientation == "forward"
                else complement_sequence(raw_second_base)
            )
        span = spans_by_index.get(base_call.base_index)
        if span is not None:
            span_left[column] = span.left
            span_right[column] = span.right
        if 0 <= base_call.base_index < len(display_qualities):
            quality[column] = min(
                max(int(display_qualities[base_call.base_index]), 0),
                MISSING_QUALITY - 1,
            )

    windows = display_trim_windows(trim_result, orientation=orientation)
    return {
        "version": TRACE_VIEWER_PAYLOAD_VERSION,
        "record": record_name,
        "name": record_name if display_name is None else display_name,
        "orientation": orientation,
        "trace_length": view.trace_length,
        "sequence_length": trim_result.original_length,
        "channels": [
            {"base": channel.base, **_encode_integers(channel.signal)}
            for channel in view.channels
        ],
        "bases": "".join(base_call.base for base_call in base_calls),
        "base_index": _encode_array(
            np.fromiter(
                (base_call.base_index for base_call in base_calls),
                dtype=np.int32,
                count=len(base_calls),
            )
        ),
        "peak": _encode_array(
            np.fromiter(
                (base_call.position for base_call in base_calls),
                dtype=np.int32,
                count=len(base_calls),
            )
        ),
        "span_left": _encode_array(span_left),
        "span_right": _encode_array(span_right),
        "quality": _encode_array(quality),
        "second_ratio": _encode_array(second_ratio),
        "second_base": "".join(second_base),
        "mixed": _encode_array(mixed),
        "qc": {
            "mixed_ratio_percent": round(MIXED_PEAK_RATIO * 100),
            "mixed_min_count": MIXED_FLAG_MIN_COUNT,
            "mixed_min_fraction": MIXED_FLAG_MIN_FRACTION,
            "flags": [
                {"kind": flag.kind, "label": flag.label, "severity": flag.severity}
                for flag in flags
                if flag.kind != "mixed_peaks"
            ],
        },
        "trim": {
            "keep_start": windows.keep_start,
            "keep_end": windows.keep_end,
            "quality_start": windows.quality_start,
            "quality_end": windows.quality_end,
            "quality_trimmed": (
                windows.quality_start > 0
                or windows.quality_end < trim_result.original_length
            ),
            "min_length": min_length,
            "passed_min_length": trim_result.passed_min_length,
        },
        "edits": (
            call_marks
            if call_marks is not None
            else {
                "editable": False,
                "count": 0,
                "checked_quality": CHECKED_QUALITY,
                "calls": [],
                "removed": [],
            }
        ),
        "run": dict(run or {}),
    }


def _annotation_text(value: object) -> str | None:
    if isinstance(value, bytes):
        value = value.decode("utf-8", "replace")
    if not isinstance(value, str):
        return None
    text = " ".join(value.split())
    return text or None


def _annotation_int(value: object) -> int | None:
    if isinstance(value, bool) or not isinstance(value, int):
        return None
    return value


def read_run_details(record: SequenceRecord) -> dict[str, str | int]:
    """What an ABI file says about its run, for Read details.

    The instrument, plate well and run start, and the base caller's own scores:
    trace score (mean quality of the calls after its trim), PUP score (purity of
    the peaks) and CRL (contiguous read length: the longest stretch of good
    bases). Only what the file has; FASTA and GenBank records have none.
    """
    annotations = record.annotations
    details: dict[str, str | int] = {}
    for key, source in (
        ("instrument", "machine_model"),
        ("well", "sample_well"),
        ("run_start", "run_start"),
    ):
        text = _annotation_text(annotations.get(source))
        if text is not None:
            details[key] = text
    for key in ("trace_score", "pup_score", "crl_score"):
        number = _annotation_int(annotations.get(key))
        if number is not None:
            details[key] = number
    return details


def _display_qualities(
    qualities: list[int] | None,
    *,
    orientation: SequenceOrientation,
) -> list[int]:
    if qualities is None:
        return []
    if orientation == "forward":
        return list(qualities)
    return list(reversed(qualities))


def _encode_integers(values: tuple[int, ...] | list[int]) -> dict[str, str]:
    array = np.asarray(values, dtype=np.int64)
    int16 = np.iinfo(np.int16)
    if array.size == 0 or (
        int(np.min(array)) >= int16.min and int(np.max(array)) <= int16.max
    ):
        return _encode_array(array.astype(np.int16))
    return _encode_array(array.astype(np.int32))


_DTYPE_CODES: Final[dict[str, str]] = {
    "int16": "i2",
    "int32": "i4",
    "uint8": "u1",
    "float32": "f4",
}


def _encode_array(array: np.ndarray) -> dict[str, str]:
    """Encode a 1-D array as little-endian base64 with a dtype code for the JS side."""
    code = _DTYPE_CODES[array.dtype.name]
    little_endian = array.astype(array.dtype.newbyteorder("<"), copy=False)
    return {
        "dtype": code,
        "b64": base64.b64encode(little_endian.tobytes()).decode("ascii"),
    }


__all__ = [
    "CALL_EDIT_ACTIONS",
    "CallEditRequest",
    "DisplayTrimWindows",
    "MISSING_QUALITY",
    "OrientationRequest",
    "TRACE_VIEWER_PAYLOAD_VERSION",
    "TrimWindowRequest",
    "build_call_edit_marks",
    "build_trace_viewer_payload",
    "display_trim_windows",
    "parse_call_request",
    "parse_history_request",
    "parse_navigation_request",
    "parse_orientation_request",
    "parse_trim_window_request",
    "read_run_details",
    "trim_config_for_display_window",
]
