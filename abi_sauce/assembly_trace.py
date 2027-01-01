from __future__ import annotations

from dataclasses import dataclass
import math

from abi_sauce.assembly_types import (
    AssemblyStrand,
)
from abi_sauce.chromatogram import (
    ChromatogramBaseCall,
    ChromatogramBaseSpan,
    ChromatogramChannel,
    ChromatogramView,
    build_chromatogram_view,
    reverse_complement_chromatogram_view,
)
from abi_sauce.models import SequenceRecord
from abi_sauce.trace_coordinates import oriented_trim_interval
from abi_sauce.trimming import TrimResult


@dataclass(frozen=True, slots=True)
class AssemblyTraceRowSource:
    view: ChromatogramView
    trimmed_start: int
    trimmed_length: int
    channels: tuple[ChromatogramChannel, ...] = ()
    base_calls_by_full_index: dict[int, ChromatogramBaseCall] | None = None
    base_spans_by_full_index: dict[int, ChromatogramBaseSpan] | None = None
    signal_scale: float = 1.0


def build_assembly_trace_row_source(
    *,
    raw_record: SequenceRecord,
    trim_result: TrimResult,
    strand: AssemblyStrand,
) -> AssemblyTraceRowSource:
    view = build_chromatogram_view(raw_record, trim_result)
    oriented_view = (
        view if strand == "forward" else reverse_complement_chromatogram_view(view)
    )
    trimmed_start, _trimmed_end = oriented_trim_interval(
        raw_record=raw_record,
        trim_result=trim_result,
        strand=strand,
    )
    base_calls_by_full_index = {
        base_call.base_index: base_call for base_call in oriented_view.base_calls
    }
    base_spans_by_full_index = {
        base_span.base_index: base_span for base_span in oriented_view.base_spans
    }
    signal_scale = _row_signal_scale(
        view=oriented_view,
        base_spans_by_full_index=base_spans_by_full_index,
        trimmed_start=trimmed_start,
        trimmed_length=trim_result.trimmed_length,
    )
    return AssemblyTraceRowSource(
        view=oriented_view,
        trimmed_start=trimmed_start,
        trimmed_length=trim_result.trimmed_length,
        channels=oriented_view.channels,
        base_calls_by_full_index=base_calls_by_full_index,
        base_spans_by_full_index=base_spans_by_full_index,
        signal_scale=signal_scale,
    )


def _row_signal_scale(
    *,
    view: ChromatogramView,
    base_spans_by_full_index: dict[int, ChromatogramBaseSpan],
    trimmed_start: int,
    trimmed_length: int,
) -> float:
    if not view.is_renderable or not view.channels or trimmed_length <= 0:
        return 1.0

    trimmed_spans = [
        base_spans_by_full_index[full_index]
        for full_index in range(trimmed_start, trimmed_start + trimmed_length)
        if full_index in base_spans_by_full_index
    ]
    if not trimmed_spans:
        return 1.0

    left = max(0, int(math.floor(min(span.left for span in trimmed_spans))))
    right = min(
        max(view.trace_length - 1, 0),
        int(math.ceil(max(span.right for span in trimmed_spans))),
    )
    if right < left:
        return 1.0

    max_signal = max(
        channel.signal[sample_index]
        for channel in view.channels
        for sample_index in range(left, right + 1)
    )
    return float(max(max_signal, 1))
