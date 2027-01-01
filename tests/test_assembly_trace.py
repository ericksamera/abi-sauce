from __future__ import annotations

from abi_sauce.assembly_trace import build_assembly_trace_row_source
from abi_sauce.models import SequenceRecord, TraceData
from abi_sauce.trimming import TrimConfig, trim_sequence_record


def _record(*, with_trace: bool = True) -> SequenceRecord:
    # Ten samples per base; the tallest signal, 900, is in the first base.
    signal = [900 if sample < 10 else 100 + sample for sample in range(60)]
    return SequenceRecord(
        record_id="read",
        name="read",
        description="",
        sequence="AACGTT",
        source_format="abi",
        qualities=[40] * 6,
        trace_data=(
            TraceData(
                channels={
                    "DATA9": signal,
                    "DATA10": [0] * 60,
                    "DATA11": [0] * 60,
                    "DATA12": [0] * 60,
                },
                base_positions=[5, 15, 25, 35, 45, 55],
                channel_order="GATC",
            )
            if with_trace
            else None
        ),
    )


def test_a_row_source_follows_the_kept_bases_of_a_forward_read() -> None:
    record = _record()
    source = build_assembly_trace_row_source(
        raw_record=record,
        trim_result=trim_sequence_record(record, TrimConfig(left_trim=2, right_trim=1)),
        strand="forward",
    )

    assert (source.trimmed_start, source.trimmed_length) == (2, 3)
    assert source.base_calls_by_full_index is not None
    assert source.base_spans_by_full_index is not None
    assert source.base_calls_by_full_index[2].base == "C"
    assert source.base_calls_by_full_index[2].position == 25
    span = source.base_spans_by_full_index[2]
    assert (span.left, span.right) == (20.0, 30.0)
    # The peaks are scaled to the kept bases: the trimmed-off 900 doesn't count.
    assert source.signal_scale == 150.0


def test_a_row_source_turns_a_reverse_complemented_read_round() -> None:
    record = _record()
    source = build_assembly_trace_row_source(
        raw_record=record,
        trim_result=trim_sequence_record(record, TrimConfig(left_trim=2, right_trim=1)),
        strand="reverse_complement",
    )

    assert (source.trimmed_start, source.trimmed_length) == (1, 3)
    assert source.base_calls_by_full_index is not None
    # AACGTT reads the same on the other strand; its last base is sample 5 of 59.
    assert source.base_calls_by_full_index[5].base == "T"
    assert source.base_calls_by_full_index[5].position == 54
    assert tuple(channel.base for channel in source.channels) == ("C", "T", "A", "G")
    assert source.signal_scale == 150.0


def test_a_row_source_without_a_trace_has_no_signal() -> None:
    record = _record(with_trace=False)
    source = build_assembly_trace_row_source(
        raw_record=record,
        trim_result=trim_sequence_record(record, TrimConfig()),
        strand="forward",
    )

    assert source.view.is_renderable is False
    assert source.channels == ()
    assert source.signal_scale == 1.0
