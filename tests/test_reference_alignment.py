# tests/test_reference_alignment.py
from __future__ import annotations

from abi_sauce.models import SequenceRecord, TraceData
from abi_sauce.reference_alignment import (
    align_trimmed_read_to_reference,
    alignment_events_to_rows,
    normalize_reference,
)
from abi_sauce.trimming import TrimConfig, trim_sequence_record


def make_record(
    *,
    name: str,
    sequence: str,
    qualities: list[int] | None = None,
    base_positions: list[int] | None = None,
) -> SequenceRecord:
    trace_length = 100
    return SequenceRecord(
        record_id=f"{name}_id",
        name=name,
        description="synthetic record",
        sequence=sequence,
        source_format="abi",
        qualities=qualities,
        trace_data=TraceData(
            channels={
                "DATA9": [1] * trace_length,
                "DATA10": [1] * trace_length,
                "DATA11": [1] * trace_length,
                "DATA12": [1] * trace_length,
            },
            base_positions=base_positions
            or list(range(5, 5 + (10 * len(sequence)), 10)),
            channel_order="GATC",
        ),
    )


def test_normalize_reference_parses_fasta_header_and_sequence() -> None:
    reference_name, reference_sequence = normalize_reference(
        ">amplicon_001\nACGT AC\nGT\n"
    )

    assert reference_name == "amplicon_001"
    assert reference_sequence == "ACGTACGT"


def test_align_trimmed_read_to_reference_returns_perfect_forward_match() -> None:
    raw_record = make_record(
        name="trace_forward",
        sequence="AACCGGTT",
        qualities=[10, 20, 30, 40, 50, 40, 30, 20],
    )
    trim_result = trim_sequence_record(
        raw_record,
        TrimConfig(left_trim=2, right_trim=2),
    )

    alignment_result = align_trimmed_read_to_reference(
        raw_record=raw_record,
        trim_result=trim_result,
        reference_text=">ref\nCCGG\n",
        strand_policy="auto",
    )

    assert alignment_result.strand == "forward"
    assert alignment_result.reference_start == 1
    assert alignment_result.reference_end == 4
    assert alignment_result.query_start == 1
    assert alignment_result.query_end == 4
    assert alignment_result.percent_identity == 100.0
    assert alignment_result.mismatch_count == 0
    assert alignment_result.insertion_count == 0
    assert alignment_result.deletion_count == 0
    assert len(alignment_result.columns) == 4
    assert alignment_result.columns[0].ref_base == "C"
    assert alignment_result.columns[0].query_base == "C"
    assert alignment_result.columns[0].event_type == "match"
    assert alignment_events_to_rows(alignment_result) == []


def test_align_trimmed_read_to_reference_auto_picks_reverse_complement() -> None:
    raw_record = make_record(
        name="trace_reverse",
        sequence="GTTTT",
        qualities=[10, 11, 12, 13, 14],
    )
    trim_result = trim_sequence_record(raw_record, TrimConfig())

    alignment_result = align_trimmed_read_to_reference(
        raw_record=raw_record,
        trim_result=trim_result,
        reference_text="AAAAC",
        strand_policy="auto",
    )

    assert alignment_result.strand == "reverse_complement"
    assert alignment_result.percent_identity == 100.0
    assert alignment_result.aligned_reference == "AAAAC"
    assert alignment_result.aligned_query == "AAAAC"


def test_align_trimmed_read_to_reference_forward_uses_display_orientation() -> None:
    raw_record = make_record(
        name="trace_display_forward",
        sequence="GTTTT",
        qualities=[10, 11, 12, 13, 14],
    )
    raw_record.orientation = "reverse_complement"
    trim_result = trim_sequence_record(raw_record, TrimConfig())

    alignment_result = align_trimmed_read_to_reference(
        raw_record=raw_record,
        trim_result=trim_result,
        reference_text="AAAAC",
        strand_policy="forward",
    )

    assert alignment_result.strand == "forward"
    assert alignment_result.percent_identity == 100.0
    assert alignment_result.aligned_reference == "AAAAC"
    assert alignment_result.aligned_query == "AAAAC"


def test_alignment_events_include_qscore_and_trace_position_for_mismatch() -> None:
    raw_record = make_record(
        name="trace_mismatch",
        sequence="AACCGGTT",
        qualities=[10, 20, 30, 40, 50, 40, 30, 20],
        base_positions=[5, 15, 25, 35, 45, 55, 65, 75],
    )
    trim_result = trim_sequence_record(
        raw_record,
        TrimConfig(left_trim=2, right_trim=2),
    )

    alignment_result = align_trimmed_read_to_reference(
        raw_record=raw_record,
        trim_result=trim_result,
        reference_text="CCGA",
        strand_policy="forward",
    )
    event_rows = alignment_events_to_rows(alignment_result)

    assert len(event_rows) == 1
    assert event_rows[0]["column"] == 4
    assert event_rows[0]["type"] == "mismatch"
    assert event_rows[0]["ref_pos"] == 4
    assert event_rows[0]["query_pos"] == 4
    assert event_rows[0]["ref_base"] == "A"
    assert event_rows[0]["query_base"] == "G"
    assert event_rows[0]["qscore"] == 40
    assert event_rows[0]["trace_x"] == 55


def test_alignment_events_use_display_trace_coordinates_for_reverse_complement_samples() -> (
    None
):
    raw_record = make_record(
        name="trace_display_trace_x",
        sequence="GTTTT",
        qualities=[10, 20, 30, 40, 50],
        base_positions=[5, 15, 25, 35, 45],
    )
    raw_record.orientation = "reverse_complement"
    trim_result = trim_sequence_record(raw_record, TrimConfig())

    alignment_result = align_trimmed_read_to_reference(
        raw_record=raw_record,
        trim_result=trim_result,
        reference_text="AAAAT",
        strand_policy="forward",
    )
    event_rows = alignment_events_to_rows(alignment_result)

    assert len(event_rows) == 1
    assert event_rows[0]["column"] == 5
    assert event_rows[0]["type"] == "mismatch"
    assert event_rows[0]["query_pos"] == 5
    assert event_rows[0]["trace_x"] == 94


def _scan_flanking_qualities(qualities, query_indices, column):
    """Reference oracle: the original per-column scan, kept to pin behaviour."""
    current = query_indices[column]
    if current >= 0:
        left = qualities[current - 1] if current - 1 >= 0 else None
        right = qualities[current + 1] if current + 1 < len(qualities) else None
        return left, right
    previous = next(
        (query_indices[i] for i in range(column - 1, -1, -1) if query_indices[i] >= 0),
        None,
    )
    following = next(
        (
            query_indices[i]
            for i in range(column + 1, len(query_indices))
            if query_indices[i] >= 0
        ),
        None,
    )
    return (
        None if previous is None else qualities[previous],
        None if following is None else qualities[following],
    )


def _scan_context_index(indices, column):
    if indices[column] >= 0:
        return indices[column]
    for i in range(column + 1, len(indices)):
        if indices[i] >= 0:
            return indices[i]
    for i in range(column - 1, -1, -1):
        if indices[i] >= 0:
            return indices[i]
    return None


def test_alignment_events_flanks_and_context_match_column_scan() -> None:
    # Reference overhangs on both sides plus an internal insertion and deletion,
    # so gap columns occur at the ends and in the middle of the alignment.
    reference = "TTTTTTGGACGTACGTTAGCATGCCAGTAAAAAA"
    read = "GGACGTACGTCTAGCATGCAGTA"
    qualities = list(range(10, 10 + len(read)))
    raw_record = make_record(name="gappy", sequence=read, qualities=qualities)
    trim_result = trim_sequence_record(raw_record, TrimConfig())

    result = align_trimmed_read_to_reference(
        raw_record=raw_record,
        trim_result=trim_result,
        reference_text=reference,
        strand_policy="forward",
        context_window=3,
    )

    target_indices = [-1 if char == "-" else 0 for char in result.aligned_reference]
    query_indices = [-1 if char == "-" else 0 for char in result.aligned_query]
    next_target = next_query = 0
    for column, (ref_char, query_char) in enumerate(
        zip(result.aligned_reference, result.aligned_query, strict=True)
    ):
        if ref_char != "-":
            target_indices[column] = next_target
            next_target += 1
        if query_char != "-":
            query_indices[column] = next_query
            next_query += 1

    reference_sequence = reference
    assert any(event.event_type == "deletion" for event in result.events)
    assert any(event.event_type == "insertion" for event in result.events)
    for event in result.events:
        assert event.column_index is not None
        column = event.column_index - 1
        assert (event.flank_q_left, event.flank_q_right) == _scan_flanking_qualities(
            qualities, query_indices, column
        )
        ref_index = _scan_context_index(target_indices, column)
        query_index = _scan_context_index(query_indices, column)
        assert (
            event.context_ref
            == reference_sequence[max(ref_index - 3, 0) : ref_index + 4]
        )
        assert event.context_query == read[max(query_index - 3, 0) : query_index + 4]
