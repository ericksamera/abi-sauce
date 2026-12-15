from __future__ import annotations

from abi_sauce.assembly_types import AssemblyConfig
from abi_sauce.models import SequenceRecord, TraceData
from abi_sauce.reference_alignment_multi import align_trimmed_reads_to_reference
from abi_sauce.trimming import TrimConfig, trim_sequence_record


def make_record(
    *,
    name: str,
    sequence: str,
    qualities: list[int] | None = None,
    base_positions: list[int] | None = None,
) -> SequenceRecord:
    resolved_base_positions = base_positions or list(
        range(5, 5 + (10 * len(sequence)), 10)
    )
    trace_length = max(resolved_base_positions[-1] + 10, 200)
    return SequenceRecord(
        record_id=f"{name}_id",
        name=name,
        description="synthetic shared-reference alignment record",
        sequence=sequence,
        source_format="abi",
        qualities=qualities,
        trace_data=TraceData(
            channels={
                "DATA9": list(range(trace_length)),
                "DATA10": [value * 2 for value in range(trace_length)],
                "DATA11": [value * 3 for value in range(trace_length)],
                "DATA12": [value * 4 for value in range(trace_length)],
            },
            base_positions=resolved_base_positions,
            channel_order="GATC",
        ),
    )


def make_inputs():
    raw_records_by_source_filename = {
        "read_1.ab1": make_record(
            name="read_1",
            sequence="AACCGGTT",
            qualities=[40] * 8,
        ),
        "read_2.ab1": make_record(
            name="read_2",
            sequence="AACCGGTT",
            qualities=[38] * 8,
        ),
        "read_3.ab1": make_record(
            name="read_3",
            sequence="AACCGGTA",
            qualities=[35] * 8,
        ),
        "read_ins.ab1": make_record(
            name="read_ins",
            sequence="AACCGGGTT",
            qualities=[30] * 9,
        ),
        "read_bad.ab1": make_record(
            name="read_bad",
            sequence="TTTTTTTT",
            qualities=[20] * 8,
        ),
    }
    trim_results_by_source_filename = {
        source_filename: trim_sequence_record(record, TrimConfig())
        for source_filename, record in raw_records_by_source_filename.items()
    }
    return raw_records_by_source_filename, trim_results_by_source_filename


def test_align_trimmed_reads_to_reference_builds_shared_reference_consensus() -> None:
    raw_records_by_source_filename, trim_results_by_source_filename = make_inputs()

    result = align_trimmed_reads_to_reference(
        source_filenames=("read_1.ab1", "read_2.ab1", "read_3.ab1", "read_bad.ab1"),
        raw_records_by_source_filename=raw_records_by_source_filename,
        trim_results_by_source_filename=trim_results_by_source_filename,
        reference_text=">ref\nAACCGGTT\n",
        strand_policy="forward",
        config=AssemblyConfig(
            min_overlap_length=6,
            min_percent_identity=80.0,
            quality_margin=3,
        ),
    )

    assert result.reference_name == "ref"
    assert result.accepted is True
    assert result.included_member_count == 3
    assert result.excluded_member_count == 1
    assert result.gapped_reference == "AACCGGTT"
    assert result.consensus_sequence == "AACCGGTT"
    assert result.columns[-1].ref_base == "T"
    assert result.columns[-1].support_counts == (("T", 2), ("A", 1))
    assert result.columns[-1].consensus_base == "T"
    assert result.columns[-1].resolution == "majority_resolved"

    excluded_member = next(member for member in result.members if not member.included)
    assert excluded_member.source_filename == "read_bad.ab1"
    assert excluded_member.inclusion_reason is not None
    assert excluded_member.inclusion_reason.startswith("overlap length below threshold")


def test_align_trimmed_reads_to_reference_resolves_insertion_buckets() -> None:
    raw_records_by_source_filename, trim_results_by_source_filename = make_inputs()

    result = align_trimmed_reads_to_reference(
        source_filenames=("read_1.ab1", "read_2.ab1", "read_ins.ab1"),
        raw_records_by_source_filename=raw_records_by_source_filename,
        trim_results_by_source_filename=trim_results_by_source_filename,
        reference_text=">ref\nAACCGGTT\n",
        strand_policy="forward",
        config=AssemblyConfig(
            min_overlap_length=6,
            min_percent_identity=80.0,
            quality_margin=3,
        ),
    )

    insertion_column = next(
        column for column in result.columns if column.anchor_kind == "insertion"
    )

    assert result.accepted is True
    assert result.gapped_reference.count("-") == 1
    assert insertion_column.ref_base == "-"
    assert insertion_column.consensus_base != "-"
    assert insertion_column.resolution == "single_read"
    assert insertion_column.non_gap_member_count == 1
    assert insertion_column.gap_member_count == 2


_GAP_REFERENCE = (
    "ATGACCGTTAGCAAGGTCTACGGATCCTTGACAGCTAGTCAGGTACCAATGCGTAAC"
    "GGTCTAGCATGCATCGGAATTCTGACGTAGCATCGATAGCTAGCTTGCAGGACTAAC"
)


def _align_gap_reads(*reads: tuple[str, str, int]):
    raw_records_by_source_filename = {
        f"{name}.ab1": make_record(
            name=name, sequence=sequence, qualities=[quality] * len(sequence)
        )
        for name, sequence, quality in reads
    }
    trim_results_by_source_filename = {
        source_filename: trim_sequence_record(
            record, TrimConfig(quality_trim_enabled=False)
        )
        for source_filename, record in raw_records_by_source_filename.items()
    }
    return align_trimmed_reads_to_reference(
        source_filenames=tuple(raw_records_by_source_filename),
        raw_records_by_source_filename=raw_records_by_source_filename,
        trim_results_by_source_filename=trim_results_by_source_filename,
        reference_text=f">ref\n{_GAP_REFERENCE}\n",
        strand_policy="forward",
    )


def _reference_column(result, ref_pos: int):
    return next(column for column in result.columns if column.ref_pos == ref_pos)


def test_a_deletion_in_most_reads_wins_the_consensus() -> None:
    deleted = _GAP_REFERENCE[:50] + _GAP_REFERENCE[53:]
    result = _align_gap_reads(
        ("del_1", deleted, 40), ("del_2", deleted, 40), ("full", _GAP_REFERENCE, 15)
    )

    for ref_pos in (51, 52, 53):
        column = _reference_column(result, ref_pos)
        assert column.consensus_base == "-"
        assert column.resolution == "deleted"
        assert column.support_counts == (("-", 2), (_GAP_REFERENCE[ref_pos - 1], 1))
    assert result.consensus_sequence == deleted


def test_an_insertion_in_one_read_of_three_is_left_out() -> None:
    inserted = _GAP_REFERENCE[:60] + "G" + _GAP_REFERENCE[60:]
    result = _align_gap_reads(
        ("a", _GAP_REFERENCE, 40), ("b", _GAP_REFERENCE, 40), ("ins", inserted, 20)
    )

    (insertion_column,) = [
        column for column in result.columns if column.anchor_kind == "insertion"
    ]
    assert insertion_column.consensus_base == "-"
    assert insertion_column.resolution == "majority_resolved"
    assert dict(insertion_column.support_counts) == {"-": 2, "G": 1}
    assert result.consensus_sequence == _GAP_REFERENCE


def test_reads_do_not_vote_past_their_ends() -> None:
    short = _GAP_REFERENCE[:80]
    result = _align_gap_reads(("full", _GAP_REFERENCE, 40), ("short", short, 40))

    column = _reference_column(result, 100)
    assert column.consensus_base == _GAP_REFERENCE[99]
    assert column.support_counts == ((_GAP_REFERENCE[99], 1),)
    assert result.consensus_sequence == _GAP_REFERENCE


def test_a_deletion_against_a_base_of_equal_quality_is_ambiguous() -> None:
    deleted = _GAP_REFERENCE[:50] + _GAP_REFERENCE[51:]
    result = _align_gap_reads(("full", _GAP_REFERENCE, 40), ("del", deleted, 40))

    column = _reference_column(result, 51)
    assert column.consensus_base == "N"
    assert column.resolution == "ambiguous"


def test_one_placed_read_is_a_result_and_none_says_why() -> None:
    raw_records_by_source_filename, trim_results_by_source_filename = make_inputs()
    config = AssemblyConfig(min_overlap_length=6, min_percent_identity=80.0)

    def aligned(*names: str):
        return align_trimmed_reads_to_reference(
            source_filenames=names,
            raw_records_by_source_filename=raw_records_by_source_filename,
            trim_results_by_source_filename=trim_results_by_source_filename,
            reference_text=">ref\nAACCGGTT\n",
            strand_policy="forward",
            config=config,
        )

    # One read fits, the other doesn't: the one is shown, like any result.
    one = aligned("read_1.ab1", "read_bad.ab1")
    assert one.accepted is True and one.rejection_reason is None
    assert (one.included_member_count, one.excluded_member_count) == (1, 1)
    assert one.consensus_sequence == "AACCGGTT"
    # None fits: rejected, saying what it takes to be placed.
    none = aligned("read_bad.ab1")
    assert none.accepted is False
    assert none.rejection_reason == (
        "No read fits the reference: none is at least 80% identical to it over "
        "6 bases (Advanced, in Edit)."
    )
