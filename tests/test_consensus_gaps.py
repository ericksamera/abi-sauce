"""The reference consensus where no read covers the reference."""

from __future__ import annotations

import random

from abi_sauce.models import SequenceRecord
from abi_sauce.reference_alignment_multi import align_trimmed_reads_to_reference
from abi_sauce.reference_alignment_multi_exports import (
    consensus_record_from_reference_multi_result,
    uncovered_gaps_text,
)
from abi_sauce.reference_alignment_types import ReferenceMultiAlignmentResult
from abi_sauce.trimming import TrimConfig, trim_sequence_record

_random = random.Random(7)
REFERENCE = "".join(_random.choice("ACGT") for _ in range(900))


def _align(*reads: str, circular: bool = False) -> ReferenceMultiAlignmentResult:
    records = {
        f"read{index}.ab1": SequenceRecord(
            record_id=f"read{index}",
            name=f"read{index}",
            description="",
            sequence=read,
            source_format="abi",
            qualities=[40] * len(read),
        )
        for index, read in enumerate(reads, start=1)
    }
    return align_trimmed_reads_to_reference(
        source_filenames=tuple(records),
        raw_records_by_source_filename=records,
        trim_results_by_source_filename={
            name: trim_sequence_record(record, TrimConfig())
            for name, record in records.items()
        },
        reference_text=REFERENCE,
        circular=circular,
    )


def test_a_gap_between_reads_is_n_and_the_ends_are_left_out() -> None:
    result = _align(REFERENCE[100:300], REFERENCE[500:700])

    assert result.accepted
    assert (
        result.consensus_sequence == REFERENCE[100:300] + "N" * 200 + REFERENCE[500:700]
    )
    assert result.gapped_consensus.replace("-", "") == result.consensus_sequence
    assert result.uncovered_gaps == ((301, 500),)
    assert uncovered_gaps_text(result) == "301–500"
    # An N for no read isn't an ambiguous call.
    assert result.ambiguous_column_count == 0
    assert "301–500" in (
        consensus_record_from_reference_multi_result(result).description or ""
    )


def test_a_real_deletion_is_still_left_out() -> None:
    read = REFERENCE[100:300] + REFERENCE[303:500]
    result = _align(read, read)

    assert result.consensus_sequence == read
    assert result.uncovered_gaps == ()
    assert {
        column.ref_pos for column in result.columns if column.resolution == "deleted"
    } >= {302}


def test_overlapping_reads_have_no_gap() -> None:
    result = _align(REFERENCE[100:400], REFERENCE[350:700])

    assert result.consensus_sequence == REFERENCE[100:700]
    assert result.uncovered_gaps == ()


def test_a_gap_on_a_circular_reference_keeps_its_own_numbering() -> None:
    across_origin = REFERENCE[800:] + REFERENCE[:150]
    result = _align(across_origin, REFERENCE[250:500], circular=True)

    assert result.consensus_sequence == across_origin + "N" * 100 + REFERENCE[250:500]
    assert result.uncovered_gaps == ((151, 250),)
