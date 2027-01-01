from __future__ import annotations

from abi_sauce.models import SequenceRecord
from abi_sauce.reference_alignment_exports import circular_frame_note
from abi_sauce.reference_alignment_types import ReferenceMultiAlignmentResult


def format_reference_multi_alignment_fasta(
    result: ReferenceMultiAlignmentResult,
    *,
    consensus_name: str | None = None,
) -> str:
    """Render a shared-reference multi-read alignment as gapped FASTA."""
    note = circular_frame_note(result.circular, result.origin_offset)
    lines = [f">{result.reference_name}{note}", result.gapped_reference]

    members_by_index = {
        member.member_index: member for member in result.members if member.included
    }
    for member_index, aligned_sequence in zip(
        result.included_member_indices,
        result.aligned_member_sequences,
        strict=True,
    ):
        member = members_by_index[member_index]
        lines.append(f">{member.display_name}__{member.chosen_strand}")
        lines.append(aligned_sequence)

    resolved_consensus_name = (
        consensus_name.strip()
        if isinstance(consensus_name, str) and consensus_name.strip()
        else f"{result.reference_name}_consensus"
    )
    lines.append(f">{resolved_consensus_name}__gapped_consensus")
    lines.append(result.gapped_consensus)
    return "\n".join(lines) + "\n"


def uncovered_gaps_text(result: ReferenceMultiAlignmentResult) -> str:
    """The reference positions between reads that no read covers: "901–2,000"."""
    return ", ".join(
        f"{first:,}" if first == last else f"{first:,}–{last:,}"
        for first, last in result.uncovered_gaps
    )


def consensus_record_from_reference_multi_result(
    result: ReferenceMultiAlignmentResult,
    *,
    name: str | None = None,
) -> SequenceRecord:
    """Project a shared-reference multi-read alignment consensus into a SequenceRecord."""
    consensus_name = (
        name.strip()
        if isinstance(name, str) and name.strip()
        else f"{result.reference_name}_consensus"
    )
    return SequenceRecord(
        record_id=consensus_name,
        name=consensus_name,
        description=(
            f"reference-guided consensus from {result.included_member_count} included reads"
            + (
                f", read from position {result.origin_offset + 1} of a circular reference"
                if result.circular and result.origin_offset
                else ""
            )
            + (
                f", N where no read covers the reference ({uncovered_gaps_text(result)})"
                if result.uncovered_gaps
                else ""
            )
        ),
        sequence=result.consensus_sequence,
        source_format="alignment",
        orientation="forward",
        qualities=None,
        trace_data=None,
        annotations={
            "alignment_engine_kind": "reference_multi",
            "reference_name": result.reference_name,
            "member_filenames": [member.source_filename for member in result.members],
            "included_member_count": result.included_member_count,
            "excluded_member_count": result.excluded_member_count,
            "ambiguous_column_count": result.ambiguous_column_count,
            "alignment_accepted": result.accepted,
            "alignment_rejection_reason": result.rejection_reason,
            "reference_circular": result.circular,
            # The consensus follows the reference shown from this 0-based index.
            "reference_origin_offset": result.origin_offset,
        },
    )


__all__ = [
    "format_reference_multi_alignment_fasta",
    "consensus_record_from_reference_multi_result",
    "uncovered_gaps_text",
]
