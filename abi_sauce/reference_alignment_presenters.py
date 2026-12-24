from __future__ import annotations

from abi_sauce.number_text import percent_text
from abi_sauce.reference_alignment_types import AlignmentResult


def alignment_events_to_rows(
    result: AlignmentResult,
    *,
    include_matches: bool = False,
) -> list[dict[str, object]]:
    """Convert alignment events into Streamlit-table-friendly rows."""
    rows: list[dict[str, object]] = []
    for event in result.events:
        if not include_matches and event.event_type == "match":
            continue
        rows.append(
            {
                "column": event.column_index,
                "ref_pos": event.ref_pos,
                "query_pos": event.query_pos,
                "type": event.event_type,
                "ref_base": event.ref_base,
                "query_base": event.query_base,
                "qscore": event.qscore,
                "flank_q_left": event.flank_q_left,
                "flank_q_right": event.flank_q_right,
                "trace_x": event.trace_x,
                "context_ref": event.context_ref,
                "context_query": event.context_query,
            }
        )
    return rows


def format_alignment_block(
    result: AlignmentResult,
    *,
    line_width: int = 80,
) -> str:
    """Render a three-line gapped alignment block for display."""
    lines: list[str] = []
    for start in range(0, len(result.aligned_reference), line_width):
        end = start + line_width
        lines.append(result.aligned_reference[start:end])
        lines.append(result.match_line[start:end])
        lines.append(result.aligned_query[start:end])
        lines.append("")
    return "\n".join(lines).rstrip()


def _plural(count: int, noun: str, plural: str | None = None) -> str:
    return f"{count:,} {noun if count == 1 else (plural or noun + 's')}"


def covered_span_summary(result: AlignmentResult) -> str:
    """One line for a read on a reference, counted only where the read covers it.

    The result's own identity and indel counts include the reference beyond
    the read's ends (as deletions), which says more about the reference's
    length than about the read: here the span runs from the first to the last
    column where both have a base, and gaps inside it are the read's indels.
    """
    reference = result.aligned_reference
    query = result.aligned_query
    both = [
        column
        for column, (ref_base, query_base) in enumerate(zip(reference, query))
        if ref_base != "-" and query_base != "-"
    ]
    strand = result.strand.replace("_", "-")
    if not both:
        return f"{strand} · the read doesn't overlap the reference"
    first, last = both[0], both[-1]
    overlap = matches = insertions = deletions = 0
    for ref_base, query_base in zip(
        reference[first : last + 1], query[first : last + 1]
    ):
        if ref_base == "-":
            insertions += 1
        elif query_base == "-":
            deletions += 1
        else:
            overlap += 1
            matches += ref_base.upper() == query_base.upper()
    span_start = len(reference[:first].replace("-", "")) + 1
    span_end = len(reference[: last + 1].replace("-", ""))
    across = ""
    if result.circular:
        # The reference is shown from origin_offset: back to its own numbering.
        length = len(reference.replace("-", ""))
        span_start = (span_start - 1 + result.origin_offset) % length + 1
        span_end = (span_end - 1 + result.origin_offset) % length + 1
        across = " (across the origin)" if span_end < span_start else ""
    return " · ".join(
        [
            strand,
            f"reference {span_start:,}–{span_end:,}{across}",
            f"{percent_text(100 * matches / overlap)} identity over {overlap:,} bp",
            _plural(overlap - matches, "mismatch", "mismatches"),
            _plural(insertions, "insertion"),
            _plural(deletions, "deletion"),
        ]
    )


__all__ = [
    "alignment_events_to_rows",
    "covered_span_summary",
    "format_alignment_block",
]
