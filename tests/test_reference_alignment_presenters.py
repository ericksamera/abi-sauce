from __future__ import annotations

from abi_sauce import reference_alignment as reference_alignment_module
from abi_sauce import reference_alignment_presenters
from abi_sauce import reference_alignment_types


def test_reference_alignment_module_reexports_types_and_presenters() -> None:
    assert (
        reference_alignment_module.AlignmentEvent
        is reference_alignment_types.AlignmentEvent
    )
    assert (
        reference_alignment_module.AlignmentResult
        is reference_alignment_types.AlignmentResult
    )
    assert (
        reference_alignment_module.ReferenceAlignmentColumn
        is reference_alignment_types.ReferenceAlignmentColumn
    )
    assert (
        reference_alignment_module.alignment_events_to_rows
        is reference_alignment_presenters.alignment_events_to_rows
    )
    assert (
        reference_alignment_module.format_alignment_block
        is reference_alignment_presenters.format_alignment_block
    )


def _result(
    aligned_reference: str, aligned_query: str, strand: str = "forward"
) -> reference_alignment_types.AlignmentResult:
    return reference_alignment_types.AlignmentResult(
        sample_name="read",
        reference_name="ref",
        strand=strand,  # type: ignore[arg-type]
        score=0.0,
        reference_start=None,
        reference_end=None,
        query_start=None,
        query_end=None,
        percent_identity=0.0,
        mismatch_count=0,
        insertion_count=0,
        deletion_count=0,
        aligned_reference=aligned_reference,
        match_line="",
        aligned_query=aligned_query,
        events=(),
    )


def test_covered_span_summary_counts_only_where_the_read_covers() -> None:
    # The reference runs on past both ends of the read: those columns aren't
    # deletions. Inside: one mismatch (G/T), one deleted base, one inserted.
    result = _result(
        "AAAACCGTA-CGTAAAA",
        "----CCTTAGC-T----",
        strand="reverse_complement",
    )
    assert reference_alignment_presenters.covered_span_summary(result) == (
        "reverse-complement · reference 5–12 · 85.7% identity over 7 bp"
        " · 1 mismatch · 1 insertion · 1 deletion"
    )


def test_covered_span_summary_without_an_overlap() -> None:
    assert reference_alignment_presenters.covered_span_summary(
        _result("ACGT----", "----ACGT")
    ) == ("forward · the read doesn't overlap the reference")
