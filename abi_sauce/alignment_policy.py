from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any, Final, Literal

from Bio import Align

from abi_sauce.orientation import reverse_complement_sequence

AlignmentStrand = Literal["forward", "reverse_complement"]
AlignmentStrandPolicy = Literal["auto", "forward", "reverse_complement"]


@dataclass(frozen=True, slots=True)
class SelectedOrientedAlignment:
    """One chosen alignment plus the oriented query sequence it used."""

    strand: AlignmentStrand
    sequence: str
    qualities: list[int] | None
    alignment: Any
    score: float


def build_semiglobal_aligner(
    *,
    match_score: float = 1.0,
    mismatch_score: float = -1.0,
    open_internal_gap_score: float = -3.0,
    extend_internal_gap_score: float = -1.0,
) -> Align.PairwiseAligner:
    """Build a global aligner with free terminal gaps and penalized internal gaps."""
    aligner = Align.PairwiseAligner(mode="global")
    aligner.match_score = match_score
    aligner.mismatch_score = mismatch_score

    aligner.open_internal_insertion_score = open_internal_gap_score
    aligner.extend_internal_insertion_score = extend_internal_gap_score
    aligner.open_internal_deletion_score = open_internal_gap_score
    aligner.extend_internal_deletion_score = extend_internal_gap_score

    aligner.open_left_insertion_score = 0.0
    aligner.extend_left_insertion_score = 0.0
    aligner.open_right_insertion_score = 0.0
    aligner.extend_right_insertion_score = 0.0
    aligner.open_left_deletion_score = 0.0
    aligner.extend_left_deletion_score = 0.0
    aligner.open_right_deletion_score = 0.0
    aligner.extend_right_deletion_score = 0.0

    return aligner


def oriented_qualities(
    display_qualities: list[int] | None,
    *,
    strand: AlignmentStrand,
) -> list[int] | None:
    """Return display-oriented qualities in the requested strand orientation."""
    if display_qualities is None:
        return None
    if strand == "forward":
        return [int(value) for value in display_qualities]
    return [int(value) for value in reversed(display_qualities)]


def alignment_strands_for_policy(
    strand_policy: AlignmentStrandPolicy,
) -> tuple[AlignmentStrand, ...]:
    """Return the strand search order for one alignment policy."""
    if strand_policy == "auto":
        return ("forward", "reverse_complement")
    if strand_policy == "forward":
        return ("forward",)
    if strand_policy == "reverse_complement":
        return ("reverse_complement",)
    raise ValueError(f"Unsupported strand policy: {strand_policy}")


def select_best_oriented_alignment(
    *,
    target_sequence: str,
    display_query_sequence: str,
    display_query_qualities: list[int] | None,
    aligner: Align.PairwiseAligner,
    allowed_strands: tuple[AlignmentStrand, ...] | None = None,
) -> SelectedOrientedAlignment | None:
    """Align forward and/or reverse-complement query candidates and keep the best."""
    candidate_strands = (
        allowed_strands
        if allowed_strands is not None
        else ("forward", "reverse_complement")
    )
    oriented_sequences = {
        strand: (
            display_query_sequence
            if strand == "forward"
            else reverse_complement_sequence(display_query_sequence)
        )
        for strand in candidate_strands
    }

    # Pick the strand from scores alone (no traceback), then build the alignment
    # once. Earlier strands win ties, as before. ``next(iter(...))`` takes the
    # first optimal alignment without ``len()``, which would count every
    # co-optimal path.
    ranked_strands = _strands_by_descending_score(
        candidate_strands,
        scores={
            strand: float(aligner.score(target_sequence, oriented_sequences[strand]))
            for strand in candidate_strands
        },
    )
    for strand in ranked_strands:
        alignment = next(
            iter(aligner.align(target_sequence, oriented_sequences[strand])),
            None,
        )
        if alignment is None:
            continue
        return SelectedOrientedAlignment(
            strand=strand,
            sequence=oriented_sequences[strand],
            qualities=oriented_qualities(display_query_qualities, strand=strand),
            alignment=alignment,
            score=float(alignment.score),
        )

    return None


def _strands_by_descending_score(
    strands: tuple[AlignmentStrand, ...],
    *,
    scores: dict[AlignmentStrand, float],
) -> tuple[AlignmentStrand, ...]:
    """Order strands by score, keeping the original order among ties."""
    return tuple(sorted(strands, key=lambda strand: -scores[strand]))


# Identity over good columns only needs this many of them; with fewer, every
# column counts (a short or poor overlap can't be judged on a handful).
IDENTITY_MIN_GOOD_COLUMNS: Final[int] = 20


def alignment_overlap_metrics(
    alignment: Any,
    *,
    target_sequence: str,
    query_sequence: str,
    target_qualities: Sequence[int] | None = None,
    query_qualities: Sequence[int] | None = None,
    min_quality: int = 0,
) -> tuple[int, float]:
    """Return overlap length and percent identity across non-gap aligned columns.

    With ``min_quality`` and both reads' qualities, identity counts only the
    columns where both bases are at least that good (overlap length still
    counts every column), unless fewer than ``IDENTITY_MIN_GOOD_COLUMNS`` are.
    """
    overlap_length = 0
    match_count = 0
    good_length = 0
    good_matches = 0
    judge_quality = (
        min_quality > 0 and target_qualities is not None and query_qualities is not None
    )
    for target_index, query_index in zip(
        alignment.indices[0],
        alignment.indices[1],
        strict=True,
    ):
        resolved_target_index = int(target_index)
        resolved_query_index = int(query_index)
        if resolved_target_index < 0 or resolved_query_index < 0:
            continue
        overlap_length += 1
        matched = (
            target_sequence[resolved_target_index]
            == query_sequence[resolved_query_index]
        )
        if matched:
            match_count += 1
        if (
            judge_quality
            and target_qualities[resolved_target_index] >= min_quality  # type: ignore[index]
            and query_qualities[resolved_query_index] >= min_quality  # type: ignore[index]
        ):
            good_length += 1
            good_matches += matched

    return overlap_length, identity_percent(
        match_count, overlap_length, good_matches=good_matches, good_length=good_length
    )


def identity_percent(
    matches: int, length: int, *, good_matches: int = 0, good_length: int = 0
) -> float:
    """Percent identity: over the good columns when there are enough of them."""
    if good_length >= IDENTITY_MIN_GOOD_COLUMNS:
        return good_matches / good_length * 100.0
    return matches / length * 100.0 if length else 0.0
