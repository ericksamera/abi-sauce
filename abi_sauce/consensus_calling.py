"""Call an assembly's consensus base by base, weighting reads by quality.

Each read that covers a column votes for what it has there: a base, or a gap
when the read runs through the column without a base (another read has an
extra base). A gap's quality is the lower of the read's bases either side,
since that is how sure the read is that nothing lies between them. Outside a
read (before its first base or after its last) it has no vote.

Votes are added up in Phred units: a read's quality Q is how sure it is, on a
log scale, so summing qualities multiplies the reads' error probabilities, as
if they were independent. The allele with the highest sum wins, and the
consensus quality is its lead over the runner-up: two Q15 reads saying A (30)
against one Q40 read saying G (40) give G at consensus Q10. This is how
phrap and CAP3 call a consensus. A low-quality base counts for little, and a
read's single extra base (an over-called homopolymer) is outvoted by the
gaps of the reads around it.

Where the consensus quality is below a threshold (Q20 by default), the
consensus says N rather than guess; where a gap wins, the column has no base.
An N read base, or a mixed-base call (W, K, R, Y, M, S...), carries no choice
of base and does not vote.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass, field
from typing import Final

from abi_sauce.assembly_types import ConflictResolution

GAP: Final[str] = "-"
DEFAULT_MIN_CONSENSUS_QUALITY: Final[int] = 20
MAX_CONSENSUS_QUALITY: Final[int] = 90
# A read without qualities (a FASTA read, say) counts as this.
UNKNOWN_QUALITY: Final[int] = 20
# What a read can vote for. N and mixed-base calls (IUPAC W, K, R, Y, M, S...)
# say the read can't tell, so they don't vote.
_VOTING: Final[frozenset[str]] = frozenset("ACGT-")

ReadCell = tuple[str, int | None]  # (base or "-", quality)


@dataclass(frozen=True, slots=True)
class Vote:
    base: str  # A, C, G, T, N or "-"
    quality: int


@dataclass(frozen=True, slots=True)
class ConsensusCall:
    base: str  # the consensus base, "N", or "-" (no base in this column)
    quality: int  # 0 to MAX_CONSENSUS_QUALITY
    resolution: ConflictResolution
    # Reads that span the column (each votes, or would but for an N).
    depth: int = field(default=0, compare=False)


def _quality(value: int | None) -> int:
    return UNKNOWN_QUALITY if value is None else max(0, int(value))


def column_votes(rows: Sequence[Sequence[ReadCell]]) -> list[list[Vote]]:
    """Each column's votes, from each read's cells across the columns.

    A row is one read: ``("-", None)`` where it has no base. Gaps before the
    read's first base or after its last are outside it and do not vote.
    """
    length = max((len(row) for row in rows), default=0)
    votes: list[list[Vote]] = [[] for _ in range(length)]
    for row in rows:
        covered = [index for index, (base, _q) in enumerate(row) if base != GAP]
        if not covered:
            continue
        first, last = covered[0], covered[-1]
        previous_quality: int | None = None
        # The quality of the next base to the right, for each gap.
        next_quality: list[int | None] = [None] * len(row)
        upcoming: int | None = None
        for index in range(last, first - 1, -1):
            base, quality = row[index]
            if base != GAP:
                upcoming = _quality(quality)
            next_quality[index] = upcoming
        for index in range(first, last + 1):
            base, quality = row[index]
            if base != GAP:
                previous_quality = _quality(quality)
                votes[index].append(Vote(base.upper(), previous_quality))
                continue
            flanks = [
                value
                for value in (previous_quality, next_quality[index])
                if value is not None
            ]
            votes[index].append(Vote(GAP, min(flanks) if flanks else 0))
    return votes


def call_column(
    votes: Sequence[Vote],
    *,
    min_quality: int = DEFAULT_MIN_CONSENSUS_QUALITY,
) -> ConsensusCall:
    """The consensus of one column's votes (see the module docstring)."""
    scores: Counter[str] = Counter()
    counts: Counter[str] = Counter()
    for vote in votes:
        if vote.base not in _VOTING:
            continue  # N or a mixed-base call (W, K, R...): no vote
        scores[vote.base] += vote.quality
        counts[vote.base] += 1
    depth = len(votes)
    if not scores:
        return ConsensusCall("N", 0, "ambiguous", depth)
    ranked = sorted(scores, key=lambda base: (-scores[base], -counts[base], base))
    top = ranked[0]
    runner_up = scores[ranked[1]] if len(ranked) > 1 else 0
    quality = min(MAX_CONSENSUS_QUALITY, scores[top] - runner_up)
    if quality < min_quality:
        # Not sure enough: no base if a gap leads, otherwise N.
        return ConsensusCall(GAP if top == GAP else "N", quality, "ambiguous", depth)
    resolution: ConflictResolution
    if len(ranked) == 1:
        resolution = "single_read" if counts[top] == 1 else "concordant"
    elif counts[top] > max(counts[base] for base in ranked[1:]):
        resolution = "majority_resolved"
    else:
        resolution = "quality_resolved"
    return ConsensusCall(top, quality, resolution, depth)


def call_consensus(
    rows: Sequence[Sequence[ReadCell]],
    *,
    min_quality: int = DEFAULT_MIN_CONSENSUS_QUALITY,
) -> list[ConsensusCall]:
    """One call per column, from the reads' cells (see ``column_votes``)."""
    return [call_column(votes, min_quality=min_quality) for votes in column_votes(rows)]


def kept_range(
    qualities: Sequence[int],
    depths: Sequence[int] = (),
    *,
    run: int,
    min_quality: int,
    min_depth: int = 1,
) -> tuple[int, int] | None:
    """The consensus kept once its ends are trimmed, as ``[start, end)``.

    Each end is trimmed until ``run`` bases in a row are at least
    ``min_quality`` (and, with ``min_depth`` 2, covered by two reads or more).
    Only the ends: a weak stretch inside stays, as Ns where it falls below the
    N threshold. A consensus shorter than ``run`` needs all its bases good.
    ``run`` 0 keeps everything. None when no stretch is good enough: then
    nothing is trimmed, rather than everything.
    """
    length = len(qualities)
    if run <= 0 or length == 0:
        return 0, length
    window = min(run, length)
    good = [
        quality >= min_quality
        and (depths[index] if index < len(depths) else min_depth) >= min_depth
        for index, quality in enumerate(qualities)
    ]
    streak = 0
    start: int | None = None
    for index, ok in enumerate(good):
        streak = streak + 1 if ok else 0
        if streak == window:
            start = index - window + 1
            break
    if start is None:
        return None
    streak = 0
    end = length
    for index in range(length - 1, -1, -1):
        streak = streak + 1 if good[index] else 0
        if streak == window:
            end = index + window
            break
    return start, end


__all__ = [
    "DEFAULT_MIN_CONSENSUS_QUALITY",
    "GAP",
    "MAX_CONSENSUS_QUALITY",
    "UNKNOWN_QUALITY",
    "ConsensusCall",
    "ReadCell",
    "Vote",
    "call_column",
    "call_consensus",
    "column_votes",
    "kept_range",
]
