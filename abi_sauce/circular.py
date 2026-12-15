"""Circular references: reads that run across a plasmid's origin.

A circular reference is stored and numbered like a linear one, from position 1.
Aligned to it as a linear sequence, a read across the origin would come out in
two pieces: one part placed, the rest hanging off an end.

Here each read is aligned once to the reference with its first bases appended
(as many as the read could need), which finds where the read sits on the
circle. The reads are then shown on a *frame*: the reference rotated to start
at ``offset``, picked so that no read runs across the frame's ends.

- With no read across the origin the offset is 0, so nothing changes.
- Otherwise the frame starts where the reads that run across the origin
  start: the first base after the last stretch no read covers before the
  origin. Positions keep the reference's own numbering, so they run on past
  the end and round to 1.
- When the reads cover the whole circle, some read has to be cut: the frame
  starts where the fewest reads do, at the origin when that is as good. Those
  reads are aligned to the frame as before, and listed in ``split``.

Each read's alignment is moved onto the frame rather than aligned again, so a
circular reference costs one alignment per read, against a slightly longer
sequence.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from typing import Any, Final

import numpy as np
from Bio import Align

from abi_sauce.alignment_policy import (
    AlignmentStrand,
    SelectedOrientedAlignment,
    select_best_oriented_alignment,
)

# Bases appended beyond a read's own length, for its gaps against the reference.
EXTENSION_MARGIN: Final[int] = 100


@dataclass(frozen=True, slots=True)
class CircularFrame:
    """Where a circular reference is cut to be shown as a line.

    ``offset`` is the 0-based reference index the frame starts at; ``split``
    holds the indices (into the aligned queries) of reads that still run across
    the frame's ends, which only happens when the reads cover the whole circle.
    """

    length: int
    offset: int = 0
    split: tuple[int, ...] = ()

    def position(self, index: int) -> int:
        """The 1-based reference position of 0-based frame index ``index``."""
        return (index + self.offset) % self.length + 1

    def rotate(self, sequence: str) -> str:
        """``sequence`` (the reference) as the frame shows it."""
        return sequence[self.offset :] + sequence[: self.offset]


def wrapped_position(position: int, length: int | None) -> int:
    """A 1-based position that may run on past a circle's end, back on it."""
    return (position - 1) % length + 1 if length else position


def extension_length(reference_length: int, query_length: int) -> int:
    """How many of the reference's first bases to append for one read."""
    return min(
        reference_length,
        query_length + max(EXTENSION_MARGIN, query_length // 2),
    )


def aligned_span(alignment: Any) -> tuple[int, int] | None:
    """First and one-past-last target index of the columns where both sequences
    have a base, or None when there are none."""
    coordinates = np.asarray(alignment.coordinates)
    start: int | None = None
    end: int | None = None
    for index in range(1, coordinates.shape[1]):
        target_step = coordinates[0, index] - coordinates[0, index - 1]
        query_step = coordinates[1, index] - coordinates[1, index - 1]
        if target_step > 0 and query_step > 0:
            if start is None:
                start = int(coordinates[0, index - 1])
            end = int(coordinates[0, index])
    if start is None or end is None:
        return None
    return start, end


def crosses(offset: int, start: int, size: int, length: int) -> bool:
    """Whether a read covering ``size`` bases from ``start`` on a circle of
    ``length`` runs across the cut before index ``offset``."""
    if size > length:
        return True
    return 0 < (offset - start) % length < size


def choose_offset(
    spans: Sequence[tuple[int, int]], length: int
) -> tuple[int, tuple[int, ...]]:
    """Where to cut the circle, and which spans still cross the cut.

    ``spans`` are (start, size) on the circle, start in ``range(length)``.
    """
    if length <= 0 or not any(start + size > length for start, size in spans):
        return 0, ()

    covered = np.zeros(length + 1, dtype=np.int64)
    for start, size in spans:
        if size >= length:
            covered[0] += 1
            covered[length] -= 1
            continue
        end = start + size
        covered[start] += 1
        if end <= length:
            covered[end] -= 1
        else:
            covered[length] -= 1
            covered[0] += 1
            covered[end - length] -= 1
    depth = np.cumsum(covered[:length])
    uncovered = np.flatnonzero(depth == 0)
    if uncovered.size:
        # The last position no read covers before the origin; the frame starts
        # just after it, where the reads across the origin begin.
        offset = (int(uncovered[-1]) + 1) % length
        return offset, ()

    # Every base is covered: cut where the fewest reads cross, preferring the
    # origin, then the nearest cut before it.
    crossing = np.zeros(length + 1, dtype=np.int64)
    for start, size in spans:
        if size >= length:
            crossing[0] += 1
            crossing[length] -= 1
            continue
        first = start + 1
        last = start + size  # exclusive
        if last <= length:
            crossing[first] += 1
            crossing[last] -= 1
        else:
            crossing[first] += 1
            crossing[length] -= 1
            crossing[0] += 1
            crossing[last - length] -= 1
    counts = np.cumsum(crossing[:length])
    fewest = int(np.min(counts))
    order = [0, *range(length - 1, 0, -1)]
    offset = next(cut for cut in order if counts[cut] == fewest)
    split = tuple(
        index
        for index, (start, size) in enumerate(spans)
        if crosses(offset, start, size, length)
    )
    return offset, split


def rotate_alignment(
    selected: SelectedOrientedAlignment,
    *,
    span: tuple[int, int],
    frame: CircularFrame,
    frame_sequence: str,
) -> SelectedOrientedAlignment | None:
    """The same alignment on the frame, or None when it runs across its ends.

    ``span`` is the alignment's ``aligned_span`` on the extended reference. The
    reference's unaligned ends become end gaps on the frame; bases of the read
    hanging off either end stay next to its aligned part.
    """
    start, end = span
    length = frame.length
    frame_start = (start - frame.offset) % length
    frame_end = frame_start + (end - start)
    if frame_end > length:
        return None

    coordinates = np.asarray(selected.alignment.coordinates)
    steps = [
        (
            int(coordinates[0, index] - coordinates[0, index - 1]),
            int(coordinates[1, index] - coordinates[1, index - 1]),
        )
        for index in range(1, coordinates.shape[1])
    ]
    both = [index for index, (dt, dq) in enumerate(steps) if dt > 0 and dq > 0]
    if not both:
        return None
    first, last = both[0], both[-1]
    leading_query = sum(dq for _dt, dq in steps[:first])
    trailing_query = sum(dq for _dt, dq in steps[last + 1 :])

    moved: list[tuple[int, int]] = []
    if frame_start:
        moved.append((frame_start, 0))
    if leading_query:
        moved.append((0, leading_query))
    moved.extend(steps[first : last + 1])
    if trailing_query:
        moved.append((0, trailing_query))
    if length - frame_end:
        moved.append((length - frame_end, 0))

    target = [0]
    query = [0]
    for dt, dq in moved:
        target.append(target[-1] + dt)
        query.append(query[-1] + dq)
    alignment: Any = Align.Alignment(
        [frame_sequence, selected.sequence], np.array([target, query])
    )
    alignment.score = selected.score
    return SelectedOrientedAlignment(
        strand=selected.strand,
        sequence=selected.sequence,
        qualities=selected.qualities,
        alignment=alignment,
        score=selected.score,
    )


def align_on_circle(
    *,
    reference_sequence: str,
    queries: Sequence[tuple[str, list[int] | None]],
    aligner: Align.PairwiseAligner,
    allowed_strands: tuple[AlignmentStrand, ...],
    counts: Callable[[SelectedOrientedAlignment, str], bool] | None = None,
) -> tuple[CircularFrame, str, list[SelectedOrientedAlignment | None]]:
    """Align reads to a circular reference and move them onto one frame.

    ``queries`` are (display sequence, display qualities), as
    ``select_best_oriented_alignment`` takes them. ``counts`` says whether a
    read's alignment (on the extended reference, given as the second argument)
    should decide where the circle is cut; reads it turns down, such as those
    too poor to place, still get an alignment.

    Returns the frame, the reference as the frame shows it, and one alignment
    per query on that sequence (None where a query is empty or can't align).
    """
    length = len(reference_sequence)
    found: list[tuple[SelectedOrientedAlignment, tuple[int, int]] | None] = []
    not_counted: set[int] = set()
    for sequence, qualities in queries:
        if not sequence or not length:
            found.append(None)
            continue
        extended = (
            reference_sequence
            + reference_sequence[: extension_length(length, len(sequence))]
        )
        selected = select_best_oriented_alignment(
            target_sequence=extended,
            display_query_sequence=sequence,
            display_query_qualities=qualities,
            aligner=aligner,
            allowed_strands=allowed_strands,
        )
        span = None if selected is None else aligned_span(selected.alignment)
        if selected is None or span is None:
            found.append(None)
            continue
        if counts is not None and not counts(selected, extended):
            not_counted.add(len(found))
        found.append((selected, span))

    counted = [
        index
        for index, item in enumerate(found)
        if item is not None and index not in not_counted
    ]
    spans = []
    for index in counted:
        item = found[index]
        assert item is not None
        start, end = item[1]
        spans.append((start % length, end - start))
    offset, split_spans = choose_offset(spans, length)
    frame = CircularFrame(
        length=length,
        offset=offset,
        split=tuple(counted[index] for index in split_spans),
    )
    frame_sequence = frame.rotate(reference_sequence)

    aligned: list[SelectedOrientedAlignment | None] = []
    for (sequence, qualities), item in zip(queries, found, strict=True):
        if item is None:
            aligned.append(None)
            continue
        selected, span = item
        moved = rotate_alignment(
            selected, span=span, frame=frame, frame_sequence=frame_sequence
        )
        if moved is None:
            # Across the frame's ends: aligned to the frame as a line.
            moved = select_best_oriented_alignment(
                target_sequence=frame_sequence,
                display_query_sequence=sequence,
                display_query_qualities=qualities,
                aligner=aligner,
                allowed_strands=allowed_strands,
            )
        aligned.append(moved)
    return frame, frame_sequence, aligned


__all__ = [
    "EXTENSION_MARGIN",
    "CircularFrame",
    "align_on_circle",
    "aligned_span",
    "choose_offset",
    "crosses",
    "extension_length",
    "rotate_alignment",
    "wrapped_position",
]
