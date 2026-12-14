"""Turn the New alignment dialog's choices into the alignments to create.

The user ticks reads and picks references (or none). The engine follows:
one read against a reference, several reads against a reference, two reads
joined without one, or three reads or more aligned with each other without
one (a multiple alignment, ``abi_sauce.msa``). Each read is screened against
the references
(``reference_screen``) and goes into the alignment of every picked reference it
fits, so a read in a stretch that two references share is placed on both.
Reads that go nowhere are listed with the reason.
"""

from __future__ import annotations

import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Final

from abi_sauce.alignment_state import AlignmentEngineKind
from abi_sauce.assembly_planning import overlap_words
from abi_sauce.msa import shared_words
from abi_sauce.reference_screen import FIT_PERCENT, SCREEN_WORD, fitting, screen_reads

# Placement rule for reads against a reference: a read is placed when it is at
# least this identical over at least this many aligned bases. Bases hanging off
# either end of the reference are not aligned, so they don't count against it.
# At the old 70% / 25 bp, a read of a gene 82-88% identical, a read only half
# from this gene (76%), and an unrelated read sharing 40 bp of primer or vector
# were all placed; correct reads, noisy ones included, are 96% or more.
PLACEMENT_IDENTITY: Final[float] = 90.0
PLACEMENT_OVERLAP: Final[int] = 50

_DATE = re.compile(r"(?<!\d)(20\d{2})(\d{2})(\d{2})(?!\d)")


@dataclass(frozen=True, slots=True)
class PlanReference:
    """A reference the user can pick: an id, its name and its sequence."""

    key: str
    name: str
    reference_text: str
    sequence: str
    # A plasmid: reads may run across its origin (abi_sauce.circular).
    circular: bool = False

    @property
    def screen_sequence(self) -> str:
        """The sequence to screen reads against: a circular one gets its first
        bases again at the end, so words across the origin count."""
        if not self.circular:
            return self.sequence
        return self.sequence + self.sequence[: SCREEN_WORD - 1]


@dataclass(frozen=True, slots=True)
class PlannedAlignment:
    reference: PlanReference | None
    source_filenames: tuple[str, ...]
    engine_kind: AlignmentEngineKind
    name: str


@dataclass(frozen=True, slots=True)
class UnplacedRead:
    source_filename: str
    reason: str


@dataclass(frozen=True, slots=True)
class AlignmentPlan:
    alignments: tuple[PlannedAlignment, ...]
    unplaced: tuple[UnplacedRead, ...]
    # Why nothing can be created yet, if so.
    problem: str | None = None
    # Things worth knowing before creating (reads likely left out, say).
    notes: tuple[str, ...] = ()


def engine_for(read_count: int, *, with_reference: bool) -> AlignmentEngineKind | None:
    """The engine a selection implies, or None when it implies none."""
    if with_reference:
        if read_count == 1:
            return "reference_single"
        return "reference_multi" if read_count >= 2 else None
    if read_count == 2:
        return "pairwise"
    return "msa" if read_count >= 3 else None


def suggest_base_name(source_filenames: Sequence[str]) -> str:
    """ "Run 2021-10-13" when every file name carries the same date, else from stems."""
    if not source_filenames:
        return "Alignment"
    dates = set()
    for filename in source_filenames:
        found = _DATE.findall(Path(filename).stem)
        dates.add(found[-1] if found else None)
    if len(dates) == 1 and None not in dates:
        ((year, month, day),) = dates  # type: ignore[misc]
        return f"Run {year}-{month}-{day}"
    stems = [Path(filename).stem for filename in source_filenames]
    if len(stems) == 1:
        return stems[0]
    if len(stems) == 2:
        return f"{stems[0]} + {stems[1]}"
    return f"{stems[0]} + {len(stems) - 1} more"


def _alignment_name(base: str, reference: PlanReference, *, several: bool) -> str:
    return f"{base} · {reference.name}" if several else base


def plan_with_references(
    *,
    reads: Sequence[str],
    kept: Mapping[str, str],
    picked: Sequence[PlanReference],
    available: Sequence[PlanReference] = (),
    base_name: str,
    fit_percent: float = FIT_PERCENT,
) -> AlignmentPlan:
    """One alignment per picked reference, holding every ticked read that fits it.

    ``kept`` is each read's trimmed sequence on its own strand; ``available``
    (all loaded references, picked or not) lets a reason name the reference a
    read does fit when that one isn't picked.
    """
    references = {reference.key: reference for reference in (*available, *picked)}
    picked_keys = [reference.key for reference in picked]
    usable = {name: kept.get(name, "") for name in reads if kept.get(name, "")}
    percents = screen_reads(
        usable,
        {key: reference.screen_sequence for key, reference in references.items()},
    )

    members: dict[str, list[str]] = {key: [] for key in picked_keys}
    unplaced: list[UnplacedRead] = []
    for name in reads:
        if name not in usable:
            unplaced.append(UnplacedRead(name, "nothing kept after trimming"))
            continue
        fits = fitting(percents[name], threshold=fit_percent)
        placed = [key for key in fits if key in members]
        for key in placed:
            members[key].append(name)
        if placed:
            continue
        if fits:
            other = references[fits[0]]
            unplaced.append(
                UnplacedRead(
                    name,
                    f"fits {other.name} ({percents[name][fits[0]]:.0f}%), "
                    "which isn't picked",
                )
            )
        elif picked_keys:
            best = max(picked_keys, key=lambda key: percents[name][key])
            unplaced.append(
                UnplacedRead(
                    name,
                    "fits none of the picked references (best: "
                    f"{percents[name][best]:.0f}% of its words in "
                    f"{references[best].name})",
                )
            )
        else:
            unplaced.append(UnplacedRead(name, "no reference picked"))

    filled = [key for key in picked_keys if members[key]]
    alignments = tuple(
        PlannedAlignment(
            reference=references[key],
            source_filenames=tuple(members[key]),
            engine_kind=engine_for(len(members[key]), with_reference=True)
            or "reference_multi",
            name=_alignment_name(base_name, references[key], several=len(filled) > 1),
        )
        for key in filled
    )
    problem = None
    if not picked_keys:
        problem = "Pick at least one reference."
    elif not reads:
        problem = "Tick at least one read."
    elif not alignments:
        problem = "No ticked read fits the picked references."
    return AlignmentPlan(alignments, tuple(unplaced), problem)


def plan_without_reference(
    *,
    reads: Sequence[str],
    kept: Mapping[str, str],
    base_name: str,
    min_overlap: int = 25,
) -> AlignmentPlan:
    """Two reads joined, or three or more aligned with each other, with no reference.

    For three or more, the reads are screened with shared 15-base words
    (either strand): a read that shares too few with every other read to
    overlap one is likely left out, and reads that don't all overlap each
    other likely tile a longer region, which a multiple alignment doesn't
    join.
    """
    usable = tuple(name for name in reads if kept.get(name, ""))
    unplaced = tuple(
        UnplacedRead(name, "nothing kept after trimming")
        for name in reads
        if name not in usable
    )
    engine = engine_for(len(usable), with_reference=False)
    if engine is None:
        return AlignmentPlan(
            (),
            unplaced,
            "Without a reference, tick two reads or more: two are joined, and "
            "three or more are aligned with each other.",
        )
    notes = _msa_notes(usable, kept, min_overlap) if engine == "msa" else ()
    return AlignmentPlan(
        (PlannedAlignment(None, usable, engine, base_name),), unplaced, notes=notes
    )


def _msa_notes(
    reads: Sequence[str], kept: Mapping[str, str], min_overlap: int
) -> tuple[str, ...]:
    needed = overlap_words(min_overlap)
    shared = shared_words({name: kept[name] for name in reads})
    alone = [
        name for name in reads if all(count < needed for count in shared[name].values())
    ]
    notes = [
        f"{Path(name).stem} shares too little sequence with the other reads to "
        "overlap any of them, so it will likely be left out."
        for name in alone
    ]
    rest = [name for name in reads if name not in alone]
    apart = next(
        (
            (first, second)
            for position, first in enumerate(rest)
            for second in rest[position + 1 :]
            if shared[first][second] < needed
        ),
        None,
    )
    if apart is not None:
        notes.append(
            f"Not every read overlaps every other ({Path(apart[0]).stem} and "
            f"{Path(apart[1]).stem} don't), so these reads may cover different "
            "parts of a longer region. A multiple alignment lines up reads of the "
            "same stretch; to join a primer walk into one sequence, use the "
            "Assembly page."
        )
    return tuple(notes)


__all__ = [
    "PLACEMENT_IDENTITY",
    "PLACEMENT_OVERLAP",
    "AlignmentPlan",
    "PlanReference",
    "PlannedAlignment",
    "UnplacedRead",
    "engine_for",
    "plan_with_references",
    "plan_without_reference",
    "suggest_base_name",
]
