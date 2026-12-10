"""Turn the New alignment dialog's choices into the alignments to create.

The user ticks reads and picks references (or none). The engine follows:
one read against a reference, several reads against a reference, or two reads
joined without one. Each read is screened against the references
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
from abi_sauce.reference_screen import FIT_PERCENT, fitting, screen_reads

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


def engine_for(read_count: int, *, with_reference: bool) -> AlignmentEngineKind | None:
    """The engine a selection implies, or None when it implies none."""
    if with_reference:
        if read_count == 1:
            return "reference_single"
        return "reference_multi" if read_count >= 2 else None
    return "pairwise" if read_count == 2 else None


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
        {key: reference.sequence for key, reference in references.items()},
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
) -> AlignmentPlan:
    """Two reads joined without a reference (the pairwise engine)."""
    usable = tuple(name for name in reads if kept.get(name, ""))
    unplaced = tuple(
        UnplacedRead(name, "nothing kept after trimming")
        for name in reads
        if name not in usable
    )
    if len(usable) != 2:
        return AlignmentPlan(
            (),
            unplaced,
            "Without a reference, tick exactly two reads to join. "
            "To join more, use the Assembly page.",
        )
    return AlignmentPlan(
        (PlannedAlignment(None, usable, "pairwise", base_name),), unplaced
    )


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
