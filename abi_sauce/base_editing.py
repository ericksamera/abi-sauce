"""Changing the bases of a plain sequence (FASTA, GenBank or ApE record).

One edit replaces the bases between two edges with others: nothing with
something (typing, pasting), something with nothing (deleting), or both. An
edge is the number of bases before it. Edits arrive on the strand shown and
are made on the stored one.

The features follow: those after the edit move, one around it grows or
shrinks, and one whose bases are all deleted goes. Bases typed right at a
feature's end stay outside it.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, replace
from typing import Final

from abi_sauce.feature_editing import stored_dna, stored_geometry
from abi_sauce.models import (
    BaseEdits,
    GenBankDetails,
    SequenceFeature,
    SequenceRecord,
)
from abi_sauce.orientation import reverse_complement_sequence
from abi_sauce.sequence_viewer import translate_feature

BASES: Final[frozenset[str]] = frozenset("ACGTRYKMSWBDHVN")
# The viewer redraws every line as you type, so longer sequences stay locked.
MAX_EDITABLE_BASES: Final[int] = 100_000
_NAMED_CHANGES: Final[int] = 3
_NAMED_BASES: Final[int] = 12

Part = tuple[int, int]


class BaseEditError(ValueError):
    """An edit that can't be made."""


@dataclass(frozen=True, slots=True)
class BaseEdit:
    """Replace the bases between two edges of the shown strand with ``text``."""

    start: int
    end: int
    text: str


@dataclass(frozen=True, slots=True)
class EditedRecord:
    """A record after an edit, and where each of its features went: by its
    place before, its place now, or None if it was deleted."""

    record: SequenceRecord
    places: tuple[int | None, ...]


def _moved_part(part: Part, start: int, end: int, added: int) -> Part | None:
    """A range after [start, end) became ``added`` bases; None once empty."""
    first, last = part
    shift = added - (end - start)

    def moved(edge: int) -> int:
        # An edge inside the replaced bases keeps its place among the new.
        return start + min(edge - start, added)

    new_first = (
        first
        if first < start or (first == start and end > start)
        else first + shift if first >= end else moved(first)
    )
    new_last = last if last <= start else last + shift if last >= end else moved(last)
    return (new_first, new_last) if new_last > new_first else None


def _moved_parts(
    parts: tuple[Part, ...],
    start: int,
    end: int,
    added: int,
    *,
    length: int,
    circular: bool,
) -> tuple[Part, ...]:
    """A feature's parts after an edit, those deleted left out."""
    if start == end and added:
        # Typed where two of its parts meet, or at the origin a feature of a
        # circular record runs across: inside the feature, so one part grows.
        at_origin = circular and start in (0, length)
        ends = [k for k, part in enumerate(parts) if part[1] == start]
        starts = [k for k, part in enumerate(parts) if part[0] == start]
        if at_origin:
            ends = [k for k, part in enumerate(parts) if part[1] == length]
            starts = [k for k, part in enumerate(parts) if part[0] == 0]
        if ends and starts and ends[0] != starts[0]:
            grown = starts[0] if at_origin and start == 0 else ends[0]
            return tuple(
                (
                    (first, last + added)
                    if k == grown
                    else (first + added, last + added) if first >= start else part
                )
                for k, part in enumerate(parts)
                for first, last in (part,)
            )
    moved = (_moved_part(part, start, end, added) for part in parts)
    return tuple(part for part in moved if part is not None)


def _merged(ranges: Sequence[Part]) -> tuple[Part, ...]:
    merged: list[Part] = []
    for first, last in sorted(ranges):
        if merged and first <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], last))
        else:
            merged.append((first, last))
    return tuple(merged)


def _marked(
    record: SequenceRecord, sequence: str, start: int, end: int, added: int
) -> BaseEdits | None:
    """The marks of what was edited, after one more edit; None once the bases
    are the file's again."""
    edits = record.base_edits or BaseEdits(loaded=record.sequence)
    if sequence == edits.loaded:
        return None
    typed: list[Part] = []
    kept_out = end - start  # deleted bases that were the file's
    for first, last in edits.typed:
        kept_out -= max(0, min(last, end) - max(first, start))
        # Its bases either side of the edit; the new ones are added below.
        if first < start:
            typed.append((first, min(last, start)))
        if last > end:
            shift = added - (end - start)
            typed.append((max(first, end) + shift, last + shift))
    if added:
        typed.append((start, start + added))
    cuts = {
        cut if cut <= start else cut + added - (end - start)
        for cut in edits.cuts
        if cut <= start or cut >= end
    }
    if not added and (kept_out or any(start < cut < end for cut in edits.cuts)):
        cuts.add(start)
    return BaseEdits(
        loaded=edits.loaded, typed=_merged(typed), cuts=tuple(sorted(cuts))
    )


def _moved_details(
    details: GenBankDetails | None, start: int, end: int, added: int, *, length: int
) -> GenBankDetails | None:
    """A GenBank file's own ranges (its references', its source's), moved."""
    if details is None:
        return None

    def moved(parts: tuple[Part, ...]) -> tuple[Part, ...]:
        # These cover the record, or a stretch of it: bases typed at the very
        # end are part of it too.
        if start == end == length:
            return tuple(
                (first, last + added if last == length else last)
                for first, last in parts
            )
        if start == end == 0:
            return tuple(
                (first if first == 0 else first + added, last + added)
                for first, last in parts
            )
        return _moved_parts(parts, start, end, added, length=length, circular=False)

    return replace(
        details,
        references=tuple(
            replace(reference, parts=moved(reference.parts))
            for reference in details.references
        ),
        source_parts=moved(details.source_parts),
    )


def edit_bases(record: SequenceRecord, edit: BaseEdit) -> EditedRecord:
    """Make one edit, given on the strand shown, and move the features."""
    length = len(record.sequence)
    text = edit.text.upper().replace("U", "T")
    if not 0 <= edit.start <= edit.end <= length:
        raise BaseEditError("The edit is outside the sequence.")
    if not set(text) <= BASES:
        raise BaseEditError("Only bases can be typed.")
    if edit.start == edit.end and not text:
        raise BaseEditError("Nothing to change.")
    if length - (edit.end - edit.start) + len(text) < 1:
        raise BaseEditError("A sequence needs at least one base.")
    start, end = edit.start, edit.end
    if record.orientation == "reverse_complement":
        start, end = length - end, length - start
        text = reverse_complement_sequence(text)
    added = len(text)
    sequence = record.sequence[:start] + text + record.sequence[end:]

    features: list[SequenceFeature] = []
    places: list[int | None] = []
    for feature in record.features:
        parts = _moved_parts(
            feature.parts,
            start,
            end,
            added,
            length=length,
            circular=record.topology == "circular",
        )
        if not parts:
            places.append(None)
            continue
        same_bases = stored_dna(sequence, feature.strand, parts) == stored_dna(
            record.sequence, feature.strand, feature.parts
        )
        places.append(len(features))
        features.append(
            replace(
                feature,
                parts=parts,
                # The file's translation was of the bases it had.
                file_translation=feature.file_translation if same_bases else None,
            )
        )
    return EditedRecord(
        record=replace(
            record,
            sequence=sequence,
            features=tuple(features),
            genbank=_moved_details(record.genbank, start, end, added, length=length),
            base_edits=_marked(record, sequence, start, end, added),
        ),
        places=tuple(places),
    )


# ---- what an edit did ----------------------------------------------------------


@dataclass(frozen=True, slots=True)
class EditRun:
    """Edits made one after another in one place: one change to undo.

    ``start`` is the edge they begin at on the strand shown, ``old`` the bases
    they replaced and ``new`` those there now; ``before`` is the record they
    began from, and ``places`` where its features are now.
    """

    group: str
    before: SequenceRecord
    start: int
    old: str
    new: str
    places: tuple[int | None, ...]
    # Deleted in several places at once: the parts of a joined feature.
    scattered: bool = False

    @property
    def label(self) -> str:
        """``Typed 3 bases at 650``."""

        def bases(count: int) -> str:
            return f"{count:,} base{'' if count == 1 else 's'}"

        at = f"{self.start + 1:,}"
        if self.scattered:
            return f"Deleted {bases(len(self.old))}"
        if not self.old:
            return f"Typed {bases(len(self.new))} at {at}"
        if not self.new:
            return f"Deleted {bases(len(self.old))} at {at}"
        if len(self.old) == len(self.new) == 1:
            return f"Changed {self.old} to {self.new} at {at}"
        return f"Replaced {bases(len(self.old))} with {len(self.new):,} at {at}"


def shown_sequence(record: SequenceRecord) -> str:
    """The bases as shown."""
    if record.orientation == "reverse_complement":
        return reverse_complement_sequence(record.sequence)
    return record.sequence


def extend_run(
    run: EditRun | None,
    *,
    group: str,
    record: SequenceRecord,
    edit: BaseEdit,
    places: tuple[int | None, ...],
) -> EditRun:
    """The run of edits after one more, ``record`` being as it was before it.

    It joins the run when it is in the same ``group`` and carries on where the
    run left off: typing after what was typed, or deleting on either side.
    """
    removed = shown_sequence(record)[edit.start : edit.end]
    text = edit.text.upper().replace("U", "T")
    if run is not None and run.group == group:
        joined = tuple(None if place is None else places[place] for place in run.places)
        if not removed and edit.start == run.start + len(run.new):
            return replace(run, new=run.new + text, places=joined)
        if not text and not run.new:
            if edit.end == run.start:
                return replace(
                    run, start=edit.start, old=removed + run.old, places=joined
                )
            if edit.start == run.start:
                return replace(run, old=run.old + removed, places=joined)
            return replace(
                run,
                start=edit.start,
                old=removed + run.old,
                places=joined,
                scattered=True,
            )
    return EditRun(
        group=group,
        before=record,
        start=edit.start,
        old=removed,
        new=text,
        places=places,
    )


@dataclass(frozen=True, slots=True)
class EditEffect:
    """What an edit did to one feature."""

    text: str
    warning: bool


def _protein(record: SequenceRecord, feature: SequenceFeature) -> str:
    translation = translate_feature(record, replace(feature, kind="CDS"))
    return "" if translation is None else str(translation["protein"])


def _coding_effect(
    before: SequenceRecord,
    old: SequenceFeature,
    after: SequenceRecord,
    new: SequenceFeature,
) -> EditEffect | None:
    old_dna = stored_dna(before.sequence, old.strand, old.parts)
    new_dna = stored_dna(after.sequence, new.strand, new.parts)
    if old_dna == new_dna:
        return None
    was_over = (len(old_dna) - old.codon_start + 1) % 3
    over = (len(new_dna) - new.codon_start + 1) % 3
    change = len(new_dna) - len(old_dna)
    if over and change % 3:
        return EditEffect(f"{new.name} goes out of frame", True)
    if was_over and not over:
        return EditEffect(f"{new.name} is a whole number of codons again", False)

    old_protein, new_protein = _protein(before, old), _protein(after, new)
    first_stop = new_protein[:-1].find("*")
    new_stop = first_stop >= 0 and old_protein[:-1].find("*") != first_stop
    if change:
        codons = abs(change) // 3
        size = (
            f"{codons:,} codon{'' if codons == 1 else 's'} "
            f"{'longer' if change > 0 else 'shorter'}"
        )
        if new_stop:
            size += f", with a stop at codon {first_stop + 1:,}"
        return EditEffect(f"{new.name} is {size}", new_stop)
    changes = [
        f"{a}{index}{b}"
        for index, (a, b) in enumerate(
            zip(old_protein, new_protein, strict=False), start=1
        )
        if a != b
    ]
    if not changes:
        return EditEffect(f"{new.name}: same protein", False)
    shown = ", ".join(changes[:_NAMED_CHANGES])
    if len(changes) > _NAMED_CHANGES:
        shown += f" and {len(changes) - _NAMED_CHANGES:,} more"
    return EditEffect(f"{new.name}: {shown}", new_stop)


def describe_run(run: EditRun, after: SequenceRecord) -> tuple[EditEffect, ...]:
    """What a run of edits did: to each coding sequence it changed, and which
    features it deleted. The warnings come first."""
    effects: list[EditEffect] = []
    for old, place in zip(run.before.features, run.places, strict=True):
        if place is None:
            effects.append(EditEffect(f"{old.name} is deleted", True))
            continue
        new = after.features[place]
        if translate_feature(run.before, old) is None and old.kind != "CDS":
            continue
        effect = _coding_effect(run.before, old, after, new)
        if effect is not None:
            effects.append(effect)
    return tuple(sorted(effects, key=lambda effect: not effect.warning))


def variation_for(run: EditRun, record: SequenceRecord) -> SequenceFeature:
    """A feature that marks what a run of edits changed.

    Deleted bases leave nothing to mark, so theirs covers the base either side.
    """
    length = len(record.sequence)
    if run.new:
        shown = (run.start + 1, run.start + len(run.new))
    else:
        shown = (max(1, run.start), min(length, run.start + 1))
    strand, parts = stored_geometry(
        (shown,),
        "none",
        length=length,
        reverse=record.orientation == "reverse_complement",
    )

    def named(bases: str) -> str:
        return bases if len(bases) <= _NAMED_BASES else f"{len(bases):,} bp"

    if run.old and run.new:
        name = f"{named(run.old)}→{named(run.new)}"
        note = f"was {run.old}"
    elif run.new:
        name, note = f"+{named(run.new)}", "inserted"
    else:
        name, note = f"−{named(run.old)}", f"deleted {run.old}"
    return SequenceFeature(
        name=name, kind="variation", strand=strand, parts=parts, note=note
    )


__all__ = [
    "BASES",
    "MAX_EDITABLE_BASES",
    "BaseEdit",
    "BaseEditError",
    "EditEffect",
    "EditRun",
    "EditedRecord",
    "describe_run",
    "edit_bases",
    "extend_run",
    "shown_sequence",
    "variation_for",
]
