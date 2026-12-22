"""Edit an ABI read's base calls: change, add or remove a call.

The trace (the four channels) never changes; only the calls do. Edits are
kept against the base caller's calls (``BaseCalls``): which of its calls were
changed or removed, and which calls were added, each at the trace position of
the peak it reads. The read's sequence, qualities and peak positions are then
rebuilt from the two, so everything that reads the record (trimming, QC,
exports, BLAST, alignments, assemblies) uses the edited calls without knowing
about edits.

A call you changed or added counts as checked: it gets ``CHECKED_QUALITY``,
and it is no longer flagged as a mixed peak (``read_qc``).

Indexes and positions here are in raw (file) orientation. The trace viewer
works in display orientation; ``raw_index``, ``raw_position`` and
``raw_base`` map its requests back.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Final, Literal

from abi_sauce.models import (
    BaseCalls,
    CallEdits,
    SequenceOrientation,
    SequenceRecord,
    TraceData,
)
from abi_sauce.orientation import complement_sequence

# The quality of a call you changed or added: you checked it.
CHECKED_QUALITY: Final[int] = 40
# The letters a call can be: the four bases, the IUPAC codes for two or more,
# and N.
CALL_LETTERS: Final[frozenset[str]] = frozenset("ACGTRYKMSWBDHVN")

CallKind = Literal["kept", "changed", "added"]


class CallEditError(ValueError):
    """An edit that can't be made on this read."""


@dataclass(frozen=True, slots=True)
class CallOrigin:
    """Where one of the read's current calls comes from.

    ``kept`` and ``changed`` calls are the base caller's call ``source``;
    an ``added`` call is ``CallEdits.added[source]``.
    """

    kind: CallKind
    source: int


@dataclass(frozen=True, slots=True)
class RemovedCall:
    """A base caller's call that was removed: where it was and what it read."""

    source: int
    position: int
    base: str
    quality: int | None


def can_edit_calls(record: SequenceRecord) -> bool:
    """Whether the record is a read whose calls each have a peak position."""
    base = record.base_caller
    if base is not None:
        return True
    trace = record.trace_data
    return (
        trace is not None
        and bool(record.sequence)
        and len(trace.base_positions) == len(record.sequence)
    )


def base_calls_of(record: SequenceRecord) -> BaseCalls:
    """The base caller's calls: kept on an edited read, else the read's own."""
    if record.base_caller is not None:
        return record.base_caller
    if not can_edit_calls(record):
        raise CallEditError("This read's calls can't be edited: it has no peaks.")
    assert record.trace_data is not None
    return BaseCalls(
        sequence=record.sequence,
        qualities=None if record.qualities is None else tuple(record.qualities),
        positions=tuple(int(p) for p in record.trace_data.base_positions),
    )


def edits_of(record: SequenceRecord) -> CallEdits:
    return record.call_edits or CallEdits()


def _calls(
    base: BaseCalls, edits: CallEdits
) -> list[tuple[int, str, int | None, CallOrigin]]:
    """(position, letter, quality, origin) of each call, in trace order."""
    changed = dict(edits.changed)
    removed = set(edits.removed)
    calls: list[tuple[int, int, str, int | None, CallOrigin]] = []
    for index, (letter, position) in enumerate(zip(base.sequence, base.positions)):
        if index in removed:
            continue
        quality = None if base.qualities is None else base.qualities[index]
        if index in changed:
            calls.append(
                (
                    position,
                    0,
                    changed[index],
                    None if quality is None else CHECKED_QUALITY,
                    CallOrigin("changed", index),
                )
            )
        else:
            calls.append((position, 0, letter, quality, CallOrigin("kept", index)))
    for number, (position, letter) in enumerate(edits.added):
        calls.append(
            (
                position,
                1,
                letter,
                None if base.qualities is None else CHECKED_QUALITY,
                CallOrigin("added", number),
            )
        )
    # A call added at a peak sorts after a call at the same sample.
    calls.sort(key=lambda call: (call[0], call[1]))
    return [(position, letter, q, origin) for position, _, letter, q, origin in calls]


def _normalised(edits: CallEdits) -> CallEdits:
    return CallEdits(
        changed=tuple(sorted(edits.changed)),
        removed=tuple(sorted(set(edits.removed))),
        added=tuple(sorted(edits.added)),
    )


def apply_call_edits(record: SequenceRecord, edits: CallEdits) -> SequenceRecord:
    """The read with ``edits`` made to its base caller's calls.

    No edits gives back the base caller's calls exactly, as loaded.
    """
    base = base_calls_of(record)
    edits = _normalised(edits)
    trace = record.trace_data
    assert trace is not None
    calls = _calls(base, edits)
    sequence = "".join(letter for _, letter, _, _ in calls)
    qualities = (
        None
        if base.qualities is None
        else [int(q) if q is not None else 0 for _, _, q, _ in calls]
    )
    positions = [position for position, _, _, _ in calls]
    edited = not edits.is_empty
    return replace(
        record,
        sequence=sequence,
        qualities=qualities,
        trace_data=TraceData(
            channels=trace.channels,
            base_positions=positions,
            channel_order=trace.channel_order,
        ),
        call_edits=edits if edited else None,
        base_caller=base if edited else None,
    )


def edits_describe(record: SequenceRecord) -> bool:
    """Whether the record's calls are the ones its edits make.

    A record derived from an edited read (trimmed, or turned the other way
    round for export) keeps the read's edits but not its calls; its calls are
    then shown and measured as plain calls.
    """
    if record.call_edits is None:
        return True
    if record.base_caller is None:
        return False
    calls = _calls(record.base_caller, record.call_edits)
    return len(calls) == len(record.sequence) and record.sequence == "".join(
        letter for _, letter, _, _ in calls
    )


def call_origins(record: SequenceRecord) -> list[CallOrigin]:
    """Where each of the read's current calls comes from, in order."""
    if record.call_edits is None or not edits_describe(record):
        return [CallOrigin("kept", index) for index in range(len(record.sequence))]
    return [
        origin for _, _, _, origin in _calls(base_calls_of(record), record.call_edits)
    ]


def checked_indexes(record: SequenceRecord) -> set[int]:
    """Current indexes of the calls you changed or added."""
    if record.call_edits is None:
        return set()
    return {
        index
        for index, origin in enumerate(call_origins(record))
        if origin.kind != "kept"
    }


def removed_calls(record: SequenceRecord) -> list[RemovedCall]:
    """The base caller's calls that were removed, in trace order."""
    if record.call_edits is None or not edits_describe(record):
        return []
    base = base_calls_of(record)
    return [
        RemovedCall(
            source=index,
            position=base.positions[index],
            base=base.sequence[index],
            quality=None if base.qualities is None else base.qualities[index],
        )
        for index in record.call_edits.removed
    ]


def _origin_at(record: SequenceRecord, index: int) -> CallOrigin:
    origins = call_origins(record)
    if not 0 <= index < len(origins):
        raise CallEditError(f"There is no call {index + 1} in this read.")
    return origins[index]


def _check_letter(letter: str) -> str:
    letter = letter.upper()
    if letter not in CALL_LETTERS:
        raise CallEditError(f"{letter!r} is not a base or an IUPAC code.")
    return letter


def change_call(record: SequenceRecord, index: int, letter: str) -> CallEdits:
    """Edits with the call at current ``index`` set to ``letter``.

    Changing a call back to the base caller's letter undoes the change.
    """
    letter = _check_letter(letter)
    edits = edits_of(record)
    origin = _origin_at(record, index)
    if origin.kind == "added":
        added = list(edits.added)
        added[origin.source] = (added[origin.source][0], letter)
        return _normalised(replace(edits, added=tuple(added)))
    changed = dict(edits.changed)
    if base_calls_of(record).sequence[origin.source] == letter:
        changed.pop(origin.source, None)
    else:
        changed[origin.source] = letter
    return _normalised(replace(edits, changed=tuple(changed.items())))


def remove_call(record: SequenceRecord, index: int) -> CallEdits:
    """Edits with the call at current ``index`` removed."""
    edits = edits_of(record)
    origin = _origin_at(record, index)
    if origin.kind == "added":
        added = list(edits.added)
        del added[origin.source]
        return _normalised(replace(edits, added=tuple(added)))
    changed = dict(edits.changed)
    changed.pop(origin.source, None)
    return _normalised(
        replace(
            edits,
            changed=tuple(changed.items()),
            removed=(*edits.removed, origin.source),
        )
    )


def add_call(record: SequenceRecord, position: int, letter: str) -> CallEdits:
    """Edits with a call added at trace ``position`` (a sample)."""
    letter = _check_letter(letter)
    trace = record.trace_data
    if trace is None:
        raise CallEditError("This read has no trace.")
    length = min((len(signal) for signal in trace.channels.values()), default=0)
    if not 0 <= position < length:
        raise CallEditError("That position is outside the trace.")
    if position in trace.base_positions:
        raise CallEditError("A call already sits at that peak.")
    edits = edits_of(record)
    return _normalised(replace(edits, added=(*edits.added, (position, letter))))


def restore_call(record: SequenceRecord, index: int) -> CallEdits:
    """Edits with the call at current ``index`` back to the base caller's.

    A changed call gets its letter back; an added call goes.
    """
    edits = edits_of(record)
    origin = _origin_at(record, index)
    if origin.kind == "added":
        return remove_call(record, index)
    changed = dict(edits.changed)
    changed.pop(origin.source, None)
    return _normalised(replace(edits, changed=tuple(changed.items())))


def restore_removed(record: SequenceRecord, source: int) -> CallEdits:
    """Edits with the base caller's removed call ``source`` put back."""
    edits = edits_of(record)
    return _normalised(
        replace(edits, removed=tuple(i for i in edits.removed if i != source))
    )


def raw_index(index: int, *, length: int, orientation: SequenceOrientation) -> int:
    """A display call index in raw orientation."""
    return index if orientation == "forward" else length - 1 - index


def raw_position(
    position: int, *, trace_length: int, orientation: SequenceOrientation
) -> int:
    """A display trace sample in raw orientation."""
    return position if orientation == "forward" else trace_length - 1 - position


def raw_base(letter: str, *, orientation: SequenceOrientation) -> str:
    """A letter typed on the display strand, as stored on the raw strand."""
    return letter if orientation == "forward" else complement_sequence(letter)


__all__ = [
    "CALL_LETTERS",
    "CHECKED_QUALITY",
    "CallEditError",
    "CallOrigin",
    "RemovedCall",
    "add_call",
    "apply_call_edits",
    "base_calls_of",
    "call_origins",
    "can_edit_calls",
    "change_call",
    "checked_indexes",
    "edits_describe",
    "edits_of",
    "raw_base",
    "raw_index",
    "raw_position",
    "remove_call",
    "removed_calls",
    "restore_call",
    "restore_removed",
]
