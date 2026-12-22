"""Turn a call edit from the trace viewer into the read's new calls.

The viewer names calls and peaks as it shows them, which may be the read's
reverse complement; ``call_editing`` works in raw orientation. This maps one
``CallEditRequest`` across and says, in the viewer's terms, what it did.
"""

from __future__ import annotations

from dataclasses import dataclass

from abi_sauce.call_editing import (
    CallEditError,
    add_call,
    apply_call_edits,
    base_calls_of,
    call_origins,
    change_call,
    raw_base,
    raw_index,
    raw_position,
    remove_call,
    restore_call,
    restore_removed,
)
from abi_sauce.models import CallEdits, SequenceRecord
from abi_sauce.trace_viewer import CallEditRequest


@dataclass(frozen=True, slots=True)
class CallEditOutcome:
    """The read with the edit made, and a few words on what changed."""

    record: SequenceRecord
    label: str


def _trace_length(record: SequenceRecord) -> int:
    trace = record.trace_data
    if trace is None or not trace.channels:
        return 0
    return min(len(signal) for signal in trace.channels.values())


def apply_call_request(
    record: SequenceRecord,
    request: CallEditRequest,
) -> CallEditOutcome:
    """Make one call edit; raise ``CallEditError`` if it can't be made."""
    orientation = request.orientation
    length = len(record.sequence)
    base = request.base or ""

    def raw(index: int) -> int:
        if not 0 <= index < length:
            raise CallEditError(f"There is no call {index + 1} in this read.")
        return raw_index(index, length=length, orientation=orientation)

    def shown(letter: str) -> str:
        return raw_base(letter, orientation=orientation)

    if request.action in ("set", "remove", "restore"):
        assert request.index is not None
        index = raw(request.index)
        number = request.index + 1
        was = shown(record.sequence[index])
        if request.action == "set":
            edits = change_call(record, index, shown(base))
            label = (
                f"Base {number} stays {base}"
                if was == base
                else f"Base {number}: {was} → {base}"
            )
        elif request.action == "remove":
            edits = remove_call(record, index)
            label = f"Removed {was} at base {number}"
        else:
            origin = call_origins(record)[index]
            edits = restore_call(record, index)
            if origin.kind == "added":
                label = f"Removed the added {was} at base {number}"
            else:
                original = shown(base_calls_of(record).sequence[origin.source])
                label = f"Base {number} back to {original}"
    elif request.action == "restore_all":
        count = (record.call_edits or CallEdits()).count
        if not count:
            raise CallEditError("This read's calls are the base caller's.")
        edits = CallEdits()
        label = f"Restored the base caller's calls ({count} edit{'s' if count != 1 else ''})"
    elif request.action == "add":
        assert request.position is not None
        position = raw_position(
            request.position,
            trace_length=_trace_length(record),
            orientation=orientation,
        )
        edits = add_call(record, position, shown(base))
        label = f"Added {base}"
    else:
        assert request.source is not None
        removed = {source for source in (record.call_edits or CallEdits()).removed}
        if request.source not in removed:
            raise CallEditError("That call isn't removed.")
        letter = shown(base_calls_of(record).sequence[request.source])
        edits = restore_removed(record, request.source)
        label = f"Put back {letter}"
    return CallEditOutcome(record=apply_call_edits(record, edits), label=label)


def restore_call_edits(
    record: SequenceRecord,
    edits: CallEdits | None,
) -> SequenceRecord:
    """The read with exactly these call edits (None: the base caller's calls)."""
    if edits is None and record.call_edits is None:
        return record
    return apply_call_edits(record, edits or CallEdits())


__all__ = ["CallEditOutcome", "apply_call_request", "restore_call_edits"]
