from __future__ import annotations

from dataclasses import replace

import pytest

from abi_sauce.call_edit_actions import apply_call_request, restore_call_edits
from abi_sauce.call_editing import (
    CHECKED_QUALITY,
    CallEditError,
    add_call,
    apply_call_edits,
    call_origins,
    change_call,
    checked_indexes,
    edits_describe,
    remove_call,
    removed_calls,
    restore_call,
    restore_removed,
)
from abi_sauce.chromatogram import build_chromatogram_view
from abi_sauce.models import CallEdits, SequenceRecord, TraceData
from abi_sauce.orientation import materialize_oriented_record
from abi_sauce.read_qc import measure_secondary_peaks
from abi_sauce.trace_viewer import (
    CallEditRequest,
    build_call_edit_marks,
    build_trace_viewer_payload,
    parse_call_request,
)
from abi_sauce.trim_history import (
    CallChange,
    can_redo,
    can_undo,
    record_call_change,
    record_trim_change,
    redo_change,
    undo_change,
)
from abi_sauce.trim_state import BatchTrimState
from abi_sauce.trimming import TrimConfig, trim_sequence_record
from abi_sauce.upload_state import _carry_over

_KEYS = dict(zip("GATC", ("DATA9", "DATA10", "DATA11", "DATA12")))
SPACING = 10


def _read(
    sequence: str = "ACGTACGT",
    *,
    qualities: list[int] | None = None,
    missed: dict[int, str] | None = None,
) -> SequenceRecord:
    """A read with one 1000-high peak per call, 10 samples apart.

    ``missed`` maps a sample to a base with a peak there but no call.
    """
    positions = [5 + SPACING * index for index in range(len(sequence))]
    length = positions[-1] + 6
    channels = {key: [0] * length for key in _KEYS.values()}
    for position, base in zip(positions, sequence):
        if base in _KEYS:
            channels[_KEYS[base]][position] = 1000
    for position, base in (missed or {}).items():
        channels[_KEYS[base]][position] = 800
    return SequenceRecord(
        record_id="r",
        name="r",
        description="",
        sequence=sequence,
        source_format="abi",
        qualities=(
            [10 + index for index in range(len(sequence))]
            if qualities is None
            else qualities
        ),
        trace_data=TraceData(
            channels=channels,
            base_positions=positions,
            channel_order="GATC",
        ),
    )


def _positions(record: SequenceRecord) -> list[int]:
    assert record.trace_data is not None
    return list(record.trace_data.base_positions)


def test_no_edits_gives_the_base_callers_calls_back() -> None:
    read = _read()
    same = apply_call_edits(read, CallEdits())
    assert same.sequence == read.sequence
    assert same.qualities == read.qualities
    assert _positions(same) == _positions(read)
    assert same.call_edits is None and same.base_caller is None


def test_changing_a_call_marks_it_checked_and_keeps_the_original() -> None:
    read = _read()
    edited = apply_call_edits(read, change_call(read, 2, "t"))

    assert edited.sequence == "ACTTACGT"
    assert edited.qualities is not None
    assert edited.qualities[2] == CHECKED_QUALITY
    assert edited.qualities[1] == read.qualities[1]  # type: ignore[index]
    assert _positions(edited) == _positions(read)
    assert edited.call_edits == CallEdits(changed=((2, "T"),))
    assert edited.base_caller is not None
    assert edited.base_caller.sequence == "ACGTACGT"
    assert [origin.kind for origin in call_origins(edited)][1:4] == [
        "kept",
        "changed",
        "kept",
    ]
    # The trace itself is untouched.
    assert edited.trace_data is not None and read.trace_data is not None
    assert edited.trace_data.channels is read.trace_data.channels


def test_changing_a_call_back_drops_the_edit() -> None:
    read = _read()
    edited = apply_call_edits(read, change_call(read, 2, "T"))
    back = apply_call_edits(edited, change_call(edited, 2, "G"))
    assert back.sequence == read.sequence
    assert back.qualities == read.qualities
    assert back.call_edits is None and back.base_caller is None

    restored = apply_call_edits(edited, restore_call(edited, 2))
    assert restored.sequence == read.sequence
    assert restored.call_edits is None


def test_removing_and_putting_back_a_call() -> None:
    read = _read()
    removed = apply_call_edits(read, remove_call(read, 3))

    assert removed.sequence == "ACGACGT"
    assert _positions(removed) == [5, 15, 25, 45, 55, 65, 75]
    assert removed.qualities == [10, 11, 12, 14, 15, 16, 17]
    [mark] = removed_calls(removed)
    assert (mark.source, mark.position, mark.base, mark.quality) == (3, 35, "T", 13)

    back = apply_call_edits(removed, restore_removed(removed, 3))
    assert back.sequence == read.sequence
    assert back.qualities == read.qualities
    assert back.call_edits is None


def test_removing_a_changed_call_forgets_the_change() -> None:
    read = _read()
    changed = apply_call_edits(read, change_call(read, 3, "A"))
    removed = apply_call_edits(changed, remove_call(changed, 3))
    assert removed.call_edits == CallEdits(removed=(3,))


def test_adding_a_call_at_a_peak_with_none() -> None:
    read = _read(missed={30: "C"})
    added = apply_call_edits(read, add_call(read, 30, "c"))

    assert added.sequence == "ACGCTACGT"
    assert _positions(added) == [5, 15, 25, 30, 35, 45, 55, 65, 75]
    assert added.qualities is not None
    assert added.qualities[3] == CHECKED_QUALITY
    assert checked_indexes(added) == {3}
    assert call_origins(added)[3].kind == "added"


def test_an_added_call_can_be_changed_and_removed() -> None:
    read = _read()
    added = apply_call_edits(read, add_call(read, 30, "C"))
    changed = apply_call_edits(added, change_call(added, 3, "Y"))
    assert changed.sequence == "ACGYTACGT"
    assert changed.call_edits == CallEdits(added=((30, "Y"),))

    gone = apply_call_edits(changed, remove_call(changed, 3))
    assert gone.sequence == read.sequence
    assert gone.call_edits is None
    assert apply_call_edits(changed, restore_call(changed, 3)).call_edits is None


def test_edits_that_cannot_be_made() -> None:
    read = _read()
    with pytest.raises(CallEditError):
        add_call(read, 25, "A")  # a call is already at that peak
    with pytest.raises(CallEditError):
        add_call(read, 10_000, "A")
    with pytest.raises(CallEditError):
        change_call(read, 2, "X")
    with pytest.raises(CallEditError):
        change_call(read, 99, "A")


def test_a_checked_call_is_not_a_mixed_peak() -> None:
    read = _read("ACYTACGT")
    assert measure_secondary_peaks(read).is_mixed[2]

    # Checking it and keeping Y: still Y, but no longer flagged.
    edited = apply_call_edits(read, change_call(read, 2, "Y"))
    assert edited.call_edits is None  # Y is the base caller's own call
    edited = apply_call_edits(read, change_call(read, 2, "C"))
    edited = apply_call_edits(edited, change_call(edited, 2, "Y"))
    assert edited.call_edits is None

    added = apply_call_edits(read, add_call(read, 30, "R"))
    peaks = measure_secondary_peaks(added)
    assert not peaks.is_mixed[3]
    assert peaks.is_mixed[2]


def test_trimming_and_exports_use_the_edited_calls() -> None:
    read = _read()
    edited = apply_call_edits(read, change_call(read, 0, "T"))
    trimmed = trim_sequence_record(
        edited,
        TrimConfig(left_trim=0, right_trim=2, quality_trim_enabled=False),
    )
    assert trimmed.record.sequence == "TCGTAC"
    # A derived record keeps the read's edits but they don't describe it.
    assert not edits_describe(trimmed.record)
    assert checked_indexes(trimmed.record) == set()
    flipped = materialize_oriented_record(
        replace(edited, orientation="reverse_complement")
    )
    assert flipped.sequence == "ACGTACGA"
    assert not edits_describe(flipped)


def test_requests_from_a_reverse_complemented_read_map_to_raw_calls() -> None:
    read = replace(_read(), orientation="reverse_complement")
    # Shown: ACGTACGT reverse-complemented is ACGTACGT; display 0 is raw 7.
    outcome = apply_call_request(
        read,
        CallEditRequest(
            record="r",
            orientation="reverse_complement",
            action="set",
            index=0,
            base="G",
        ),
    )
    assert outcome.record.call_edits == CallEdits(changed=((7, "C"),))
    assert outcome.record.sequence == "ACGTACGC"
    assert outcome.label == "Base 1: A → G"

    # Display sample 50 of an 81-sample trace is raw sample 30.
    added = apply_call_request(
        read,
        CallEditRequest(
            record="r",
            orientation="reverse_complement",
            action="add",
            position=50,
            base="A",
        ),
    )
    assert added.record.call_edits == CallEdits(added=((30, "T"),))

    removed = apply_call_request(
        read,
        CallEditRequest(
            record="r", orientation="reverse_complement", action="remove", index=1
        ),
    )
    assert removed.record.call_edits == CallEdits(removed=(6,))
    assert removed.label == "Removed C at base 2"


def test_restore_requests() -> None:
    read = _read()
    removed = apply_call_edits(read, remove_call(read, 3))
    back = apply_call_request(
        removed,
        CallEditRequest(
            record="r", orientation="forward", action="restore_removed", source=3
        ),
    )
    assert back.record.sequence == read.sequence
    with pytest.raises(CallEditError):
        apply_call_request(
            read,
            CallEditRequest(
                record="r", orientation="forward", action="restore_removed", source=3
            ),
        )
    changed = apply_call_edits(read, change_call(read, 1, "A"))
    restored = apply_call_request(
        changed,
        CallEditRequest(record="r", orientation="forward", action="restore", index=1),
    )
    assert restored.record.call_edits is None
    assert restored.label == "Base 2 back to C"
    assert restore_call_edits(changed, None).call_edits is None
    assert restore_call_edits(read, None) is read


def test_restore_all_puts_back_every_call() -> None:
    read = _read()
    edited = apply_call_edits(
        read, CallEdits(changed=((1, "T"),), removed=(3,), added=((40, "G"),))
    )
    request = parse_call_request(
        {"record": "r", "orientation": "forward", "action": "restore_all"}
    )
    assert request is not None
    outcome = apply_call_request(edited, request)
    assert outcome.record.sequence == read.sequence
    assert outcome.record.qualities == read.qualities
    assert outcome.record.call_edits is None
    assert outcome.label == "Restored the base caller's calls (3 edits)"
    with pytest.raises(CallEditError):
        apply_call_request(read, request)


def test_marks_for_the_viewer_are_in_display_orientation() -> None:
    read = _read()
    edits = CallEdits(changed=((1, "T"),), removed=(3,), added=((40, "G"),))
    edited = apply_call_edits(read, edits)
    assert edited.sequence == "ATGGACGT"

    forward = build_call_edit_marks(edited, trace_length=81)
    assert forward["editable"] is True
    assert forward["count"] == 3
    assert forward["calls"] == [
        [1, "changed", "C", 11, 0, None],
        [3, "added", None, None, 0, None],
    ]
    assert forward["removed"] == [[35, "T", 13, 3, 0, None]]

    flipped = build_call_edit_marks(
        replace(edited, orientation="reverse_complement"), trace_length=81
    )
    assert flipped["calls"] == [
        [4, "added", None, None, 0, None],
        [6, "changed", "G", 11, 0, None],
    ]
    assert flipped["removed"] == [[45, "A", 13, 3, 0, None]]


def test_marks_say_why_the_base_callers_call_was_worth_editing() -> None:
    read = _read()
    assert read.trace_data is not None
    # A second peak, a T at 60% of the C, under call 1.
    read.trace_data.channels["DATA11"][15] = 600
    edited = apply_call_edits(read, change_call(read, 1, "Y"))
    [mark] = build_call_edit_marks(edited, trace_length=81)["calls"]
    assert mark == [1, "changed", "C", 11, 60, "T"]
    flipped = build_call_edit_marks(
        replace(edited, orientation="reverse_complement"), trace_length=81
    )
    assert flipped["calls"] == [[6, "changed", "G", 11, 60, "A"]]


def test_payload_carries_the_edits() -> None:
    read = _read()
    edited = apply_call_edits(read, change_call(read, 1, "T"))
    trim = trim_sequence_record(edited, TrimConfig(quality_trim_enabled=False))
    view = build_chromatogram_view(edited, trim)
    payload = build_trace_viewer_payload(
        view,
        trim,
        record_name="r",
        orientation="forward",
        qualities=edited.qualities,
        min_length=0,
        call_marks=build_call_edit_marks(edited, trace_length=view.trace_length),
    )
    assert payload["bases"] == "ATGTACGT"
    assert payload["edits"]["calls"] == [[1, "changed", "C", 11, 0, None]]
    plain = build_trace_viewer_payload(
        view,
        trim,
        record_name="r",
        orientation="forward",
        qualities=edited.qualities,
        min_length=0,
    )
    assert plain["edits"]["editable"] is False


def test_parse_call_request() -> None:
    base = {"record": "r", "orientation": "forward"}
    assert parse_call_request({**base, "action": "set", "index": 2, "base": "y"}) == (
        CallEditRequest(
            record="r", orientation="forward", action="set", index=2, base="Y"
        )
    )
    assert parse_call_request({**base, "action": "set", "index": 2}) is None
    assert (
        parse_call_request({**base, "action": "set", "index": 2, "base": "Q"}) is None
    )
    assert parse_call_request({**base, "action": "add", "base": "A"}) is None
    assert parse_call_request({**base, "action": "remove", "index": -1}) is None
    assert parse_call_request({**base, "action": "remove", "index": True}) is None
    assert parse_call_request({**base, "action": "restore_removed"}) is None
    assert parse_call_request({**base, "action": "zap", "index": 1}) is None
    assert parse_call_request("set") is None


def test_call_edits_share_the_undo_stack_with_trims() -> None:
    session: dict[str, object] = {}
    trims = BatchTrimState()
    read = _read()
    edited = apply_call_edits(read, change_call(read, 1, "T"))
    records = {"r": edited}

    record_call_change(
        session, record="r", before=None, after=edited.call_edits, label="x"
    )
    assert can_undo(session, trims, records)
    # Without the records, a call edit can't be checked, so it can't be undone.
    assert not can_undo(session, trims)

    change = undo_change(session, trims, records)
    assert isinstance(change, CallChange) and change.before is None
    records = {"r": restore_call_edits(edited, change.before)}
    assert can_redo(session, trims, records)
    again = redo_change(session, trims, records)
    assert isinstance(again, CallChange) and again.after == edited.call_edits


def test_a_stale_call_edit_is_dropped_not_undone() -> None:
    session: dict[str, object] = {}
    trims = BatchTrimState()
    read = _read()
    edited = apply_call_edits(read, change_call(read, 1, "T"))
    record_trim_change(
        session, before=trims, after=replace(trims, trim_scope="selected")
    )
    record_call_change(
        session, record="r", before=None, after=edited.call_edits, label="x"
    )
    # The read's calls changed elsewhere since: the history is dropped.
    assert undo_change(session, trims, {"r": read}) is None
    assert not can_undo(session, trims, {"r": edited})


def test_re_uploading_keeps_the_edits_of_the_same_read() -> None:
    read = _read()
    edited = apply_call_edits(read, change_call(read, 1, "T"))
    edited = replace(edited, orientation="reverse_complement")
    fresh = _read()

    kept = _carry_over(fresh, edited)
    assert kept.sequence == edited.sequence
    assert kept.call_edits == edited.call_edits
    assert kept.orientation == "reverse_complement"

    # A different read under the same name starts afresh.
    other = _read("TTTTACGT")
    assert _carry_over(other, edited) is other
