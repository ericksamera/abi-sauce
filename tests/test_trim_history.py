from __future__ import annotations

from abi_sauce.trim_history import (
    can_redo,
    can_undo,
    record_trim_change,
    redo_trim_change,
    undo_trim_change,
)
from abi_sauce.trim_state import BatchTrimState
from abi_sauce.trimming import TrimConfig


def _state(left_trim: int) -> BatchTrimState:
    return BatchTrimState(
        trim_scope="selected",
        trim_configs_by_record={"a.ab1": TrimConfig(left_trim=left_trim)},
    )


def test_undo_and_redo_walk_the_recorded_changes() -> None:
    session: dict[str, object] = {}
    first, second, third = _state(0), _state(5), _state(9)
    record_trim_change(session, before=first, after=second)
    record_trim_change(session, before=second, after=third)

    assert can_undo(session, third)
    assert not can_redo(session, third)
    assert undo_trim_change(session, third) == second
    assert undo_trim_change(session, second) == first
    assert not can_undo(session, first)
    assert undo_trim_change(session, first) is None
    assert redo_trim_change(session, first) == second
    assert redo_trim_change(session, second) == third
    assert redo_trim_change(session, third) is None


def test_recording_a_change_clears_redo_and_ignores_no_ops() -> None:
    session: dict[str, object] = {}
    first, second, other = _state(0), _state(5), _state(7)
    record_trim_change(session, before=first, after=first)
    assert not can_undo(session, first)

    record_trim_change(session, before=first, after=second)
    assert undo_trim_change(session, second) == first
    assert can_redo(session, first)
    record_trim_change(session, before=first, after=other)
    assert not can_redo(session, other)


def test_undo_is_dropped_when_trims_changed_elsewhere() -> None:
    session: dict[str, object] = {}
    record_trim_change(session, before=_state(0), after=_state(5))
    changed_elsewhere = _state(20)

    assert not can_undo(session, changed_elsewhere)
    assert undo_trim_change(session, changed_elsewhere) is None
    # The stale history is gone rather than applied later.
    assert not can_undo(session, _state(5))
