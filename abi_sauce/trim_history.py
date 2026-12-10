"""Undo and redo for trim changes made on the Sequence Viewer.

Each entry records the trim state before and after one change. Undo only applies
while the current state still equals the entry's ``after`` state: if another page
changed the trims in between, the history no longer describes how the current
state came about, so it is dropped rather than applied on top.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Final, TypeAlias

from abi_sauce.trim_state import BatchTrimState

SessionState: TypeAlias = Any

_HISTORY_SESSION_KEY: Final[str] = "abi_sauce.sample_viewer.trim_history"
_MAX_ENTRIES: Final[int] = 100


@dataclass(frozen=True, slots=True)
class TrimChange:
    before: BatchTrimState
    after: BatchTrimState


@dataclass(frozen=True, slots=True)
class TrimHistory:
    undo: tuple[TrimChange, ...] = ()
    redo: tuple[TrimChange, ...] = ()


def read_trim_history(session_state: SessionState) -> TrimHistory:
    history = session_state.get(_HISTORY_SESSION_KEY)
    return history if isinstance(history, TrimHistory) else TrimHistory()


def record_trim_change(
    session_state: SessionState,
    *,
    before: BatchTrimState,
    after: BatchTrimState,
) -> None:
    """Remember one trim change so it can be undone; clears the redo stack."""
    if before == after:
        return
    history = read_trim_history(session_state)
    session_state[_HISTORY_SESSION_KEY] = TrimHistory(
        undo=(*history.undo, TrimChange(before, after))[-_MAX_ENTRIES:],
    )


def can_undo(session_state: SessionState, current: BatchTrimState) -> bool:
    history = read_trim_history(session_state)
    return bool(history.undo) and history.undo[-1].after == current


def can_redo(session_state: SessionState, current: BatchTrimState) -> bool:
    history = read_trim_history(session_state)
    return bool(history.redo) and history.redo[-1].before == current


def undo_trim_change(
    session_state: SessionState,
    current: BatchTrimState,
) -> BatchTrimState | None:
    """Return the trim state to restore, or None if there is nothing to undo."""
    history = read_trim_history(session_state)
    if not history.undo:
        return None
    if history.undo[-1].after != current:
        session_state[_HISTORY_SESSION_KEY] = TrimHistory()
        return None
    change = history.undo[-1]
    session_state[_HISTORY_SESSION_KEY] = TrimHistory(
        undo=history.undo[:-1],
        redo=(*history.redo, change),
    )
    return change.before


def redo_trim_change(
    session_state: SessionState,
    current: BatchTrimState,
) -> BatchTrimState | None:
    """Return the trim state to re-apply, or None if there is nothing to redo."""
    history = read_trim_history(session_state)
    if not history.redo:
        return None
    if history.redo[-1].before != current:
        session_state[_HISTORY_SESSION_KEY] = TrimHistory(undo=history.undo)
        return None
    change = history.redo[-1]
    session_state[_HISTORY_SESSION_KEY] = TrimHistory(
        undo=(*history.undo, change),
        redo=history.redo[:-1],
    )
    return change.after


__all__ = [
    "TrimChange",
    "TrimHistory",
    "can_redo",
    "can_undo",
    "read_trim_history",
    "record_trim_change",
    "redo_trim_change",
    "undo_trim_change",
]
