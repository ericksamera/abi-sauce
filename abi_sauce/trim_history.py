"""Undo and redo for trim changes and call edits made on the Sequence Viewer.

Each entry records the state before and after one change: the batch's trims
(``TrimChange``) or one read's call edits (``CallChange``), in one stack, so
Ctrl+Z undoes whichever came last. Undo only applies while the current state
still equals the entry's ``after`` state: if another page changed it in
between, the history no longer describes how the current state came about, so
it is dropped rather than applied on top.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any, Final, TypeAlias

from abi_sauce.models import CallEdits, SequenceRecord
from abi_sauce.trim_state import BatchTrimState

SessionState: TypeAlias = Any

_HISTORY_SESSION_KEY: Final[str] = "abi_sauce.sample_viewer.trim_history"
_MAX_ENTRIES: Final[int] = 100


@dataclass(frozen=True, slots=True)
class TrimChange:
    before: BatchTrimState
    after: BatchTrimState


@dataclass(frozen=True, slots=True)
class CallChange:
    """One edit to one read's calls; ``label`` says what it did."""

    record: str
    before: CallEdits | None
    after: CallEdits | None
    label: str = "Call edit"


HistoryEntry: TypeAlias = TrimChange | CallChange


@dataclass(frozen=True, slots=True)
class TrimHistory:
    undo: tuple[HistoryEntry, ...] = ()
    redo: tuple[HistoryEntry, ...] = ()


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


def record_call_change(
    session_state: SessionState,
    *,
    record: str,
    before: CallEdits | None,
    after: CallEdits | None,
    label: str,
) -> None:
    """Remember one call edit so it can be undone; clears the redo stack."""
    if before == after:
        return
    history = read_trim_history(session_state)
    session_state[_HISTORY_SESSION_KEY] = TrimHistory(
        undo=(*history.undo, CallChange(record, before, after, label))[-_MAX_ENTRIES:],
    )


def _is_current(
    entry: HistoryEntry,
    state: str,
    current: BatchTrimState,
    records: Mapping[str, SequenceRecord] | None,
) -> bool:
    """Whether the ``state`` ("before" or "after") side of ``entry`` holds now."""
    expected = entry.before if state == "before" else entry.after
    if isinstance(entry, TrimChange):
        return expected == current
    record = None if records is None else records.get(entry.record)
    return record is not None and record.call_edits == expected


def can_undo(
    session_state: SessionState,
    current: BatchTrimState,
    records: Mapping[str, SequenceRecord] | None = None,
) -> bool:
    history = read_trim_history(session_state)
    return bool(history.undo) and _is_current(
        history.undo[-1], "after", current, records
    )


def can_redo(
    session_state: SessionState,
    current: BatchTrimState,
    records: Mapping[str, SequenceRecord] | None = None,
) -> bool:
    history = read_trim_history(session_state)
    return bool(history.redo) and _is_current(
        history.redo[-1], "before", current, records
    )


def undo_change(
    session_state: SessionState,
    current: BatchTrimState,
    records: Mapping[str, SequenceRecord] | None = None,
) -> HistoryEntry | None:
    """The change to undo (restore its ``before``), or None if there is none."""
    history = read_trim_history(session_state)
    if not history.undo:
        return None
    change = history.undo[-1]
    if not _is_current(change, "after", current, records):
        session_state[_HISTORY_SESSION_KEY] = TrimHistory()
        return None
    session_state[_HISTORY_SESSION_KEY] = TrimHistory(
        undo=history.undo[:-1],
        redo=(*history.redo, change),
    )
    return change


def redo_change(
    session_state: SessionState,
    current: BatchTrimState,
    records: Mapping[str, SequenceRecord] | None = None,
) -> HistoryEntry | None:
    """The change to redo (re-apply its ``after``), or None if there is none."""
    history = read_trim_history(session_state)
    if not history.redo:
        return None
    change = history.redo[-1]
    if not _is_current(change, "before", current, records):
        session_state[_HISTORY_SESSION_KEY] = TrimHistory(undo=history.undo)
        return None
    session_state[_HISTORY_SESSION_KEY] = TrimHistory(
        undo=(*history.undo, change),
        redo=history.redo[:-1],
    )
    return change


def undo_trim_change(
    session_state: SessionState,
    current: BatchTrimState,
) -> BatchTrimState | None:
    """Return the trim state to restore, or None if there is nothing to undo.

    Only for a history of trim changes alone; with call edits in it, use
    ``undo_change``.
    """
    change = undo_change(session_state, current)
    return change.before if isinstance(change, TrimChange) else None


def redo_trim_change(
    session_state: SessionState,
    current: BatchTrimState,
) -> BatchTrimState | None:
    """Return the trim state to re-apply, or None if there is nothing to redo."""
    change = redo_change(session_state, current)
    return change.after if isinstance(change, TrimChange) else None


__all__ = [
    "CallChange",
    "HistoryEntry",
    "TrimChange",
    "TrimHistory",
    "can_redo",
    "can_undo",
    "read_trim_history",
    "record_call_change",
    "record_trim_change",
    "redo_change",
    "redo_trim_change",
    "undo_change",
    "undo_trim_change",
]
