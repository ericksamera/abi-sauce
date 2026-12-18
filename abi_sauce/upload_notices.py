"""Tell the user what an upload did, on whichever page they are looking at.

Uploads finish with a rerun (and, from the sidebar, a closing dialog), so the
outcome is kept in session state and shown as toasts on the next run. Without
this a file that cannot be read simply never appears anywhere.
"""

from __future__ import annotations

from typing import Any, Final

import streamlit as st

from abi_sauce.models import is_sequence_only
from abi_sauce.upload_state import UploadOutcome, get_active_parsed_batch

_UPLOAD_NOTICES_SESSION_KEY: Final[str] = "abi_sauce.upload_notices"
_MAX_ERROR_TOASTS: Final[int] = 4


def build_upload_notices(
    outcome: UploadOutcome,
    *,
    sequence_record_names: frozenset[str] | set[str],
) -> list[tuple[str, str]]:
    """Return ``(kind, message)`` notices for one upload outcome."""
    notices: list[tuple[str, str]] = []
    errors = outcome.errors_by_filename
    for filename, message in errors[:_MAX_ERROR_TOASTS]:
        # Parser messages usually name the file already.
        notices.append(
            (
                "error",
                (
                    message
                    if filename in message
                    else f"Could not read {filename}: {message}"
                ),
            )
        )
    if len(errors) > _MAX_ERROR_TOASTS:
        notices.append(
            (
                "error",
                f"{len(errors) - _MAX_ERROR_TOASTS} more files could not be read; "
                "Home lists them all.",
            )
        )

    sequences = [
        name for name in outcome.added_record_names if name in sequence_record_names
    ]
    traces = len(outcome.added_record_names) - len(sequences)
    parts: list[str] = []
    if traces:
        parts.append(f"{traces} trace{'s' if traces != 1 else ''}")
    if sequences:
        parts.append(f"{len(sequences)} sequence{'s' if len(sequences) != 1 else ''}")
    if parts:
        message = f"Added {' and '.join(parts)}."
        if sequences:
            message += " Sequences open in the Sequence Viewer."
        notices.append(("success", message))
    return notices


def queue_upload_notices(session_state: Any, outcome: UploadOutcome) -> None:
    """Store the notices for ``outcome`` so the next run can show them."""
    if not outcome.changed:
        return
    parsed_batch = get_active_parsed_batch(session_state)
    sequence_record_names = (
        set()
        if parsed_batch is None
        else {
            name
            for name, record in parsed_batch.parsed_records.items()
            if is_sequence_only(record)
        }
    )
    queue_notices(
        session_state,
        build_upload_notices(outcome, sequence_record_names=sequence_record_names),
    )


def queue_notices(session_state: Any, notices: list[tuple[str, str]]) -> None:
    """Queue ``(kind, message)`` notices ("error", "info" or "success")."""
    if notices:
        session_state[_UPLOAD_NOTICES_SESSION_KEY] = [
            *session_state.get(_UPLOAD_NOTICES_SESSION_KEY, []),
            *notices,
        ]


def show_upload_notices(session_state: Any) -> None:
    """Show and clear any queued upload notices."""
    notices = session_state.pop(_UPLOAD_NOTICES_SESSION_KEY, None)
    if not isinstance(notices, list):
        return
    for kind, message in notices:
        if kind == "error":
            st.toast(message, icon=":material/error:", duration="long")
        elif kind == "info":
            st.toast(message, icon=":material/info:", duration="long")
        else:
            st.toast(message, icon=":material/check_circle:")


__all__ = [
    "build_upload_notices",
    "queue_notices",
    "queue_upload_notices",
    "show_upload_notices",
]
