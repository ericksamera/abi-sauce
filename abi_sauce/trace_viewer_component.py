"""Streamlit mount for the sample viewer's trace component (st.components.v2).

The frontend lives in ``trace_viewer_frontend/`` and is passed to Streamlit as
inline CSS/JS, so no build step or package manifest is needed. Styles are not
isolated in a shadow root (``isolate_styles=False``) because the sequence panel
relies on the page's native text selection; every selector is prefixed with
``abi-tv``.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any, Final

import streamlit as st

from abi_sauce.trace_viewer import (
    CallEditRequest,
    OrientationRequest,
    TrimWindowRequest,
    parse_call_request,
    parse_history_request,
    parse_navigation_request,
    parse_orientation_request,
    parse_trim_window_request,
)

_FRONTEND_DIR: Final[Path] = Path(__file__).with_name("trace_viewer_frontend")
_COMPONENT_NAME: Final[str] = "abi_sauce_trace_viewer"

_trace_viewer = st.components.v2.component(
    _COMPONENT_NAME,
    css=(_FRONTEND_DIR / "trace_viewer.css").read_text(encoding="utf-8"),
    # The figure export is shared with the alignment viewer: its script goes
    # first, so its names are top-level in the viewer's.
    js=(_FRONTEND_DIR / "figure_export.js").read_text(encoding="utf-8")
    + "\n"
    + (_FRONTEND_DIR / "trace_viewer.js").read_text(encoding="utf-8"),
    isolate_styles=False,
)


def render_trace_viewer(
    payload: Mapping[str, Any],
    *,
    key: str,
    on_trim: Callable[[], None],
    on_history: Callable[[], None],
    on_navigate: Callable[[], None],
    on_orientation: Callable[[], None] | None = None,
    on_call: Callable[[], None] | None = None,
    can_undo: bool = False,
    can_redo: bool = False,
    focus: Mapping[str, Any] | None = None,
) -> None:
    """Mount the trace viewer.

    ``on_trim`` runs when a trim drag or trim menu action ends, ``on_history``
    on undo/redo, ``on_navigate`` on previous/next sample and ``on_orientation``
    on the Reverse-complement switch (shown only when it is given) and
    ``on_call`` on a call edit (calls can be edited only when it is given and
    the payload says the read's calls are editable). Inside them, read the
    request with ``read_trim_request``, ``read_history_request``,
    ``read_navigation_request``, ``read_orientation_request`` or
    ``read_call_request``. ``focus`` (``{"record", "base", "nonce"}``)
    selects and centres one base of that record, once per nonce; ``base`` is a
    display base index.
    """
    data: dict[str, Any] = {
        **payload,
        "ui": {
            "can_undo": can_undo,
            "can_redo": can_redo,
            "can_orient": on_orientation is not None,
            "can_edit_calls": on_call is not None,
        },
    }
    if focus is not None:
        data["focus"] = dict(focus)
    callbacks: dict[str, Any] = {
        "on_trim_change": on_trim,
        "on_history_change": on_history,
        "on_navigate_change": on_navigate,
    }
    if on_orientation is not None:
        callbacks["on_orientation_change"] = on_orientation
    if on_call is not None:
        callbacks["on_call_change"] = on_call
    _trace_viewer(
        key=key,
        data=data,
        width="stretch",
        height="content",
        **callbacks,
    )


def _read_trigger(key: str, name: str) -> object:
    component_state = st.session_state.get(key)
    if component_state is None:
        return None
    if isinstance(component_state, Mapping):
        return component_state.get(name)
    return getattr(component_state, name, None)


def read_history_request(key: str) -> str | None:
    """Return "undo" or "redo" if that triggered the current rerun."""
    return parse_history_request(_read_trigger(key, "history"))


def read_navigation_request(key: str) -> int | None:
    """Return -1 or +1 if previous/next sample triggered the current rerun."""
    return parse_navigation_request(_read_trigger(key, "navigate"))


def read_orientation_request(key: str) -> OrientationRequest | None:
    """Return the Reverse-complement switch's request if it triggered the rerun."""
    return parse_orientation_request(_read_trigger(key, "orientation"))


def read_call_request(key: str) -> CallEditRequest | None:
    """Return the call edit that triggered the current rerun, if any."""
    return parse_call_request(_read_trigger(key, "call"))


def read_trim_request(key: str) -> TrimWindowRequest | None:
    """Return the trim change that triggered the current rerun, if any."""
    return parse_trim_window_request(_read_trigger(key, "trim"))


__all__ = [
    "read_call_request",
    "read_history_request",
    "read_navigation_request",
    "read_orientation_request",
    "read_trim_request",
    "render_trace_viewer",
]
