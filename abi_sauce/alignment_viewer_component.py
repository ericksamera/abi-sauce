"""Streamlit mount for the Alignments page's alignment viewer (st.components.v2).

Shares the trace viewer's stylesheet for the toolbar, buttons, badges, base
menu and status bar. The viewer sends two triggers:

- ``open_read`` when the user asks to open a read in the Sequence Viewer, at a
  base when the request names one; read it with ``read_open_read_request``;
- ``trim_read`` when the user trims a read before or after a base from the
  base menu; read it with ``read_trim_read_request``.

Coordinates are explained in ``abi_sauce.read_navigation``.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any, Final

import streamlit as st

from abi_sauce.read_navigation import (
    OpenReadRequest,
    TrimReadRequest,
    parse_open_read_request,
    parse_trim_read_request,
)

_FRONTEND_DIR: Final[Path] = Path(__file__).with_name("trace_viewer_frontend")

_alignment_viewer = st.components.v2.component(
    "abi_sauce_alignment_viewer",
    css=(
        (_FRONTEND_DIR / "trace_viewer.css").read_text(encoding="utf-8")
        + "\n"
        + (_FRONTEND_DIR / "alignment_viewer.css").read_text(encoding="utf-8")
    ),
    js=(_FRONTEND_DIR / "alignment_viewer.js").read_text(encoding="utf-8"),
    isolate_styles=False,
)


def render_alignment_viewer(
    payload: Mapping[str, Any],
    *,
    key: str,
    on_open_read: Callable[[], None] | None = None,
    on_trim_read: Callable[[], None] | None = None,
    focus: Mapping[str, Any] | None = None,
) -> None:
    """Mount the alignment viewer for one alignment.

    ``focus`` (``{"column", "position", "nonce"}``) selects and centres a column
    once per nonce: the column with that reference position when there is one,
    otherwise the column itself.
    """
    data = dict(payload)
    if focus is not None:
        data["focus"] = dict(focus)
    _alignment_viewer(
        key=key,
        data=data,
        width="stretch",
        height="content",
        on_open_read_change=on_open_read,
        on_trim_read_change=on_trim_read,
    )


def _read_trigger(key: str, name: str) -> object:
    component_state = st.session_state.get(key)
    if component_state is None:
        return None
    if isinstance(component_state, Mapping):
        return component_state.get(name)
    return getattr(component_state, name, None)


def read_open_read_request(key: str) -> OpenReadRequest | None:
    """Return the read the user asked to open, if that caused the rerun."""
    return parse_open_read_request(_read_trigger(key, "open_read"))


def read_trim_read_request(key: str) -> TrimReadRequest | None:
    """Return the trim the user asked for in the base menu, if that caused the rerun."""
    return parse_trim_read_request(_read_trigger(key, "trim_read"))


__all__ = [
    "parse_open_read_request",
    "read_open_read_request",
    "read_trim_read_request",
    "render_alignment_viewer",
]
