"""Streamlit mount for the Alignments page's alignment viewer (st.components.v2).

Shares the trace viewer's stylesheet for the toolbar, buttons, badges and
status bar. The viewer sends one trigger, ``open_read`` (``{"source": ...}``),
when the user asks to open a read in the Sequence Viewer; read it with
``read_open_read_request``.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any, Final

import streamlit as st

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
) -> None:
    """Mount the alignment viewer for one alignment."""
    _alignment_viewer(
        key=key,
        data=dict(payload),
        width="stretch",
        height="content",
        on_open_read_change=on_open_read,
    )


def parse_open_read_request(value: object) -> str | None:
    """Return the source filename of the read to open, if the value names one."""
    if not isinstance(value, Mapping):
        return None
    source = value.get("source")
    return source if isinstance(source, str) and source else None


def read_open_read_request(key: str) -> str | None:
    """Return the read the user asked to open, if that caused the rerun."""
    component_state = st.session_state.get(key)
    if component_state is None:
        return None
    if isinstance(component_state, Mapping):
        value = component_state.get("open_read")
    else:
        value = getattr(component_state, "open_read", None)
    return parse_open_read_request(value)


__all__ = [
    "parse_open_read_request",
    "read_open_read_request",
    "render_alignment_viewer",
]
