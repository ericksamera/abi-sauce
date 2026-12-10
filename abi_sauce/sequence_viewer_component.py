"""Streamlit mount for the Sample Viewer's sequence view (st.components.v2).

Shares the trace viewer's stylesheet for buttons, badges and the find box.
The component is display-only: it sends nothing back to Python.
"""

from __future__ import annotations

from collections.abc import Mapping
from pathlib import Path
from typing import Any, Final

import streamlit as st

_FRONTEND_DIR: Final[Path] = Path(__file__).with_name("trace_viewer_frontend")

_sequence_viewer = st.components.v2.component(
    "abi_sauce_sequence_viewer",
    css=(
        (_FRONTEND_DIR / "trace_viewer.css").read_text(encoding="utf-8")
        + "\n"
        + (_FRONTEND_DIR / "sequence_viewer.css").read_text(encoding="utf-8")
    ),
    js=(_FRONTEND_DIR / "sequence_viewer.js").read_text(encoding="utf-8"),
    isolate_styles=False,
)


def render_sequence_viewer(payload: Mapping[str, Any], *, key: str) -> None:
    """Mount the sequence view for one plain sequence record."""
    _sequence_viewer(
        key=key,
        data=dict(payload),
        width="stretch",
        height="content",
    )


__all__ = ["render_sequence_viewer"]
