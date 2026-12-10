"""Streamlit mount for the Sequence Viewer's sequence view (st.components.v2).

Shares the trace viewer's stylesheet for buttons, badges and the find box.

The component has two modes:

- ``"viewer"``: an overview map above the full-width annotated sequence. It
  selects a feature when ``select`` (``{"id", "nonce"}``) changes.
- ``"features"``: the circular map (for a circular record) and the feature
  table, for the Features dialog. Clicking a feature sends its id as the
  ``feature`` trigger; read it with ``read_feature_request``.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any, Final, Literal

import streamlit as st

from abi_sauce.sequence_viewer import parse_feature_request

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

SequenceViewerMode = Literal["viewer", "features"]


def render_sequence_viewer(
    payload: Mapping[str, Any],
    *,
    key: str,
    mode: SequenceViewerMode = "viewer",
    select: Mapping[str, int] | None = None,
    selected_id: int | None = None,
    on_feature: Callable[[], None] | None = None,
) -> None:
    """Mount the sequence view for one plain sequence record."""
    data = {
        **payload,
        "mode": mode,
        "select": dict(select) if select is not None else None,
        "selected_id": selected_id,
    }
    _sequence_viewer(
        key=key,
        data=data,
        width="stretch",
        height="content",
        on_feature_change=on_feature,
    )


def read_feature_request(key: str) -> int | None:
    """Return the id of the feature clicked in the dialog, if that caused the rerun."""
    component_state = st.session_state.get(key)
    if component_state is None:
        return None
    if isinstance(component_state, Mapping):
        value = component_state.get("feature")
    else:
        value = getattr(component_state, "feature", None)
    return parse_feature_request(value)


__all__ = ["read_feature_request", "render_sequence_viewer"]
