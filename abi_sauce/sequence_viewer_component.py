"""Streamlit mount for the Sequence Viewer's sequence view (st.components.v2).

Shares the trace viewer's stylesheet for buttons, badges and the find box.

The component has two modes:

- ``"viewer"``: an overview map above the full-width annotated sequence. It
  selects a feature when ``select`` (``{"id", "nonce"}``) changes.
- ``"features"``: the circular map (for a circular record) and the feature
  table, for the Features dialog. Clicking a feature sends its id as the
  ``feature`` trigger; read it with ``read_feature_request``.

In the viewer, ``on_edit`` turns on Add feature (for the selected bases), Edit
and Delete, in the status bar and a right-click menu. Each sends the
``edit_feature`` trigger; read it with ``read_edit_request``.

With ``bases`` and ``on_bases`` it also offers Edit bases. Once unlocked, each
edit is drawn as it is typed and sent as the ``edit_bases`` trigger; read it
with ``read_base_edits_request``.

With ``panes``, the viewer fills the window below its top: the sequence is the
main pane (a circular record's loops when scrolled past either end), and the
map, the circular map and the feature table are tabs of a bottom pane. With
``on_orientation`` its toolbar has a Reverse-complement switch, which sends
the ``orientation`` trigger; read it with ``read_sequence_orientation_request``.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any, Final, Literal

import streamlit as st

from abi_sauce.feature_editing import DIRECTIONS as _DIRECTIONS
from abi_sauce.sequence_viewer import parse_feature_request
from abi_sauce.trace_viewer import OrientationRequest, parse_orientation_request

_FRONTEND_DIR: Final[Path] = Path(__file__).with_name("trace_viewer_frontend")
# The most search matches that become features in one go (as in the viewer).
MAX_MATCH_FEATURES: Final[int] = 200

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
    on_edit: Callable[[], None] | None = None,
    panes: bool = False,
    on_orientation: Callable[[], None] | None = None,
    unsaved: str | None = None,
    tools: Mapping[str, str | None] | None = None,
    toolbar_into: str | None = None,
    bases: Mapping[str, Any] | None = None,
    on_bases: Callable[[], None] | None = None,
) -> None:
    """Mount the sequence view for one plain sequence record.

    With ``on_edit``, the viewer offers Add feature, Edit and Delete, and
    calls it with the request readable through ``read_edit_request``.
    ``unsaved`` is shown in the status bar (features changed here, say).
    ``tools`` gives the widget keys of the page's feature buttons (``add``,
    ``orfs``, ``genbank``, ``undo``, ``redo``), ``undo_label`` and
    ``redo_label``: the toolbar's Features menu, Undo and Redo, and Ctrl+Z and
    Ctrl+Shift+Z, click those buttons, which the page can hide.
    With ``toolbar_into`` (a container's key), the toolbar moves up into that
    row of the page when it fits there.
    ``bases`` says whether the bases are unlocked and what the last edit did
    (``base_editor.base_editing_for_viewer``).
    Nothing may follow a viewer with ``panes`` on the page.
    """
    data = {
        **payload,
        "mode": mode,
        "select": dict(select) if select is not None else None,
        "selected_id": selected_id,
        "editable": on_edit is not None,
        "panes": panes and mode == "viewer",
        "can_orient": on_orientation is not None and mode == "viewer",
        "unsaved": unsaved,
        "tools": dict(tools) if tools is not None else None,
        "bases": dict(bases) if bases is not None and on_bases is not None else None,
        "toolbar_into": toolbar_into if panes and mode == "viewer" else None,
    }
    callbacks: dict[str, Any] = {
        "on_feature_change": on_feature,
        "on_edit_feature_change": on_edit,
    }
    if on_bases is not None:
        callbacks["on_edit_bases_change"] = on_bases
    if on_orientation is not None:
        callbacks["on_orientation_change"] = on_orientation
    _sequence_viewer(
        key=key,
        data=data,
        width="stretch",
        height="content",
        **callbacks,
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


def read_sequence_orientation_request(key: str) -> OrientationRequest | None:
    """Return the Reverse-complement switch's request if it caused the rerun."""
    component_state = st.session_state.get(key)
    if component_state is None:
        return None
    if isinstance(component_state, Mapping):
        value = component_state.get("orientation")
    else:
        value = getattr(component_state, "orientation", None)
    return parse_orientation_request(value)


def read_edit_request(key: str) -> dict[str, Any] | None:
    """Return the Add/Edit/Delete request the viewer sent, if that caused the rerun.

    ``{"action": "add", "start": int, "end": int}`` (shown positions), with
    ``"direction"`` when it came from a search match; ``{"action": "add",
    "matches": [(start, end, direction), ...]}`` for a feature at every match;
    ``{"action": "edit", "id": int}``; or ``{"action": "delete", "ids": [int]}``.
    For the bases: ``{"action": "unlock" | "lock" | "mark"}``.
    """
    component_state = st.session_state.get(key)
    if component_state is None:
        return None
    if isinstance(component_state, Mapping):
        value = component_state.get("edit_feature")
    else:
        value = getattr(component_state, "edit_feature", None)
    return parse_edit_request(value)


def parse_edit_request(value: object) -> dict[str, Any] | None:
    """Check a value sent as the edit trigger; None unless it is well formed."""
    if not isinstance(value, Mapping):
        return None
    action = value.get("action")

    def whole(name: str) -> int | None:
        number = value.get(name)
        return (
            number if isinstance(number, int) and not isinstance(number, bool) else None
        )

    if action in ("unlock", "lock", "mark"):
        return {"action": action}
    if action == "add":
        if "matches" in value:
            return _parse_matches(value.get("matches"))
        start, end = whole("start"), whole("end")
        if start is None or end is None or start < 1 or end < start:
            return None
        request: dict[str, Any] = {"action": "add", "start": start, "end": end}
        direction = value.get("direction")
        if direction is not None:
            if direction not in _DIRECTIONS:
                return None
            request["direction"] = direction
        return request
    if action == "edit":
        feature_id = whole("id")
        if feature_id is None or feature_id < 0:
            return None
        return {"action": action, "id": feature_id}
    if action == "delete":
        # One feature ({"id"}) or several under a selection ({"ids"}).
        ids = value.get("ids", [value.get("id")])
        if not isinstance(ids, list) or not ids:
            return None
        if not all(
            isinstance(item, int) and not isinstance(item, bool) and item >= 0
            for item in ids
        ):
            return None
        return {"action": "delete", "ids": sorted(set(ids))}
    return None


def read_base_edits_request(key: str) -> dict[str, Any] | None:
    """Return the edits to the bases the viewer sent, if that caused the rerun."""
    component_state = st.session_state.get(key)
    if component_state is None:
        return None
    if isinstance(component_state, Mapping):
        value = component_state.get("edit_bases")
    else:
        value = getattr(component_state, "edit_bases", None)
    return parse_base_edits_request(value)


def parse_base_edits_request(value: object) -> dict[str, Any] | None:
    """Check a value sent as the edits trigger; None unless it is well formed.

    ``{"record": str, "client": str, "edits": [{"seq", "group", "start",
    "end", "length", "text"}]}``: edges on the shown strand, ``length`` the
    sequence's before the edit.
    """
    if not isinstance(value, Mapping):
        return None
    record, client, edits = (value.get(k) for k in ("record", "client", "edits"))
    if not isinstance(record, str) or not isinstance(client, str):
        return None
    if not isinstance(edits, list) or not edits:
        return None
    parsed: list[dict[str, Any]] = []
    for edit in edits:
        if not isinstance(edit, Mapping) or not isinstance(edit.get("text"), str):
            return None
        numbers = {k: edit.get(k) for k in ("seq", "group", "start", "end", "length")}
        if not all(
            isinstance(number, int) and not isinstance(number, bool) and number >= 0
            for number in numbers.values()
        ):
            return None
        parsed.append({**numbers, "text": edit["text"]})
    return {"record": record, "client": client, "edits": parsed}


def _parse_matches(matches: object) -> dict[str, Any] | None:
    if not isinstance(matches, list) or not 1 <= len(matches) <= MAX_MATCH_FEATURES:
        return None
    parsed: list[tuple[int, int, str]] = []
    for match in matches:
        if not isinstance(match, list | tuple) or len(match) != 3:
            return None
        start, end, direction = match
        if not all(
            isinstance(number, int) and not isinstance(number, bool)
            for number in (start, end)
        ):
            return None
        if start < 1 or end < start or direction not in _DIRECTIONS:
            return None
        parsed.append((start, end, direction))
    return {"action": "add", "matches": parsed}


__all__ = [
    "MAX_MATCH_FEATURES",
    "parse_base_edits_request",
    "parse_edit_request",
    "read_base_edits_request",
    "read_edit_request",
    "read_feature_request",
    "read_sequence_orientation_request",
    "render_sequence_viewer",
]
