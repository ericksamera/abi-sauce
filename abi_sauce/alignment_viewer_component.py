"""Streamlit mount for the Alignments page's alignment viewer (st.components.v2).

Shares the trace viewer's stylesheet for the toolbar, buttons, badges, base
menu and status bar. The viewer sends two triggers:

- ``open_read`` when the user asks to open a read in the Sequence Viewer, at a
  base when the request names one; read it with ``read_open_read_request``;
- ``trim_read`` when the user trims a read before or after a base from the
  base menu; read it with ``read_trim_read_request``;
- ``remove_read`` (``{"source"}``) when the user removes a read from the
  alignment or assembly, from the menu on its name; read it with
  ``read_remove_read_request``;
- ``grouping`` (``{"by": "name" | "read"}``) when the user switches whether
  reads that share a sample name are one sample; read it with
  ``read_grouping_request``.

Coordinates are explained in ``abi_sauce.read_navigation``.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any, Final

import streamlit as st

from abi_sauce.assembly_planning import short_read_names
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
    # The figure export is shared with the trace viewer: its script goes
    # first, so its names are top-level in the viewer's.
    js=(_FRONTEND_DIR / "figure_export.js").read_text(encoding="utf-8")
    + "\n"
    + (_FRONTEND_DIR / "alignment_viewer.js").read_text(encoding="utf-8"),
    isolate_styles=False,
)


def render_alignment_viewer(
    payload: Mapping[str, Any],
    *,
    key: str,
    on_open_read: Callable[[], None] | None = None,
    on_trim_read: Callable[[], None] | None = None,
    focus: Mapping[str, Any] | None = None,
    on_remove_read: Callable[[], None] | None = None,
    remove: Mapping[str, Any] | None = None,
    panes: bool = False,
    tables: Sequence[Mapping[str, Any]] = (),
    on_grouping: Callable[[], None] | None = None,
) -> None:
    """Mount the alignment viewer for one alignment.

    ``focus`` (``{"column", "position", "nonce"}``) selects and centres a column
    once per nonce: the column with that reference position when there is one,
    otherwise the column itself.

    ``remove`` (``{"label", "note", "min_reads"}``) offers "Remove" in the menu
    on a read's name, with ``on_remove_read`` to do it.

    ``panes`` makes the viewer fill the window below its top: the reads
    scroll in the main pane under the reference and consensus, and Protein by
    sample, the disagreements and Alleles by sample become tabs in a bottom
    pane. Nothing may follow the viewer on the page.

    ``on_grouping`` offers the switch between reads grouped by sample name
    and each read on its own (Alleles by sample and the Samples tab).

    ``tables`` (with ``panes``) adds the page's own tables as more tabs, after
    the viewer's: ``{"id", "label", "columns": [{"label", "numeric"?}],
    "rows": [{"source", "cells": [str], "muted"?}]}``. A row whose ``source``
    is one of the reads' file names is linked to it: pointing at the row bands
    the read, and clicking it picks the read.
    """
    data = dict(payload)
    if "row_noun" not in data:
        # Reads: "Sample-12 · 27-F" in place of their file names. (Compared
        # assemblies are named already.)
        data["read_names"] = short_read_names(
            row["source"] for row in data.get("rows", ())
        )
    if panes:
        data["panes"] = True
        if tables:
            data["tables"] = [dict(table) for table in tables]
    if focus is not None:
        data["focus"] = dict(focus)
    if remove is not None and on_remove_read is not None:
        data["remove"] = dict(remove)
    if on_grouping is not None:
        data["grouping_switch"] = True
    _alignment_viewer(
        key=key,
        data=data,
        width="stretch",
        height="content",
        on_open_read_change=on_open_read,
        on_trim_read_change=on_trim_read,
        on_remove_read_change=on_remove_read,
        on_grouping_change=on_grouping,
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


def read_grouping_request(key: str) -> bool | None:
    """True for reads grouped by sample name, False for each read on its own,
    if the user switched; None otherwise."""
    value = _read_trigger(key, "grouping")
    if not isinstance(value, Mapping):
        return None
    by = value.get("by")
    return {"name": True, "read": False}.get(by) if isinstance(by, str) else None


def read_remove_read_request(key: str) -> str | None:
    """The file name of the read the user asked to remove, if that caused the rerun."""
    value = _read_trigger(key, "remove_read")
    if not isinstance(value, Mapping):
        return None
    source = value.get("source")
    return source if isinstance(source, str) and source else None


__all__ = [
    "parse_open_read_request",
    "read_grouping_request",
    "read_open_read_request",
    "read_remove_read_request",
    "read_trim_read_request",
    "render_alignment_viewer",
]
