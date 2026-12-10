"""What the alignment viewer's base menu does, for any page that shows it.

"Open in Sequence Viewer" stores where the read came from (an alignment or an
assembly) so that the Sequence Viewer can offer a way back; the page then
switches to the Sequence Viewer on its next run. "Trim before/after this
base" changes the read's trim like a trim made in the Sequence Viewer, so it
can be undone there.
"""

from __future__ import annotations

import streamlit as st

from abi_sauce.alignment_viewer_component import (
    read_open_read_request,
    read_trim_read_request,
)
from abi_sauce.read_navigation import (
    ViewerPage,
    keep_window_for_trim,
    store_read_arrival,
    strand_window,
)
from abi_sauce.trace_viewer import (
    display_trim_windows,
    trim_config_for_display_window,
)
from abi_sauce.trim_history import record_trim_change
from abi_sauce.trim_state import resolve_active_trim_config, with_record_trim_config
from abi_sauce.trimming import trim_sequence_record
from abi_sauce.upload_state import get_active_parsed_batch
from abi_sauce.viewer_state import get_batch_trim_state, set_batch_trim_state


def apply_open_read(
    viewer_key: str,
    *,
    item_id: str,
    item_name: str,
    page: ViewerPage,
    request_key: str,
) -> None:
    """Remember the read to open, and where it was opened from."""
    request = read_open_read_request(viewer_key)
    if request is None:
        return
    parsed_batch = get_active_parsed_batch(st.session_state)
    record = (
        None
        if parsed_batch is None
        else parsed_batch.parsed_records.get(request.source)
    )
    if record is None:
        return
    store_read_arrival(
        st.session_state,
        request,
        record_orientation=record.orientation,
        alignment_id=item_id,
        alignment_name=item_name,
        page=page,
    )
    st.session_state[request_key] = request.source


def apply_trim_read(viewer_key: str, *, notice_key: str) -> None:
    """Trim a read before or after a base, from the viewer's base menu."""
    request = read_trim_read_request(viewer_key)
    parsed_batch = get_active_parsed_batch(st.session_state)
    if request is None or parsed_batch is None:
        return
    record = parsed_batch.parsed_records.get(request.source)
    if record is None:
        return
    trim_state = get_batch_trim_state(st.session_state)
    current_config = resolve_active_trim_config(
        trim_state, selected_record_name=request.source
    )
    current_result = trim_sequence_record(record, current_config)
    windows = display_trim_windows(current_result, orientation=record.orientation)
    window = keep_window_for_trim(
        request,
        length=current_result.original_length,
        keep_start=windows.keep_start,
        keep_end=windows.keep_end,
    )
    if window is None:
        return
    submitted_config = trim_config_for_display_window(
        current_config,
        current_result,
        orientation=record.orientation,
        keep_start=window[0],
        keep_end=window[1],
    )
    if submitted_config == current_config:
        return
    updated_state = with_record_trim_config(
        trim_state, record_name=request.source, trim_config=submitted_config
    )
    # Recorded like a trim made in the Sequence Viewer, so it can be undone there.
    record_trim_change(st.session_state, before=trim_state, after=updated_state)
    set_batch_trim_state(st.session_state, updated_state)

    trimmed = trim_sequence_record(record, submitted_config)
    kept = display_trim_windows(trimmed, orientation=record.orientation)
    start, end = strand_window(
        kept.keep_start,
        kept.keep_end,
        strand=request.strand,
        length=trimmed.original_length,
    )
    st.session_state[notice_key] = (
        f"{request.source} now keeps bases {start + 1:,}–{end:,} "
        f"({trimmed.trimmed_length:,} bp). Undo it in the Sequence Viewer."
    )


__all__ = ["apply_open_read", "apply_trim_read"]
