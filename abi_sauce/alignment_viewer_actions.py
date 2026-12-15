"""What the alignment viewer's menus do, for any page that shows them.

"Open in Sequence Viewer" stores where the read came from (an alignment or an
assembly) so that the Sequence Viewer can offer a way back; the page then
switches to the Sequence Viewer on its next run. "Trim before/after this
base" changes the read's trim like a trim made in the Sequence Viewer, so it
can be undone there. "Remove from alignment/assembly" (the menu on a read's
name) saves the alignment or assembly without the read, as its Edit dialog
would, and leaves a notice with Undo.
"""

from __future__ import annotations

from collections.abc import Mapping
from typing import Any

import streamlit as st

from abi_sauce.alignment_planning import engine_for
from abi_sauce.alignment_state import (
    read_alignment_session_state,
    update_alignment_definition,
)
from abi_sauce.alignment_viewer_component import (
    read_open_read_request,
    read_remove_read_request,
    read_trim_read_request,
)
from abi_sauce.assembly_planning import engine_for_reads
from abi_sauce.assembly_state import (
    read_assembly_session_state,
    update_assembly_definition,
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


# ---- removing a read ----------------------------------------------------------------


def apply_remove_read(
    viewer_key: str,
    *,
    page: ViewerPage,
    item_id: str,
    notice_key: str,
    labels: Mapping[str, str] | None = None,
    display_strands: Mapping[str, str] | None = None,
) -> None:
    """Save the alignment (or assembly) without the read the user removed.

    The engine follows the count, as in the Edit dialog. An assembly keeps
    showing the same strand: it reads on the strand of its first read, so when
    the first read goes and the next one is shown on the other strand, the
    assembly's reverse-complement setting flips to make up for it.
    ``display_strands`` is each shown read's strand in the viewer.
    """
    source = read_remove_read_request(viewer_key)
    if source is None:
        return
    label = (labels or {}).get(source, source)
    if page == "alignments":
        alignment = read_alignment_session_state(st.session_state).alignments_by_id.get(
            item_id
        )
        if alignment is None or source not in alignment.source_filenames:
            return
        remaining = tuple(n for n in alignment.source_filenames if n != source)
        engine = engine_for(
            len(remaining),
            with_reference=alignment.engine_kind
            in ("reference_single", "reference_multi"),
        )
        if engine is None:
            return
        update_alignment_definition(
            st.session_state,
            alignment_id=alignment.alignment_id,
            name=alignment.name,
            source_filenames=remaining,
            engine_kind=engine,
            assembly_config=alignment.assembly_config,
            reference_name=alignment.reference_name,
            reference_text=alignment.reference_text,
            strand_policy=alignment.strand_policy,
        )
        st.session_state[notice_key] = {
            "page": page,
            "item_id": item_id,
            "item_name": alignment.name,
            "label": label,
            "previous": list(alignment.source_filenames),
            "previous_engine": alignment.engine_kind,
            "remaining": list(remaining),
        }
        return
    assembly = read_assembly_session_state(st.session_state).assemblies_by_id.get(
        item_id
    )
    if assembly is None or source not in assembly.source_filenames:
        return
    remaining = tuple(n for n in assembly.source_filenames if n != source)
    assembly_engine = engine_for_reads(len(remaining))
    if assembly_engine is None:
        return
    reverse_complement = assembly.reverse_complement
    strands = display_strands or {}
    first_before = next((n for n in assembly.source_filenames if n in strands), None)
    first_after = next((n for n in remaining if n in strands), None)
    if (
        first_before is not None
        and first_after is not None
        and first_before != first_after
        and strands[first_before] != strands[first_after]
    ):
        reverse_complement = not reverse_complement
    update_assembly_definition(
        st.session_state,
        assembly_id=assembly.assembly_id,
        name=assembly.name,
        source_filenames=remaining,
        config=assembly.config,
        engine_kind=assembly_engine,
        reverse_complement=reverse_complement,
    )
    st.session_state[notice_key] = {
        "page": page,
        "item_id": item_id,
        "item_name": assembly.name,
        "label": label,
        "previous": list(assembly.source_filenames),
        "previous_engine": assembly.engine_kind,
        "previous_reverse_complement": assembly.reverse_complement,
        "remaining": list(remaining),
    }


def removal_notice(notice_key: str, item_id: str) -> dict[str, Any] | None:
    """The last removal from this alignment or assembly, while it still stands.

    A notice goes once the item's reads no longer match what the removal left
    (an edit since, say).
    """
    notice = st.session_state.get(notice_key)
    if not isinstance(notice, dict) or notice.get("item_id") != item_id:
        return None
    sources: tuple[str, ...] | None
    if notice.get("page") == "alignments":
        alignment = read_alignment_session_state(st.session_state).alignments_by_id.get(
            item_id
        )
        sources = None if alignment is None else alignment.source_filenames
    else:
        assembly = read_assembly_session_state(st.session_state).assemblies_by_id.get(
            item_id
        )
        sources = None if assembly is None else assembly.source_filenames
    if sources is None or list(sources) != notice.get("remaining"):
        st.session_state.pop(notice_key, None)
        return None
    return notice


def undo_remove_read(notice_key: str) -> None:
    """Put the removed read back, as the alignment or assembly was."""
    notice = st.session_state.pop(notice_key, None)
    if not isinstance(notice, dict):
        return
    item_id = notice["item_id"]
    if notice["page"] == "alignments":
        alignment = read_alignment_session_state(st.session_state).alignments_by_id.get(
            item_id
        )
        if alignment is None:
            return
        update_alignment_definition(
            st.session_state,
            alignment_id=item_id,
            name=alignment.name,
            source_filenames=notice["previous"],
            engine_kind=notice["previous_engine"],
            assembly_config=alignment.assembly_config,
            reference_name=alignment.reference_name,
            reference_text=alignment.reference_text,
            strand_policy=alignment.strand_policy,
        )
        return
    assembly = read_assembly_session_state(st.session_state).assemblies_by_id.get(
        item_id
    )
    if assembly is None:
        return
    update_assembly_definition(
        st.session_state,
        assembly_id=item_id,
        name=assembly.name,
        source_filenames=notice["previous"],
        config=assembly.config,
        engine_kind=notice["previous_engine"],
        reverse_complement=notice.get(
            "previous_reverse_complement", assembly.reverse_complement
        ),
    )


def render_removal_notice(notice_key: str, item_id: str) -> None:
    """ "Removed … · Undo", above the viewer, after a read was removed."""
    notice = removal_notice(notice_key, item_id)
    if notice is None:
        return
    count = len(notice["remaining"])
    recomputed = (
        f"the consensus and the calls are recomputed from {count} read"
        f"{'' if count == 1 else 's'}"
        if notice["page"] == "alignments"
        else f"the consensus is rebuilt from {count} reads"
    )
    text_col, undo_col = st.columns([9, 1], vertical_alignment="center")
    with text_col:
        st.success(
            f"Removed {notice['label']} from {notice['item_name']}: {recomputed}.",
            icon=":material/remove_circle_outline:",
        )
    with undo_col:
        st.button(
            "Undo",
            key=f"{notice_key}.undo",
            on_click=undo_remove_read,
            args=(notice_key,),
            width="stretch",
        )
