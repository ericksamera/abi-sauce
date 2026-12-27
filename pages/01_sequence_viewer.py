"""Sequence Viewer: one page for ABI traces and plain sequences.

A trace (.ab1) opens in the trace viewer with its trimming tools. A FASTA,
GenBank or ApE record opens as an overview map above its full-width annotated
sequence, with its features (and, for a circular record, its map) in a dialog.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import replace
from functools import partial
import hashlib
from typing import cast

import streamlit as st
from streamlit.delta_generator import DeltaGenerator

from abi_sauce.alignment_state import set_selected_alignment_id
from abi_sauce.assembly_planning import short_read_names
from abi_sauce.assembly_state import set_selected_assembly_id
from abi_sauce.base_editor import (
    base_editing_for_viewer,
    handle_base_edits,
    handle_sequence_trigger,
    render_base_editor,
)
from abi_sauce.call_edit_actions import apply_call_request, restore_call_edits
from abi_sauce.call_editing import CallEditError
from abi_sauce.feature_editor import (
    feature_tools_for_viewer,
    features_changed_here,
    render_feature_editor,
    render_feature_tools,
)
from abi_sauce.models import SequenceOrientation, SequenceRecord, is_sequence_only
from abi_sauce.orientation import (
    orient_trim_config_for_display,
    raw_trim_config_from_display,
)
from abi_sauce.orientation_state import set_shown_orientation
from abi_sauce.read_navigation import (
    ReadArrival,
    clear_read_arrival,
    read_read_arrival,
    shown_orientation,
    store_alignment_focus,
)
from abi_sauce.trim_state import (
    BatchTrimState,
    build_record_annotations,
    resolve_active_trim_config,
    with_record_trim_config,
)
from abi_sauce.streamlit_cache import (
    build_chromatogram_views,
    build_trace_viewer_payload_for_record,
    read_qc_by_record,
    prepare_batch_for_trim_state,
)
from abi_sauce.read_qc import format_sample_label
from abi_sauce.sequence_viewer import (
    build_sequence_viewer_payload,
    feature_selection_for,
    format_sequence_label,
)
from abi_sauce.sequence_viewer_component import (
    read_sequence_orientation_request,
    render_sequence_viewer,
)
from abi_sauce.tab_titles import read_subject, set_tab_title
from abi_sauce.trace_viewer import trim_config_for_display_window
from abi_sauce.trace_viewer_component import (
    read_call_request,
    read_history_request,
    read_navigation_request,
    read_orientation_request,
    read_trim_request,
    render_trace_viewer,
)
from abi_sauce.trim_history import (
    CallChange,
    can_redo,
    can_undo,
    record_call_change,
    record_trim_change,
    redo_change,
    undo_change,
)
from abi_sauce.trim_choice_ui import error_rate_text
from abi_sauce.trimming import TrimConfig, trim_sequence_record
from abi_sauce.upload_state import (
    get_active_parsed_batch,
    update_active_parsed_record,
)
from abi_sauce.viewer_state import (
    get_batch_trim_state,
    get_selected_record_name,
    set_batch_trim_state,
    set_selected_record_name,
    sync_viewer_session_state,
)

_SAMPLE_TRIM_LEFT_KEY = "sample_viewer.trim_left"
_SAMPLE_TRIM_RIGHT_KEY = "sample_viewer.trim_right"
_SAMPLE_TRIM_MIN_LENGTH_KEY = "sample_viewer.trim_min_length"
_SAMPLE_TRIM_QUALITY_ENABLED_KEY = "sample_viewer.trim_quality_enabled"
_SAMPLE_TRIM_ERROR_CUTOFF_KEY = "sample_viewer.trim_error_probability_cutoff"
_SAMPLE_SELECTED_RECORD_WIDGET_KEY = "sample_viewer.selected_record_widget"
# The header row (sample picker): a plain sequence's toolbar moves up into it.
_PAGE_HEADER_KEY = "sample_viewer_header"
# Holds the feature buttons, hidden: the viewer's Features menu clicks them.
_FEATURE_TOOLS_KEY = "sample_viewer_feature_tools"
# Bumped by ‹ and ›: part of the picker's key, so it starts afresh at the
# sample they chose. (Setting its value through session state instead made
# Streamlit warn, in the header row, that the widget "was created with a
# default value but also had its value set via the Session State API".)
_SAMPLE_PICKER_NONCE_KEY = "sample_viewer.picker_nonce"
_SAMPLE_TRIM_FORM_SCOPE_KEY = "sample_viewer.trim_form_scope"
_SAMPLE_TRIM_FORM_RECORD_NAME_KEY = "sample_viewer.trim_form_record_name"
_SAMPLE_TRIM_FORM_CONFIG_KEY = "sample_viewer.trim_form_config"
_SAMPLE_TRIM_FORM_ORIENTATION_KEY = "sample_viewer.trim_form_orientation"
_SAMPLE_TRACE_VIEWER_KEY = "sample_viewer.trace_viewer"
_SAMPLE_SEQUENCE_VIEWER_KEY = "sample_viewer.sequence_viewer"
_SAMPLE_FEATURE_SELECTION_KEY = "sample_viewer.feature_selection"

# The page is hidden until files are loaded (app.py), but a reload or a saved link
# can still land here with nothing to show. Go Home, where files are added, before
# this page collapses the sidebar.
_loaded_batch = get_active_parsed_batch(st.session_state)
if _loaded_batch is None or not _loaded_batch.parsed_records:
    st.switch_page("pages/00_home.py")

# The viewer wants the full window width, so the workspace sidebar starts collapsed
# here; the arrow at the top left opens it.
st.set_page_config(
    page_title="Sequence Viewer",
    layout="wide",
    initial_sidebar_state="collapsed",
)


def _load_trim_config_into_form(
    config: TrimConfig,
    *,
    orientation: SequenceOrientation,
) -> None:
    display_trim_config = orient_trim_config_for_display(config, orientation)
    st.session_state[_SAMPLE_TRIM_LEFT_KEY] = display_trim_config.left_trim
    st.session_state[_SAMPLE_TRIM_RIGHT_KEY] = display_trim_config.right_trim
    st.session_state[_SAMPLE_TRIM_MIN_LENGTH_KEY] = config.min_length
    st.session_state[_SAMPLE_TRIM_QUALITY_ENABLED_KEY] = config.quality_trim_enabled
    st.session_state[_SAMPLE_TRIM_ERROR_CUTOFF_KEY] = config.error_probability_cutoff


def _trim_config_from_form(
    *,
    orientation: SequenceOrientation,
) -> TrimConfig:
    display_trim_config = TrimConfig(
        left_trim=int(st.session_state[_SAMPLE_TRIM_LEFT_KEY]),
        right_trim=int(st.session_state[_SAMPLE_TRIM_RIGHT_KEY]),
        min_length=int(st.session_state[_SAMPLE_TRIM_MIN_LENGTH_KEY]),
        quality_trim_enabled=bool(st.session_state[_SAMPLE_TRIM_QUALITY_ENABLED_KEY]),
        error_probability_cutoff=float(st.session_state[_SAMPLE_TRIM_ERROR_CUTOFF_KEY]),
    )
    return raw_trim_config_from_display(display_trim_config, orientation)


def _resolve_sample_form_trim_config(
    trim_state: BatchTrimState,
    *,
    selected_record_name: str,
) -> TrimConfig:
    return resolve_active_trim_config(
        trim_state,
        selected_record_name=selected_record_name,
    )


def _commit_trim_state(updated_trim_state: BatchTrimState) -> None:
    """Store a trim change made on this page so that it can be undone."""
    current_trim_state = get_batch_trim_state(st.session_state)
    record_trim_change(
        st.session_state,
        before=current_trim_state,
        after=updated_trim_state,
    )
    set_batch_trim_state(st.session_state, updated_trim_state)


def _selected_trim_state_with(
    selected_record_name: str,
    submitted_trim_config: TrimConfig,
) -> BatchTrimState:
    return with_record_trim_config(
        get_batch_trim_state(st.session_state),
        record_name=selected_record_name,
        trim_config=submitted_trim_config,
    )


def _shown_orientation(record_name: str, record: SequenceRecord) -> SequenceOrientation:
    """The way round the page shows a record: as the alignment it was opened
    from has it, if it was opened from one, otherwise as the record is displayed."""
    return shown_orientation(
        st.session_state,
        record_name=record_name,
        record_orientation=record.orientation,
    )


def _apply_trim_form() -> None:
    parsed_batch = get_active_parsed_batch(st.session_state)
    selected_record_name = cast(str, get_selected_record_name(st.session_state))
    if parsed_batch is None:
        return

    record = parsed_batch.parsed_records.get(selected_record_name)
    if record is None:
        return

    _commit_trim_state(
        _selected_trim_state_with(
            selected_record_name,
            _trim_config_from_form(
                orientation=_shown_orientation(selected_record_name, record)
            ),
        )
    )


def _apply_trace_viewer_trim() -> None:
    """Store the trim window chosen in the trace viewer (drag or base menu)."""
    request = read_trim_request(_SAMPLE_TRACE_VIEWER_KEY)
    parsed_batch = get_active_parsed_batch(st.session_state)
    selected_record_name = get_selected_record_name(st.session_state)
    if request is None or parsed_batch is None or selected_record_name is None:
        return
    if request.record != selected_record_name:
        return

    record = parsed_batch.parsed_records.get(selected_record_name)
    if record is None:
        return
    orientation = _shown_orientation(selected_record_name, record)
    if orientation != request.orientation:
        return

    current_config = resolve_active_trim_config(
        get_batch_trim_state(st.session_state),
        selected_record_name=selected_record_name,
    )
    submitted_config = trim_config_for_display_window(
        current_config,
        trim_sequence_record(record, current_config),
        orientation=orientation,
        keep_start=request.keep_start,
        keep_end=request.keep_end,
    )
    if submitted_config == current_config:
        return

    _commit_trim_state(
        _selected_trim_state_with(selected_record_name, submitted_config)
    )


def _apply_trace_viewer_history() -> None:
    """Undo or redo the last trim change or call edit made on this page."""
    action = read_history_request(_SAMPLE_TRACE_VIEWER_KEY)
    if action not in ("undo", "redo"):
        return
    current_trim_state = get_batch_trim_state(st.session_state)
    parsed_batch = get_active_parsed_batch(st.session_state)
    records = None if parsed_batch is None else parsed_batch.parsed_records
    step = undo_change if action == "undo" else redo_change
    change = step(st.session_state, current_trim_state, records)
    if change is None:
        return
    if isinstance(change, CallChange):
        record = None if records is None else records.get(change.record)
        if record is None:
            return
        update_active_parsed_record(
            st.session_state,
            source_filename=change.record,
            record=restore_call_edits(
                record, change.before if action == "undo" else change.after
            ),
        )
        return
    set_batch_trim_state(
        st.session_state, change.before if action == "undo" else change.after
    )


def _apply_trace_viewer_call() -> None:
    """A call edit in the trace viewer: change, add, remove or restore a call.

    The edited calls are kept with the record, so trimming, exports, BLAST,
    alignments and assemblies use them; Ctrl+Z undoes them like a trim.
    """
    request = read_call_request(_SAMPLE_TRACE_VIEWER_KEY)
    parsed_batch = get_active_parsed_batch(st.session_state)
    selected_record_name = get_selected_record_name(st.session_state)
    if request is None or parsed_batch is None or selected_record_name is None:
        return
    if request.record != selected_record_name:
        return
    record = parsed_batch.parsed_records.get(selected_record_name)
    if record is None:
        return
    if _shown_orientation(selected_record_name, record) != request.orientation:
        return
    try:
        outcome = apply_call_request(record, request)
    except CallEditError as error:
        st.toast(str(error), icon=":material/error:")
        return
    if outcome.record.call_edits == record.call_edits:
        return
    update_active_parsed_record(
        st.session_state,
        source_filename=selected_record_name,
        record=outcome.record,
    )
    record_call_change(
        st.session_state,
        record=selected_record_name,
        before=record.call_edits,
        after=outcome.record.call_edits,
        label=outcome.label,
    )


def _names_in_order(records: Mapping[str, SequenceRecord]) -> list[str]:
    """The picker's order: the reads, then the sequences without a trace."""
    return sorted(records, key=lambda name: is_sequence_only(records[name]))


def _step_selected_sample(delta: int) -> None:
    """Select the previous (-1) or next (+1) sample."""
    parsed_batch = get_active_parsed_batch(st.session_state)
    if parsed_batch is None or not parsed_batch.parsed_records:
        return
    record_names = _names_in_order(parsed_batch.parsed_records)
    current_name = get_selected_record_name(st.session_state)
    current_index = (
        record_names.index(current_name) if current_name in record_names else 0
    )
    next_index = min(max(current_index + delta, 0), len(record_names) - 1)
    st.session_state[_SAMPLE_PICKER_NONCE_KEY] = (
        int(st.session_state.get(_SAMPLE_PICKER_NONCE_KEY, 0)) + 1
    )
    set_selected_record_name(st.session_state, record_names[next_index])


def _apply_trace_viewer_navigation() -> None:
    delta = read_navigation_request(_SAMPLE_TRACE_VIEWER_KEY)
    if delta is not None:
        _step_selected_sample(delta)


def _apply_sequence_viewer_orientation() -> None:
    """The Reverse-complement switch in a plain sequence's viewer."""
    request = read_sequence_orientation_request(_SAMPLE_SEQUENCE_VIEWER_KEY)
    selected_record_name = get_selected_record_name(st.session_state)
    if request is None or request.record != selected_record_name:
        return
    set_shown_orientation(
        st.session_state,
        record_name=selected_record_name,
        orientation=request.orientation,
    )


def _apply_trace_viewer_orientation() -> None:
    """The Reverse-complement switch in the trace viewer's toolbar."""
    request = read_orientation_request(_SAMPLE_TRACE_VIEWER_KEY)
    selected_record_name = get_selected_record_name(st.session_state)
    if request is None or request.record != selected_record_name:
        return
    set_shown_orientation(
        st.session_state,
        record_name=selected_record_name,
        orientation=request.orientation,
    )


def _markdown_text(text: str) -> str:
    """Text for st.markdown, with Markdown's special characters escaped."""
    return "".join(
        f"\\{character}" if character in "\\`*_{}[]()#+-.!|<>~$" else character
        for character in text
    )


def _render_arrival_bar(arrival: ReadArrival, *, flipped: bool) -> None:
    """Where a read opened from an alignment came from, with the way back."""
    with st.container(border=True):
        back_col, text_col = st.columns([3, 17], vertical_alignment="center")
        with back_col:
            back_clicked = st.button(
                (
                    "Back to assembly"
                    if arrival.page == "assembly"
                    else "Back to alignment"
                ),
                icon=":material/arrow_back:",
                key="sample_viewer.arrival_back",
                width="stretch",
            )
        with text_col:
            where = arrival.where or ""
            text = f"From **{_markdown_text(arrival.alignment_name)}**"
            if where:
                text += f", {_markdown_text(where[0].lower() + where[1:])}"
            details = []
            if arrival.call:
                details.append(f"this read: {_markdown_text(arrival.call)}")
            if flipped:
                details.append("shown reverse-complemented, as in the alignment")
            if details:
                text += " · " + " · ".join(details)
            st.markdown(text)
    if back_clicked:
        store_alignment_focus(st.session_state, arrival)
        clear_read_arrival(st.session_state)
        if arrival.page == "assembly":
            set_selected_assembly_id(st.session_state, arrival.alignment_id)
            st.switch_page("pages/03_assembly.py")
        set_selected_alignment_id(st.session_state, arrival.alignment_id)
        st.switch_page("pages/04_alignments.py")


def _render_trim_popover(*, orientation: SequenceOrientation) -> None:
    with st.popover(
        "Modify trimming",
        key="modify_trim",
        icon=":material/discover_tune:",
    ):
        if orientation == "reverse_complement":
            st.caption(
                "The read is shown reverse-complemented: start and end are as "
                "you see them."
            )

        quality_trim_enabled = st.checkbox(
            "Trim weak ends by quality",
            key=_SAMPLE_TRIM_QUALITY_ENABLED_KEY,
            on_change=_apply_trim_form,
            help="Mott's method: keeps the stretch with the best quality.",
        )
        cutoff = st.number_input(
            "Allowed error rate",
            min_value=0.0,
            max_value=1.0,
            step=0.0001,
            format="%.4f",
            key=_SAMPLE_TRIM_ERROR_CUTOFF_KEY,
            disabled=not quality_trim_enabled,
            help="Lower trims more: 0.01 is Q20, 0.001 is Q30, 0.0001 is Q40.",
            on_change=_apply_trim_form,
        )
        if quality_trim_enabled and (text := error_rate_text(cutoff)):
            st.caption(text)

        trim_left_col, trim_right_col, trim_min_length_col = st.columns(3)
        with trim_left_col:
            st.number_input(
                "Also cut from the start",
                min_value=0,
                step=1,
                key=_SAMPLE_TRIM_LEFT_KEY,
                on_change=_apply_trim_form,
            )
        with trim_right_col:
            st.number_input(
                "And from the end",
                min_value=0,
                step=1,
                key=_SAMPLE_TRIM_RIGHT_KEY,
                on_change=_apply_trim_form,
            )
        with trim_min_length_col:
            st.number_input(
                "Shortest read to keep",
                min_value=0,
                step=1,
                key=_SAMPLE_TRIM_MIN_LENGTH_KEY,
                on_change=_apply_trim_form,
            )


def _render_sequence_record(record_name: str, header: DeltaGenerator) -> None:
    """Show a plain sequence: no trace and no trimming. Its feature tools end
    the header row; the viewer fills the window under it, with the map, the
    circular map and the feature table as tabs."""
    parsed_batch = get_active_parsed_batch(st.session_state)
    assert parsed_batch is not None
    record = parsed_batch.parsed_records[record_name]
    payload = build_sequence_viewer_payload(record, record_name=record_name)

    selection = st.session_state.get(_SAMPLE_FEATURE_SELECTION_KEY)
    if isinstance(selection, dict) and selection.get("close"):
        # Left over from a dialog that closed some other way.
        st.session_state[_SAMPLE_FEATURE_SELECTION_KEY] = {**selection, "close": False}

    # The feature tools are in the viewer's toolbar (Features ▾, Undo): their
    # buttons stay here, hidden (sequence_viewer.css), for it to click.
    with header:
        with st.container(key=_FEATURE_TOOLS_KEY, horizontal=True):
            render_feature_tools(record_name, record)

    render_feature_editor(record_name, _SAMPLE_FEATURE_SELECTION_KEY)
    render_base_editor(record_name)
    render_sequence_viewer(
        payload,
        key=_SAMPLE_SEQUENCE_VIEWER_KEY,
        select=feature_selection_for(selection, record_name),
        on_edit=partial(
            handle_sequence_trigger,
            record_name,
            _SAMPLE_SEQUENCE_VIEWER_KEY,
            _SAMPLE_FEATURE_SELECTION_KEY,
        ),
        bases=base_editing_for_viewer(record_name, record),
        on_bases=partial(handle_base_edits, record_name, _SAMPLE_SEQUENCE_VIEWER_KEY),
        panes=True,
        on_orientation=_apply_sequence_viewer_orientation,
        unsaved=(
            "Bases changed here: download GenBank to keep them"
            if record.base_edits is not None
            else (
                "Features changed here: download GenBank to keep them"
                if features_changed_here(record_name, record)
                else None
            )
        ),
        tools=feature_tools_for_viewer(record_name, record),
        toolbar_into=_PAGE_HEADER_KEY,
    )


parsed_batch = _loaded_batch
parsed_records = parsed_batch.parsed_records
parse_errors = parsed_batch.parse_errors

record_names = _names_in_order(parsed_records)
viewer_state = sync_viewer_session_state(
    st.session_state,
    batch_signature=parsed_batch.signature,
    parsed_record_names=tuple(record_names),
)
trim_state = viewer_state.trim_state
selected_record_name = viewer_state.selected_record_name or record_names[0]

record_annotations = build_record_annotations(
    parsed_records.keys(),
    trim_state.trim_configs_by_record,
)
prepared_batch = prepare_batch_for_trim_state(parsed_batch, trim_state)
# Flags and kept lengths for every sample, so problem reads show in the list.
qc_by_record = read_qc_by_record(prepared_batch)

# "Sample-12 · 27-F" rather than the file name, which is cut off in the picker;
# with a star, as before, after a read with a trim of its own.
short_names = short_read_names(
    name for name in record_names if not is_sequence_only(parsed_records[name])
)
sample_labels = {
    filename: (
        format_sequence_label(filename, parsed_records[filename])
        if is_sequence_only(parsed_records[filename])
        else format_sample_label(
            short_names[filename]
            + record_annotations.display_labels_by_record[filename].removeprefix(
                filename
            ),
            qc_by_record[filename],
        )
    )
    for filename in record_names
}
# Streamlit keeps showing the old label of the selected option when only the
# label text changes (for example after a trim), so the widget key follows the
# labels: new labels give a fresh widget, initialised from the stored selection.
sample_selectbox_key = (
    f"{_SAMPLE_SELECTED_RECORD_WIDGET_KEY}."
    + hashlib.blake2b(
        "\n".join(sample_labels.values()).encode("utf-8"),
        digest_size=6,
    ).hexdigest()
    + f".{int(st.session_state.get(_SAMPLE_PICKER_NONCE_KEY, 0))}"
)

# Filled once the sample is known: the bar for a read opened from an alignment.
arrival_slot = st.container()

# One header row: the sample picker and, for a trace, its switches and trimming.
# The viewer below it fills the rest of the window.
page_header = st.container(
    horizontal=True, vertical_alignment="center", gap="small", key=_PAGE_HEADER_KEY
)
with page_header:
    selected_record_name = cast(
        str,
        st.selectbox(
            "Sample",
            options=record_names,
            index=record_names.index(selected_record_name),
            format_func=sample_labels.__getitem__,
            key=sample_selectbox_key,
            label_visibility="collapsed",
            width=400,
        ),
    )
selected_record_index = record_names.index(selected_record_name)
set_tab_title("Sequence Viewer", read_subject(selected_record_name))
with page_header:
    st.button(
        "‹",
        key="sample_viewer.previous_sample",
        help="Previous sample ( [ )",
        on_click=_step_selected_sample,
        args=(-1,),
        disabled=selected_record_index <= 0,
    )
    st.button(
        "›",
        key="sample_viewer.next_sample",
        help="Next sample ( ] )",
        on_click=_step_selected_sample,
        args=(1,),
        disabled=selected_record_index >= len(record_names) - 1,
    )
    # The whole file name on hover: the picker shows the short one.
    st.caption(
        f"{selected_record_index + 1} of {len(record_names)}",
        width="content",
        help=_markdown_text(selected_record_name),
    )
set_selected_record_name(st.session_state, selected_record_name)
record = parsed_records[selected_record_name]

# A read opened from an alignment is shown the way round the alignment has it,
# with its base selected, until another sample is picked.
arrival = read_read_arrival(st.session_state)
if arrival is not None and arrival.record != selected_record_name:
    clear_read_arrival(st.session_state)
    arrival = None
shown = _shown_orientation(selected_record_name, record)
flipped_for_alignment = shown != record.orientation
if flipped_for_alignment:
    record = replace(record, orientation=shown)
if arrival is not None and not is_sequence_only(record):
    with arrival_slot:
        _render_arrival_bar(arrival, flipped=flipped_for_alignment)
trace_focus = (
    {"record": selected_record_name, "base": arrival.base, "nonce": arrival.nonce}
    if arrival is not None and arrival.base is not None
    else None
)

active_form_trim_config = _resolve_sample_form_trim_config(
    trim_state,
    selected_record_name=selected_record_name,
)
should_refresh_trim_form = (
    st.session_state.get(_SAMPLE_TRIM_FORM_SCOPE_KEY) != trim_state.trim_scope
    or st.session_state.get(_SAMPLE_TRIM_FORM_RECORD_NAME_KEY) != selected_record_name
    or st.session_state.get(_SAMPLE_TRIM_FORM_CONFIG_KEY) != active_form_trim_config
    or st.session_state.get(_SAMPLE_TRIM_FORM_ORIENTATION_KEY) != record.orientation
)
if should_refresh_trim_form:
    _load_trim_config_into_form(
        active_form_trim_config,
        orientation=record.orientation,
    )
    st.session_state[_SAMPLE_TRIM_FORM_SCOPE_KEY] = trim_state.trim_scope
    st.session_state[_SAMPLE_TRIM_FORM_RECORD_NAME_KEY] = selected_record_name
    st.session_state[_SAMPLE_TRIM_FORM_CONFIG_KEY] = active_form_trim_config
    st.session_state[_SAMPLE_TRIM_FORM_ORIENTATION_KEY] = record.orientation
trim_result = prepared_batch.trim_results[selected_record_name]
effective_trim_config = resolve_active_trim_config(
    trim_state,
    selected_record_name=selected_record_name,
)
if is_sequence_only(record):
    _render_sequence_record(selected_record_name, page_header)
    st.stop()

# Reverse-complement is in the viewer's toolbar (beside Base colours); the
# classic Plotly chart is gone from this page for now.
with page_header:
    st.space("stretch")
    _render_trim_popover(orientation=record.orientation)

# The payload depends only on the record and its trim; it is cached, and the
# browser handles zoom, resize, selection, search and colouring without reruns.
trace_viewer_payload, trace_viewer_failure_reason = (
    build_trace_viewer_payload_for_record(
        record,
        trim_result,
        record_name=selected_record_name,
        min_length=effective_trim_config.min_length,
    )
)
if trace_viewer_payload is None:
    st.warning("Selected record does not have enough trace data to render a chart.")
    st.write({"render_failure_reason": trace_viewer_failure_reason})
else:
    render_trace_viewer(
        trace_viewer_payload,
        key=_SAMPLE_TRACE_VIEWER_KEY,
        on_trim=_apply_trace_viewer_trim,
        on_history=_apply_trace_viewer_history,
        on_navigate=_apply_trace_viewer_navigation,
        on_orientation=_apply_trace_viewer_orientation,
        on_call=_apply_trace_viewer_call,
        can_undo=can_undo(st.session_state, trim_state, parsed_records),
        can_redo=can_redo(st.session_state, trim_state, parsed_records),
        focus=trace_focus,
    )


debug = False
if debug:
    st.write(
        {
            "selected_record": selected_record_name,
            "record_id": record.record_id,
            "name": record.name,
            "has_trace_data": record.trace_data is not None,
            "quality_count": 0 if record.qualities is None else len(record.qualities),
            "trim_scope": trim_state.trim_scope,
            "quality_trim_enabled": effective_trim_config.quality_trim_enabled,
            "error_probability_cutoff": effective_trim_config.error_probability_cutoff,
            "custom_trim_override": record_annotations.custom_trim_flags_by_record.get(
                selected_record_name,
                False,
            ),
            "passed_min_length": trim_result.passed_min_length,
        }
    )

    if not trim_result.passed_min_length:
        st.warning("Trimmed sequence did not meet the minimum length.")

    raw_chromatogram_view, column_chromatogram_view = build_chromatogram_views(
        record,
        trim_result,
    )
    with st.expander("Chromatogram debug info"):
        st.write(
            {
                "trace_length": raw_chromatogram_view.trace_length,
                "base_columns": column_chromatogram_view.base_count,
                "channels": [
                    f"{channel.data_key}:{channel.base}"
                    for channel in raw_chromatogram_view.channels
                ],
                "base_calls": len(raw_chromatogram_view.base_calls),
                "quality_segments": len(raw_chromatogram_view.quality_segments),
                "left_trim_boundary": column_chromatogram_view.trim_boundaries.left,
                "right_trim_boundary": column_chromatogram_view.trim_boundaries.right,
            }
        )

    with st.expander("Batch/session info"):
        st.write(
            {
                "uploaded_files": len(parsed_batch.uploads),
                "parsed_files": len(parsed_records),
                "failed_files": len(parse_errors),
            }
        )
        if parse_errors:
            for filename, message in parse_errors.items():
                st.error(f"{filename}: {message}")

    raw_col, trimmed_col = st.columns(2)
    with raw_col:
        st.subheader("Raw sequence")
        st.code(record.sequence[:1000] or "<empty>")
    with trimmed_col:
        st.subheader("Trimmed sequence")
        st.code(trim_result.record.sequence[:1000] or "<empty>")
