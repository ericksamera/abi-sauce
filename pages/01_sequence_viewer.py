"""Sequence Viewer: one page for ABI traces and plain sequences.

A trace (.ab1) opens in the trace viewer with its trimming tools. A FASTA,
GenBank or ApE record opens as an overview map above its full-width annotated
sequence, with its features (and, for a circular record, its map) in a dialog.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import replace
from functools import partial
import hashlib
from typing import Any, cast

import plotly.graph_objects as go
import streamlit as st

from abi_sauce.alignment_state import set_selected_alignment_id
from abi_sauce.assembly_state import set_selected_assembly_id
from abi_sauce.chromatogram_figure import build_chromatogram_column_figure
from abi_sauce.export import to_fasta
from abi_sauce.feature_editor import (
    features_changed_here,
    handle_edit_trigger,
    render_feature_editor,
    render_feature_tools,
)
from abi_sauce.models import SequenceOrientation, SequenceRecord, is_sequence_only
from abi_sauce.orientation import (
    orient_left_right_values,
    orient_trim_config_for_display,
    raw_trim_config_from_display,
)
from abi_sauce.read_navigation import (
    ReadArrival,
    clear_read_arrival,
    keep_arrival_orientation_only,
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
    build_cached_figure,
    build_chromatogram_cache_key,
    build_chromatogram_views,
    build_trace_viewer_payload_for_record,
    read_qc_by_record,
    prepare_batch_for_trim_state,
)
from abi_sauce.read_qc import format_sample_label
from abi_sauce.parsers.sequence_files import SEQUENCE_FILE_SUFFIXES
from abi_sauce.sequence_viewer import (
    build_sequence_viewer_payload,
    feature_selection_for,
    features_button_label,
    features_dialog_title,
    format_sequence_label,
    request_feature_selection,
)
from abi_sauce.sequence_viewer_component import (
    read_feature_request,
    render_sequence_viewer,
)
from abi_sauce.services.batch_parse import TRACE_FILE_SUFFIXES, UploadedFileLike
from abi_sauce.trace_viewer import trim_config_for_display_window
from abi_sauce.trace_viewer_component import (
    read_history_request,
    read_navigation_request,
    read_trim_request,
    render_trace_viewer,
)
from abi_sauce.trim_history import (
    can_redo,
    can_undo,
    record_trim_change,
    redo_trim_change,
    undo_trim_change,
)
from abi_sauce.trimming import TrimConfig, trim_sequence_record
from abi_sauce.upload_notices import queue_upload_notices
from abi_sauce.upload_state import (
    add_uploaded_files_to_active_batch,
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
_SAMPLE_SELECTBOX_KEY_NAME = "sample_viewer.selected_record_widget_key"
_SAMPLE_TRIM_FORM_SCOPE_KEY = "sample_viewer.trim_form_scope"
_SAMPLE_TRIM_FORM_RECORD_NAME_KEY = "sample_viewer.trim_form_record_name"
_SAMPLE_TRIM_FORM_CONFIG_KEY = "sample_viewer.trim_form_config"
_SAMPLE_TRIM_FORM_ORIENTATION_KEY = "sample_viewer.trim_form_orientation"
_SAMPLE_ORIENTATION_WIDGET_KEY = "sample_viewer.orientation_is_reverse_complement"
_SAMPLE_ORIENTATION_RECORD_NAME_KEY = "sample_viewer.orientation_record_name"
_SAMPLE_TRACE_VIEWER_KEY = "sample_viewer.trace_viewer"
_SAMPLE_CLASSIC_CHART_KEY = "sample_viewer.classic_chart"
_SAMPLE_SEQUENCE_VIEWER_KEY = "sample_viewer.sequence_viewer"
_SAMPLE_FEATURES_DIALOG_VIEWER_KEY = "sample_viewer.features_dialog_viewer"
_SAMPLE_FEATURE_SELECTION_KEY = "sample_viewer.feature_selection"
_SAMPLE_UPLOADER_NONCE_KEY = "sample_viewer.uploader_nonce"
_SAMPLE_UPLOADER_KEY_PREFIX = "sample_viewer.uploader"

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
    """Undo or redo the last trim change made on this page."""
    action = read_history_request(_SAMPLE_TRACE_VIEWER_KEY)
    current_trim_state = get_batch_trim_state(st.session_state)
    if action == "undo":
        restored_trim_state = undo_trim_change(st.session_state, current_trim_state)
    elif action == "redo":
        restored_trim_state = redo_trim_change(st.session_state, current_trim_state)
    else:
        return
    if restored_trim_state is not None:
        set_batch_trim_state(st.session_state, restored_trim_state)


def _step_selected_sample(delta: int) -> None:
    """Select the previous (-1) or next (+1) sample."""
    parsed_batch = get_active_parsed_batch(st.session_state)
    if parsed_batch is None or not parsed_batch.parsed_records:
        return
    record_names = list(parsed_batch.parsed_records)
    current_name = get_selected_record_name(st.session_state)
    current_index = (
        record_names.index(current_name) if current_name in record_names else 0
    )
    next_index = min(max(current_index + delta, 0), len(record_names) - 1)
    selectbox_key = st.session_state.get(_SAMPLE_SELECTBOX_KEY_NAME)
    if isinstance(selectbox_key, str):
        st.session_state[selectbox_key] = record_names[next_index]
    set_selected_record_name(st.session_state, record_names[next_index])


def _apply_trace_viewer_navigation() -> None:
    delta = read_navigation_request(_SAMPLE_TRACE_VIEWER_KEY)
    if delta is not None:
        _step_selected_sample(delta)


def _apply_orientation_toggle() -> None:
    parsed_batch = get_active_parsed_batch(st.session_state)
    selected_record_name = get_selected_record_name(st.session_state)
    if parsed_batch is None or selected_record_name is None:
        return

    record = parsed_batch.parsed_records.get(selected_record_name)
    if record is None:
        return
    # A read opened from an alignment may be shown the other way round; the
    # switch then says how to show it from now on.
    keep_arrival_orientation_only(st.session_state)

    next_orientation: SequenceOrientation = (
        "reverse_complement"
        if bool(st.session_state.get(_SAMPLE_ORIENTATION_WIDGET_KEY))
        else "forward"
    )
    if record.orientation == next_orientation:
        return

    update_active_parsed_record(
        st.session_state,
        source_filename=selected_record_name,
        record=replace(record, orientation=next_orientation),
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
        width="stretch",
        icon=":material/discover_tune:",
    ):
        if orientation == "reverse_complement":
            st.caption(
                "Trim inputs are interpreted relative to the displayed reverse-complement view."
            )

        trim_left_col, trim_right_col, trim_min_length_col = st.columns(3)
        with trim_left_col:
            st.number_input(
                "Left trim",
                min_value=0,
                step=1,
                key=_SAMPLE_TRIM_LEFT_KEY,
                on_change=_apply_trim_form,
            )
        with trim_right_col:
            st.number_input(
                "Right trim",
                min_value=0,
                step=1,
                key=_SAMPLE_TRIM_RIGHT_KEY,
                on_change=_apply_trim_form,
            )
        with trim_min_length_col:
            st.number_input(
                "Minimum length",
                min_value=0,
                step=1,
                key=_SAMPLE_TRIM_MIN_LENGTH_KEY,
                on_change=_apply_trim_form,
            )

        quality_trim_enabled = st.checkbox(
            "Enable Mott quality trimming",
            key=_SAMPLE_TRIM_QUALITY_ENABLED_KEY,
            on_change=_apply_trim_form,
        )
        st.number_input(
            "Mott max acceptable error probability",
            min_value=0.0,
            max_value=1.0,
            step=0.0001,
            format="%.4f",
            key=_SAMPLE_TRIM_ERROR_CUTOFF_KEY,
            disabled=not quality_trim_enabled,
            help=(
                "Lower values trim more aggressively. Examples: "
                "Q20 = 0.01, Q30 = 0.001, Q40 = 0.0001."
            ),
            on_change=_apply_trim_form,
        )


def _add_files_from_page(uploaded_files: Sequence[UploadedFileLike]) -> None:
    """Add files picked on this page to the session batch and show the first one."""
    outcome = add_uploaded_files_to_active_batch(st.session_state, uploaded_files)
    queue_upload_notices(st.session_state, outcome)
    if outcome.added_record_names:
        set_selected_record_name(st.session_state, outcome.added_record_names[0])
    # A fresh widget key empties the picker.
    st.session_state[_SAMPLE_UPLOADER_NONCE_KEY] = (
        int(st.session_state.get(_SAMPLE_UPLOADER_NONCE_KEY, 0)) + 1
    )


def _render_empty_state() -> None:
    st.subheader("Sequence Viewer")
    st.markdown(
        "Open ABI traces (.ab1) to check and trim them, or FASTA, GenBank and ApE "
        "files to see their features and annotated sequence. Files opened here "
        "join the session, like those loaded from the sidebar."
    )
    nonce = int(st.session_state.get(_SAMPLE_UPLOADER_NONCE_KEY, 0))
    uploaded_files = st.file_uploader(
        "Choose trace or sequence files",
        type=[*TRACE_FILE_SUFFIXES, *SEQUENCE_FILE_SUFFIXES],
        accept_multiple_files=True,
        key=f"{_SAMPLE_UPLOADER_KEY_PREFIX}.{nonce}",
    )
    if uploaded_files:
        with st.spinner("Reading files..."):
            _add_files_from_page(uploaded_files)
        st.rerun()


def _apply_feature_pick(record_name: str) -> None:
    feature_id = read_feature_request(_SAMPLE_FEATURES_DIALOG_VIEWER_KEY)
    if feature_id is None:
        return
    st.session_state[_SAMPLE_FEATURE_SELECTION_KEY] = request_feature_selection(
        st.session_state.get(_SAMPLE_FEATURE_SELECTION_KEY),
        record_name=record_name,
        feature_id=feature_id,
    )


def _features_dialog_body(record_name: str, payload: dict[str, Any]) -> None:
    selection = st.session_state.get(_SAMPLE_FEATURE_SELECTION_KEY)
    if (
        isinstance(selection, dict)
        and selection.get("record") == record_name
        and selection.get("close")
    ):
        # A feature was picked: close the dialog and show it in the sequence.
        st.session_state[_SAMPLE_FEATURE_SELECTION_KEY] = {**selection, "close": False}
        st.rerun()
    current = feature_selection_for(selection, record_name)
    render_sequence_viewer(
        payload,
        key=_SAMPLE_FEATURES_DIALOG_VIEWER_KEY,
        mode="features",
        selected_id=None if current is None else current["id"],
        on_feature=partial(_apply_feature_pick, record_name),
    )
    st.caption("Click a feature to show it in the sequence.")


@st.dialog("Features", width="large")
def _features_dialog(record_name: str, payload: dict[str, Any]) -> None:
    _features_dialog_body(record_name, payload)


@st.dialog("Map and features", width="large")
def _map_and_features_dialog(record_name: str, payload: dict[str, Any]) -> None:
    _features_dialog_body(record_name, payload)


def _render_sequence_record(record_name: str) -> None:
    """Show a plain sequence: no trace and no trimming."""
    parsed_batch = get_active_parsed_batch(st.session_state)
    assert parsed_batch is not None
    record = parsed_batch.parsed_records[record_name]
    payload = build_sequence_viewer_payload(record, record_name=record_name)

    selection = st.session_state.get(_SAMPLE_FEATURE_SELECTION_KEY)
    if isinstance(selection, dict) and selection.get("close"):
        # Left over from a dialog that closed some other way.
        st.session_state[_SAMPLE_FEATURE_SELECTION_KEY] = {**selection, "close": False}

    orientation_col, tools_col = st.columns([5, 23], vertical_alignment="center")
    with orientation_col:
        st.toggle(
            "Reverse-complement",
            key=_SAMPLE_ORIENTATION_WIDGET_KEY,
            help="Show and export this sequence as its reverse complement.",
            on_change=_apply_orientation_toggle,
        )
    with tools_col, st.container(
        horizontal=True,
        horizontal_alignment="right",
        vertical_alignment="center",
    ):
        render_feature_tools(record_name, record)
        button_label = features_button_label(record)
        if button_label is not None and st.button(
            button_label,
            key="sample_viewer.features_button",
            icon=":material/list:",
        ):
            if features_dialog_title(record) == "Map and features":
                _map_and_features_dialog(record_name, payload)
            else:
                _features_dialog(record_name, payload)

    render_feature_editor(record_name, _SAMPLE_FEATURE_SELECTION_KEY)
    render_sequence_viewer(
        payload,
        key=_SAMPLE_SEQUENCE_VIEWER_KEY,
        select=feature_selection_for(selection, record_name),
        on_edit=partial(
            handle_edit_trigger,
            record_name,
            _SAMPLE_SEQUENCE_VIEWER_KEY,
            _SAMPLE_FEATURE_SELECTION_KEY,
        ),
    )
    if features_changed_here(record_name, record):
        st.caption(
            "Features added or changed here last for this session: download "
            "GenBank to keep them. The Alignments page already uses them."
        )
    else:
        st.caption(
            "Select bases and right-click to add a feature there or delete the "
            "ones under them; right-click a feature to edit it. Sequences are "
            "also listed under existing references on the Alignments page."
        )


parsed_batch = get_active_parsed_batch(st.session_state)
if parsed_batch is None:
    _render_empty_state()
    st.stop()

parsed_records = parsed_batch.parsed_records
parse_errors = parsed_batch.parse_errors


if not parsed_records:
    st.error("No files could be parsed from this batch.")
    st.stop()

viewer_state = sync_viewer_session_state(
    st.session_state,
    batch_signature=parsed_batch.signature,
    parsed_record_names=tuple(parsed_records),
)
trim_state = viewer_state.trim_state
record_names = list(parsed_records.keys())
selected_record_name = viewer_state.selected_record_name or record_names[0]

record_annotations = build_record_annotations(
    parsed_records.keys(),
    trim_state.trim_configs_by_record,
)
prepared_batch = prepare_batch_for_trim_state(parsed_batch, trim_state)
# Flags and kept lengths for every sample, so problem reads show in the list.
qc_by_record = read_qc_by_record(prepared_batch)

sample_labels = {
    filename: (
        format_sequence_label(filename, parsed_records[filename])
        if is_sequence_only(parsed_records[filename])
        else format_sample_label(
            record_annotations.display_labels_by_record[filename],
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
)
st.session_state[_SAMPLE_SELECTBOX_KEY_NAME] = sample_selectbox_key

# Filled once the sample is known: the bar for a read opened from an alignment.
arrival_slot = st.container()

sample_col, previous_col, next_col, position_col = st.columns(
    [30, 1.4, 1.4, 2.4],
    vertical_alignment="bottom",
)
with sample_col:
    selected_record_name = cast(
        str,
        st.selectbox(
            "Sample",
            options=record_names,
            index=record_names.index(selected_record_name),
            format_func=sample_labels.__getitem__,
            key=sample_selectbox_key,
        ),
    )
selected_record_index = record_names.index(selected_record_name)
with previous_col:
    st.button(
        "‹",
        key="sample_viewer.previous_sample",
        help="Previous sample ( [ )",
        on_click=_step_selected_sample,
        args=(-1,),
        disabled=selected_record_index <= 0,
        width="stretch",
    )
with next_col:
    st.button(
        "›",
        key="sample_viewer.next_sample",
        help="Next sample ( ] )",
        on_click=_step_selected_sample,
        args=(1,),
        disabled=selected_record_index >= len(record_names) - 1,
        width="stretch",
    )
with position_col:
    st.caption(f"{selected_record_index + 1} of {len(record_names)}")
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

orientation_is_reverse_complement = record.orientation == "reverse_complement"
should_refresh_orientation_widget = (
    st.session_state.get(_SAMPLE_ORIENTATION_RECORD_NAME_KEY) != selected_record_name
    or st.session_state.get(_SAMPLE_ORIENTATION_WIDGET_KEY)
    != orientation_is_reverse_complement
)
if should_refresh_orientation_widget:
    st.session_state[_SAMPLE_ORIENTATION_WIDGET_KEY] = orientation_is_reverse_complement
    st.session_state[_SAMPLE_ORIENTATION_RECORD_NAME_KEY] = selected_record_name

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
display_bases_removed_left, display_bases_removed_right = orient_left_right_values(
    trim_result.bases_removed_left,
    trim_result.bases_removed_right,
    record.orientation,
)

if is_sequence_only(record):
    _render_sequence_record(selected_record_name)
    st.stop()

orientation_col, classic_col, _spacer_col, trim_col = st.columns(
    [5, 4, 15, 5],
    vertical_alignment="center",
)
with orientation_col:
    st.toggle(
        "Reverse-complement",
        key=_SAMPLE_ORIENTATION_WIDGET_KEY,
        help=(
            "Persist this sample in reverse-complement orientation for "
            "sequence preview, export output, and chromatogram display."
        ),
        on_change=_apply_orientation_toggle,
    )
with classic_col:
    use_classic_chart = st.toggle(
        "Classic chart",
        key=_SAMPLE_CLASSIC_CHART_KEY,
        help="Show the previous Plotly chart instead of the interactive trace viewer.",
    )
with trim_col:
    _render_trim_popover(orientation=record.orientation)

if not use_classic_chart:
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
            can_undo=can_undo(st.session_state, trim_state),
            can_redo=can_redo(st.session_state, trim_state),
            focus=trace_focus,
        )
else:
    # Views and figure depend only on the record, its trim and the theme; cache them
    # so clicks elsewhere on the page do not resample every base of the trace again.
    _raw_view, column_chromatogram_view = build_chromatogram_views(record, trim_result)
    if not column_chromatogram_view.is_renderable:
        st.warning("Selected record does not have enough trace data to render a chart.")
        st.write(
            {
                "render_failure_reason": column_chromatogram_view.render_failure_reason,
            }
        )
    else:
        theme_type = str(getattr(getattr(st.context, "theme", None), "type", "light"))

        def _build_sample_figure() -> go.Figure:
            sample_figure = build_chromatogram_column_figure(
                column_chromatogram_view,
                theme_type=theme_type,
            )
            sample_figure.update_layout(
                height=500,
                margin={"l": 24, "r": 24, "t": 24, "b": 24},
            )
            return sample_figure

        figure = build_cached_figure(
            figure_key=(
                "chromatogram_columns",
                build_chromatogram_cache_key(record, trim_result),
                theme_type,
            ),
            build=_build_sample_figure,
        )
        st.plotly_chart(
            figure,
            width="stretch",
            config={"scrollZoom": False},
        )

    # The interactive viewer shows these in its own status bar and copy buttons.
    metric_col_1, metric_col_2, metric_col_3, metric_col_4 = st.columns(4)
    with metric_col_1:
        st.metric("Original length", trim_result.original_length)
    with metric_col_2:
        st.metric("Trimmed length", trim_result.trimmed_length)
    with metric_col_3:
        st.metric("Bases removed left", display_bases_removed_left)
    with metric_col_4:
        st.metric("Bases removed right", display_bases_removed_right)

    trimmed_fasta = to_fasta(trim_result.record, line_width=None)
    st.code(trimmed_fasta, wrap_lines=True)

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
