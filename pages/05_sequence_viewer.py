"""Sequence Viewer: map, features and text of FASTA, GenBank and ApE files.

The page for sequences that have no trace. It works on its own (no .ab1 needed)
and has its own file picker; files added here join the shared session batch, so
they are also offered as references on the Alignments page.
"""

from __future__ import annotations

from dataclasses import replace
import hashlib
from typing import cast

import streamlit as st

from abi_sauce.models import SequenceOrientation, is_sequence_only
from abi_sauce.parsers.sequence_files import SEQUENCE_FILE_SUFFIXES
from abi_sauce.sequence_viewer import (
    build_sequence_viewer_payload,
    format_sequence_label,
)
from abi_sauce.sequence_viewer_component import render_sequence_viewer
from abi_sauce.upload_notices import queue_upload_notices
from abi_sauce.upload_state import (
    add_uploaded_files_to_active_batch,
    get_active_parsed_batch,
    update_active_parsed_record,
)

_SELECTED_SEQUENCE_KEY = "sequence_viewer.selected_record_name"
_SELECTBOX_KEY_PREFIX = "sequence_viewer.selected_record_widget"
_ORIENTATION_WIDGET_KEY = "sequence_viewer.orientation_is_reverse_complement"
_UPLOADER_NONCE_KEY = "sequence_viewer.uploader_nonce"
_UPLOADER_KEY_PREFIX = "sequence_viewer.uploader"
_VIEWER_KEY = "sequence_viewer.viewer"
_FILE_KINDS = "FASTA, GenBank or ApE"

# Like the Sample Viewer, this page wants the full window width, so the workspace
# sidebar starts collapsed; the arrow at the top left opens it.
st.set_page_config(
    page_title="Sequence Viewer",
    layout="wide",
    initial_sidebar_state="collapsed",
)


def _sequence_record_names() -> list[str]:
    parsed_batch = get_active_parsed_batch(st.session_state)
    if parsed_batch is None:
        return []
    return [
        record_name
        for record_name, record in parsed_batch.parsed_records.items()
        if is_sequence_only(record)
    ]


def _render_file_picker(*, label: str) -> None:
    """Add the chosen sequence files to the session as soon as they are picked."""
    nonce = int(st.session_state.get(_UPLOADER_NONCE_KEY, 0))
    uploaded_files = st.file_uploader(
        label,
        type=list(SEQUENCE_FILE_SUFFIXES),
        accept_multiple_files=True,
        key=f"{_UPLOADER_KEY_PREFIX}.{nonce}",
    )
    if not uploaded_files:
        return

    with st.spinner("Reading sequence files..."):
        outcome = add_uploaded_files_to_active_batch(st.session_state, uploaded_files)
    queue_upload_notices(st.session_state, outcome)

    # Show what was just added (or, for a file that was already loaded, that one).
    sequence_names = _sequence_record_names()
    picked_filenames = [uploaded_file.name for uploaded_file in uploaded_files]
    newest = next(
        (
            record_name
            for record_name in sequence_names
            if any(
                record_name == filename or record_name.startswith(f"{filename} › ")
                for filename in picked_filenames
            )
        ),
        None,
    )
    if newest is not None:
        st.session_state[_SELECTED_SEQUENCE_KEY] = newest
    # A fresh widget key empties the picker for the next file.
    st.session_state[_UPLOADER_NONCE_KEY] = nonce + 1
    st.rerun()


def _render_unreadable_files() -> None:
    parsed_batch = get_active_parsed_batch(st.session_state)
    if parsed_batch is None:
        return
    unreadable = {
        filename: message
        for filename, message in parsed_batch.parse_errors.items()
        if filename.rsplit(".", 1)[-1].lower() in SEQUENCE_FILE_SUFFIXES
    }
    if not unreadable:
        return
    count = len(unreadable)
    with st.expander(
        f"{count} sequence file{'s' if count != 1 else ''} could not be read",
        icon=":material/warning:",
    ):
        for filename, message in unreadable.items():
            st.error(message if filename in message else f"{filename}: {message}")


def _step_selected_sequence(delta: int) -> None:
    sequence_names = _sequence_record_names()
    current = st.session_state.get(_SELECTED_SEQUENCE_KEY)
    if current not in sequence_names:
        return
    next_index = min(
        max(sequence_names.index(current) + delta, 0),
        len(sequence_names) - 1,
    )
    st.session_state[_SELECTED_SEQUENCE_KEY] = sequence_names[next_index]


def _apply_sequence_choice(widget_key: str) -> None:
    st.session_state[_SELECTED_SEQUENCE_KEY] = st.session_state.get(widget_key)


def _apply_orientation_toggle() -> None:
    parsed_batch = get_active_parsed_batch(st.session_state)
    selected_name = st.session_state.get(_SELECTED_SEQUENCE_KEY)
    if parsed_batch is None or not isinstance(selected_name, str):
        return
    record = parsed_batch.parsed_records.get(selected_name)
    if record is None:
        return

    next_orientation: SequenceOrientation = (
        "reverse_complement"
        if bool(st.session_state.get(_ORIENTATION_WIDGET_KEY))
        else "forward"
    )
    if record.orientation != next_orientation:
        update_active_parsed_record(
            st.session_state,
            source_filename=selected_name,
            record=replace(record, orientation=next_orientation),
        )


sequence_names = _sequence_record_names()

if not sequence_names:
    st.subheader("Sequence Viewer")
    st.markdown(
        f"Open a {_FILE_KINDS} file to see its map, feature table and annotated "
        "sequence. No trace is needed, and a file opened here is also offered as "
        "a reference on the Alignments page."
    )
    _render_file_picker(label=f"Choose {_FILE_KINDS} files")
    _render_unreadable_files()
    st.stop()

parsed_batch = get_active_parsed_batch(st.session_state)
assert parsed_batch is not None  # sequence_names is non-empty
parsed_records = parsed_batch.parsed_records

selected_name = st.session_state.get(_SELECTED_SEQUENCE_KEY)
if selected_name not in sequence_names:
    selected_name = sequence_names[0]

sequence_labels = {
    record_name: format_sequence_label(record_name, parsed_records[record_name])
    for record_name in sequence_names
}
# The widget key follows the labels so that a re-uploaded file with the same
# name shows its new label (Streamlit otherwise keeps the old text).
selectbox_key = (
    f"{_SELECTBOX_KEY_PREFIX}."
    + hashlib.blake2b(
        "\n".join(sequence_labels.values()).encode("utf-8"),
        digest_size=6,
    ).hexdigest()
)
# The stored selection is the source of truth: ‹ ›, new uploads and the list
# itself (through its callback) all write there, and the widget follows it.
st.session_state[selectbox_key] = selected_name

sequence_col, previous_col, next_col, position_col = st.columns(
    [30, 1.4, 1.4, 2.4],
    vertical_alignment="bottom",
)
with sequence_col:
    selected_name = cast(
        str,
        st.selectbox(
            "Sequence",
            options=sequence_names,
            format_func=sequence_labels.__getitem__,
            key=selectbox_key,
            on_change=_apply_sequence_choice,
            args=(selectbox_key,),
        ),
    )
st.session_state[_SELECTED_SEQUENCE_KEY] = selected_name
selected_index = sequence_names.index(selected_name)
with previous_col:
    st.button(
        "‹",
        key="sequence_viewer.previous_sequence",
        help="Previous sequence",
        on_click=_step_selected_sequence,
        args=(-1,),
        disabled=selected_index <= 0,
        width="stretch",
    )
with next_col:
    st.button(
        "›",
        key="sequence_viewer.next_sequence",
        help="Next sequence",
        on_click=_step_selected_sequence,
        args=(1,),
        disabled=selected_index >= len(sequence_names) - 1,
        width="stretch",
    )
with position_col:
    st.caption(f"{selected_index + 1} of {len(sequence_names)}")

record = parsed_records[selected_name]
st.session_state[_ORIENTATION_WIDGET_KEY] = record.orientation == "reverse_complement"

orientation_col, _spacer_col, add_col = st.columns(
    [5, 19, 5],
    vertical_alignment="center",
)
with orientation_col:
    st.toggle(
        "Reverse-complement",
        key=_ORIENTATION_WIDGET_KEY,
        help="Show and export this sequence as its reverse complement.",
        on_change=_apply_orientation_toggle,
    )
with add_col:
    with st.popover(
        "Add sequences",
        key="sequence_viewer.add_sequences",
        width="stretch",
        icon=":material/add:",
    ):
        _render_file_picker(label=f"Add {_FILE_KINDS} files")

render_sequence_viewer(
    build_sequence_viewer_payload(record, record_name=selected_name),
    key=_VIEWER_KEY,
)
st.caption(
    "Loaded sequences are also listed under existing references on the Alignments page."
)
_render_unreadable_files()
