"""Editing a plain sequence's bases in the Sequence Viewer.

The bases are locked until Edit bases, which asks first whether to edit a copy
or the sequence itself. Then the viewer draws each edit as it is typed and
sends it here; the record is changed and drawn again from what it became.

The viewer numbers its edits and sends every one not yet answered, so that one
lost on the way (a rerun cut short by the next key) comes again. An edit
already made is skipped.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import replace
from typing import Any, Final
from uuid import uuid4

import streamlit as st

from abi_sauce.alignment_state import read_alignment_session_state
from abi_sauce.base_editing import (
    BASES,
    MAX_EDITABLE_BASES,
    BaseEdit,
    BaseEditError,
    EditRun,
    describe_run,
    edit_bases,
    extend_run,
    variation_for,
)
from abi_sauce.export import genbank_file_name, to_genbank
from abi_sauce.feature_editing import (
    insert_feature,
    record_base_change,
    record_feature_change,
    sequence_digest,
)
from abi_sauce.feature_editor import handle_edit_trigger
from abi_sauce.file_drop import DroppedFile
from abi_sauce.models import SequenceRecord
from abi_sauce.reference_library_state import forget_reference
from abi_sauce.sequence_viewer import request_feature_selection
from abi_sauce.sequence_viewer_component import (
    read_base_edits_request,
    read_edit_request,
)
from abi_sauce.upload_state import (
    add_uploaded_files_to_active_batch,
    get_active_parsed_batch,
    update_active_parsed_record,
)
from abi_sauce.viewer_state import set_selected_record_name

# The record whose bases are unlocked now, and those that no longer ask.
_EDITING_KEY: Final[str] = "sample_viewer.bases.editing"
_ALLOWED_KEY: Final[str] = "sample_viewer.bases.allowed"
# The record the page should ask about.
_ASK_KEY: Final[str] = "sample_viewer.bases.ask"
# By record: the last edit made of the viewer that sent it, and the run of
# edits the status line describes.
_ACKS_KEY: Final[str] = "sample_viewer.bases.acks"
_RUNS_KEY: Final[str] = "sample_viewer.bases.runs"
_MAX_EFFECTS: Final[int] = 3


def _record(record_name: str) -> SequenceRecord | None:
    batch = get_active_parsed_batch(st.session_state)
    return None if batch is None else batch.parsed_records.get(record_name)


def _by_record(key: str) -> dict[str, Any]:
    value = st.session_state.get(key)
    return dict(value) if isinstance(value, Mapping) else {}


def _remember(key: str, record_name: str, value: Any) -> None:
    st.session_state[key] = {**_by_record(key), record_name: value}


def is_editing(record_name: str) -> bool:
    """Whether this record's bases are unlocked."""
    return bool(st.session_state.get(_EDITING_KEY) == record_name)


def _start_editing(record_name: str) -> None:
    st.session_state[_ALLOWED_KEY] = frozenset(
        {*st.session_state.get(_ALLOWED_KEY, ()), record_name}
    )
    st.session_state[_EDITING_KEY] = record_name


# ---- requests from the viewer ------------------------------------------------------


def handle_sequence_trigger(
    record_name: str, viewer_key: str, selection_key: str
) -> None:
    """Callback for the viewer's Edit bases, Done and Mark, and for its feature
    requests."""
    request = read_edit_request(viewer_key)
    action = None if request is None else request["action"]
    if action == "unlock":
        if record_name in st.session_state.get(_ALLOWED_KEY, ()):
            _start_editing(record_name)
        else:
            st.session_state[_ASK_KEY] = record_name
    elif action == "lock":
        st.session_state.pop(_EDITING_KEY, None)
    elif action == "mark":
        _mark_last_run(record_name, selection_key)
    else:
        handle_edit_trigger(record_name, viewer_key, selection_key)


def handle_base_edits(record_name: str, viewer_key: str) -> None:
    """Callback for edits typed in the viewer: make those not made yet."""
    request = read_base_edits_request(viewer_key)
    if (
        request is None
        or request["record"] != record_name
        or not is_editing(record_name)
    ):
        return
    ack = _by_record(_ACKS_KEY).get(record_name)
    done = ack["seq"] if ack is not None and ack["client"] == request["client"] else 0
    for item in request["edits"]:
        if item["seq"] <= done:
            continue
        done = item["seq"]
        _make_edit(
            record_name,
            BaseEdit(item["start"], item["end"], item["text"]),
            length=item["length"],
            group=f"{request['client']}.{item['group']}",
        )
    _remember(_ACKS_KEY, record_name, {"client": request["client"], "seq": done})


def _make_edit(record_name: str, edit: BaseEdit, *, length: int, group: str) -> None:
    before = _record(record_name)
    # Typed on other bases than these (the file was loaded again, say): the
    # viewer shows the record as it is.
    if before is None or len(before.sequence) != length:
        return
    if length - (edit.end - edit.start) + len(edit.text) > MAX_EDITABLE_BASES:
        return
    try:
        edited = edit_bases(before, edit)
    except BaseEditError:
        return
    run = _by_record(_RUNS_KEY).get(record_name)
    if run is not None and run[1] != sequence_digest(before):
        run = None  # undone, or changed some other way since
    extended = extend_run(
        None if run is None else run[0],
        group=group,
        record=before,
        edit=edit,
        places=edited.places,
    )
    joins = run is not None and extended.before is run[0].before
    step = run[2] if run is not None and joins else uuid4().hex
    record_base_change(
        st.session_state,
        record_name=record_name,
        label=extended.label,
        before=before,
        after=edited.record,
        # Each run is one step to undo, also when a group holds several.
        group=step,
    )
    update_active_parsed_record(
        st.session_state, source_filename=record_name, record=edited.record
    )
    # New alignment offers the sequence as it is now, not as it was as well.
    forget_reference(
        st.session_state,
        name=before.name,
        reference_text=f">{before.name}\n{before.sequence}",
    )
    _remember(_RUNS_KEY, record_name, (extended, sequence_digest(edited.record), step))


def _current_run(record_name: str, record: SequenceRecord) -> EditRun | None:
    """The last run of edits, while the bases are still as it left them."""
    run = _by_record(_RUNS_KEY).get(record_name)
    if run is None or run[1] != sequence_digest(record):
        return None
    return run[0] if isinstance(run[0], EditRun) else None


def _mark_last_run(record_name: str, selection_key: str) -> None:
    record = _record(record_name)
    run = None if record is None else _current_run(record_name, record)
    if record is None or run is None or run.scattered:
        return
    feature = variation_for(run, record)
    features, index = insert_feature(record.features, feature)
    record_feature_change(
        st.session_state,
        record_name=record_name,
        label=f"Marked {feature.name}",
        before=record,
    )
    update_active_parsed_record(
        st.session_state,
        source_filename=record_name,
        record=replace(record, features=features),
    )
    _remember(_RUNS_KEY, record_name, None)  # marked once is enough
    st.session_state[selection_key] = request_feature_selection(
        st.session_state.get(selection_key), record_name=record_name, feature_id=index
    )


# ---- for the viewer -------------------------------------------------------------


def base_editing_for_viewer(record_name: str, record: SequenceRecord) -> dict[str, Any]:
    """What the viewer needs to offer and draw base editing."""
    if not is_editing(record_name):
        # Another record is shown: the one that was unlocked is locked again.
        st.session_state.pop(_EDITING_KEY, None)
    locked_because = None
    if len(record.sequence) > MAX_EDITABLE_BASES:
        locked_because = (
            f"Bases can be edited in sequences up to {MAX_EDITABLE_BASES:,} bp"
        )
    elif not set(record.sequence) <= BASES:
        locked_because = "This sequence has letters that aren't DNA bases"
    run = _current_run(record_name, record)
    note = None
    if run is not None and is_editing(record_name):
        effects = describe_run(run, record)
        shown = [effect.text for effect in effects[:_MAX_EFFECTS]]
        if len(effects) > _MAX_EFFECTS:
            shown.append(f"{len(effects) - _MAX_EFFECTS} more features changed")
        note = {
            "label": run.label,
            "marks": not run.scattered,
            "effects": shown,
            "warning": any(effect.warning for effect in effects),
        }
    return {
        "editing": is_editing(record_name) and locked_because is None,
        "locked_because": locked_because,
        "limit": MAX_EDITABLE_BASES,
        "ack": _by_record(_ACKS_KEY).get(record_name),
        "note": note,
    }


# ---- asking first ------------------------------------------------------------------


def render_base_editor(record_name: str) -> None:
    """Ask what to edit, if Edit bases was just pressed."""
    if st.session_state.pop(_ASK_KEY, None) == record_name:
        _ask_dialog(record_name)


def _alignments_with(record: SequenceRecord) -> int:
    text = f">{record.name}\n{record.sequence}"
    return sum(
        definition.reference_text == text
        for definition in read_alignment_session_state(
            st.session_state
        ).alignments_by_id.values()
    )


@st.dialog("Edit the bases?")
def _ask_dialog(record_name: str) -> None:
    record = _record(record_name)
    if record is None:
        return
    st.markdown(
        "Once unlocked, what you type goes straight into the sequence. Its "
        "features move with the bases, and Undo takes changes back."
    )
    lines = ["Your file isn't touched. Download GenBank to keep the changes."]
    count = _alignments_with(record)
    if count:
        lines.append(
            f"{count} alignment{'' if count == 1 else 's'} made with this sequence "
            f"keep{'s' if count == 1 else ''} the bases as they are now."
        )
    st.caption(" ".join(lines))
    copy_col, this_col, cancel_col = st.columns(3)
    if copy_col.button(
        "Edit a copy", type="primary", width="stretch", key="edit_bases_copy"
    ):
        _edit_a_copy(record_name)
        st.rerun()
    if this_col.button("Edit this one", width="stretch", key="edit_bases_this"):
        _start_editing(record_name)
        st.rerun()
    if cancel_col.button("Cancel", width="stretch", key="edit_bases_cancel"):
        st.rerun()


def _edit_a_copy(record_name: str) -> None:
    """Add "name (edited)" to the session, show it and unlock it."""
    batch = get_active_parsed_batch(st.session_state)
    record = _record(record_name)
    if batch is None or record is None:
        return
    stem = genbank_file_name(record_name).removesuffix(".gb")
    taken_files = {upload.filename for upload in batch.uploads}
    taken_names = {item.name for item in batch.parsed_records.values()}
    number = 1
    while True:
        suffix = "edited" if number == 1 else f"edited {number}"
        filename = f"{stem} ({suffix}).gb"
        name = f"{record.name}_{suffix.replace(' ', '_')}"
        if filename not in taken_files and name not in taken_names:
            break
        number += 1
    copy = replace(record, name=name, orientation="forward")
    add_uploaded_files_to_active_batch(
        st.session_state, [DroppedFile(filename, to_genbank(copy).encode())]
    )
    parsed = _record(filename)
    if parsed is None:
        return
    # As it was, rather than as the file format has it.
    update_active_parsed_record(
        st.session_state,
        source_filename=filename,
        record=replace(
            parsed,
            name=name,
            features=record.features,
            genbank=record.genbank,
            topology=record.topology,
            orientation=record.orientation,
        ),
    )
    set_selected_record_name(st.session_state, filename)
    _start_editing(filename)


__all__ = [
    "base_editing_for_viewer",
    "handle_base_edits",
    "handle_sequence_trigger",
    "is_editing",
    "render_base_editor",
]
