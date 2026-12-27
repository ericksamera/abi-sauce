"""The Sequence Viewer's feature editor, for plain sequence records.

Add feature (from the selected bases, an ORF, or a typed location), Edit,
Delete, Undo and Redo, Find ORFs, and Download GenBank. Changes replace the record
in the active parsed batch, so the Alignments page sees them too; they last
for the session, and the GenBank download keeps them.

Positions in the editor are those shown: on the reverse complement when the
record is shown that way.
"""

from __future__ import annotations

from dataclasses import replace
from functools import partial
from typing import Any, Final

import streamlit as st

from abi_sauce.export import genbank_file_name, to_genbank
from abi_sauce.feature_editing import (
    DIRECTED_TYPES,
    DIRECTION_LABELS,
    DIRECTIONS,
    FEATURE_TYPES,
    ORF_STARTS,
    TRANSLATION_TABLES,
    Direction,
    LocationError,
    check_coding_sequence,
    default_direction,
    edited_feature,
    feature_type_label,
    find_orfs,
    format_location,
    has_feature_changes,
    insert_feature,
    last_feature_change,
    last_undone_feature_change,
    matching_feature,
    orf_feature,
    parse_location,
    pop_feature_change,
    pop_undone_feature_change,
    record_feature_change,
    record_translation_table,
    remove_feature,
    replace_feature,
    shown_geometry,
    stored_dna,
    stored_geometry,
    translation_table_label,
)
from abi_sauce.models import SequenceFeature, SequenceRecord
from abi_sauce.sequence_viewer import (
    feature_colour,
    request_feature_selection,
    type_colour,
)
from abi_sauce.sequence_viewer_component import read_edit_request
from abi_sauce.upload_state import get_active_parsed_batch, update_active_parsed_record

_REQUEST_KEY: Final[str] = "sample_viewer.feature_editor.request"
_NONCE_KEY: Final[str] = "sample_viewer.feature_editor.nonce"
_NOTICE_KEY: Final[str] = "sample_viewer.feature_editor.notice"
_WIDGET_PREFIX: Final[str] = "sample_viewer.feature_editor"
_ORF_ROWS: Final[int] = 20
_LISTED_MATCHES: Final[int] = 8
_ARROWS: Final[dict[str, str]] = {"forward": "→", "reverse": "←", "none": "—"}
_ORF_STARTS_KEY: Final[str] = "sample_viewer.orfs.starts"
_ORF_STARTS_LAST_KEY: Final[str] = "sample_viewer.orfs.starts_last"


# ---- requests --------------------------------------------------------------------


def open_feature_editor(record_name: str, **request: Any) -> None:
    """Ask the page to open Add feature or Edit feature on its next run.

    ``request`` holds ``mode`` ("add" or "edit") and, for "edit", ``index``;
    an add may preset ``location``, ``kind``, ``direction``, ``name`` and
    ``table``.
    """
    nonce = int(st.session_state.get(_NONCE_KEY, 0)) + 1
    st.session_state[_NONCE_KEY] = nonce
    st.session_state[_REQUEST_KEY] = {**request, "record": record_name, "nonce": nonce}


def take_feature_editor_request(record_name: str) -> dict[str, Any] | None:
    """The pending editor request for this record, removed so it opens once."""
    request = st.session_state.get(_REQUEST_KEY)
    if request is None:
        return None
    del st.session_state[_REQUEST_KEY]
    if not isinstance(request, dict) or request.get("record") != record_name:
        return None
    return request


def handle_edit_trigger(record_name: str, viewer_key: str, selection_key: str) -> None:
    """Callback for the viewer's Add feature, Edit and Delete."""
    request = read_edit_request(viewer_key)
    if request is None:
        return
    if request["action"] == "add" and "matches" in request:
        open_feature_editor(
            record_name,
            mode="add",
            matches=[
                {"location": format_location(((start, end),)), "direction": direction}
                for start, end, direction in request["matches"]
            ],
        )
    elif request["action"] == "add":
        # A search match brings the strand it was found on.
        preset = {"direction": request["direction"]} if "direction" in request else {}
        open_feature_editor(
            record_name,
            mode="add",
            location=format_location(((request["start"], request["end"]),)),
            **preset,
        )
    elif request["action"] == "edit":
        open_feature_editor(record_name, mode="edit", index=request["id"])
    else:
        delete_features(record_name, request["ids"])


# ---- changes -----------------------------------------------------------------------


def _current_record(record_name: str) -> SequenceRecord | None:
    parsed_batch = get_active_parsed_batch(st.session_state)
    if parsed_batch is None:
        return None
    return parsed_batch.parsed_records.get(record_name)


def _save_features(
    record_name: str,
    record: SequenceRecord,
    features: tuple[SequenceFeature, ...],
    *,
    label: str,
) -> None:
    record_feature_change(
        st.session_state, record_name=record_name, label=label, before=record
    )
    update_active_parsed_record(
        st.session_state,
        source_filename=record_name,
        record=replace(record, features=features),
    )
    st.session_state[_NOTICE_KEY] = f"{label}."


def _select(selection_key: str, record_name: str, index: int) -> None:
    st.session_state[selection_key] = request_feature_selection(
        st.session_state.get(selection_key),
        record_name=record_name,
        feature_id=index,
    )


def delete_feature(record_name: str, index: int) -> None:
    """Remove one feature; Undo puts it back."""
    delete_features(record_name, [index])


def delete_features(record_name: str, indexes: list[int]) -> None:
    """Remove features (those still there) as one change; Undo puts them back."""
    record = _current_record(record_name)
    if record is None:
        return
    present = sorted(
        {index for index in indexes if 0 <= index < len(record.features)},
        reverse=True,
    )
    if not present:
        return
    features = record.features
    for index in present:
        features = remove_feature(features, index)
    label = (
        f"Deleted {record.features[present[0]].name}"
        if len(present) == 1
        else f"Deleted {len(present)} features"
    )
    _save_features(record_name, record, features, label=label)


def undo_feature_change(record_name: str) -> None:
    """Take back the last feature change on this record."""
    _step_feature_history(record_name, redo=False)


def redo_feature_change(record_name: str) -> None:
    """Make the last undone feature change on this record again."""
    _step_feature_history(record_name, redo=True)


def _step_feature_history(record_name: str, *, redo: bool) -> None:
    record = _current_record(record_name)
    if record is None:
        return
    step = pop_undone_feature_change if redo else pop_feature_change
    change = step(st.session_state, record, record_name)
    if change is None:
        return
    update_active_parsed_record(
        st.session_state,
        source_filename=record_name,
        record=replace(record, features=change.features),
    )
    st.session_state[_NOTICE_KEY] = (
        f"{'Redone' if redo else 'Undone'}: "
        f"{change.label[0].lower()}{change.label[1:]}."
    )


# ---- toolbar ------------------------------------------------------------------------

UNDO_BUTTON_KEY: Final[str] = "sample_viewer.feature_undo_button"
REDO_BUTTON_KEY: Final[str] = "sample_viewer.feature_redo_button"
ADD_BUTTON_KEY: Final[str] = "sample_viewer.add_feature_button"
ORFS_BUTTON_KEY: Final[str] = "sample_viewer.find_orfs_button"
GENBANK_BUTTON_KEY: Final[str] = "sample_viewer.genbank_download"


def feature_tools_for_viewer(
    record_name: str, record: SequenceRecord
) -> dict[str, str | None]:
    """The keys of the buttons from ``render_feature_tools``, and the undo and
    redo labels, for the viewer's toolbar and keys (which click those buttons)."""
    change = last_feature_change(st.session_state, record, record_name)
    undone = last_undone_feature_change(st.session_state, record, record_name)
    return {
        "add": ADD_BUTTON_KEY,
        "orfs": ORFS_BUTTON_KEY,
        "genbank": GENBANK_BUTTON_KEY,
        "undo": UNDO_BUTTON_KEY if change is not None else None,
        "undo_label": f"Undo: {change.label}" if change is not None else None,
        "redo": REDO_BUTTON_KEY if undone is not None else None,
        "redo_label": f"Redo: {undone.label}" if undone is not None else None,
    }


def render_feature_tools(record_name: str, record: SequenceRecord) -> None:
    """Undo, Redo, Add feature, Find ORFs and Download GenBank, in a row.

    Call inside a horizontal container: the page adds its Features button
    after these.
    """
    change = last_feature_change(st.session_state, record, record_name)
    if change is not None:
        st.button(
            "Undo",
            key=UNDO_BUTTON_KEY,
            icon=":material/undo:",
            help=f"Undo: {change.label}",
            on_click=undo_feature_change,
            args=(record_name,),
        )
    undone = last_undone_feature_change(st.session_state, record, record_name)
    if undone is not None:
        st.button(
            "Redo",
            key=REDO_BUTTON_KEY,
            icon=":material/redo:",
            help=f"Redo: {undone.label}",
            on_click=redo_feature_change,
            args=(record_name,),
        )
    st.button(
        "Add feature",
        key=ADD_BUTTON_KEY,
        icon=":material/add:",
        help=(
            "Select bases in the sequence and use Add feature there to fill in "
            "the location, or type it in."
        ),
        on_click=partial(open_feature_editor, record_name, mode="add"),
    )
    if st.button(
        "Find ORFs",
        key=ORFS_BUTTON_KEY,
        icon=":material/search:",
    ):
        _orfs_dialog(record_name)
    st.download_button(
        "GenBank",
        # Built on click, from the record as shown on this run: the callable
        # runs outside the session, so it cannot look the record up itself.
        data=partial(to_genbank, record),
        file_name=genbank_file_name(record_name),
        mime="text/plain",
        key=GENBANK_BUTTON_KEY,
        icon=":material/download:",
        help=(
            "Download this sequence and its features as GenBank, for ApE, "
            "SnapGene or Benchling. Features added here are only kept this way."
        ),
        on_click="ignore",
    )


def render_feature_editor(record_name: str, selection_key: str) -> None:
    """Open the editor if asked, and show what the last change did."""
    notice = st.session_state.get(_NOTICE_KEY)
    if notice:
        del st.session_state[_NOTICE_KEY]
        st.toast(str(notice), icon=":material/check:")
    request = take_feature_editor_request(record_name)
    if request is None:
        return
    if request.get("mode") == "edit":
        _edit_feature_dialog(record_name, request, selection_key)
    elif request.get("matches"):
        _add_at_matches_dialog(record_name, request, selection_key)
    else:
        _add_feature_dialog(record_name, request, selection_key)


def features_changed_here(record_name: str, record: SequenceRecord) -> bool:
    """Whether this record's features were changed in this session."""
    return has_feature_changes(st.session_state, record, record_name)


# ---- the editor dialog --------------------------------------------------------------


@st.dialog("Add feature")
def _add_feature_dialog(
    record_name: str, request: dict[str, Any], selection_key: str
) -> None:
    _feature_editor_body(record_name, request, selection_key)


@st.dialog("Add a feature at each match")
def _add_at_matches_dialog(
    record_name: str, request: dict[str, Any], selection_key: str
) -> None:
    _feature_editor_body(record_name, request, selection_key)


@st.dialog("Edit feature")
def _edit_feature_dialog(
    record_name: str, request: dict[str, Any], selection_key: str
) -> None:
    _feature_editor_body(record_name, request, selection_key)


def _follow_type(
    keys: dict[str, str], *, follow_direction: bool, follow_colour: bool
) -> None:
    """A new type brings its own direction and colour, unless either was picked."""
    kind = st.session_state.get(keys["kind"])
    if not isinstance(kind, str):
        return
    if follow_direction and not st.session_state.get(keys["direction_picked"]):
        st.session_state[keys["direction"]] = default_direction(kind)
        st.session_state[keys["direction_last"]] = default_direction(kind)
    if follow_colour and not st.session_state.get(keys["colour_picked"]):
        st.session_state[keys["colour"]] = type_colour(kind)


def _mark(key: str) -> None:
    st.session_state[key] = True


def _keep_one(key: str, last_key: str, picked_key: str | None = None) -> None:
    """Keep a choice in a segmented control: clicking the chosen one again
    would clear it, so put it back. (``required=True`` does this only from
    Streamlit 1.56.)"""
    value = st.session_state.get(key)
    if value is None:
        st.session_state[key] = st.session_state.get(last_key)
        return
    st.session_state[last_key] = value
    if picked_key is not None:
        st.session_state[picked_key] = True


def _requested_matches(
    request: dict[str, Any], *, length: int, reverse: bool
) -> list[tuple[int, tuple[tuple[int, int], ...]]] | None:
    """Stored strand and parts for each search match in an add request, or None."""
    requested = request.get("matches")
    if not requested:
        return None
    matches = []
    for match in requested:
        shown_parts = parse_location(match["location"], length=length, circular=False)
        matches.append(
            stored_geometry(
                shown_parts, match["direction"], length=length, reverse=reverse
            )
        )
    return matches


def _feature_editor_body(
    record_name: str, request: dict[str, Any], selection_key: str
) -> None:
    record = _current_record(record_name)
    if record is None:
        st.warning("This sequence is no longer loaded.")
        return
    length = len(record.sequence)
    reverse = record.orientation == "reverse_complement"
    circular = record.topology == "circular"
    index = request.get("index")
    original = (
        record.features[index]
        if request.get("mode") == "edit"
        and isinstance(index, int)
        and 0 <= index < len(record.features)
        else None
    )
    if request.get("mode") == "edit" and original is None:
        st.warning("That feature is no longer there.")
        return

    nonce = request["nonce"]
    keys = {
        name: f"{_WIDGET_PREFIX}.{nonce}.{name}"
        for name in (
            "name",
            "kind",
            "direction",
            "direction_last",
            "direction_picked",
            "location",
            "colour",
            "colour_picked",
            "note",
            "table",
            "codon_start",
        )
    }

    if original is not None:
        start_direction, shown_parts = shown_geometry(
            original, length=length, reverse=reverse
        )
        start_kind = original.kind
        start_location = format_location(shown_parts)
        start_name = original.name
        start_note = original.note or ""
        start_table = original.translation_table
        start_codon_start = original.codon_start
        start_colour = feature_colour(original)
    else:
        start_kind = str(request.get("kind") or "misc_feature")
        start_direction = request.get("direction") or default_direction(start_kind)
        start_location = str(request.get("location") or "")
        start_name = str(request.get("name") or "")
        start_note = ""
        start_table = int(request.get("table") or record_translation_table(record))
        start_codon_start = 1
        start_colour = type_colour(start_kind)
    # The editor's widgets start from these; afterwards they keep what is typed.
    defaults: dict[str, Any] = {
        "kind": start_kind,
        "direction": start_direction,
        "location": start_location,
        "colour": start_colour,
        "table": start_table,
        "codon_start": start_codon_start,
    }
    for name, value in defaults.items():
        st.session_state.setdefault(keys[name], value)
    st.session_state.setdefault(keys["direction_last"], start_direction)
    # A direction that came with the request (a search match's strand, an
    # ORF's) stays when the type changes.
    st.session_state.setdefault(
        keys["direction_picked"], original is None and "direction" in request
    )
    matches = _requested_matches(request, length=length, reverse=reverse)

    name_col, colour_col = st.columns([5, 1], vertical_alignment="bottom")
    with name_col:
        name = st.text_input(
            "Name",
            value=start_name,
            key=keys["name"],
            placeholder="For example lacZ, lacZ-F or a site's name",
        )
    with colour_col:
        colour = st.color_picker(
            "Colour",
            key=keys["colour"],
            on_change=_mark,
            args=(keys["colour_picked"],),
        )

    kinds = list(FEATURE_TYPES)
    for existing in (start_kind, *(feature.kind for feature in record.features)):
        if existing not in kinds:
            kinds.append(existing)
    kind = st.selectbox(
        "Type",
        options=kinds,
        key=keys["kind"],
        format_func=feature_type_label,
        accept_new_options=True,
        on_change=_follow_type,
        args=(keys,),
        kwargs={
            # When adding, the direction follows the type until one is picked;
            # an existing feature keeps its own. A colour of its own stays.
            "follow_direction": original is None,
            "follow_colour": original is None or original.colour is None,
        },
        help="Any GenBank feature key can be typed in.",
    )
    kind = str(kind or "misc_feature").strip() or "misc_feature"

    errors: list[str] = []
    strand = 1
    parts: tuple[tuple[int, int], ...] = ()
    if matches is not None:
        # One feature per search match, each on the strand it was found on.
        shown = [
            f"{match['location']} {_ARROWS[match['direction']]}"
            for match in request["matches"][:_LISTED_MATCHES]
        ]
        more = len(matches) - len(shown)
        st.markdown(f"**{len(matches):,} matches**, each on the strand it was found on")
        st.caption(", ".join(shown) + (f" and {more:,} more" if more else ""))
        undirected = sum(1 for match_strand, _ in matches if match_strand == 0)
        if kind in DIRECTED_TYPES and undirected:
            errors.append(
                f"A {kind} reads one way, but {undirected:,} of these matches read "
                "the same on both strands."
            )
    else:
        direction: Direction | None = st.segmented_control(
            "Direction",
            options=DIRECTIONS,
            key=keys["direction"],
            format_func=DIRECTION_LABELS.__getitem__,
            on_change=_keep_one,
            args=(keys["direction"], keys["direction_last"], keys["direction_picked"]),
            help=(
                "On the strand shown. Primers, genes and promoters read one way; a "
                "region, an allele site or a note has no direction."
            ),
        )

        location_text = st.text_input(
            "Location",
            key=keys["location"],
            placeholder="215..1519",
            help=(
                "Positions on the strand shown, start..end. A feature in pieces lists "
                "its parts: 215..600, 701..1519."
                + (
                    " On this circular sequence a part may run on past the end: "
                    "1400..100."
                    if circular
                    else ""
                )
            ),
        )

        try:
            shown_parts = parse_location(
                location_text, length=length, circular=circular
            )
        except LocationError as error:
            # Nothing typed yet is not an error to show, but there is nothing to add.
            if location_text.strip():
                errors.append(str(error))
        else:
            if direction is not None:
                strand, parts = stored_geometry(
                    shown_parts, direction, length=length, reverse=reverse
                )
        if direction is None:
            errors.append("Pick a direction.")
        elif direction == "none" and kind in DIRECTED_TYPES:
            errors.append(f"A {kind} reads one way: pick Forward or Reverse.")

    note = st.text_input(
        "Note (optional)",
        value=start_note,
        key=keys["note"],
        placeholder=(
            "The allele it marks, such as a frameshift: -1 in CGCGCGCG"
            if kind == "variation"
            else "Shown with the feature and written to GenBank as /note"
        ),
    )

    table = start_table
    codon_start = start_codon_start
    if kind == "CDS":
        table_col, codon_col = st.columns([3, 1])
        with table_col:
            table = st.selectbox(
                "Translation table",
                options=sorted(TRANSLATION_TABLES),
                key=keys["table"],
                format_func=translation_table_label,
            )
        with codon_col:
            codon_start = st.selectbox(
                "Codon start",
                options=[1, 2, 3],
                key=keys["codon_start"],
                help="Where the first codon starts, for a CDS cut off at its start.",
            )

    dna = (
        stored_dna(record.sequence, strand, parts)
        if parts and not errors and matches is None
        else ""
    )
    if dna and kind == "CDS":
        with st.container(border=True):
            st.markdown("**Checked as a coding sequence**")
            st.markdown(
                "\n".join(
                    (
                        f"- :green[✓] {check.text}"
                        if check.ok
                        else f"- :orange[!] {check.text}"
                    )
                    for check in check_coding_sequence(
                        dna, table=int(table), codon_start=int(codon_start)
                    )
                )
            )
    elif dna and kind == "primer_bind":
        with st.container(border=True):
            st.markdown(f"**Primer, 5′→3′** · {len(dna):,} bp")
            st.code(dna, language=None, wrap_lines=True)

    for message in errors:
        st.error(message, icon=":material/error:")

    save_col, cancel_col, delete_col = st.columns(3)
    with save_col:
        save = st.button(
            (
                "Save changes"
                if original is not None
                else f"Add {len(matches):,} features" if matches else "Add feature"
            ),
            type="primary",
            disabled=bool(errors) or not (parts or matches),
            width="stretch",
        )
    with cancel_col:
        cancel = st.button("Cancel", width="stretch")
    remove = False
    if original is not None:
        with delete_col:
            remove = st.button("Delete feature", width="stretch")

    if cancel:
        st.rerun()
    if remove and original is not None and isinstance(index, int):
        delete_feature(record_name, index)
        st.rerun()
    if not save or errors or not (parts or matches):
        return

    picked_colour = bool(st.session_state.get(keys["colour_picked"]))
    fields: dict[str, Any] = {
        "name": name,
        "kind": kind,
        "colour": (
            colour
            if picked_colour
            else original.colour if original is not None else None
        ),
        "note": note,
        "translation_table": (
            int(table)
            if kind == "CDS"
            else (original.translation_table if original is not None else 1)
        ),
        "codon_start": (
            int(codon_start)
            if kind == "CDS"
            else (original.codon_start if original is not None else 1)
        ),
    }
    if matches:
        features = record.features
        added = []
        for match_strand, match_parts in matches:
            new_feature = edited_feature(
                None, strand=match_strand, parts=match_parts, **fields
            )
            features, _ = insert_feature(features, new_feature)
            added.append(new_feature)
        _save_features(
            record_name,
            record,
            features,
            label=f"Added {len(added):,} features ({added[0].name})",
        )
        _select(selection_key, record_name, features.index(added[0]))
        st.rerun()
    feature = edited_feature(original, strand=strand, parts=parts, **fields)
    if original is None:
        features, new_index = insert_feature(record.features, feature)
        label = f"Added {feature.name}"
    else:
        assert isinstance(index, int)
        features = replace_feature(record.features, index, feature)
        new_index = index
        label = f"Changed {feature.name}"
    _save_features(record_name, record, features, label=label)
    _select(selection_key, record_name, new_index)
    st.rerun()


# ---- Find ORFs ------------------------------------------------------------------------


@st.dialog("Find ORFs", width="large")
def _orfs_dialog(record_name: str) -> None:
    record = _current_record(record_name)
    if record is None:
        st.warning("This sequence is no longer loaded.")
        return
    length = len(record.sequence)
    reverse = record.orientation == "reverse_complement"
    codons_col, starts_col, table_col = st.columns(
        [2, 3, 4], vertical_alignment="bottom"
    )
    with codons_col:
        min_codons = st.number_input(
            "At least (codons)",
            min_value=10,
            max_value=10000,
            value=100,
            step=10,
            key="sample_viewer.orfs.min_codons",
        )
    with starts_col:
        st.session_state.setdefault(_ORF_STARTS_KEY, "ATG")
        st.session_state.setdefault(_ORF_STARTS_LAST_KEY, "ATG")
        starts = st.segmented_control(
            "Start codons",
            options=list(ORF_STARTS),
            key=_ORF_STARTS_KEY,
            on_change=_keep_one,
            args=(_ORF_STARTS_KEY, _ORF_STARTS_LAST_KEY),
        )
    with table_col:
        table = st.selectbox(
            "Translation table",
            options=sorted(TRANSLATION_TABLES),
            index=sorted(TRANSLATION_TABLES).index(record_translation_table(record)),
            format_func=translation_table_label,
            key="sample_viewer.orfs.table",
        )
    orfs = find_orfs(
        record.sequence,
        min_codons=int(min_codons),
        starts=ORF_STARTS[starts or "ATG"],
        table=int(table),
        circular=record.topology == "circular",
        limit=_ORF_ROWS + 1,
    )
    if not orfs:
        st.info(f"No ORF of at least {int(min_codons):,} codons on either strand.")
        return

    widths = [2, 1, 4, 3, 3]
    header = st.columns(widths)
    for column, title in zip(
        header, ("Direction", "Frame", "Location", "Length", ""), strict=True
    ):
        column.markdown(f"**{title}**" if title else "")
    for number, orf in enumerate(orfs[:_ORF_ROWS], start=1):
        direction, shown_parts = shown_geometry(
            orf_feature(orf, table=int(table), name=""), length=length, reverse=reverse
        )
        location = format_location(shown_parts)
        row = st.columns(widths, vertical_alignment="center")
        row[0].write(DIRECTION_LABELS[direction])
        row[1].write(str(orf.frame))
        row[2].markdown(f"`{location}`")
        row[3].write(f"{orf.codons:,} aa · {orf.length:,} bp")
        existing = matching_feature(record.features, orf)
        with row[4]:
            if existing is not None:
                st.caption(f"Already {existing.name}")
            elif st.button("Add as CDS", key=f"sample_viewer.orfs.add.{number}"):
                open_feature_editor(
                    record_name,
                    mode="add",
                    kind="CDS",
                    direction=direction,
                    location=location,
                    name=f"ORF {orf.codons} aa",
                    table=int(table),
                )
                st.rerun()
    more = len(orfs) > _ORF_ROWS
    st.caption(
        "Longest first, on both strands, in positions on the strand shown."
        + (
            " Longer lists are cut at 20: raise the minimum to see fewer."
            if more
            else ""
        )
        + " Add as CDS opens Add feature with the ORF filled in."
    )


__all__ = [
    "delete_feature",
    "delete_features",
    "features_changed_here",
    "handle_edit_trigger",
    "open_feature_editor",
    "redo_feature_change",
    "render_feature_editor",
    "render_feature_tools",
    "feature_tools_for_viewer",
    "take_feature_editor_request",
    "undo_feature_change",
]
