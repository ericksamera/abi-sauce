from __future__ import annotations

import zlib
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, replace
from functools import partial
from pathlib import Path
from typing import Any, Literal, Protocol, cast

import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from streamlit.delta_generator import DeltaGenerator

from abi_sauce.alignment_planning import (
    PLACEMENT_IDENTITY,
    PLACEMENT_OVERLAP,
    AlignmentPlan,
    PlanReference,
    engine_for,
    plan_with_references,
    plan_without_reference,
    suggest_base_name,
)
from abi_sauce.alignment_state import (
    AlignmentDefinition,
    AlignmentEngineKind,
    create_alignment_definition,
    delete_alignment_definition,
    set_alignment_grouping,
    set_selected_alignment_id,
    sync_alignment_session_state,
    update_alignment_definition,
)
from abi_sauce.alignment_viewer_actions import (
    apply_open_read,
    apply_remove_read,
    apply_trim_read,
    render_removal_notice,
)
from abi_sauce.alignment_viewer_component import (
    read_grouping_request,
    render_alignment_viewer,
)
from abi_sauce.assembly_exports import format_assembly_alignment_fasta
from abi_sauce.assembly_planning import guess_samples
from abi_sauce.assembly_presenters import (
    assembly_conflicts_to_rows,
    format_assembly_block,
)
from abi_sauce.assembly_trace_figure import build_assembly_trace_figure
from abi_sauce.assembly_types import (
    AssemblyConfig,
    AssemblyResult,
    MultiAssemblyResult,
)
from abi_sauce.batch_retrim import trial_trim_results
from abi_sauce.export import to_fasta
from abi_sauce.models import is_sequence_only
from abi_sauce.msa import aligner_label, find_mafft, mafft_turned_off
from abi_sauce.msa_presenters import (
    MAFFT_INSTALL_HINT,
    aligner_text,
    msa_alignment_fasta,
    msa_problems,
    msa_reads_table,
    msa_summary,
    msa_summary_help,
    uses_mafft,
)
from abi_sauce.number_text import percent_text
from abi_sauce.read_list_text import new_dialog_footer, reads_summary
from abi_sauce.read_navigation import (
    clear_alignment_focus,
    read_alignment_focus,
)
from abi_sauce.reference_alignment import normalize_reference
from abi_sauce.reference_alignment_exports import format_reference_alignment_fasta
from abi_sauce.reference_alignment_multi_exports import (
    consensus_record_from_reference_multi_result,
    format_reference_multi_alignment_fasta,
)
from abi_sauce.reference_alignment_multi_trace_figure import (
    build_reference_multi_alignment_trace_figure,
)
from abi_sauce.reference_alignment_presenters import (
    covered_span_summary,
    format_alignment_block,
)
from abi_sauce.reference_alignment_trace_figure import (
    build_reference_alignment_trace_figure,
)
from abi_sauce.reference_alignment_types import StrandPolicy
from abi_sauce.reference_library_state import (
    StoredReference,
    get_stored_reference,
    list_stored_references,
    store_reference,
)
from abi_sauce.reference_screen import close_fits, fitting, screen_reads
from abi_sauce.services.alignment_compute import ComputedAlignment
from abi_sauce.services.batch_trim import PreparedBatch
from abi_sauce.streamlit_cache import (
    build_alignment_viewer_payload_for,
    build_cached_figure,
    build_prepared_batch_cache_key,
    build_selected_assembly_trace_view,
    compute_saved_alignment_for_definition,
    prepare_batch_for_trim_state,
)
from abi_sauce.tab_titles import set_tab_title
from abi_sauce.trim_choice_ui import (
    apply_trim_choice,
    current_trim_choice,
    render_trim_choice,
)
from abi_sauce.trim_state import (
    build_record_annotations,
)
from abi_sauce.trimming import TrimResult
from abi_sauce.upload_state import get_active_parsed_batch
from abi_sauce.viewer_state import (
    get_batch_trim_state,
    set_selected_record_name,
    sync_viewer_session_state,
)

_ALIGNMENT_SELECT_WIDGET_KEY = "alignments.selected_alignment_widget"
_CLASSIC_CHART_KEY = "alignments.classic_chart"
_OPEN_READ_REQUEST_KEY = "alignments.open_read_request"
_TRIM_NOTICE_KEY = "alignments.trim_notice"
_REMOVE_NOTICE_KEY = "alignments.remove_notice"
_VIEWER_KEY_PREFIX = "alignments.viewer"
_SELECTED_EVENT_WIDGET_KEY = "alignments.selected_event_widget"

# Every widget of the New alignment dialog lives under this prefix, so the dialog
# opens fresh after a create or a cancel.
_NEW_PREFIX = "alignments.dialog.new."
_NEW_SUGGESTION_KEY = "alignments.new_alignment.name_suggestion"
_NEW_PENDING_PICK_KEY = "alignments.new_alignment.pending_reference"
# The alignments one Create made, settled on the next run (_settle_created).
_NEW_CREATED_KEY = "alignments.new_alignment.created"
# The batch the New alignment dialog last opened by itself for (cleared with
# the rest of the alignment state, as alignment_state does).
_AUTO_PROMPTED_SIGNATURE_KEY = "abi_sauce.alignments.auto_prompted_signature"

_EDIT_NAME_WIDGET_KEY_PREFIX = "alignments.dialog.edit.name"
_EDIT_READS_WIDGET_KEY_PREFIX = "alignments.dialog.edit.reads"
_EDIT_MODE_WIDGET_KEY_PREFIX = "alignments.dialog.edit.mode"
_EDIT_REFERENCE_SOURCE_WIDGET_KEY_PREFIX = "alignments.dialog.edit.reference_source"
_EDIT_EXISTING_REFERENCE_ID_WIDGET_KEY_PREFIX = (
    "alignments.dialog.edit.reference_existing_id"
)
_EDIT_REFERENCE_INPUT_MODE_WIDGET_KEY_PREFIX = (
    "alignments.dialog.edit.reference_input_mode"
)
_EDIT_REFERENCE_NAME_WIDGET_KEY_PREFIX = "alignments.dialog.edit.reference_name"
_EDIT_REFERENCE_TEXT_WIDGET_KEY_PREFIX = "alignments.dialog.edit.reference_text"
_EDIT_REFERENCE_UPLOAD_WIDGET_KEY_PREFIX = "alignments.dialog.edit.reference_upload"
_EDIT_STRAND_POLICY_WIDGET_KEY_PREFIX = "alignments.dialog.edit.strand_policy"
_EDIT_MIN_OVERLAP_WIDGET_KEY_PREFIX = "alignments.dialog.edit.min_overlap"
_EDIT_MIN_IDENTITY_WIDGET_KEY_PREFIX = "alignments.dialog.edit.min_identity"
_EDIT_WORTH_A_LOOK_WIDGET_KEY_PREFIX = "alignments.dialog.edit.disagreement_min_quality"
_EDIT_CIRCULAR_WIDGET_KEY_PREFIX = "alignments.dialog.edit.circular"
_CIRCULAR_HELP = (
    "Reads may run across the origin: each is placed whole, and the view "
    "starts where the reads across the origin start, numbered as the "
    "reference is. GenBank and ApE files say whether they are circular."
)
_WORTH_A_LOOK_HELP = (
    "The viewer steps through variants, splits and N, and through any other "
    "difference when the reads that differ add up to this quality (Q20: one "
    "Q20 read, or two Q10 reads); a mixed-base call this good is listed as a "
    "possible mixed base. Weaker calls, and N or mixed-base calls below it, "
    "are counted: Everything lists them."
)

ReferenceSourceMode = Literal["existing", "new"]
NewReferenceInputMode = Literal["upload", "paste"]

_ALIGNED_TRACE_ROW_HEIGHT_PX = 84
_ALIGNED_TRACE_BASE_HEIGHT_PX = 72
_ALIGNED_TRACE_MIN_HEIGHT_PX = 240
_ALIGNED_TRACE_VISIBLE_COLUMNS = 150

st.set_page_config(page_title="Alignments", layout="wide")

# "Open in Sequence Viewer" from the alignment viewer: show that read there. The
# viewer's callback has stored where it came from (abi_sauce.read_navigation).
_open_read = st.session_state.pop(_OPEN_READ_REQUEST_KEY, None)
if isinstance(_open_read, str):
    set_selected_record_name(st.session_state, _open_read)
    st.switch_page("pages/01_sequence_viewer.py")

_trim_notice = st.session_state.pop(_TRIM_NOTICE_KEY, None)
if isinstance(_trim_notice, str):
    st.toast(_trim_notice, icon=":material/content_cut:")


def _engine_label(engine_kind: AlignmentEngineKind) -> str:
    if engine_kind == "pairwise":
        return "Two reads joined, no reference"
    if engine_kind == "msa":
        return "Reads aligned with each other, no reference"
    if engine_kind == "reference_single":
        return "One read vs reference"
    return "Many reads vs reference"


def _reference_required(engine_kind: AlignmentEngineKind) -> bool:
    return engine_kind in {"reference_single", "reference_multi"}


def _centered_alignment_x_range(
    *,
    alignment_length: int,
    cell_width: float,
    center_column_index: int | None,
    visible_columns: int = _ALIGNED_TRACE_VISIBLE_COLUMNS,
) -> list[float]:
    if alignment_length <= 0:
        return [0.0, 1.0]

    full_left = 0.0
    full_right = float(alignment_length) * cell_width
    visible_width = min(float(visible_columns) * cell_width, full_right - full_left)
    if visible_width <= 0:
        return [full_left, full_right]

    if center_column_index is None:
        return [full_left, full_left + visible_width]

    center = (float(center_column_index) - 0.5) * cell_width
    half_width = visible_width / 2.0
    left = max(full_left, center - half_width)
    right = min(full_right, center + half_width)
    if right - left < visible_width:
        if left <= full_left:
            right = min(full_right, left + visible_width)
        elif right >= full_right:
            left = max(full_left, right - visible_width)
    return [left, right]


def _event_option_label(event_row: dict[str, object]) -> str:
    event_type = str(event_row["type"])
    ref_pos = event_row["ref_pos"]
    query_pos = event_row["query_pos"]
    ref_base = str(event_row["ref_base"])
    query_base = str(event_row["query_base"])
    qscore = event_row["qscore"]
    qscore_label = "NA" if qscore is None else str(qscore)
    return (
        f"{event_type} | ref {ref_pos} | query {query_pos} | "
        f"{ref_base}>{query_base} | Q={qscore_label}"
    )


def _remember_picked_alignment() -> None:
    """Store the alignment picked in the selectbox before the page reruns."""
    picked = st.session_state.get(_ALIGNMENT_SELECT_WIDGET_KEY)
    if isinstance(picked, str):
        set_selected_alignment_id(st.session_state, picked)


def _alignment_select_label(
    alignment_definitions_by_id: dict[str, AlignmentDefinition],
    alignment_id: str,
) -> str:
    definition = alignment_definitions_by_id[alignment_id]
    return definition.name


def _safe_filename_stem(value: str) -> str:
    collapsed = "_".join(value.split())
    cleaned = "".join(
        character
        for character in collapsed
        if character.isalnum() or character in {"-", "_", "."}
    ).strip("._-")
    return cleaned or "alignment"


def _normalized_optional_text(value: str | None) -> str | None:
    if not isinstance(value, str):
        return None
    stripped_value = value.strip()
    return stripped_value or None


def _selection_index(
    options: tuple[str, ...],
    *,
    current_value: str | None,
    default_value: str,
) -> int:
    resolved_value = (
        current_value
        if current_value in options
        else (default_value if default_value in options else options[0])
    )
    return options.index(resolved_value)


class _UploadedReferenceLike(Protocol):
    name: str

    def getvalue(self) -> bytes: ...


def _coerce_uploaded_reference(
    uploaded_reference: object,
) -> _UploadedReferenceLike | None:
    if uploaded_reference is None:
        return None
    if not hasattr(uploaded_reference, "getvalue"):
        return None
    if not hasattr(uploaded_reference, "name"):
        return None
    return cast(_UploadedReferenceLike, uploaded_reference)


def _uploaded_reference_text(uploaded_reference: object) -> str:
    uploaded_file = _coerce_uploaded_reference(uploaded_reference)
    if uploaded_file is None:
        return ""
    uploaded_bytes = uploaded_file.getvalue()
    if not isinstance(uploaded_bytes, bytes):
        return ""
    return uploaded_bytes.decode("utf-8", errors="ignore")


def _uploaded_reference_name(uploaded_reference: object) -> str | None:
    uploaded_file = _coerce_uploaded_reference(uploaded_reference)
    if uploaded_file is None:
        return None
    uploaded_name = uploaded_file.name
    if not isinstance(uploaded_name, str) or not uploaded_name.strip():
        return None
    return Path(uploaded_name).stem or None


def _raw_reference_has_header(reference_text: str) -> bool:
    for line in reference_text.splitlines():
        if line.strip():
            return line.lstrip().startswith(">")
    return False


def _canonical_reference_input(
    *,
    reference_name: str | None,
    reference_text: str,
    fallback_name: str | None = None,
) -> tuple[str, str]:
    parsed_name, sequence = normalize_reference(reference_text)
    explicit_name = _normalized_optional_text(reference_name)
    resolved_name = (
        explicit_name
        or (
            parsed_name
            if _raw_reference_has_header(reference_text)
            else _normalized_optional_text(fallback_name)
        )
        or parsed_name
    )
    return resolved_name, f">{resolved_name}\n{sequence}\n"


def _reference_display_label(stored_reference: StoredReference) -> str:
    _reference_name, reference_sequence = normalize_reference(
        stored_reference.reference_text
    )
    return _reference_label(
        stored_reference.name,
        len(reference_sequence),
        circular=stored_reference.circular,
    )


def _same_sequence(reference_text: str, other_text: str | None) -> bool:
    """Whether two references (FASTA or plain text) hold the same sequence."""
    if other_text is None:
        return False
    try:
        return (
            normalize_reference(reference_text)[1] == normalize_reference(other_text)[1]
        )
    except ValueError:
        return False


def _reference_label(name: str, length: int, *, circular: bool) -> str:
    """A reference in a picker: its name, length and, for a plasmid, "circular"."""
    return f"{name} ({length:,} bp{', circular' if circular else ''})"


def _matching_stored_reference_id(
    stored_references: tuple[StoredReference, ...],
    *,
    reference_name: str | None,
    reference_text: str | None,
) -> str | None:
    normalized_reference_text = _normalized_optional_text(reference_text)
    if normalized_reference_text is None:
        return None
    try:
        _resolved_name, canonical_reference_text = _canonical_reference_input(
            reference_name=reference_name,
            reference_text=normalized_reference_text,
        )
    except ValueError:
        return None

    for stored_reference in stored_references:
        # Loaded GenBank/ApE/FASTA files are stored without the canonical
        # form's last newline, so compare both canonical.
        try:
            _stored_name, stored_canonical_text = _canonical_reference_input(
                reference_name=stored_reference.name,
                reference_text=stored_reference.reference_text,
            )
        except ValueError:
            continue
        if stored_canonical_text == canonical_reference_text:
            return stored_reference.reference_id
    return None


@dataclass(frozen=True, slots=True)
class _ResolvedReferenceSelection:
    source_mode: ReferenceSourceMode
    reference_name: str | None
    reference_text: str | None
    is_valid: bool
    # A stored reference's topology; a new one is linear until ticked.
    circular: bool = False


def _render_reference_selection(
    *,
    engine_kind: AlignmentEngineKind,
    stored_references: tuple[StoredReference, ...],
    reference_source_key: str,
    existing_reference_id_key: str,
    reference_input_mode_key: str,
    reference_name_key: str,
    reference_text_key: str,
    reference_upload_key: str,
    default_reference_name: str | None = None,
    default_reference_text: str | None = None,
) -> _ResolvedReferenceSelection:
    if not _reference_required(engine_kind):
        return _ResolvedReferenceSelection(
            source_mode="new",
            reference_name=None,
            reference_text=None,
            is_valid=True,
        )

    matched_reference_id = _matching_stored_reference_id(
        stored_references,
        reference_name=default_reference_name,
        reference_text=default_reference_text,
    )
    source_options: tuple[ReferenceSourceMode, ...]
    if stored_references:
        source_options = ("existing", "new")
    else:
        source_options = ("new",)

    default_source_mode: ReferenceSourceMode = (
        "existing"
        if stored_references
        and (
            matched_reference_id is not None
            or _normalized_optional_text(default_reference_text) is None
        )
        else "new"
    )
    reference_source = cast(
        ReferenceSourceMode,
        st.selectbox(
            "Reference source",
            options=list(source_options),
            index=_selection_index(
                source_options,
                current_value=cast(
                    str | None,
                    st.session_state.get(reference_source_key),
                ),
                default_value=default_source_mode,
            ),
            format_func=lambda value: (
                "Use existing reference"
                if value == "existing"
                else "Upload/paste new reference"
            ),
            key=reference_source_key,
        ),
    )

    if reference_source == "existing":
        reference_ids = tuple(
            stored_reference.reference_id for stored_reference in stored_references
        )
        selected_reference_id = cast(
            str,
            st.selectbox(
                "Existing reference",
                options=list(reference_ids),
                index=_selection_index(
                    reference_ids,
                    current_value=cast(
                        str | None,
                        st.session_state.get(existing_reference_id_key),
                    ),
                    default_value=matched_reference_id or reference_ids[0],
                ),
                format_func=lambda reference_id: _reference_display_label(
                    next(
                        stored_reference
                        for stored_reference in stored_references
                        if stored_reference.reference_id == reference_id
                    )
                ),
                key=existing_reference_id_key,
            ),
        )
        stored_reference = get_stored_reference(
            st.session_state,
            reference_id=selected_reference_id,
        )
        if stored_reference is None:
            st.warning("The selected stored reference is no longer available.")
            return _ResolvedReferenceSelection(
                source_mode="existing",
                reference_name=None,
                reference_text=None,
                is_valid=False,
            )
        return _ResolvedReferenceSelection(
            source_mode="existing",
            reference_name=stored_reference.name,
            reference_text=stored_reference.reference_text,
            is_valid=True,
            circular=stored_reference.circular,
        )

    if not stored_references:
        st.caption("No stored references are available in this session yet.")

    input_mode_options: tuple[NewReferenceInputMode, ...] = ("upload", "paste")
    default_input_mode: NewReferenceInputMode = (
        "paste" if _normalized_optional_text(default_reference_text) else "upload"
    )
    input_mode = cast(
        NewReferenceInputMode,
        st.selectbox(
            "New reference input",
            options=list(input_mode_options),
            index=_selection_index(
                input_mode_options,
                current_value=cast(
                    str | None,
                    st.session_state.get(reference_input_mode_key),
                ),
                default_value=default_input_mode,
            ),
            format_func=lambda value: (
                "Upload file" if value == "upload" else "Paste text"
            ),
            key=reference_input_mode_key,
        ),
    )
    reference_name_value = st.text_input(
        "Reference name (optional)",
        value=default_reference_name or "",
        key=reference_name_key,
    )

    upload_col, paste_col = st.columns(2)
    with upload_col:
        uploaded_reference = st.file_uploader(
            "Upload FASTA/text reference",
            type=["fa", "fasta", "txt"],
            accept_multiple_files=False,
            key=reference_upload_key,
            disabled=input_mode != "upload",
        )
    with paste_col:
        pasted_reference_text = st.text_area(
            "Paste reference sequence",
            value=default_reference_text or "",
            key=reference_text_key,
            height=180,
            disabled=input_mode != "paste",
            placeholder="Paste a FASTA record or plain sequence here.",
        )

    raw_reference_text = (
        _uploaded_reference_text(uploaded_reference)
        if input_mode == "upload"
        else pasted_reference_text
    )
    if not raw_reference_text.strip():
        return _ResolvedReferenceSelection(
            source_mode="new",
            reference_name=_normalized_optional_text(reference_name_value),
            reference_text=None,
            is_valid=False,
        )

    try:
        resolved_reference_name, canonical_reference_text = _canonical_reference_input(
            reference_name=reference_name_value,
            reference_text=raw_reference_text,
            fallback_name=(
                _uploaded_reference_name(uploaded_reference)
                if input_mode == "upload"
                else None
            ),
        )
    except ValueError as exc:
        st.warning(str(exc))
        return _ResolvedReferenceSelection(
            source_mode="new",
            reference_name=_normalized_optional_text(reference_name_value),
            reference_text=None,
            is_valid=False,
        )

    st.caption(f"Resolved reference: {resolved_reference_name}")
    return _ResolvedReferenceSelection(
        source_mode="new",
        reference_name=resolved_reference_name,
        reference_text=canonical_reference_text,
        is_valid=True,
    )


def _apply_open_read(viewer_key: str, definition: AlignmentDefinition) -> None:
    apply_open_read(
        viewer_key,
        item_id=definition.alignment_id,
        item_name=definition.name,
        page="alignments",
        request_key=_OPEN_READ_REQUEST_KEY,
    )


def _apply_grouping(viewer_key: str, definition: AlignmentDefinition) -> None:
    """Reads grouped by sample name, or each on its own, from the viewer."""
    group_by_name = read_grouping_request(viewer_key)
    if group_by_name is None or group_by_name == definition.group_by_name:
        return
    set_alignment_grouping(
        st.session_state,
        alignment_id=definition.alignment_id,
        group_by_name=group_by_name,
    )


def _apply_trim_read(viewer_key: str) -> None:
    apply_trim_read(viewer_key, notice_key=_TRIM_NOTICE_KEY)


@dataclass(frozen=True, slots=True)
class _Download:
    label: str
    data: str
    file_name: str


# A tab of the details dialog: its label and what draws it.
_DetailsTab = tuple[str, Callable[[], object]]


@st.dialog("Details", width="large")
def _details_dialog(name: str, tabs: Sequence[_DetailsTab]) -> None:
    """The tables and text that used to sit under the viewer, one tab each."""
    st.caption(name)
    for tab, (_label, render) in zip(
        st.tabs([label for label, _render in tabs]), tabs, strict=True
    ):
        with tab:
            render()


def _render_header_tools(
    header: DeltaGenerator,
    *,
    name: str,
    summary: str | None,
    downloads: Sequence[_Download] = (),
    details: Sequence[_DetailsTab] = (),
    summary_help: str | None = None,
) -> bool:
    """The rest of the header row: a one-line summary, then a ⋯ menu with the
    downloads, the details dialog and Classic chart. Returns whether Classic
    chart is on."""
    with header:
        # The summary takes the room left in the row (and wraps inside it on a
        # narrow window), which keeps the ⋯ menu at the row's end.
        if summary:
            with st.container(width="stretch"):
                st.caption(summary, help=summary_help)
        else:
            st.space("stretch")
        with st.popover(
            "",
            icon=":material/more_vert:",
            help="Downloads, details and the classic chart",
        ):
            for download in downloads:
                st.download_button(
                    download.label,
                    data=download.data,
                    file_name=download.file_name,
                    mime="text/plain",
                    icon=":material/download:",
                    on_click="ignore",
                    width="stretch",
                )
            open_details = bool(details) and st.button(
                "Details…",
                icon=":material/table_view:",
                help=", ".join(label for label, _render in details),
                width="stretch",
            )
            use_classic_chart = st.toggle(
                "Classic chart",
                key=_CLASSIC_CHART_KEY,
                help="Show the previous Plotly chart instead of the alignment viewer.",
            )
    if open_details:
        _details_dialog(name, details)
    return use_classic_chart


def _plural(count: int, noun: str) -> str:
    return f"{count:,} {noun}{'' if count == 1 else 's'}"


def _render_alignment_section(
    *,
    computed_alignment: ComputedAlignment,
    prepared_batch: PreparedBatch,
    render_classic: Callable[[], None],
    use_classic_chart: bool,
    tables: Sequence[Mapping[str, Any]] = (),
) -> None:
    """The alignment viewer, or the previous Plotly chart. ``tables`` are more
    tabs for the viewer's bottom pane (see ``render_alignment_viewer``)."""
    definition = computed_alignment.definition
    render_removal_notice(_REMOVE_NOTICE_KEY, definition.alignment_id)
    if use_classic_chart:
        render_classic()
        return
    payload = build_alignment_viewer_payload_for(computed_alignment, prepared_batch)
    if payload is None:
        st.warning("The alignment viewer is unavailable for this alignment.")
        return
    viewer_key = f"{_VIEWER_KEY_PREFIX}.{definition.alignment_id}"
    # Back from the Sequence Viewer: select and centre the column the read was
    # opened at (once; the viewer ignores a focus it has already applied).
    focus = read_alignment_focus(st.session_state)
    if focus is not None and focus["alignment_id"] != definition.alignment_id:
        focus = None
    render_alignment_viewer(
        payload,
        key=viewer_key,
        on_open_read=partial(_apply_open_read, viewer_key, definition),
        on_trim_read=partial(_apply_trim_read, viewer_key),
        focus=focus,
        panes=True,
        tables=tables,
        on_grouping=partial(_apply_grouping, viewer_key, definition),
        on_remove_read=partial(
            apply_remove_read,
            viewer_key,
            page="alignments",
            item_id=definition.alignment_id,
            notice_key=_REMOVE_NOTICE_KEY,
            labels={row["source"]: row["name"] for row in payload["rows"]},
        ),
        remove={
            "label": "Remove from alignment",
            "note": "recomputes the calls",
            # Reads aligned with each other need two; a reference alignment one.
            "min_reads": (2 if definition.engine_kind in ("pairwise", "msa") else 1),
        },
    )
    if focus is not None:
        clear_alignment_focus(st.session_state)


def _render_pairwise_result(
    *,
    computed_alignment: ComputedAlignment,
    prepared_batch,
    theme_type: str,
    header: DeltaGenerator,
) -> None:
    computed_assembly = computed_alignment.assembly
    if computed_assembly is None or computed_assembly.result is None:
        st.error(computed_alignment.status_reason or "Assembly result is unavailable.")
        return

    if not isinstance(computed_assembly.result, AssemblyResult):
        st.info("The new Alignments page currently renders only pairwise results.")
        return

    result = computed_assembly.result
    summary_parts = [
        f"overlap {result.overlap_length:,} bp",
        f"{percent_text(result.percent_identity)} identity",
        _plural(result.conflict_count, "conflict column"),
        f"second read {result.chosen_right_orientation.replace('_', '-')}",
    ]
    if result.score != float("-inf"):
        summary_parts.append(f"score {result.score:.1f}")

    conflict_rows = assembly_conflicts_to_rows(result)

    def _render_gapped() -> None:
        st.code(format_assembly_block(result), wrap_lines=False)

    def _render_conflicts() -> None:
        if conflict_rows:
            st.dataframe(conflict_rows, hide_index=True, width="stretch")
        else:
            st.caption("No conflict columns were detected in this pairwise result.")

    details: list[_DetailsTab] = [
        ("Gapped alignment", _render_gapped),
        ("Conflict columns", _render_conflicts),
    ]
    downloads: list[_Download] = []
    if (
        computed_assembly.consensus_record is not None
        and computed_assembly.consensus_record.sequence
    ):
        consensus_record = computed_assembly.consensus_record
        consensus_fasta = to_fasta(consensus_record, line_width=None)
        filename_stem = _safe_filename_stem(consensus_record.name)
        downloads = [
            _Download("Consensus FASTA", consensus_fasta, f"{filename_stem}.fasta"),
            _Download(
                "Alignment FASTA",
                format_assembly_alignment_fasta(
                    result, consensus_name=consensus_record.name
                ),
                f"{filename_stem}.msa.fasta",
            ),
        ]
        details.append(
            ("Consensus", partial(st.code, consensus_fasta, wrap_lines=True))
        )
    use_classic_chart = _render_header_tools(
        header,
        name=computed_alignment.definition.name,
        summary=" · ".join(summary_parts),
        downloads=downloads,
        details=details,
    )

    def _build_pairwise_figure() -> go.Figure | None:
        assembly_trace_view = build_selected_assembly_trace_view(
            prepared_batch,
            computed_assembly,
        )
        if assembly_trace_view is None:
            return None
        figure = build_assembly_trace_figure(
            assembly_trace_view,
            theme_type=theme_type,
        )
        figure.update_xaxes(
            range=_centered_alignment_x_range(
                alignment_length=assembly_trace_view.alignment_length,
                cell_width=assembly_trace_view.cell_width,
                center_column_index=None,
            )
        )
        figure.update_layout(
            height=max(
                _ALIGNED_TRACE_MIN_HEIGHT_PX,
                _ALIGNED_TRACE_BASE_HEIGHT_PX
                + (len(assembly_trace_view.rows) * _ALIGNED_TRACE_ROW_HEIGHT_PX),
            ),
            margin={"l": 24, "r": 24, "t": 24, "b": 56},
        )
        return figure

    def _render_classic_pairwise() -> None:
        # Pure function of (batch, definition, theme): reuse across reruns.
        aligned_trace_figure = build_cached_figure(
            figure_key=(
                "pairwise",
                build_prepared_batch_cache_key(prepared_batch),
                computed_alignment.definition,
                theme_type,
            ),
            build=_build_pairwise_figure,
        )
        if aligned_trace_figure is not None:
            st.plotly_chart(
                aligned_trace_figure,
                width="stretch",
                config={"scrollZoom": False},
            )

    _render_alignment_section(
        computed_alignment=computed_alignment,
        prepared_batch=prepared_batch,
        render_classic=_render_classic_pairwise,
        use_classic_chart=use_classic_chart,
    )


def _render_msa_result(
    *,
    computed_alignment: ComputedAlignment,
    prepared_batch: PreparedBatch,
    theme_type: str,
    header: DeltaGenerator,
) -> None:
    """Three reads or more aligned with each other, with no reference."""
    computed_assembly = computed_alignment.assembly
    result = None if computed_assembly is None else computed_assembly.result
    if computed_assembly is None or not isinstance(result, MultiAssemblyResult):
        st.error(computed_alignment.status_reason or "The alignment is unavailable.")
        return

    for problem in msa_problems(result):
        st.warning(problem, icon=":material/info:")

    def _render_gapped() -> None:
        st.code(
            msa_alignment_fasta(
                result, consensus_name=computed_alignment.definition.name
            ),
            wrap_lines=False,
        )

    details: list[_DetailsTab] = [("Gapped alignment", _render_gapped)]
    downloads: list[_Download] = []
    consensus_record = computed_assembly.consensus_record
    if consensus_record is not None and consensus_record.sequence:
        consensus_fasta = to_fasta(consensus_record, line_width=None)
        filename_stem = _safe_filename_stem(consensus_record.name)
        downloads = [
            _Download("Consensus FASTA", consensus_fasta, f"{filename_stem}.fasta"),
            _Download(
                "Alignment FASTA",
                msa_alignment_fasta(result, consensus_name=consensus_record.name),
                f"{filename_stem}.msa.fasta",
            ),
        ]
        details.append(
            ("Consensus", partial(st.code, consensus_fasta, wrap_lines=True))
        )
    use_classic_chart = _render_header_tools(
        header,
        name=computed_alignment.definition.name,
        summary=msa_summary(result),
        summary_help=msa_summary_help(result),
        downloads=downloads,
        details=details,
    )

    def _build_msa_figure() -> go.Figure | None:
        trace_view = build_selected_assembly_trace_view(
            prepared_batch, computed_assembly
        )
        if trace_view is None:
            return None
        figure = build_assembly_trace_figure(trace_view, theme_type=theme_type)
        figure.update_xaxes(
            range=_centered_alignment_x_range(
                alignment_length=trace_view.alignment_length,
                cell_width=trace_view.cell_width,
                center_column_index=None,
            )
        )
        figure.update_layout(
            height=max(
                _ALIGNED_TRACE_MIN_HEIGHT_PX,
                _ALIGNED_TRACE_BASE_HEIGHT_PX
                + (len(trace_view.rows) * _ALIGNED_TRACE_ROW_HEIGHT_PX),
            ),
            margin={"l": 24, "r": 24, "t": 24, "b": 56},
        )
        return figure

    def _render_classic_msa() -> None:
        figure = build_cached_figure(
            figure_key=(
                "msa",
                build_prepared_batch_cache_key(prepared_batch),
                computed_alignment.definition,
                theme_type,
            ),
            build=_build_msa_figure,
        )
        if figure is None:
            st.warning("The classic chart is unavailable for this alignment.")
            return
        st.plotly_chart(figure, width="stretch", config={"scrollZoom": False})

    _render_alignment_section(
        computed_alignment=computed_alignment,
        prepared_batch=prepared_batch,
        render_classic=_render_classic_msa,
        use_classic_chart=use_classic_chart,
        tables=[msa_reads_table(result)],
    )


def _render_reference_single_result(
    *,
    computed_alignment: ComputedAlignment,
    prepared_batch: PreparedBatch,
    theme_type: str,
    header: DeltaGenerator,
) -> None:
    reference_alignment = computed_alignment.reference_alignment
    if reference_alignment is None:
        st.error(
            computed_alignment.status_reason
            or "Reference-alignment result is unavailable."
        )
        return

    alignment_result = reference_alignment.alignment_result
    filename_stem = _safe_filename_stem(computed_alignment.definition.name)
    alignment_fasta = format_reference_alignment_fasta(alignment_result)
    event_rows = list(reference_alignment.event_rows)

    debug = False
    selected_event_row: dict[str, object] | None = None
    if debug and event_rows:
        selected_event_index = st.session_state.get(_SELECTED_EVENT_WIDGET_KEY, 0)
        if isinstance(selected_event_index, int) and 0 <= selected_event_index < len(
            event_rows
        ):
            selected_event_row = event_rows[selected_event_index]

    trace_view = reference_alignment.trace_view

    def _render_classic_single() -> None:
        if trace_view is None:
            st.warning("The classic chart is unavailable for this alignment.")
            return
        selected_column_index = (
            None if selected_event_row is None else selected_event_row.get("column")
        )
        resolved_selected_column_index = (
            int(selected_column_index)
            if isinstance(selected_column_index, (int, float))
            else None
        )

        def _build_reference_single_figure() -> go.Figure:
            figure = build_reference_alignment_trace_figure(
                trace_view,
                theme_type=theme_type,
                selected_column_index=resolved_selected_column_index,
            )
            if resolved_selected_column_index is not None:
                figure.update_xaxes(
                    range=_centered_alignment_x_range(
                        alignment_length=trace_view.alignment_length,
                        cell_width=trace_view.cell_width,
                        center_column_index=resolved_selected_column_index,
                    )
                )
            figure.update_layout(
                height=max(
                    _ALIGNED_TRACE_MIN_HEIGHT_PX,
                    _ALIGNED_TRACE_BASE_HEIGHT_PX
                    + (len(trace_view.rows) * _ALIGNED_TRACE_ROW_HEIGHT_PX),
                ),
                margin={"l": 24, "r": 24, "t": 24, "b": 56},
            )
            return figure

        # The figure is a pure function of (batch, definition, theme, selection);
        # reuse it across reruns instead of rebuilding thousands of columns.
        aligned_trace_figure = build_cached_figure(
            figure_key=(
                "reference_single",
                build_prepared_batch_cache_key(prepared_batch),
                computed_alignment.definition,
                theme_type,
                resolved_selected_column_index,
            ),
            build=_build_reference_single_figure,
        )
        st.plotly_chart(
            aligned_trace_figure,
            width="stretch",
            config={"scrollZoom": False},
        )

    use_classic_chart = _render_header_tools(
        header,
        name=computed_alignment.definition.name,
        summary=covered_span_summary(alignment_result),
        downloads=[
            _Download(
                "Gapped alignment FASTA",
                alignment_fasta,
                f"{filename_stem}.msa.fasta",
            )
        ],
    )
    _render_alignment_section(
        computed_alignment=computed_alignment,
        prepared_batch=prepared_batch,
        render_classic=_render_classic_single,
        use_classic_chart=use_classic_chart,
    )

    if debug:
        (
            metric_col_1,
            metric_col_2,
            metric_col_3,
            metric_col_4,
            metric_col_5,
            metric_col_6,
        ) = st.columns(6)
        with metric_col_1:
            st.metric("Strand", alignment_result.strand.replace("_", "-"))
        with metric_col_2:
            st.metric("Score", f"{alignment_result.score:.1f}")
        with metric_col_3:
            st.metric("Identity", percent_text(alignment_result.percent_identity))
        with metric_col_4:
            st.metric("Mismatches", alignment_result.mismatch_count)
        with metric_col_5:
            st.metric("Insertions", alignment_result.insertion_count)
        with metric_col_6:
            st.metric("Deletions", alignment_result.deletion_count)

        st.caption(
            f"Reference: {alignment_result.reference_name} | "
            f"Reference span: {alignment_result.reference_start}–"
            f"{alignment_result.reference_end} | "
            f"Query span: {alignment_result.query_start}–{alignment_result.query_end}"
        )

        st.subheader("Gapped alignment")
        st.code(format_alignment_block(alignment_result), wrap_lines=False)

        st.subheader("Alignment events")
        if event_rows:
            st.dataframe(event_rows, hide_index=True, width="stretch")
            st.selectbox(
                "Center chromatogram on event",
                options=list(range(len(event_rows))),
                format_func=lambda index: _event_option_label(event_rows[index]),
                key=_SELECTED_EVENT_WIDGET_KEY,
            )
        else:
            st.success(
                "No mismatch or indel events were detected in the current alignment."
            )


def _render_reference_multi_result(
    *,
    computed_alignment: ComputedAlignment,
    prepared_batch: PreparedBatch,
    theme_type: str,
    header: DeltaGenerator,
) -> None:
    reference_multi_alignment = computed_alignment.reference_multi_alignment
    if reference_multi_alignment is None:
        st.error(
            computed_alignment.status_reason
            or "Shared-reference alignment result is unavailable."
        )
        return

    result = reference_multi_alignment.result
    summary_parts = [_plural(result.included_member_count, "read")]
    if result.excluded_member_count:
        summary_parts.append(f"{result.excluded_member_count:,} left out")
    summary_parts += [
        f"reference {len(result.reference_sequence):,} bp"
        + (", circular" if result.circular else ""),
        f"consensus {len(result.consensus_sequence):,} bp",
    ]
    if result.ambiguous_column_count:
        summary_parts.append(f"{result.ambiguous_column_count:,} ambiguous")
    if result.circular and result.origin_offset:
        summary_parts.append(f"shown from {result.origin_offset + 1:,}")
    if result.split_member_indices:
        # The reads cover the whole plasmid, so the view had to cut one.
        summary_parts.append(
            f"{_plural(len(result.split_member_indices), 'read')} cut where the "
            "view starts: the reads go all the way round"
        )

    member_rows = list(reference_multi_alignment.member_rows)
    column_rows = list(reference_multi_alignment.column_rows)

    def _render_columns() -> None:
        if column_rows:
            st.dataframe(column_rows, hide_index=True, width="stretch")
        else:
            st.caption(
                "No non-reference support columns remain after the current filters."
            )

    details: list[_DetailsTab] = []
    if member_rows:
        details.append(
            (
                "Read placement",
                partial(st.dataframe, member_rows, hide_index=True, width="stretch"),
            )
        )
    details.append(("Support and variants", _render_columns))
    downloads: list[_Download] = []
    if result.consensus_sequence:
        consensus_record = consensus_record_from_reference_multi_result(
            result,
            name=computed_alignment.definition.name,
        )
        consensus_fasta = to_fasta(consensus_record, line_width=None)
        filename_stem = _safe_filename_stem(consensus_record.name)
        downloads = [
            _Download("Consensus FASTA", consensus_fasta, f"{filename_stem}.fasta"),
            _Download(
                "Alignment FASTA",
                format_reference_multi_alignment_fasta(
                    result, consensus_name=consensus_record.name
                ),
                f"{filename_stem}.msa.fasta",
            ),
        ]
        details.append(
            ("Consensus", partial(st.code, consensus_fasta, wrap_lines=True))
        )
    use_classic_chart = _render_header_tools(
        header,
        name=computed_alignment.definition.name,
        summary=" · ".join(summary_parts),
        downloads=downloads,
        details=details,
    )

    trace_view = reference_multi_alignment.trace_view

    def _render_classic_multi() -> None:
        if trace_view is None:
            st.warning(
                "Aligned electropherogram view is unavailable for this "
                "shared-reference alignment."
            )
            return

        def _build_reference_multi_figure() -> go.Figure:
            figure = build_reference_multi_alignment_trace_figure(
                trace_view,
                theme_type=theme_type,
                selected_column_index=None,
            )
            figure.update_layout(
                height=max(
                    _ALIGNED_TRACE_MIN_HEIGHT_PX,
                    _ALIGNED_TRACE_BASE_HEIGHT_PX
                    + (len(trace_view.rows) * _ALIGNED_TRACE_ROW_HEIGHT_PX),
                ),
                margin={"l": 24, "r": 24, "t": 24, "b": 56},
            )
            return figure

        # The figure is a pure function of (batch, definition, theme); reuse it
        # across reruns instead of rebuilding every reference column.
        aligned_trace_figure = build_cached_figure(
            figure_key=(
                "reference_multi",
                build_prepared_batch_cache_key(prepared_batch),
                computed_alignment.definition,
                theme_type,
            ),
            build=_build_reference_multi_figure,
        )
        st.plotly_chart(
            aligned_trace_figure,
            width="stretch",
            config={"scrollZoom": False},
        )

    _render_alignment_section(
        computed_alignment=computed_alignment,
        prepared_batch=prepared_batch,
        render_classic=_render_classic_multi,
        use_classic_chart=use_classic_chart,
    )


def _plan_references() -> list[PlanReference]:
    """Stored references (loaded GenBank/ApE/FASTA files included) as plan choices."""
    references: list[PlanReference] = []
    for stored_reference in list_stored_references(st.session_state):
        try:
            _name, sequence = normalize_reference(stored_reference.reference_text)
        except ValueError:
            continue
        references.append(
            PlanReference(
                key=stored_reference.reference_id,
                name=stored_reference.name,
                reference_text=stored_reference.reference_text,
                sequence=sequence,
                circular=stored_reference.circular,
            )
        )
    return references


def _kept_sequences(
    trim_results: Mapping[str, TrimResult], record_names: tuple[str, ...]
) -> dict[str, str]:
    return {
        name: (trim_results[name].record.sequence if name in trim_results else "")
        for name in record_names
    }


def _mean_quality_text(trim_results: Mapping[str, TrimResult], name: str) -> str:
    result = trim_results.get(name)
    qualities = result.record.qualities if result is not None else None
    if not qualities or not any(qualities):
        return "—"
    return f"Q{sum(qualities) / len(qualities):.0f}"


def _fits_text(
    percents: dict[str, float],
    references: dict[str, PlanReference],
    *,
    kept: str,
) -> str:
    if not kept:
        return "nothing kept"
    if not percents:
        return "no references loaded"
    fits = fitting(percents)
    if not fits:
        best = max(percents, key=lambda key: percents[key])
        return f"none (best {percents[best]:.0f}%: {references[best].name})"
    return " · ".join(f"{references[key].name} {percents[key]:.0f}%" for key in fits)


def _plan_lines(
    plan: AlignmentPlan, sample_of: dict[str, str], *, by_name: bool = True
) -> None:
    for planned in plan.alignments:
        samples: list[str] = []
        for filename in planned.source_filenames:
            sample = sample_of.get(filename, filename)
            if sample not in samples:
                samples.append(sample)
        reads = len(planned.source_filenames)
        circular = (
            f"; {planned.reference.name} is circular, so reads across its origin "
            "stay whole"
            if planned.reference is not None and planned.reference.circular
            else ""
        )
        from_samples = (
            f"from {len(samples)} sample{'' if len(samples) == 1 else 's'} "
            f"({', '.join(samples)})"
            if by_name
            else "each its own sample"
        )
        st.markdown(
            f"- **{planned.name}**: {_engine_label(planned.engine_kind).lower()}, "
            f"{reads} read{'' if reads == 1 else 's'} {from_samples}{circular}"
        )
    if plan.unplaced:
        count = len(plan.unplaced)
        with st.expander(
            f"Not placed: {count} read{'' if count == 1 else 's'}",
            expanded=count <= 4,
        ):
            for item in plan.unplaced:
                st.markdown(f"- `{item.source_filename}`: {item.reason}")


def _msa_aligner_caption() -> str:
    """Which aligner a multiple alignment will use here, in one line."""
    label = aligner_label(find_mafft())
    if uses_mafft(label):
        return (
            f"The reads are aligned all at once with {label}, then each is checked "
            "against the consensus."
        )
    built_in = (
        "the built-in aligner lines every read up against the read that shares "
        "the most sequence with the others."
    )
    if mafft_turned_off():
        return f"MAFFT is turned off (ABI_SAUCE_MAFFT=0), so {built_in}"
    return f"MAFFT isn't installed, so {built_in} {MAFFT_INSTALL_HINT}"


def _placed_reads(computed: ComputedAlignment) -> int:
    """How many reads an alignment placed (a lone read on a reference is shown)."""
    if computed.reference_multi_alignment is not None:
        return computed.reference_multi_alignment.result.included_member_count
    return len(computed.definition.source_filenames) if computed.is_ready else 0


def _settle_created(
    prepared_batch: PreparedBatch,
    definitions_by_id: dict[str, AlignmentDefinition],
) -> bool:
    """After a Create that made several alignments, one per reference.

    Opens the one that placed the most reads, and drops those that placed
    none, as long as another placed some. True when anything changed.
    """
    created_ids = st.session_state.pop(_NEW_CREATED_KEY, None)
    if not isinstance(created_ids, list):
        return False
    created = [
        definitions_by_id[key] for key in created_ids if key in definitions_by_id
    ]
    if len(created) < 2:
        return False
    with st.spinner("Placing the reads on each reference…"):
        placed = {
            definition.alignment_id: _placed_reads(
                compute_saved_alignment_for_definition(prepared_batch, definition)
            )
            for definition in created
        }
    # The first made wins a tie: the order the dialog listed them in.
    best = max(created, key=lambda definition: placed[definition.alignment_id])
    if not placed[best.alignment_id]:
        return False
    empty = [
        definition for definition in created if not placed[definition.alignment_id]
    ]
    for definition in empty:
        delete_alignment_definition(
            st.session_state, alignment_id=definition.alignment_id
        )
    set_selected_alignment_id(st.session_state, best.alignment_id)
    if empty:
        names = [definition.reference_name or definition.name for definition in empty]
        listed = (
            names[0] if len(names) == 1 else ", ".join(names[:-1]) + " or " + names[-1]
        )
        kept = (
            "that alignment wasn't" if len(empty) == 1 else "those alignments weren't"
        )
        st.toast(
            f"No read was placed on {listed}, so {kept} kept.",
            icon=":material/info:",
        )
    return True


def _clear_new_dialog_state() -> None:
    for key in [key for key in st.session_state if str(key).startswith(_NEW_PREFIX)]:
        del st.session_state[key]


def _add_reference_form() -> None:
    """Add a reference from a FASTA/text file or pasted sequence, then pick it."""
    name = st.text_input("Name (optional)", key=f"{_NEW_PREFIX}add.name")
    uploaded = st.file_uploader(
        "FASTA or plain sequence file",
        type=["fa", "fasta", "txt"],
        accept_multiple_files=False,
        key=f"{_NEW_PREFIX}add.upload",
    )
    pasted = st.text_area(
        "Or paste a FASTA record or plain sequence",
        key=f"{_NEW_PREFIX}add.text",
        height=120,
    )
    circular = st.checkbox(
        "Circular (a plasmid)",
        key=f"{_NEW_PREFIX}add.circular",
        help=_CIRCULAR_HELP,
    )
    st.caption(
        "GenBank and ApE files keep their features (and the protein effects that "
        "come with them) when added with Add on the left instead."
    )
    if not st.button("Add reference", key=f"{_NEW_PREFIX}add.button"):
        return
    raw = _uploaded_reference_text(uploaded) if uploaded is not None else pasted
    if not raw.strip():
        st.warning("Choose a file or paste a sequence first.")
        return
    try:
        resolved_name, canonical_text = _canonical_reference_input(
            reference_name=name,
            reference_text=raw,
            fallback_name=_uploaded_reference_name(uploaded) if uploaded else None,
        )
    except ValueError as exc:
        st.warning(str(exc))
        return
    stored = store_reference(
        st.session_state,
        name=resolved_name,
        reference_text=canonical_text,
        circular=circular,
    )
    st.session_state[_NEW_PENDING_PICK_KEY] = stored.reference_id
    st.rerun(scope="fragment")


def _grouping_choice(key: str, *, value: bool) -> bool:
    """Whether reads with the same sample name are read as one sample."""
    return bool(
        st.radio(
            "Samples",
            options=[True, False],
            index=0 if value else 1,
            format_func=lambda by_name: (
                "Reads with the same sample name are one sample"
                if by_name
                else "Each read is its own sample"
            ),
            horizontal=True,
            key=key,
            help=(
                "A sample's reads are read together in Alleles by sample, Protein "
                "by sample and the Samples tree. The sample name is the ABI "
                "sample name, less a primer label when that pairs reads: "
                "Sample-48_M13F and Sample-48_M13R are Sample-48. "
                "If reads are grouped that shouldn't be, make each read its own "
                "sample; the Samples tab can switch this later too."
            ),
        )
    )


def _worth_a_look_input(key: str, value: int, *, with_reference: bool) -> int:
    """How much the reads that differ must add up to for the viewer to stop."""
    return int(
        st.number_input(
            (
                "Worth a look when the reads that differ add up to Q"
                if with_reference
                else "Worth a look when the reads against add up to Q"
            ),
            min_value=0,
            max_value=200,
            step=5,
            value=value,
            key=key,
            help=_WORTH_A_LOOK_HELP,
        )
    )


@st.dialog(
    "New alignment",
    width="large",
    on_dismiss="rerun",
)
def _create_alignment_dialog(
    *,
    record_names: tuple[str, ...],
    prepared_batch: PreparedBatch,
) -> None:
    references = _plan_references()
    by_key = {reference.key: reference for reference in references}
    # Kept lengths, fits and the plan follow the trimming choice below.
    trim_choice = current_trim_choice(_NEW_PREFIX)
    trial = trial_trim_results(
        prepared_batch.parsed_records,
        prepared_batch.trim_results,
        record_names,
        trim_choice,
    )
    kept = _kept_sequences(trial, record_names)
    percents = screen_reads(
        {name: sequence for name, sequence in kept.items() if sequence},
        {reference.key: reference.screen_sequence for reference in references},
    )
    # Each read's sample, as the alignment will group them (see
    # alignment_viewer.row_sample_names): the ABI sample name, less a primer
    # label when that pairs reads.
    sample_of = guess_samples(
        {
            name: prepared_batch.parsed_records[name].name or Path(name).stem
            for name in record_names
        }
    )

    st.markdown("**1 · Reads**")
    rows = pd.DataFrame(
        {
            # Reads shorter than the minimum length after trimming start unticked.
            "use": [
                bool(kept[name]) and name in trial and trial[name].passed_min_length
                for name in record_names
            ],
            "sample": [sample_of[name] for name in record_names],
            "file": list(record_names),
            "kept": [len(kept[name]) for name in record_names],
            "quality": [_mean_quality_text(trial, name) for name in record_names],
            "fits": [
                _fits_text(percents.get(name, {}), by_key, kept=kept[name])
                for name in record_names
            ],
        }
    )
    # Every usable read starts ticked, so the table is folded away under a line
    # that says so, and Create stays in view.
    reads_line = st.empty()
    with st.expander("Choose reads", icon=":material/checklist:"):
        edited = st.data_editor(
            rows,
            key=f"{_NEW_PREFIX}reads",
            hide_index=True,
            width="stretch",
            disabled=["sample", "file", "kept", "quality", "fits"],
            column_config={
                "use": st.column_config.CheckboxColumn(
                    "Use",
                    width="small",
                    help="Reads shorter than the minimum length after trimming "
                    "start unticked.",
                ),
                "sample": st.column_config.TextColumn("Sample"),
                "file": st.column_config.TextColumn("File"),
                "kept": st.column_config.NumberColumn("Kept", format="%d bp"),
                "quality": st.column_config.TextColumn("Mean Q"),
                "fits": st.column_config.TextColumn(
                    "Fits",
                    help=(
                        "References that share at least 10% of the read's 15-base "
                        "words, either strand. A read can fit more than one."
                    ),
                ),
            },
        )
    selected_reads = [
        str(name)
        for name, use in zip(edited["file"], edited["use"], strict=True)
        if bool(use)
    ]
    reads_line.markdown(reads_summary(record_names, selected_reads, kept=kept))
    trim_choice = render_trim_choice(_NEW_PREFIX, ticked=selected_reads)
    group_by_name = _grouping_choice(f"{_NEW_PREFIX}group_by_name", value=True)

    st.markdown("**2 · Compare with**")
    with_reference = bool(
        st.radio(
            "Compare with",
            options=[True, False],
            format_func=lambda value: (
                "References: each read goes on every reference it fits"
                if value
                else "No reference: join two reads, or align three or more "
                "with each other"
            ),
            key=f"{_NEW_PREFIX}mode",
            label_visibility="collapsed",
        )
    )

    picked: list[PlanReference] = []
    if with_reference:
        pending = st.session_state.pop(_NEW_PENDING_PICK_KEY, None)
        picks_key = f"{_NEW_PREFIX}references"
        if picks_key not in st.session_state:
            # Ticked to start with: the references some read fits about as well
            # as its best, not every one it shares a few words with.
            fitted = {
                key
                for name in selected_reads
                for key in close_fits(percents.get(name, {}))
            }
            st.session_state[picks_key] = [
                reference.key for reference in references if reference.key in fitted
            ]
        if pending in by_key and pending not in st.session_state[picks_key]:
            st.session_state[picks_key] = [*st.session_state[picks_key], pending]
        picked_keys = cast(
            list[str],
            st.multiselect(
                "References",
                options=[reference.key for reference in references],
                format_func=lambda key: _reference_label(
                    by_key[key].name,
                    len(by_key[key].sequence),
                    circular=by_key[key].circular,
                ),
                key=picks_key,
                placeholder="Pick one or more references",
            ),
        )
        picked = [by_key[key] for key in picked_keys if key in by_key]
        with st.expander("Add a reference"):
            _add_reference_form()

    st.markdown("**3 · Name**")
    suggestion = suggest_base_name(selected_reads)
    name_key = f"{_NEW_PREFIX}name"
    previous = st.session_state.get(_NEW_SUGGESTION_KEY)
    current = st.session_state.get(name_key)
    if not isinstance(current, str) or not current.strip() or current == previous:
        # The name follows the choices until the user types their own.
        st.session_state[name_key] = suggestion
    st.session_state[_NEW_SUGGESTION_KEY] = suggestion
    base_name = st.text_input(
        "Name",
        key=name_key,
        label_visibility="collapsed",
        help="With several references, each alignment is named "
        '"<this> · <reference>".',
    )

    with st.expander("Advanced"):
        if with_reference:
            identity_col, overlap_col = st.columns(2)
            with identity_col:
                min_percent_identity = float(
                    st.number_input(
                        "Place a read when at least this % identical",
                        min_value=0.0,
                        max_value=100.0,
                        step=1.0,
                        value=PLACEMENT_IDENTITY,
                        key=f"{_NEW_PREFIX}identity",
                    )
                )
            with overlap_col:
                min_overlap_length = int(
                    st.number_input(
                        "over at least this many aligned bases",
                        min_value=1,
                        step=5,
                        value=PLACEMENT_OVERLAP,
                        key=f"{_NEW_PREFIX}overlap",
                    )
                )
            st.caption(
                "Bases hanging off either end of the reference don't count against "
                "a read. The old 70% over 25 bp placed reads of related genes, "
                "reads only half from this gene, and unrelated reads that share "
                "a primer. With a single read, the read is always shown."
            )
            strand_policy = cast(
                StrandPolicy,
                st.radio(
                    "Strand",
                    options=["auto", "forward", "reverse_complement"],
                    format_func=lambda value: {
                        "auto": "Auto (try both)",
                        "forward": "Forward only",
                        "reverse_complement": "Reverse only",
                    }[value],
                    horizontal=True,
                    key=f"{_NEW_PREFIX}strand",
                ),
            )
        else:
            overlap_col, identity_col = st.columns(2)
            with overlap_col:
                min_overlap_length = int(
                    st.number_input(
                        "Minimum overlap (bases)",
                        min_value=1,
                        step=1,
                        value=25,
                        key=f"{_NEW_PREFIX}pair_overlap",
                    )
                )
            with identity_col:
                min_percent_identity = float(
                    st.number_input(
                        "Minimum identity of the overlap (%)",
                        min_value=0.0,
                        max_value=100.0,
                        step=1.0,
                        value=70.0,
                        key=f"{_NEW_PREFIX}pair_identity",
                    )
                )
            st.caption(
                "With three reads or more, each read is checked against the "
                "consensus where other reads cover it too: one that overlaps "
                "them by fewer bases, or is less identical, is left out."
            )
            strand_policy = "auto"
        st.caption(
            "Scoring: match +1, mismatch −1, gap −3 to open and −1 per base, ends "
            "free. When reads disagree, the better-quality base breaks a tie."
        )
        disagreement_min_quality = _worth_a_look_input(
            f"{_NEW_PREFIX}disagreement_min_quality",
            AssemblyConfig().disagreement_min_quality,
            with_reference=with_reference,
        )

    plan = (
        plan_with_references(
            reads=selected_reads,
            kept=kept,
            picked=picked,
            available=references,
            base_name=base_name.strip() or suggestion,
        )
        if with_reference
        else plan_without_reference(
            reads=selected_reads,
            kept=kept,
            base_name=base_name.strip() or suggestion,
            min_overlap=min_overlap_length,
        )
    )

    st.markdown("**What you'll get**")
    _plan_lines(plan, sample_of, by_name=group_by_name)
    for note in plan.notes:
        st.warning(note, icon=":material/info:")
    if plan.problem:
        st.warning(plan.problem)
    elif any(planned.engine_kind == "msa" for planned in plan.alignments):
        st.caption(_msa_aligner_caption())
    elif with_reference:
        st.caption(
            "Which reads fit which reference is a quick screen of shared 15-base "
            "words. The alignment then places each read only if it passes the rule "
            "under Advanced; reads that don't are listed with the alignment."
        )

    count = len(plan.alignments)
    footer = new_dialog_footer()
    save_col, cancel_col = footer.columns(2)
    with save_col:
        save_clicked = st.button(
            "Create alignment" if count <= 1 else f"Create {count} alignments",
            type="primary",
            width="stretch",
            disabled=plan.problem is not None or not count,
            key=f"{_NEW_PREFIX}create",
        )
    with cancel_col:
        cancel_clicked = st.button(
            "Cancel", width="stretch", key=f"{_NEW_PREFIX}cancel"
        )

    if cancel_clicked:
        _clear_new_dialog_state()
        st.rerun()

    if save_clicked and count:
        notice = apply_trim_choice(trim_choice, selected_reads)
        if notice is not None:
            st.session_state[_TRIM_NOTICE_KEY] = notice
        created = [
            create_alignment_definition(
                st.session_state,
                name=planned.name,
                source_filenames=planned.source_filenames,
                engine_kind=planned.engine_kind,
                assembly_config=AssemblyConfig(
                    min_overlap_length=min_overlap_length,
                    min_percent_identity=min_percent_identity,
                    disagreement_min_quality=disagreement_min_quality,
                ),
                reference_name=(
                    planned.reference.name if planned.reference is not None else None
                ),
                reference_text=(
                    planned.reference.reference_text
                    if planned.reference is not None
                    else None
                ),
                strand_policy=strand_policy,
                reference_circular=(
                    planned.reference is not None and planned.reference.circular
                ),
                group_by_name=group_by_name,
            )
            for planned in plan.alignments
        ]
        set_selected_alignment_id(st.session_state, created[0].alignment_id)
        if len(created) > 1:
            st.session_state[_NEW_CREATED_KEY] = [
                definition.alignment_id for definition in created
            ]
        _clear_new_dialog_state()
        st.rerun()


@st.dialog(
    "Edit alignment",
    width="large",
    on_dismiss="rerun",
)
def _edit_alignment_dialog(
    definition: AlignmentDefinition,
    *,
    record_names: tuple[str, ...],
    record_annotations_by_name: dict[str, str],
    existing_names: tuple[str, ...],
) -> None:
    stored_references = list_stored_references(st.session_state)
    key_suffix = definition.alignment_id
    alignment_name = st.text_input(
        "Name",
        value=definition.name,
        key=f"{_EDIT_NAME_WIDGET_KEY_PREFIX}.{key_suffix}",
    )
    selected_reads = cast(
        list[str],
        st.multiselect(
            "Reads",
            options=record_names,
            default=[
                name for name in definition.source_filenames if name in record_names
            ],
            format_func=lambda filename: record_annotations_by_name[filename],
            key=f"{_EDIT_READS_WIDGET_KEY_PREFIX}.{key_suffix}",
        ),
    )
    group_by_name = _grouping_choice(
        f"alignments.dialog.edit.group_by_name.{key_suffix}",
        value=definition.group_by_name,
    )
    with_reference = bool(
        st.radio(
            "Compare with",
            options=[True, False],
            index=0 if _reference_required(definition.engine_kind) else 1,
            format_func=lambda value: (
                "A reference"
                if value
                else "No reference: join two reads, or align three or more"
            ),
            horizontal=True,
            key=f"{_EDIT_MODE_WIDGET_KEY_PREFIX}.{key_suffix}",
        )
    )
    reference_selection = _render_reference_selection(
        engine_kind="reference_multi" if with_reference else "pairwise",
        stored_references=stored_references,
        reference_source_key=f"{_EDIT_REFERENCE_SOURCE_WIDGET_KEY_PREFIX}.{key_suffix}",
        existing_reference_id_key=(
            f"{_EDIT_EXISTING_REFERENCE_ID_WIDGET_KEY_PREFIX}.{key_suffix}"
        ),
        reference_input_mode_key=(
            f"{_EDIT_REFERENCE_INPUT_MODE_WIDGET_KEY_PREFIX}.{key_suffix}"
        ),
        reference_name_key=f"{_EDIT_REFERENCE_NAME_WIDGET_KEY_PREFIX}.{key_suffix}",
        reference_text_key=f"{_EDIT_REFERENCE_TEXT_WIDGET_KEY_PREFIX}.{key_suffix}",
        reference_upload_key=f"{_EDIT_REFERENCE_UPLOAD_WIDGET_KEY_PREFIX}.{key_suffix}",
        default_reference_name=definition.reference_name,
        default_reference_text=definition.reference_text,
    )
    reference_circular = False
    if with_reference and reference_selection.reference_text is not None:
        same_reference = _same_sequence(
            reference_selection.reference_text, definition.reference_text
        )
        reference_circular = st.checkbox(
            "Circular (a plasmid)",
            value=(
                definition.reference_circular
                if same_reference
                else reference_selection.circular
            ),
            help=_CIRCULAR_HELP,
            # A new key per reference, so another reference starts from its own.
            key=(
                f"{_EDIT_CIRCULAR_WIDGET_KEY_PREFIX}.{key_suffix}."
                f"{zlib.crc32(reference_selection.reference_text.encode()):08x}"
            ),
        )
    engine_kind = engine_for(len(selected_reads), with_reference=with_reference)

    config = definition.assembly_config
    with st.expander("Advanced"):
        identity_col, overlap_col = st.columns(2)
        with identity_col:
            min_percent_identity = float(
                st.number_input(
                    (
                        "Place a read when at least this % identical"
                        if with_reference
                        else "Minimum identity of the overlap (%)"
                    ),
                    min_value=0.0,
                    max_value=100.0,
                    step=1.0,
                    value=config.min_percent_identity,
                    key=f"{_EDIT_MIN_IDENTITY_WIDGET_KEY_PREFIX}.{key_suffix}",
                )
            )
        with overlap_col:
            min_overlap_length = int(
                st.number_input(
                    (
                        "over at least this many aligned bases"
                        if with_reference
                        else "Minimum overlap (bases)"
                    ),
                    min_value=1,
                    step=1,
                    value=config.min_overlap_length,
                    key=f"{_EDIT_MIN_OVERLAP_WIDGET_KEY_PREFIX}.{key_suffix}",
                )
            )
        if with_reference and (
            config.min_percent_identity < PLACEMENT_IDENTITY
            or config.min_overlap_length < PLACEMENT_OVERLAP
        ):
            st.caption(
                f"New alignments use {PLACEMENT_IDENTITY:.0f}% over "
                f"{PLACEMENT_OVERLAP} bases; this one was made with "
                f"{config.min_percent_identity:.0f}% over "
                f"{config.min_overlap_length}."
            )
        strand_policy = cast(
            StrandPolicy,
            st.radio(
                "Strand",
                options=["auto", "forward", "reverse_complement"],
                index=["auto", "forward", "reverse_complement"].index(
                    definition.strand_policy
                ),
                format_func=lambda value: {
                    "auto": "Auto (try both)",
                    "forward": "Forward only",
                    "reverse_complement": "Reverse only",
                }[value],
                horizontal=True,
                key=f"{_EDIT_STRAND_POLICY_WIDGET_KEY_PREFIX}.{key_suffix}",
                disabled=not with_reference,
            ),
        )
        disagreement_min_quality = _worth_a_look_input(
            f"{_EDIT_WORTH_A_LOOK_WIDGET_KEY_PREFIX}.{key_suffix}",
            config.disagreement_min_quality,
            with_reference=with_reference,
        )

    reference_valid = (not with_reference) or (
        reference_selection.is_valid
        and reference_selection.reference_name is not None
        and reference_selection.reference_text is not None
    )
    if engine_kind is None:
        st.warning(
            "Pick at least one read."
            if with_reference
            else "Without a reference, pick two reads or more."
        )
    elif not reference_valid:
        st.warning("Pick or add a reference.")
    else:
        st.caption(f"{_engine_label(engine_kind)}.")

    save_col, cancel_col = st.columns(2)
    with save_col:
        save_clicked = st.button(
            "Save changes",
            type="primary",
            width="stretch",
            disabled=engine_kind is None or not reference_valid,
            key=f"alignments.dialog.edit.save.{key_suffix}",
        )
    with cancel_col:
        cancel_clicked = st.button(
            "Cancel",
            width="stretch",
            key=f"alignments.dialog.edit.cancel.{key_suffix}",
        )

    if cancel_clicked:
        st.rerun()

    if save_clicked and engine_kind is not None:
        reference_name = reference_selection.reference_name
        reference_text = reference_selection.reference_text
        if with_reference:
            if reference_name is None or reference_text is None:
                st.warning("Pick or add a reference.")
                return
            if reference_selection.source_mode == "new":
                stored_reference = store_reference(
                    st.session_state,
                    name=reference_name,
                    reference_text=reference_text,
                    circular=reference_circular,
                )
                reference_name = stored_reference.name
                reference_text = stored_reference.reference_text
        else:
            reference_name = None
            reference_text = None

        update_alignment_definition(
            st.session_state,
            alignment_id=definition.alignment_id,
            name=alignment_name,
            source_filenames=selected_reads,
            engine_kind=engine_kind,
            assembly_config=replace(
                config,
                min_overlap_length=min_overlap_length,
                min_percent_identity=min_percent_identity,
                disagreement_min_quality=disagreement_min_quality,
            ),
            reference_name=reference_name,
            reference_text=reference_text,
            strand_policy=strand_policy,
            reference_circular=reference_circular,
            group_by_name=group_by_name,
        )
        st.rerun()


@st.dialog(
    "Delete alignment",
    width="small",
    on_dismiss="rerun",
)
def _delete_alignment_dialog(definition: AlignmentDefinition) -> None:
    st.warning(
        f"Delete the saved alignment '{definition.name}'? "
        "This removes only the saved definition, not the source samples."
    )

    confirm_col, cancel_col = st.columns(2)
    with confirm_col:
        confirm_clicked = st.button(
            "Delete",
            type="primary",
            use_container_width=True,
            key=f"alignments.dialog.delete.confirm.{definition.alignment_id}",
        )
    with cancel_col:
        cancel_clicked = st.button(
            "Cancel",
            use_container_width=True,
            key=f"alignments.dialog.delete.cancel.{definition.alignment_id}",
        )

    if cancel_clicked:
        st.rerun()

    if confirm_clicked:
        delete_alignment_definition(
            st.session_state,
            alignment_id=definition.alignment_id,
        )
        st.rerun()


parsed_batch = get_active_parsed_batch(st.session_state)
if parsed_batch is None:
    st.info("Add .ab1 files with + on the left to begin.")
    st.stop()

# Plain sequences (FASTA/GenBank) are references, not reads to align: they are
# offered under existing references instead of in the read lists.
parsed_records = {
    name: record
    for name, record in parsed_batch.parsed_records.items()
    if not is_sequence_only(record)
}
for sequence_record in parsed_batch.parsed_records.values():
    if is_sequence_only(sequence_record):
        store_reference(
            st.session_state,
            name=sequence_record.name,
            reference_text=f">{sequence_record.name}\n{sequence_record.sequence}",
            # A FASTA file doesn't say; GenBank and ApE files do.
            circular=(
                None
                if sequence_record.topology is None
                else sequence_record.topology == "circular"
            ),
        )
if not parsed_records:
    st.error("No trace reads could be parsed from this batch.")
    st.stop()

viewer_state = sync_viewer_session_state(
    st.session_state,
    batch_signature=parsed_batch.signature,
    # Sequences too, so that one picked in the Sequence Viewer stays picked.
    parsed_record_names=tuple(parsed_batch.parsed_records),
)
trim_state = viewer_state.trim_state
record_names = tuple(parsed_records.keys())
record_annotations = build_record_annotations(
    parsed_records.keys(),
    trim_state.trim_configs_by_record,
)
alignment_state = sync_alignment_session_state(
    st.session_state,
    batch_signature=parsed_batch.signature,
    parsed_record_names=record_names,
)
alignment_definitions_by_id = alignment_state.alignments_by_id

prepared_batch = prepare_batch_for_trim_state(
    parsed_batch,
    get_batch_trim_state(st.session_state),
)
if _settle_created(prepared_batch, alignment_definitions_by_id):
    alignment_state = sync_alignment_session_state(
        st.session_state,
        batch_signature=parsed_batch.signature,
        parsed_record_names=record_names,
    )
    alignment_definitions_by_id = alignment_state.alignments_by_id

if not alignment_definitions_by_id:
    # The first visit with these files opens New alignment, as Assembly does.
    if st.session_state.get(_AUTO_PROMPTED_SIGNATURE_KEY) != parsed_batch.signature:
        st.session_state[_AUTO_PROMPTED_SIGNATURE_KEY] = parsed_batch.signature
        _create_alignment_dialog(
            record_names=record_names, prepared_batch=prepared_batch
        )
    st.info(
        "No alignments yet. Pick reads and the references to place them on, or "
        "reads to align with each other without a reference."
    )
    if st.button("New alignment", type="primary"):
        _create_alignment_dialog(
            record_names=record_names, prepared_batch=prepared_batch
        )
    st.stop()

selected_alignment_id = alignment_state.selected_alignment_id
_focus = read_alignment_focus(st.session_state)
if _focus is not None and _focus["alignment_id"] in alignment_definitions_by_id:
    # Back from the Sequence Viewer: show the alignment the read was opened from.
    selected_alignment_id = _focus["alignment_id"]
    set_selected_alignment_id(st.session_state, selected_alignment_id)
    st.session_state.pop(_ALIGNMENT_SELECT_WIDGET_KEY, None)
elif _focus is not None:
    clear_alignment_focus(st.session_state)
select_options: list[str] = list(alignment_definitions_by_id)
select_index = (
    select_options.index(selected_alignment_id)
    if selected_alignment_id in alignment_definitions_by_id
    else 0
)

if st.session_state.get(_ALIGNMENT_SELECT_WIDGET_KEY) not in (
    None,
    selected_alignment_id,
):
    # The selection changed somewhere else (a new alignment, a deletion): the
    # picker follows it rather than switching back to what it showed before.
    st.session_state.pop(_ALIGNMENT_SELECT_WIDGET_KEY, None)

# One header row: the picker, New, Edit and Delete, then (from the result) a
# one-line summary and a ⋯ menu with the downloads, details and Classic chart.
alignment_header = st.container(
    horizontal=True, vertical_alignment="center", gap="small"
)
with alignment_header:
    selected_alignment_id = cast(
        str,
        st.selectbox(
            "Alignment",
            options=select_options,
            index=select_index,
            format_func=lambda alignment_id: _alignment_select_label(
                alignment_definitions_by_id,
                alignment_id,
            ),
            key=_ALIGNMENT_SELECT_WIDGET_KEY,
            on_change=_remember_picked_alignment,
            label_visibility="collapsed",
            width=460,
        ),
    )
set_selected_alignment_id(st.session_state, selected_alignment_id)

selected_definition = alignment_definitions_by_id[selected_alignment_id]
set_tab_title("Alignments", selected_definition.name)

with alignment_header:
    new_clicked = st.button("New", icon=":material/add:")
    edit_clicked = st.button("Edit", icon=":material/edit:")
    delete_clicked = st.button("Delete", icon=":material/delete:")

if new_clicked:
    _create_alignment_dialog(record_names=record_names, prepared_batch=prepared_batch)

if edit_clicked:
    _edit_alignment_dialog(
        selected_definition,
        record_names=record_names,
        record_annotations_by_name=record_annotations.display_labels_by_record,
        existing_names=tuple(
            definition.name
            for definition in alignment_definitions_by_id.values()
            if definition.alignment_id != selected_definition.alignment_id
        ),
    )

if delete_clicked:
    _delete_alignment_dialog(selected_definition)

# Only the selected alignment is rendered, so only it is computed (and cached).
if selected_definition.engine_kind == "msa":
    # MAFFT can take a while on a plate of reads (it is cached afterwards).
    with st.spinner(
        f"Aligning {len(selected_definition.source_filenames)} reads "
        f"{aligner_text(aligner_label(find_mafft()))}…"
    ):
        selected_computed_alignment = compute_saved_alignment_for_definition(
            prepared_batch,
            selected_definition,
        )
else:
    selected_computed_alignment = compute_saved_alignment_for_definition(
        prepared_batch,
        selected_definition,
    )

# Problems get a banner; an alignment that worked doesn't need one.
status_message = selected_computed_alignment.status_reason
if selected_computed_alignment.status == "rejected":
    st.warning(status_message or "Saved alignment did not pass the current filters.")
elif selected_computed_alignment.status == "not_implemented":
    st.info(status_message or "Saved alignment engine is not implemented yet.")
elif selected_computed_alignment.status != "ok":
    st.error(status_message or "Saved alignment definition could not be resolved.")

debug = False
if debug:
    summary: dict[str, object] = {
        "engine_kind": selected_definition.engine_kind,
        "members": list(selected_definition.source_filenames),
    }
    if _reference_required(selected_definition.engine_kind):
        summary["reference_name"] = selected_definition.reference_name
        summary["strand_policy"] = selected_definition.strand_policy
    st.write(summary)

theme_type = str(getattr(getattr(st.context, "theme", None), "type", "light"))
if selected_definition.engine_kind == "pairwise":
    _render_pairwise_result(
        computed_alignment=selected_computed_alignment,
        prepared_batch=prepared_batch,
        theme_type=theme_type,
        header=alignment_header,
    )
elif selected_definition.engine_kind == "msa":
    _render_msa_result(
        computed_alignment=selected_computed_alignment,
        prepared_batch=prepared_batch,
        theme_type=theme_type,
        header=alignment_header,
    )
elif selected_definition.engine_kind == "reference_single":
    _render_reference_single_result(
        computed_alignment=selected_computed_alignment,
        prepared_batch=prepared_batch,
        theme_type=theme_type,
        header=alignment_header,
    )
elif selected_definition.engine_kind == "reference_multi":
    _render_reference_multi_result(
        computed_alignment=selected_computed_alignment,
        prepared_batch=prepared_batch,
        theme_type=theme_type,
        header=alignment_header,
    )
else:
    st.error("Unsupported alignment engine.")
