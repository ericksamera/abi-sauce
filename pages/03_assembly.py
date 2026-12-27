from __future__ import annotations

from collections import Counter
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, replace
from functools import partial
from pathlib import Path
from typing import cast
from urllib.parse import quote

import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from streamlit.delta_generator import DeltaGenerator

from abi_sauce.alignment_planning import suggest_base_name
from abi_sauce.alignment_viewer_actions import (
    apply_open_read,
    apply_remove_read,
    apply_trim_read,
    render_removal_notice,
)
from abi_sauce.alignment_viewer_component import (
    read_open_read_request,
    render_alignment_viewer,
)
from abi_sauce.assembly_compare import (
    assembly_id_of,
    comparable,
    compared_members,
    format_compared_fasta,
)
from abi_sauce.assembly_exports import (
    format_assembly_alignment_fasta,
    reverse_complement_alignment_fasta,
)
from abi_sauce.assembly_planning import (
    AssemblyPlan,
    engine_for_reads,
    file_read_label,
    guess_samples,
    guess_samples_from_files,
    plan_assemblies,
)
from abi_sauce.assembly_presenters import (
    assembly_conflicts_to_rows,
    format_assembly_block,
)
from abi_sauce.assembly_state import (
    AssemblyDefinition,
    AssemblyEngineKind,
    create_assembly_definition,
    delete_assembly_definition,
    set_assembly_reverse_complement,
    set_export_selected_assembly_ids,
    set_selected_assembly_id,
    sync_assembly_session_state,
    update_assembly_definition,
)
from abi_sauce.assembly_trace_figure import build_assembly_trace_figure
from abi_sauce.assembly_types import (
    AssemblyConfig,
    AssemblyResult,
    MultiAssemblyResult,
)
from abi_sauce.batch_retrim import trial_trim_results
from abi_sauce.chromatogram import ChromatogramView, build_chromatogram_view
from abi_sauce.chromatogram_figure import build_chromatogram_figure
from abi_sauce.consensus_calling import DEFAULT_MIN_CONSENSUS_QUALITY, MIXED_CODES
from abi_sauce.exceptions import ExportError
from abi_sauce.export import to_fasta, to_fastq
from abi_sauce.models import SequenceRecord, is_sequence_only
from abi_sauce.number_text import percent_text
from abi_sauce.read_list_text import new_dialog_footer, reads_summary
from abi_sauce.read_navigation import clear_alignment_focus, read_alignment_focus
from abi_sauce.services.assembly_compute import ComputedAssembly
from abi_sauce.services.assembly_export import prepare_assembly_download
from abi_sauce.services.batch_trim import PreparedBatch
from abi_sauce.streamlit_cache import (
    COMPARE_VIEWER_ID,
    build_assembly_comparison,
    build_assembly_viewer_payload_for,
    build_cached_figure,
    build_prepared_batch_cache_key,
    build_selected_assembly_trace_view,
    compute_saved_assemblies_for_definitions,
    prepare_batch_for_trim_state,
)
from abi_sauce.tab_titles import set_tab_title
from abi_sauce.trim_choice_ui import (
    apply_trim_choice,
    current_trim_choice,
    render_trim_choice,
)
from abi_sauce.trim_state import build_record_annotations
from abi_sauce.trimming import TrimResult
from abi_sauce.upload_state import get_active_parsed_batch
from abi_sauce.viewer_state import (
    get_batch_trim_state,
    set_selected_record_name,
    sync_viewer_session_state,
)

_ASSEMBLY_SELECT_WIDGET_KEY = "assembly.selected_assembly_widget"
_SELECTED_CONFLICT_WIDGET_KEY = "assembly.selected_conflict"
_EXPORT_SELECTED_WIDGET_KEY = "assembly.export_selected_widget"
_EXPORT_CONCATENATE_WIDGET_KEY = "assembly.export_concatenate"
_EXPORT_INCLUDE_REJECTED_WIDGET_KEY = "assembly.export_include_rejected"
_EXPORT_INCLUDE_MANIFEST_WIDGET_KEY = "assembly.export_include_manifest"
_EXPORT_FILENAME_STEM_WIDGET_KEY = "assembly.export_filename_stem"
_ASSEMBLY_SIDEBAR_EXPORT_POPOVER_KEY = "assembly.sidebar.export_popover"
_ASSEMBLY_SIDEBAR_EXPORT_CONCATENATE_WIDGET_KEY = "assembly.sidebar.export_concatenate"
_ASSEMBLY_SIDEBAR_EXPORT_INCLUDE_MANIFEST_WIDGET_KEY = (
    "assembly.sidebar.export_include_manifest"
)
_ASSEMBLY_SIDEBAR_EXPORT_FILENAME_STEM_WIDGET_KEY = (
    "assembly.sidebar.export_filename_stem"
)
_AUTO_PROMPTED_SIGNATURE_KEY = "abi_sauce.assembly.auto_prompted_signature"

_NEW_PREFIX = "assembly.dialog.new."
_NEW_SUGGESTION_KEY = "assembly.new_assembly.name_suggestion"

_EDIT_NAME_WIDGET_KEY_PREFIX = "assembly.dialog.edit.name"
_EDIT_READS_WIDGET_KEY_PREFIX = "assembly.dialog.edit.reads"
_EDIT_PREFIX = "assembly.dialog.edit."
_EDIT_REVERSE_COMPLEMENT_WIDGET_KEY_PREFIX = "assembly.dialog.edit.reverse_complement"

_CLASSIC_CHART_KEY = "assembly.classic_chart"
_SHOW_TRIMMED_ENDS_KEY = "assembly.show_trimmed_ends"
_INCLUDE_TRIMMED_ENDS_KEY = "assembly.downloads.include_trimmed_ends"
_REVERSE_COMPLEMENT_KEY_PREFIX = "assembly.reverse_complement"
_VIEWER_KEY_PREFIX = "assembly.viewer"
_OPEN_READ_REQUEST_KEY = "assembly.open_read_request"
# Compare assemblies: shown instead of one assembly while open.
_COMPARE_OPEN_KEY = "assembly.compare.open"
_COMPARE_ASSEMBLIES_KEY = "assembly.compare.assemblies"
_COMPARE_SEQUENCES_KEY = "assembly.compare.sequences"
_COMPARE_VIEWER_KEY = "assembly.compare.viewer"
_TRIM_NOTICE_KEY = "assembly.trim_notice"
_REMOVE_NOTICE_KEY = "assembly.remove_notice"

_CONSENSUS_QUALITY_HELP = (
    "Each read votes for its base, or for a gap where it runs through a column "
    "another read has an extra base in, weighted by its quality. The consensus "
    "quality is the winner's summed quality less the runner-up's: two Q15 "
    "reads against one Q40 read give Q10. Below this the consensus says N. "
    "0 never calls N."
)
_CONSENSUS_CAPTION = (
    "The consensus weighs each read by its quality: low-quality bases count for "
    "little, and a single read's extra base is outvoted by the reads around it. "
    "A read's N or mixed-base call (W, K, R…) doesn't vote."
)
_DISAGREEMENT_HELP = (
    "The viewer steps through a column where the reads disagree when the reads "
    "against the consensus add up to this quality (Q20: one Q20 read, or two "
    "Q10 reads), and always where the consensus is N or a mixed base. The rest "
    "are outvoted by better reads, or only N and mixed-base calls, which don't "
    "vote: they are counted, and Everything lists them."
)
_MIXED_HELP = (
    "Where two bases both have real support, as when 16S gene copies differ, "
    "a culture is mixed, or a sample is heterozygous, call the IUPAC code of "
    "the two instead of picking one or saying N. With this on, a read's own "
    "mixed-base call votes half for each of its two bases."
)
_MIXED_CAPTION = (
    "Agreement is the top base's share of the quality-weighted vote. A mixed "
    "base is called below {agreement}% agreement when the other base is held "
    "by enough reads on both strands and adds up to Q{q} or more (the N "
    "threshold). A mixed base every read calls the same way (the taller peak "
    "each time) isn't seen."
)
_JOIN_CAPTION = (
    "A read joins when it overlaps by at least the minimum, at the minimum "
    "identity or better. With good bases only, identity counts the overlap's "
    "columns where both reads call Q{q} or better, when there are at least 20; "
    "so a read's weak tail can't make a true overlap look poor, nor a junk "
    "overlap look good. Two reads are joined to each other; with three or more, "
    "each is aligned to the longest read. Scoring: match +1, mismatch −1, gap "
    "−3 to open and −1 per base, ends free."
)
_TRIM_ENDS_CAPTION = (
    "From each end, the consensus is trimmed up to the first run of good bases "
    "in a row. The trimmed ends stay in the viewer, greyed, and can be "
    "downloaded too; positions count the whole consensus."
)
_TRIM_TIP = (
    ":material/lightbulb: Tip: with the consensus ends trimmed (Advanced), "
    "**No trimming** usually gets the most sequence through: the reads' weaker "
    "ends still help join them and back each other up, and the consensus is "
    "trimmed where it stays weak."
)
# New assemblies' joining rule: in simulated 16S walks this joined every true
# overlap at the ends of 900 bp reads and none of the reads 100 bp apart.
_NEW_MIN_OVERLAP = 30
_NEW_MIN_IDENTITY = 80.0
_NEW_IDENTITY_MIN_QUALITY = 20

_ALIGNED_TRACE_ROW_HEIGHT_PX = 84
_ALIGNED_TRACE_BASE_HEIGHT_PX = 72
_ALIGNED_TRACE_MIN_HEIGHT_PX = 240
_ALIGNED_TRACE_VISIBLE_COLUMNS = 150

st.set_page_config(page_title="Assembly", layout="wide")

# "Open in Sequence Viewer" from the alignment viewer: show that read there. The
# viewer's callback has stored where it came from (abi_sauce.read_navigation).
_open_read = st.session_state.pop(_OPEN_READ_REQUEST_KEY, None)
if isinstance(_open_read, str):
    set_selected_record_name(st.session_state, _open_read)
    st.switch_page("pages/01_sequence_viewer.py")

_trim_notice = st.session_state.pop(_TRIM_NOTICE_KEY, None)
if isinstance(_trim_notice, str):
    st.toast(_trim_notice, icon=":material/content_cut:")


def _average_base_spacing(view: ChromatogramView) -> float:
    steps = [
        float(right.position - left.position)
        for left, right in zip(view.base_calls, view.base_calls[1:])
        if right.position > left.position
    ]
    if steps:
        return sum(steps) / len(steps)
    return 10.0


def _centered_x_range(
    view: ChromatogramView,
    *,
    center: float,
    visible_bases: int = 25,
) -> list[float]:
    half_window = _average_base_spacing(view) * visible_bases
    left = max(0.0, center - half_window)
    right = min(float(max(view.trace_length - 1, 0)), center + half_window)
    if right <= left:
        right = min(float(max(view.trace_length - 1, 0)), left + max(half_window, 1.0))
    return [left, right]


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


def _conflict_option_label(conflict_row: dict[str, object]) -> str:
    return (
        f"col {conflict_row['column']} | "
        f"{conflict_row['left_base']}>{conflict_row['right_base']} | "
        f"{conflict_row['resolution']}"
    )


def _assembly_select_label(
    assembly_definitions_by_id: dict[str, AssemblyDefinition],
    assembly_id: str,
) -> str:
    definition = assembly_definitions_by_id[assembly_id]
    return definition.name


def _engine_label(engine_kind: AssemblyEngineKind) -> str:
    return "Two reads joined" if engine_kind == "pairwise" else "Reads on the longest"


def _remember_picked_assembly() -> None:
    """Store the assembly picked in the selectbox before the page reruns."""
    picked = st.session_state.get(_ASSEMBLY_SELECT_WIDGET_KEY)
    if isinstance(picked, str):
        set_selected_assembly_id(st.session_state, picked)


def _kept_sequences(
    trim_results: Mapping[str, TrimResult], record_names: tuple[str, ...]
) -> dict[str, str]:
    return {
        name: (trim_results[name].record.sequence if name in trim_results else "")
        for name in record_names
    }


def _mean_quality(trim_results: Mapping[str, TrimResult], name: str) -> float | None:
    result = trim_results.get(name)
    qualities = result.record.qualities if result is not None else None
    if not qualities or not any(qualities):
        return None
    return sum(qualities) / len(qualities)


def _assembly_summary_rows(
    computed_assemblies: dict[str, ComputedAssembly],
    *,
    export_selected_ids: frozenset[str],
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for assembly_id, computed_assembly in computed_assemblies.items():
        result = computed_assembly.result
        rows.append(
            {
                "assembly": computed_assembly.definition.name,
                "engine_kind": computed_assembly.definition.engine_kind,
                "members": ", ".join(computed_assembly.definition.source_filenames),
                "selected_for_export": assembly_id in export_selected_ids,
                "status": computed_assembly.status,
                "status_reason": computed_assembly.status_reason,
                "right_orientation": (
                    None
                    if result is None or isinstance(result, MultiAssemblyResult)
                    else result.chosen_right_orientation.replace("_", "-")
                ),
                "overlap_length": (
                    None
                    if result is None or isinstance(result, MultiAssemblyResult)
                    else result.overlap_length
                ),
                "percent_identity": (
                    None
                    if result is None or isinstance(result, MultiAssemblyResult)
                    else result.percent_identity
                ),
                "included_members": (
                    None
                    if not isinstance(result, MultiAssemblyResult)
                    else result.included_member_count
                ),
                "conflict_count": None if result is None else result.conflict_count,
            }
        )
    return rows


def _multi_alignment_rows(result: MultiAssemblyResult) -> list[dict[str, object]]:
    members_by_index = {
        member.member_index: member for member in result.members if member.included
    }
    return [
        {
            "member": f"read {member_index + 1}",
            "display_name": members_by_index[member_index].display_name,
            "filename": members_by_index[member_index].source_filename,
            "is_seed": members_by_index[member_index].is_seed,
            "aligned_sequence": aligned_sequence,
        }
        for member_index, aligned_sequence in zip(
            result.included_member_indices,
            result.aligned_member_sequences,
            strict=True,
        )
    ]


def _strand_arrow(strand: str) -> str:
    return "←" if strand == "reverse_complement" else "→"


def _read_name(prepared_batch: PreparedBatch, filename: str) -> str:
    record = prepared_batch.parsed_records.get(filename)
    return (record.name.strip() if record is not None else "") or Path(filename).stem


def _render_problems(computed_assembly: ComputedAssembly) -> None:
    """Banners only for what went wrong: reads left out, or nothing joined.
    What was joined goes in the header's summary line."""
    result = computed_assembly.result
    if computed_assembly.status == "ok" and isinstance(result, MultiAssemblyResult):
        left_out = [member for member in result.members if not member.included]
        if left_out:
            st.warning(
                "Left out: "
                + "; ".join(
                    f"{member.display_name} ({member.inclusion_reason})"
                    for member in left_out
                )
                + ". Every read is aligned to the longest one, "
                f"{next((m.display_name for m in result.members if m.is_seed), '')}; "
                "a read that doesn't overlap it is left out.",
                icon=":material/link_off:",
            )
    elif computed_assembly.status == "rejected":
        st.warning(
            "Not joined: "
            + (computed_assembly.status_reason or "the reads didn't pass the filters")
            + ". Edit the assembly to change its reads or thresholds.",
            icon=":material/link_off:",
        )
    elif computed_assembly.status == "not_implemented":
        st.info(computed_assembly.status_reason or "Not available yet.")
    elif computed_assembly.status != "ok":
        st.error(
            computed_assembly.status_reason
            or "This assembly could not be computed from the current reads."
        )


def _assembly_summary(computed_assembly: ComputedAssembly) -> str:
    """One line for the header: what was joined, and the consensus."""
    result = computed_assembly.result
    consensus = computed_assembly.consensus_record
    parts: list[str] = []
    if computed_assembly.status == "ok" and isinstance(result, MultiAssemblyResult):
        parts.append(
            f"{result.included_member_count} of {len(result.members)} reads joined"
        )
    elif computed_assembly.status == "ok" and isinstance(result, AssemblyResult):
        parts.append(
            f"2 reads joined, overlapping {result.overlap_length:,} bp at "
            f"{percent_text(result.percent_identity)} identity"
        )
    elif computed_assembly.status == "rejected":
        parts.append("not joined")
    else:
        return ""
    if consensus is not None and consensus.sequence:
        parts.append(_consensus_summary(computed_assembly, len(consensus.sequence)))
        text = consensus.sequence.upper()
        unresolved = text.count("N")
        if unresolved:
            parts.append(f"{unresolved:,} N")
        codes = sorted({code for code in text if code in MIXED_CODES})
        mixed = sum(text.count(code) for code in codes)
        if mixed:
            parts.append(
                f"{mixed:,} mixed base{'' if mixed == 1 else 's'} ({', '.join(codes)})"
            )
    if computed_assembly.definition.reverse_complement:
        parts.append("reverse-complemented")
    return " · ".join(parts)


def _summary_help(
    computed_assembly: ComputedAssembly, prepared_batch: PreparedBatch
) -> str:
    """The summary's tooltip: the strand, the trimmed ends and what N means."""
    parts = [
        _orientation_text(computed_assembly, prepared_batch),
        _trimmed_ends_text(computed_assembly),
    ]
    consensus = computed_assembly.consensus_record
    if consensus is not None and "N" in consensus.sequence.upper():
        parts.append("N: the reads disagree there and no base leads by enough quality.")
    return "\n\n".join(part for part in parts if part)


def _consensus_summary(computed_assembly: ComputedAssembly, length: int) -> str:
    """The consensus length, and what its ends lost to trimming."""
    positions = computed_assembly.kept_positions
    if positions is None:
        return f"consensus {length:,} bp"
    return (
        f"consensus {length:,} bp kept (positions {positions[0]:,}–"
        f"{positions[1]:,})"
    )


def _member_rows(
    computed_assembly: ComputedAssembly, prepared_batch: PreparedBatch
) -> list[dict[str, object]]:
    """One row per read: its strand, length, overlap and whether it was joined."""
    result = computed_assembly.result
    if isinstance(result, MultiAssemblyResult):
        return [
            {
                "read": member.display_name,
                "file": member.source_filename,
                "strand": _strand_arrow(member.chosen_orientation),
                "kept (bp)": member.trimmed_length,
                "overlap (bp)": None if member.is_seed else member.overlap_length,
                "identity (%)": (
                    None
                    if member.is_seed or member.percent_identity is None
                    else round(member.percent_identity, 1)
                ),
                "status": (
                    "the longest: others are aligned to it"
                    if member.is_seed
                    else (
                        "joined"
                        if member.included
                        else f"left out: {member.inclusion_reason}"
                    )
                ),
            }
            for member in result.members
        ]
    filenames = computed_assembly.definition.source_filenames
    joined = computed_assembly.status == "ok"
    strands = (
        ("forward", result.chosen_right_orientation)
        if isinstance(result, AssemblyResult)
        else ("forward", "forward")
    )
    return [
        {
            "read": _read_name(prepared_batch, filename),
            "file": filename,
            "strand": _strand_arrow(strand),
            "kept (bp)": (
                prepared_batch.trim_results[filename].trimmed_length
                if filename in prepared_batch.trim_results
                else None
            ),
            "status": "joined" if joined else "not joined",
        }
        for filename, strand in zip(filenames, strands, strict=False)
    ]


def _reads_table(member_rows: Sequence[Mapping[str, object]]) -> dict[str, object]:
    """The reads, as a tab of the viewer's bottom pane: each row linked to its
    read there by file name."""

    def cell(value: object) -> str:
        if value is None:
            return ""
        if isinstance(value, float):
            return f"{value:.1f}"
        if isinstance(value, int):
            return f"{value:,}"
        return str(value)

    columns = (
        ("read", "Read", False),
        ("file", "File", False),
        ("strand", "Strand", False),
        ("kept (bp)", "Kept (bp)", True),
        ("overlap (bp)", "Overlap (bp)", True),
        ("identity (%)", "Identity (%)", True),
        ("status", "Status", False),
    )
    shown = [
        column for column in columns if any(column[0] in row for row in member_rows)
    ]
    return {
        "id": "reads",
        "label": "Reads",
        "columns": [
            {"label": label, "numeric": numeric} for _key, label, numeric in shown
        ],
        "rows": [
            {
                "source": str(row.get("file", "")),
                "cells": [cell(row.get(key)) for key, _label, _numeric in shown],
                "muted": str(row.get("status", "")).startswith(("left out", "not ")),
            }
            for row in member_rows
        ],
    }


def _render_assembly_section(
    *,
    computed_assembly: ComputedAssembly,
    prepared_batch: PreparedBatch,
    render_classic: Callable[[], None],
    use_classic_chart: bool,
    show_trimmed_ends: bool,
    member_rows: Sequence[Mapping[str, object]],
) -> None:
    """The alignment viewer, filling the window with the reads as a tab under
    it; or the previous Plotly chart with the reads below."""
    definition = computed_assembly.definition
    render_removal_notice(_REMOVE_NOTICE_KEY, definition.assembly_id)
    if use_classic_chart:
        if computed_assembly.flipped:
            st.caption(
                "The classic chart shows the assembly as built, not "
                "reverse-complemented."
            )
        render_classic()
        st.dataframe(list(member_rows), hide_index=True, width="stretch")
        return
    payload = build_assembly_viewer_payload_for(
        computed_assembly, prepared_batch, show_trimmed_ends=show_trimmed_ends
    )
    if payload is None:
        st.warning("The alignment viewer is unavailable for this assembly.")
        return
    viewer_key = f"{_VIEWER_KEY_PREFIX}.{definition.assembly_id}"
    # Back from the Sequence Viewer: select and centre the column the read was
    # opened at (once; the viewer ignores a focus it has already applied).
    focus = read_alignment_focus(st.session_state)
    if focus is not None and focus["alignment_id"] != definition.assembly_id:
        focus = None
    render_alignment_viewer(
        payload,
        key=viewer_key,
        on_open_read=partial(
            apply_open_read,
            viewer_key,
            item_id=definition.assembly_id,
            item_name=definition.name,
            page="assembly",
            request_key=_OPEN_READ_REQUEST_KEY,
        ),
        on_trim_read=partial(apply_trim_read, viewer_key, notice_key=_TRIM_NOTICE_KEY),
        focus=focus,
        panes=True,
        tables=[_reads_table(member_rows)],
        on_remove_read=partial(
            apply_remove_read,
            viewer_key,
            page="assembly",
            item_id=definition.assembly_id,
            notice_key=_REMOVE_NOTICE_KEY,
            labels={row["source"]: row["name"] for row in payload["rows"]},
            display_strands={row["source"]: row["strand"] for row in payload["rows"]},
        ),
        remove={
            "label": "Remove from assembly",
            "note": "rebuilds the consensus",
            "min_reads": 2,
        },
    )
    if focus is not None:
        clear_alignment_focus(st.session_state)


def _store_reverse_complement(assembly_id: str, widget_key: str) -> None:
    set_assembly_reverse_complement(
        st.session_state,
        assembly_id=assembly_id,
        reverse_complement=bool(st.session_state.get(widget_key)),
    )


def _orientation_text(
    computed_assembly: ComputedAssembly, prepared_batch: PreparedBatch
) -> str:
    """Which strand the assembly reads on, by its first read."""
    definition = computed_assembly.definition
    if not definition.source_filenames:
        return ""
    first = _read_name(prepared_batch, definition.source_filenames[0])
    if definition.reverse_complement:
        return (
            f"Reverse-complemented: on the other strand from {first}, its first read."
        )
    return f"On the strand of {first}, its first read."


def _trimmed_ends_text(computed_assembly: ComputedAssembly) -> str:
    positions = computed_assembly.kept_positions
    if positions is None:
        return ""
    before, after = computed_assembly.trimmed_bases
    trimmed = " and ".join(
        part
        for part in (
            f"{before:,} at the start" if before else "",
            f"{after:,} at the end" if after else "",
        )
        if part
    )
    return (
        "Its consensus ends are trimmed where they stay weak"
        + (f" ({trimmed})" if trimmed else "")
        + f"; the kept consensus, and its FASTA, starts at position {positions[0]:,}."
    )


@dataclass(frozen=True, slots=True)
class _Download:
    label: str
    data: str
    file_name: str
    disabled: bool = False
    help: str | None = None


# A tab of the details dialog: its label and what draws it.
_DetailsTab = tuple[str, Callable[[], object]]


@st.dialog("Details", width="large")
def _details_dialog(name: str, tabs: Sequence[_DetailsTab]) -> None:
    """The consensus and the column tables that used to sit under the viewer."""
    st.caption(name)
    for tab, (_label, render) in zip(
        st.tabs([label for label, _render in tabs]), tabs, strict=True
    ):
        with tab:
            render()


def _consensus_tools(
    computed_assembly: ComputedAssembly,
) -> tuple[list[_Download], list[_DetailsTab]]:
    """The consensus downloads (with or without its trimmed ends, from the
    checkbox drawn here) and the details dialog's tabs."""
    result = computed_assembly.result
    consensus_record = computed_assembly.consensus_record
    if result is None or consensus_record is None or not consensus_record.sequence:
        return [], []
    full_record = computed_assembly.full_consensus_record
    trimmed_length = (
        0
        if full_record is None
        else len(full_record.sequence) - len(consensus_record.sequence)
    )
    if (
        full_record is not None
        and trimmed_length > 0
        and st.checkbox(
            f"Include the trimmed ends ({trimmed_length:,} bp)",
            key=_INCLUDE_TRIMMED_ENDS_KEY,
            help="Download the whole consensus, weak ends and all.",
        )
    ):
        consensus_record = full_record
    consensus_fasta = to_fasta(consensus_record, line_width=None)
    alignment_fasta = format_assembly_alignment_fasta(
        result,
        consensus_name=consensus_record.name,
    )
    if computed_assembly.flipped:
        alignment_fasta = reverse_complement_alignment_fasta(alignment_fasta)
    downloads = [
        _Download("Consensus FASTA", consensus_fasta, f"{consensus_record.name}.fasta"),
        _Download(
            "Consensus FASTQ",
            (
                to_fastq(consensus_record)
                if consensus_record.qualities is not None
                else ""
            ),
            f"{consensus_record.name}.fastq",
            disabled=consensus_record.qualities is None,
            help="With each base's consensus quality (Phred+33).",
        ),
        _Download(
            "Alignment FASTA", alignment_fasta, f"{consensus_record.name}.msa.fasta"
        ),
    ]
    details: list[_DetailsTab] = [
        ("Consensus", partial(st.code, consensus_fasta, wrap_lines=True))
    ]
    if isinstance(result, MultiAssemblyResult) and result.columns:
        if result.aligned_member_sequences:
            details.append(
                (
                    "Gapped reads",
                    partial(
                        st.dataframe,
                        _multi_alignment_rows(result),
                        hide_index=True,
                        width="stretch",
                    ),
                )
            )
        details.append(
            (
                "Consensus columns",
                partial(
                    st.dataframe,
                    [
                        {
                            "column": column.column_index,
                            "consensus_base": column.consensus_base,
                            "resolution": column.resolution,
                            "support_counts": ", ".join(
                                f"{base}:{count}"
                                for base, count in column.support_counts
                            ),
                            "non_gap_members": column.non_gap_member_count,
                            "gap_members": column.gap_member_count,
                        }
                        for column in result.columns
                    ],
                    hide_index=True,
                    width="stretch",
                ),
            )
        )
    return downloads, details


def _render_header_tools(
    header: DeltaGenerator,
    *,
    computed_assembly: ComputedAssembly,
    prepared_batch: PreparedBatch,
    computed_assemblies: dict[str, ComputedAssembly],
    export_selected_ids: frozenset[str],
) -> tuple[bool, bool]:
    """The rest of the header row: a one-line summary, then a ⋯ menu with this
    assembly's downloads and details, its view switches, and the exports of
    every assembly. Returns (Classic chart, Show trimmed ends)."""
    definition = computed_assembly.definition
    with header:
        # The summary takes the room left in the row (and wraps inside it on a
        # narrow window), which keeps the ⋯ menu at the row's end.
        summary = _assembly_summary(computed_assembly)
        if summary:
            with st.container(width="stretch"):
                st.caption(
                    summary,
                    help=_summary_help(computed_assembly, prepared_batch) or None,
                )
        else:
            st.space("stretch")
        with st.popover(
            "",
            icon=":material/more_vert:",
            help="Downloads, details, view switches and every assembly's export",
        ):
            downloads, details = _consensus_tools(computed_assembly)
            for download in downloads:
                st.download_button(
                    download.label,
                    data=download.data,
                    file_name=download.file_name,
                    mime="text/plain",
                    icon=":material/download:",
                    on_click="ignore",
                    width="stretch",
                    disabled=download.disabled,
                    help=download.help,
                )
            open_details = bool(details) and st.button(
                "Details…",
                icon=":material/table_view:",
                help=", ".join(label for label, _render in details),
                width="stretch",
            )
            st.divider()
            flip_key = f"{_REVERSE_COMPLEMENT_KEY_PREFIX}.{definition.assembly_id}"
            # Follow the saved setting (a dialog may have changed it).
            st.session_state[flip_key] = definition.reverse_complement
            st.toggle(
                "Reverse-complement",
                key=flip_key,
                on_change=_store_reverse_complement,
                args=(definition.assembly_id, flip_key),
                help=(
                    "Show and export the whole assembly reverse-complemented: the "
                    "consensus, its FASTA and FASTQ, the alignment FASTA and the "
                    "reads. Saved with the assembly."
                ),
            )
            show_trimmed_ends = True
            if computed_assembly.kept is not None and not st.session_state.get(
                _CLASSIC_CHART_KEY, False
            ):
                show_trimmed_ends = st.toggle(
                    "Show trimmed ends",
                    value=True,
                    key=_SHOW_TRIMMED_ENDS_KEY,
                    help=(
                        "Greyed, outside the amber lines. Off shows only the kept "
                        "consensus; positions still count the whole consensus."
                    ),
                )
            use_classic_chart = st.toggle(
                "Classic chart",
                key=_CLASSIC_CHART_KEY,
                help="Show the previous Plotly chart instead of the alignment viewer.",
            )
            st.divider()
            export_all = st.button(
                "Export all assemblies…",
                icon=":material/download:",
                help="Every accepted assembly's consensus, as one FASTA or a ZIP.",
                width="stretch",
            )
            comparable_count = sum(
                comparable(computed) for computed in computed_assemblies.values()
            )
            compare = st.button(
                "Compare assemblies…",
                icon=":material/account_tree:",
                help=(
                    "Align the assemblies' consensus sequences with each other: "
                    "a tree, an identity matrix and where they differ."
                    if comparable_count >= 2
                    else "Needs two assemblies with a consensus."
                ),
                width="stretch",
                disabled=comparable_count < 2,
            )
            _render_blast_all(computed_assemblies, export_selected_ids)
    if open_details:
        _details_dialog(definition.name, details)
    elif export_all:
        _export_dialog(computed_assemblies, export_selected_ids)
    elif compare:
        st.session_state[_COMPARE_OPEN_KEY] = True
        st.rerun()
    return bool(use_classic_chart), bool(show_trimmed_ends)


def _effective_export_selected_ids(
    assembly_definitions_by_id: dict[str, AssemblyDefinition],
    export_selected_ids: frozenset[str],
) -> frozenset[str]:
    return frozenset(assembly_definitions_by_id)


def _build_assembly_blast_url(
    computed_assemblies: dict[str, ComputedAssembly],
    *,
    selected_ids: frozenset[str],
) -> str | None:
    download_artifact = prepare_assembly_download(
        computed_assemblies,
        selected_ids=selected_ids,
        concatenate_batch=True,
        filename_stem="abi-sauce-assemblies",
        require_accepted=True,
        include_manifest=False,
        fasta_line_width=None,
    )
    if not download_artifact.is_downloadable or not isinstance(
        download_artifact.data, str
    ):
        return None

    query_text = download_artifact.data.strip()
    if not query_text:
        return None

    return (
        "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
        "?PROGRAM=blastn"
        "&PAGE_TYPE=BlastSearch"
        "&LINK_LOC=blasthome"
        f"&QUERY={quote(query_text, safe='')}"
    )


def _sync_export_selection(
    *,
    assembly_definitions_by_id: dict[str, AssemblyDefinition],
    export_selected_ids: frozenset[str],
) -> frozenset[str]:
    """Every saved assembly is exported (the selection is kept in step)."""
    effective_export_selected_ids = _effective_export_selected_ids(
        assembly_definitions_by_id,
        export_selected_ids,
    )
    if effective_export_selected_ids != export_selected_ids:
        set_export_selected_assembly_ids(
            st.session_state,
            effective_export_selected_ids,
        )
    return effective_export_selected_ids


@st.dialog("Export assemblies")
def _export_dialog(
    computed_assemblies: dict[str, ComputedAssembly],
    selected_ids: frozenset[str],
) -> None:
    """Every accepted assembly's consensus: one FASTA, or a ZIP of files."""
    st.caption("Exports all accepted saved assemblies from the current batch.")
    concatenate_batch = st.checkbox(
        "All in one FASTA file",
        value=True,
        key=_ASSEMBLY_SIDEBAR_EXPORT_CONCATENATE_WIDGET_KEY,
    )
    if not concatenate_batch:
        st.caption("Individual consensus records will be bundled into a ZIP archive.")
    include_manifest = st.checkbox(
        "Include manifest.json in ZIP export",
        value=True,
        key=_ASSEMBLY_SIDEBAR_EXPORT_INCLUDE_MANIFEST_WIDGET_KEY,
        disabled=concatenate_batch,
    )
    filename_stem = st.text_input(
        "File name",
        value="abi-sauce-assemblies",
        key=_ASSEMBLY_SIDEBAR_EXPORT_FILENAME_STEM_WIDGET_KEY,
    )
    try:
        download_artifact = prepare_assembly_download(
            computed_assemblies,
            selected_ids=selected_ids,
            concatenate_batch=bool(concatenate_batch),
            filename_stem=filename_stem,
            require_accepted=True,
            include_manifest=bool(include_manifest),
            fasta_line_width=None,
        )
    except ExportError as exc:
        st.warning(str(exc))
        return
    st.caption(
        f"{len(download_artifact.eligible_records)} exportable consensus "
        f"record(s) · {len(download_artifact.ineligible_reasons)} excluded"
    )
    if download_artifact.ineligible_reasons:
        with st.expander("Excluded from current export"):
            for assembly_name, reasons in download_artifact.ineligible_reasons:
                st.warning(f"{assembly_name}: {', '.join(reasons)}")
    if not download_artifact.is_downloadable:
        st.warning("No saved assemblies are eligible for this export selection.")
        return
    st.download_button(
        "Download",
        data=download_artifact.data,
        file_name=download_artifact.filename,
        mime=download_artifact.mime,
        key="assembly.export_dialog.download",
        icon=":material/download:",
        on_click="ignore",
        type="primary",
    )


def _render_blast_all(
    computed_assemblies: dict[str, ComputedAssembly],
    selected_ids: frozenset[str],
) -> None:
    """BLAST every accepted assembly's consensus, or say why not."""
    blast_url = _build_assembly_blast_url(
        computed_assemblies,
        selected_ids=selected_ids,
    )
    if blast_url is None or len(blast_url) > 60_000:
        st.button(
            "BLAST all assemblies",
            icon=":material/rocket_launch:",
            disabled=True,
            width="stretch",
            help=(
                "No accepted assembly consensus sequences to BLAST."
                if blast_url is None
                else "Too many for a reliable BLAST link: export them and "
                "upload the FASTA to BLAST instead."
            ),
        )
        return
    st.link_button(
        "BLAST all assemblies",
        blast_url,
        width="stretch",
        icon=":material/rocket_launch:",
        help="Opens NCBI BLAST with every accepted assembly's consensus.",
    )


def _read_labels(
    prepared_batch: PreparedBatch,
    record_names: tuple[str, ...],
    *,
    from_files: bool,
) -> dict[str, str]:
    """Each read's short name, or its file name when two reads share one.

    From file names: the name without its run date, time and well
    (Sample-12_27-F_KitA); otherwise the ABI sample name.
    """
    names = {
        name: (
            file_read_label(name)
            if from_files
            else prepared_batch.parsed_records[name].name.strip() or Path(name).stem
        )
        for name in record_names
    }
    counts = Counter(names.values())
    return {
        name: label if counts[label] == 1 else Path(name).stem
        for name, label in names.items()
    }


def _plan_lines(plan: AssemblyPlan, label_of: dict[str, str]) -> None:
    for planned in plan.assemblies:
        reads = ", ".join(label_of[name] for name in planned.source_filenames)
        if planned.engine_kind == "pairwise":
            how = f"2 reads joined ({reads})"
        else:
            how = (
                f"{len(planned.source_filenames)} reads ({reads}), each aligned to "
                f"the longest, {label_of[planned.anchor]}"
            )
        lines = [f"- **{planned.name}**: {how}"]
        for name in planned.apart:
            other = (
                "the other read"
                if planned.engine_kind == "pairwise"
                else label_of[planned.anchor]
            )
            lines.append(
                f"    - :orange[{label_of[name]} doesn't seem to overlap {other}, "
                "so it will likely be left out]"
            )
        st.markdown("\n".join(lines))
    if plan.left_out:
        count = len(plan.left_out)
        with st.expander(
            f"Not assembled: {count} read{'' if count == 1 else 's'}",
            expanded=count <= 4,
        ):
            st.markdown(
                "\n".join(
                    f"- {label_of.get(item.source_filename, item.source_filename)}: "
                    f"{item.reason}"
                    for item in plan.left_out
                )
            )


def _advanced_settings(
    key: Callable[[str], str], config: AssemblyConfig, *, wide: bool
) -> AssemblyConfig:
    """Joining reads, the consensus and its ends; returns ``config`` changed."""

    def columns(count: int) -> list[DeltaGenerator]:
        if wide:
            return list(st.columns(count, vertical_alignment="bottom"))
        return [st.container() for _ in range(count)]

    st.markdown("**Joining reads**")
    overlap_col, identity_col, good_col = columns(3)
    with overlap_col:
        min_overlap_length = int(
            st.number_input(
                "Minimum overlap (bases)",
                min_value=1,
                step=1,
                value=config.min_overlap_length,
                key=key("overlap"),
            )
        )
    with identity_col:
        min_percent_identity = float(
            st.number_input(
                "Minimum identity of the overlap (%)",
                min_value=0.0,
                max_value=100.0,
                step=1.0,
                value=config.min_percent_identity,
                key=key("identity"),
            )
        )
    with good_col:
        good_only = st.checkbox(
            "Count identity over good bases only",
            value=config.identity_min_quality > 0,
            key=key("identity_good_only"),
        )
        identity_min_quality = int(
            st.number_input(
                "Good base: Q at least",
                min_value=1,
                max_value=60,
                step=5,
                value=config.identity_min_quality or 20,
                key=key("identity_min_quality"),
                disabled=not good_only,
            )
        )
    st.caption(_JOIN_CAPTION.format(q=identity_min_quality))

    st.markdown("**Consensus**")
    quality_col, listing_col = columns(2)
    with quality_col:
        min_consensus_quality = int(
            st.number_input(
                "Call N below consensus Q",
                min_value=0,
                max_value=90,
                step=5,
                value=config.min_consensus_quality,
                key=key("min_consensus_quality"),
                help=_CONSENSUS_QUALITY_HELP,
            )
        )
    with listing_col:
        disagreement_min_quality = int(
            st.number_input(
                "Worth a look when the reads against add up to Q",
                min_value=0,
                max_value=200,
                step=5,
                value=config.disagreement_min_quality,
                key=key("disagreement_min_quality"),
                help=_DISAGREEMENT_HELP,
            )
        )
    st.caption(_CONSENSUS_CAPTION)
    call_mixed = st.checkbox(
        "Call mixed bases (R, Y, S, W, K, M)",
        value=config.call_mixed_bases,
        key=key("call_mixed_bases"),
        help=_MIXED_HELP,
    )
    agreement_col, mixed_reads_col = columns(2)
    with agreement_col:
        mixed_agreement = float(
            st.number_input(
                "where the reads agree less than (%) on one base",
                min_value=50.0,
                max_value=99.0,
                step=5.0,
                value=float(config.mixed_agreement),
                key=key("mixed_agreement"),
                disabled=not call_mixed,
            )
        )
    with mixed_reads_col:
        mixed_min_reads = int(
            st.number_input(
                "and the other base is in at least (reads, both strands)",
                min_value=2,
                max_value=20,
                step=1,
                value=config.mixed_min_reads,
                key=key("mixed_min_reads"),
                disabled=not call_mixed,
            )
        )
    st.caption(
        _MIXED_CAPTION.format(q=min_consensus_quality, agreement=f"{mixed_agreement:g}")
    )

    st.markdown("**Consensus ends**")
    trim_col, run_col, trim_q_col = columns(3)
    with trim_col:
        trim_ends = st.checkbox(
            "Trim the consensus ends",
            value=config.consensus_trim_run > 0,
            key=key("trim_ends"),
        )
    with run_col:
        trim_run = int(
            st.number_input(
                "Good bases in a row",
                min_value=1,
                max_value=200,
                step=5,
                value=config.consensus_trim_run or 20,
                key=key("trim_run"),
                disabled=not trim_ends,
            )
        )
    with trim_q_col:
        trim_quality = int(
            st.number_input(
                "Good: consensus Q at least",
                min_value=0,
                max_value=90,
                step=5,
                value=config.consensus_trim_quality,
                key=key("trim_quality"),
                disabled=not trim_ends,
            )
        )
    trim_single_read = st.checkbox(
        "Also trim ends only one read covers",
        value=config.consensus_trim_single_read,
        key=key("trim_single_read"),
        disabled=not trim_ends,
        help=(
            "Keep only consensus that at least two reads back. Off keeps a "
            "single read's good end."
        ),
    )
    st.caption(_TRIM_ENDS_CAPTION)

    return replace(
        config,
        min_overlap_length=min_overlap_length,
        min_percent_identity=min_percent_identity,
        identity_min_quality=identity_min_quality if good_only else 0,
        min_consensus_quality=min_consensus_quality,
        consensus_trim_run=trim_run if trim_ends else 0,
        consensus_trim_quality=trim_quality,
        consensus_trim_single_read=trim_single_read,
        disagreement_min_quality=disagreement_min_quality,
        call_mixed_bases=call_mixed,
        mixed_agreement=mixed_agreement,
        mixed_min_reads=mixed_min_reads,
    )


def _new_assembly_config() -> AssemblyConfig:
    """What a new assembly starts with."""
    return AssemblyConfig(
        min_overlap_length=_NEW_MIN_OVERLAP,
        min_percent_identity=_NEW_MIN_IDENTITY,
        identity_min_quality=_NEW_IDENTITY_MIN_QUALITY,
        min_consensus_quality=DEFAULT_MIN_CONSENSUS_QUALITY,
    )


def _clear_new_dialog_state() -> None:
    for key in [key for key in st.session_state if str(key).startswith(_NEW_PREFIX)]:
        del st.session_state[key]


@st.dialog(
    "New assembly",
    width="large",
    on_dismiss="rerun",
)
def _create_assembly_dialog(
    *,
    record_names: tuple[str, ...],
    prepared_batch: PreparedBatch,
) -> None:
    # Kept lengths and the plan follow the trimming choice below.
    trim_choice = current_trim_choice(_NEW_PREFIX)
    trial = trial_trim_results(
        prepared_batch.parsed_records,
        prepared_batch.trim_results,
        record_names,
        trim_choice,
    )
    kept = _kept_sequences(trial, record_names)
    qualities = {name: _mean_quality(trial, name) for name in record_names}

    st.markdown("**1 · Reads**")
    from_files = (
        st.radio(
            "Sample names from",
            options=["files", "abi"],
            format_func=lambda value: (
                "File names" if value == "files" else "ABI sample names"
            ),
            horizontal=True,
            key=f"{_NEW_PREFIX}samples_from",
            help=(
                "File names: the sample is what comes before the primer, so "
                "Sample-12_27-F_KitA_G2_20240312.ab1 and "
                "Sample-12_1492-R_with-DMSO_A2_20240314.ab1 are both Sample-12; "
                "the DNA prep, well and run date after the primer only "
                "describe the read. Renaming files is often easier than "
                "editing the sample name stored in each ABI file."
            ),
        )
        == "files"
    )
    guessed = (
        guess_samples_from_files(record_names)
        if from_files
        else guess_samples(
            {name: prepared_batch.parsed_records[name].name for name in record_names}
        )
    )
    rows = pd.DataFrame(
        {
            # Reads shorter than the minimum length after trimming start unticked.
            "use": [
                bool(kept[name]) and name in trial and trial[name].passed_min_length
                for name in record_names
            ],
            "sample": [guessed[name] for name in record_names],
            "file": list(record_names),
            "kept": [len(kept[name]) for name in record_names],
            "quality": [
                "—" if qualities[name] is None else f"Q{qualities[name]:.0f}"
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
            disabled=["file", "kept", "quality"],
            column_config={
                "use": st.column_config.CheckboxColumn(
                    "Use",
                    width="small",
                    help="Reads shorter than the minimum length after trimming "
                    "start unticked.",
                ),
                "sample": st.column_config.TextColumn(
                    "Sample",
                    help=(
                        "Reads with the same sample name are one template and are "
                        "joined together. From file names: what comes before the "
                        "primer (27-F, 1100-R, F, M13F…), without a plate well. "
                        "From ABI sample names: the name without its primer when "
                        "that pairs reads (Sample-56_1100-R is Sample-56). Edit it to "
                        "regroup."
                    ),
                ),
                "file": st.column_config.TextColumn("File"),
                "kept": st.column_config.NumberColumn("Kept", format="%d bp"),
                "quality": st.column_config.TextColumn("Mean Q"),
            },
        )
    selected_reads = [
        str(name)
        for name, use in zip(edited["file"], edited["use"], strict=True)
        if bool(use)
    ]
    sample_of = {
        str(name): (str(sample).strip() if isinstance(sample, str) else "") or name
        for name, sample in zip(edited["file"], edited["sample"], strict=True)
    }
    reads_line.markdown(reads_summary(record_names, selected_reads, kept=kept))
    trim_choice = render_trim_choice(_NEW_PREFIX, ticked=selected_reads)
    if bool(st.session_state.get(f"{_NEW_PREFIX}trim_ends", True)):
        st.caption(_TRIM_TIP)

    st.markdown("**2 · Put together**")
    per_sample = bool(
        st.radio(
            "Put together",
            options=[True, False],
            format_func=lambda value: (
                "One assembly per sample: the reads of each sample are joined"
                if value
                else "One assembly of every ticked read"
            ),
            key=f"{_NEW_PREFIX}per_sample",
            label_visibility="collapsed",
        )
    )

    suggestion = suggest_base_name(selected_reads).replace("Alignment", "Assembly")
    base_name = suggestion
    if per_sample:
        st.caption("Each assembly is named after its sample.")
    else:
        st.markdown("**3 · Name**")
        name_key = f"{_NEW_PREFIX}name"
        previous = st.session_state.get(_NEW_SUGGESTION_KEY)
        current = st.session_state.get(name_key)
        if not isinstance(current, str) or not current.strip() or current == previous:
            # The name follows the choices until the user types their own.
            st.session_state[name_key] = suggestion
        st.session_state[_NEW_SUGGESTION_KEY] = suggestion
        base_name = (
            st.text_input("Name", key=name_key, label_visibility="collapsed").strip()
            or suggestion
        )

    reverse_complement = st.checkbox(
        "Reverse-complement the new assemblies",
        key=f"{_NEW_PREFIX}reverse_complement",
        help=(
            "Each assembly reads on the strand of its first read (the first "
            "listed under What you'll get). Tick to show and export them "
            "reverse-complemented. You can flip any assembly later."
        ),
    )

    with st.expander("Advanced"):
        config = _advanced_settings(
            lambda name: f"{_NEW_PREFIX}{name}", _new_assembly_config(), wide=True
        )
    min_overlap_length = config.min_overlap_length

    plan = plan_assemblies(
        reads=selected_reads,
        kept=kept,
        sample_of=sample_of,
        per_sample=per_sample,
        base_name=base_name,
        mean_quality={
            name: quality for name, quality in qualities.items() if quality is not None
        },
        min_overlap=min_overlap_length,
    )

    st.markdown("**What you'll get**")
    _plan_lines(plan, _read_labels(prepared_batch, record_names, from_files=from_files))
    if plan.problem:
        st.warning(plan.problem)
    elif any(planned.apart for planned in plan.assemblies):
        st.caption(
            "Overlaps are a quick screen of shared 15-base words. The assembly "
            "itself decides; reads it leaves out are listed with it."
        )

    count = len(plan.assemblies)
    footer = new_dialog_footer()
    save_col, cancel_col = footer.columns(2)
    with save_col:
        save_clicked = st.button(
            "Create assembly" if count <= 1 else f"Create {count} assemblies",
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
            create_assembly_definition(
                st.session_state,
                name=planned.name,
                source_filenames=planned.source_filenames,
                config=config,
                engine_kind=planned.engine_kind,
                reverse_complement=reverse_complement,
            )
            for planned in plan.assemblies
        ]
        set_selected_assembly_id(st.session_state, created[0].assembly_id)
        _clear_new_dialog_state()
        st.rerun()


@st.dialog(
    "Edit assembly",
    width="small",
    on_dismiss="rerun",
)
def _edit_assembly_dialog(
    definition: AssemblyDefinition,
    *,
    record_names: tuple[str, ...],
    record_annotations_by_name: dict[str, str],
    existing_names: tuple[str, ...],
) -> None:
    assembly_name = st.text_input(
        "Assembly name",
        value=definition.name,
        key=f"{_EDIT_NAME_WIDGET_KEY_PREFIX}.{definition.assembly_id}",
    )
    selected_reads = cast(
        list[str],
        st.multiselect(
            "Reads",
            options=record_names,
            default=list(definition.source_filenames),
            format_func=lambda filename: record_annotations_by_name[filename],
            key=f"{_EDIT_READS_WIDGET_KEY_PREFIX}.{definition.assembly_id}",
        ),
    )
    with st.expander("Advanced"):
        config = _advanced_settings(
            lambda name: f"{_EDIT_PREFIX}{name}.{definition.assembly_id}",
            definition.config,
            wide=False,
        )

    reverse_complement = st.checkbox(
        "Reverse-complement",
        value=definition.reverse_complement,
        key=f"{_EDIT_REVERSE_COMPLEMENT_WIDGET_KEY_PREFIX}.{definition.assembly_id}",
        help=(
            "The assembly reads on the strand of its first read; this shows "
            "and exports it reverse-complemented."
        ),
    )

    engine_kind = engine_for_reads(len(selected_reads))
    selection_valid = engine_kind is not None
    if engine_kind is None:
        st.warning("Pick at least two reads.")
    elif engine_kind == "pairwise":
        st.caption("The two reads are joined to each other.")
    else:
        st.caption(
            f"{len(selected_reads)} reads: each is aligned to the longest, and a "
            "read that doesn't overlap it is left out."
        )

    save_col, cancel_col = st.columns(2)
    with save_col:
        save_clicked = st.button(
            "Save changes",
            type="primary",
            use_container_width=True,
            disabled=not selection_valid,
            key=f"assembly.dialog.edit.save.{definition.assembly_id}",
        )
    with cancel_col:
        cancel_clicked = st.button(
            "Cancel",
            use_container_width=True,
            key=f"assembly.dialog.edit.cancel.{definition.assembly_id}",
        )

    if cancel_clicked:
        st.rerun()

    if save_clicked:
        update_assembly_definition(
            st.session_state,
            assembly_id=definition.assembly_id,
            name=assembly_name,
            source_filenames=selected_reads,
            config=config,
            engine_kind=engine_kind or definition.engine_kind,
            reverse_complement=reverse_complement,
        )
        st.rerun()


@st.dialog(
    "Delete assembly",
    width="small",
    on_dismiss="rerun",
)
def _delete_assembly_dialog(definition: AssemblyDefinition) -> None:
    st.warning(
        f"Delete the saved assembly '{definition.name}'? "
        "This removes only the saved definition, not the source samples."
    )

    confirm_col, cancel_col = st.columns(2)
    with confirm_col:
        confirm_clicked = st.button(
            "Delete",
            type="primary",
            use_container_width=True,
            key=f"assembly.dialog.delete.confirm.{definition.assembly_id}",
        )
    with cancel_col:
        cancel_clicked = st.button(
            "Cancel",
            use_container_width=True,
            key=f"assembly.dialog.delete.cancel.{definition.assembly_id}",
        )

    if cancel_clicked:
        st.rerun()

    if confirm_clicked:
        delete_assembly_definition(
            st.session_state,
            assembly_id=definition.assembly_id,
        )
        st.rerun()


def _close_compare() -> None:
    st.session_state[_COMPARE_OPEN_KEY] = False


def _open_compared(viewer_key: str) -> None:
    """Open a row of the comparison: an assembly is shown on its own, a loaded
    sequence opens in the Sequence Viewer."""
    request = read_open_read_request(viewer_key)
    if request is None:
        return
    assembly_id = assembly_id_of(request.source)
    if assembly_id is None:
        apply_open_read(
            viewer_key,
            item_id=COMPARE_VIEWER_ID,
            item_name="Assemblies compared",
            page="assembly",
            request_key=_OPEN_READ_REQUEST_KEY,
        )
        return
    set_selected_assembly_id(st.session_state, assembly_id)
    st.session_state.pop(_ASSEMBLY_SELECT_WIDGET_KEY, None)
    _close_compare()


def _render_compare_view(
    *,
    computed_assemblies: Mapping[str, ComputedAssembly],
    sequences: Mapping[str, SequenceRecord],
) -> None:
    """Compare assemblies: their consensus sequences (and any loaded
    sequences picked) aligned with each other, in the viewer, which opens on
    the Samples tab."""
    options = [
        assembly_id
        for assembly_id, computed in computed_assemblies.items()
        if comparable(computed)
    ]
    picked_before = st.session_state.get(_COMPARE_ASSEMBLIES_KEY)
    if not isinstance(picked_before, list):
        # First time: every accepted assembly.
        st.session_state[_COMPARE_ASSEMBLIES_KEY] = [
            assembly_id
            for assembly_id in options
            if computed_assemblies[assembly_id].is_accepted
        ] or options
    else:
        st.session_state[_COMPARE_ASSEMBLIES_KEY] = [
            assembly_id for assembly_id in picked_before if assembly_id in options
        ]
    sequences_before = st.session_state.get(_COMPARE_SEQUENCES_KEY)
    if isinstance(sequences_before, list):
        st.session_state[_COMPARE_SEQUENCES_KEY] = [
            key for key in sequences_before if key in sequences
        ]

    header = st.container(horizontal=True, vertical_alignment="center", gap="small")
    with header:
        st.button(
            "Assemblies",
            icon=":material/arrow_back:",
            help="Back to one assembly at a time",
            on_click=_close_compare,
        )
        picked = cast(
            list[str],
            st.multiselect(
                "Assemblies to compare",
                options=options,
                format_func=lambda assembly_id: computed_assemblies[
                    assembly_id
                ].definition.name,
                key=_COMPARE_ASSEMBLIES_KEY,
                label_visibility="collapsed",
                placeholder="Pick the assemblies to compare",
                width=440,
            ),
        )
        picked_sequences: list[str] = []
        if sequences:
            picked_sequences = cast(
                list[str],
                st.multiselect(
                    "Loaded sequences",
                    options=list(sequences),
                    format_func=lambda key: sequences[key].name or key,
                    key=_COMPARE_SEQUENCES_KEY,
                    label_visibility="collapsed",
                    placeholder="Add loaded sequences (type strains, a parent)",
                    help=(
                        "FASTA, GenBank or ApE sequences loaded with the reads, "
                        "compared as they are: every base counts."
                    ),
                    width=320,
                ),
            )

    members, unusable = compared_members(
        computed_assemblies, picked, sequences, picked_sequences
    )
    if len(members) < 2:
        with header:
            st.space("stretch")
        st.info(
            "Pick two or more to compare: assemblies, or an assembly and a "
            "loaded sequence."
        )
        return

    with st.spinner("Aligning the consensus sequences…"):
        result, payload = build_assembly_comparison(members)
    included = result.included_member_count
    lengths = [len(member.record.sequence) for member in members]
    summary = [
        f"{included:,} compared",
        (
            f"{min(lengths):,}–{max(lengths):,} bp each"
            if min(lengths) != max(lengths)
            else f"{lengths[0]:,} bp each"
        ),
        f"aligned with {result.aligner or 'the built-in aligner'}",
    ]
    left = [member for member in result.members if not member.included]
    if left or unusable:
        summary.append(f"{len(left) + len(unusable):,} left out")
    with header:
        with st.container(width="stretch"):
            st.caption(
                " · ".join(summary),
                help=(
                    "Each assembly's kept consensus (its ends trimmed where weak), "
                    "on the strand it is shown on, with its consensus qualities: "
                    "bases below Q20 don't count in the Samples tab. Loaded "
                    "sequences count every base. A row's menu opens the assembly."
                ),
            )
        with st.popover(
            "", icon=":material/more_vert:", help="Download the comparison"
        ):
            st.download_button(
                "Alignment FASTA",
                data=format_compared_fasta(result),
                file_name="assemblies compared.msa.fasta",
                mime="text/plain",
                icon=":material/download:",
                on_click="ignore",
                width="stretch",
            )
    for item in unusable:
        st.caption(f"{item.name} is left out: {item.reason}.")
    for member in left:
        st.caption(
            f"{member.display_name} is left out: "
            f"{member.inclusion_reason or 'it could not be aligned with the rest'}."
        )
    if payload is None:
        st.warning("These could not be aligned with each other.")
        return
    render_alignment_viewer(
        payload,
        key=_COMPARE_VIEWER_KEY,
        on_open_read=partial(_open_compared, _COMPARE_VIEWER_KEY),
        panes=True,
    )


parsed_batch = get_active_parsed_batch(st.session_state)
if parsed_batch is None:
    st.info("Add .ab1 files with + on the left to begin.")
    st.stop()

# Plain sequences (FASTA/GenBank) are references, not reads to assemble.
parsed_records = {
    name: record
    for name, record in parsed_batch.parsed_records.items()
    if not is_sequence_only(record)
}
if len(parsed_records) < 2:
    st.warning("Assembly needs at least two parsed trace reads in the active batch.")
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
assembly_state = sync_assembly_session_state(
    st.session_state,
    batch_signature=parsed_batch.signature,
    parsed_record_names=record_names,
)
assembly_definitions_by_id = assembly_state.assemblies_by_id

prepared_batch = prepare_batch_for_trim_state(
    parsed_batch,
    get_batch_trim_state(st.session_state),
)

if not assembly_definitions_by_id:
    auto_prompted_signature = st.session_state.get(_AUTO_PROMPTED_SIGNATURE_KEY)
    if auto_prompted_signature != parsed_batch.signature:
        st.session_state[_AUTO_PROMPTED_SIGNATURE_KEY] = parsed_batch.signature
        _create_assembly_dialog(
            record_names=record_names, prepared_batch=prepared_batch
        )

    st.info(
        "No assemblies yet. An assembly joins the reads of one template "
        "(forward and reverse, or a primer walk) into one sequence."
    )
    if st.button("New assembly", type="primary"):
        _create_assembly_dialog(
            record_names=record_names, prepared_batch=prepared_batch
        )
    st.stop()

computed_assemblies = compute_saved_assemblies_for_definitions(
    prepared_batch,
    tuple(assembly_definitions_by_id.values()),
)
effective_export_selected_ids = _sync_export_selection(
    assembly_definitions_by_id=assembly_definitions_by_id,
    export_selected_ids=assembly_state.export_selected_assembly_ids,
)

selected_assembly_id = assembly_state.selected_assembly_id
_focus = read_alignment_focus(st.session_state)
if _focus is not None and _focus["alignment_id"] in assembly_definitions_by_id:
    # Back from the Sequence Viewer: show the assembly the read was opened from.
    selected_assembly_id = _focus["alignment_id"]
    set_selected_assembly_id(st.session_state, selected_assembly_id)
    st.session_state.pop(_ASSEMBLY_SELECT_WIDGET_KEY, None)
    _close_compare()
elif _focus is not None and _focus["alignment_id"] == COMPARE_VIEWER_ID:
    # Back from a sequence opened in the comparison.
    clear_alignment_focus(st.session_state)

if st.session_state.get(_COMPARE_OPEN_KEY):
    _render_compare_view(
        computed_assemblies=computed_assemblies,
        sequences={
            name: record
            for name, record in parsed_batch.parsed_records.items()
            if is_sequence_only(record)
        },
    )
    st.stop()

select_options: list[str] = list(assembly_definitions_by_id)
select_index = (
    select_options.index(selected_assembly_id)
    if selected_assembly_id in assembly_definitions_by_id
    else 0
)

if st.session_state.get(_ASSEMBLY_SELECT_WIDGET_KEY) not in (
    None,
    selected_assembly_id,
):
    # The selection changed somewhere else (a new assembly, a deletion): the
    # picker follows it rather than switching back to what it showed before.
    st.session_state.pop(_ASSEMBLY_SELECT_WIDGET_KEY, None)

# One header row: the picker, New / Edit / Delete, a summary and a ⋯ menu.
assembly_header = st.container(
    horizontal=True, vertical_alignment="center", gap="small"
)
with assembly_header:
    selected_assembly_id = cast(
        str,
        st.selectbox(
            "Assembly",
            options=select_options,
            index=select_index,
            format_func=lambda assembly_id: _assembly_select_label(
                assembly_definitions_by_id,
                assembly_id,
            ),
            key=_ASSEMBLY_SELECT_WIDGET_KEY,
            on_change=_remember_picked_assembly,
            label_visibility="collapsed",
            width=460,
        ),
    )
set_selected_assembly_id(st.session_state, selected_assembly_id)

selected_definition = assembly_definitions_by_id[selected_assembly_id]
set_tab_title("Assembly", selected_definition.name)

with assembly_header:
    new_clicked = st.button("New", icon=":material/add:")
    edit_clicked = st.button("Edit", icon=":material/edit:")
    delete_clicked = st.button("Delete", icon=":material/delete:")

if new_clicked:
    _create_assembly_dialog(record_names=record_names, prepared_batch=prepared_batch)

if edit_clicked:
    _edit_assembly_dialog(
        selected_definition,
        record_names=record_names,
        record_annotations_by_name=record_annotations.display_labels_by_record,
        existing_names=tuple(
            definition.name
            for definition in assembly_definitions_by_id.values()
            if definition.assembly_id != selected_definition.assembly_id
        ),
    )

if delete_clicked:
    _delete_assembly_dialog(selected_definition)

if selected_definition is None:
    st.info("Select a saved assembly to inspect its current result.")
    st.stop()

selected_computed_assembly = computed_assemblies[selected_definition.assembly_id]
selected_result = selected_computed_assembly.result
use_classic_chart, show_trimmed_ends = _render_header_tools(
    assembly_header,
    computed_assembly=selected_computed_assembly,
    prepared_batch=prepared_batch,
    computed_assemblies=computed_assemblies,
    export_selected_ids=effective_export_selected_ids,
)
_render_problems(selected_computed_assembly)
member_rows = _member_rows(selected_computed_assembly, prepared_batch)

if selected_result is None:
    st.dataframe(member_rows, hide_index=True, width="stretch")
    st.stop()

consensus_record = selected_computed_assembly.consensus_record
theme_type = str(getattr(getattr(st.context, "theme", None), "type", "light"))


def _build_selected_assembly_figure() -> go.Figure | None:
    assembly_trace_view = build_selected_assembly_trace_view(
        prepared_batch,
        selected_computed_assembly,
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


def _render_classic_chart() -> None:
    # The trace view and figure are a pure function of (batch, definition,
    # theme); reuse them across reruns instead of rebuilding every column.
    aligned_trace_figure = build_cached_figure(
        figure_key=(
            "assembly",
            build_prepared_batch_cache_key(prepared_batch),
            selected_computed_assembly.definition,
            theme_type,
        ),
        build=_build_selected_assembly_figure,
    )
    if aligned_trace_figure is None:
        st.error("Aligned trace view could not be built for the selected assembly.")
        return
    st.plotly_chart(
        aligned_trace_figure,
        width="stretch",
        config={"scrollZoom": False},
    )


# The viewer fills the window from here down: nothing may follow it.
_render_assembly_section(
    computed_assembly=selected_computed_assembly,
    prepared_batch=prepared_batch,
    render_classic=_render_classic_chart,
    use_classic_chart=use_classic_chart,
    show_trimmed_ends=show_trimmed_ends,
    member_rows=member_rows,
)

if isinstance(selected_result, MultiAssemblyResult):
    st.stop()

left_source_filename, right_source_filename = selected_definition.source_filenames
left_raw_record = prepared_batch.parsed_records[left_source_filename]
right_raw_record = prepared_batch.parsed_records[right_source_filename]
left_trim_result = prepared_batch.trim_results[left_source_filename]
right_trim_result = prepared_batch.trim_results[right_source_filename]

debug = False
if debug:
    st.subheader("Saved assemblies")
    st.dataframe(
        _assembly_summary_rows(
            computed_assemblies,
            export_selected_ids=effective_export_selected_ids,
        ),
        hide_index=True,
        width="stretch",
    )

    st.subheader("Assembly members")
    st.dataframe(member_rows, hide_index=True, width="stretch")

    metric_col_1, metric_col_2, metric_col_3, metric_col_4, metric_col_5 = st.columns(5)
    with metric_col_1:
        st.metric(
            "Right orientation",
            selected_result.chosen_right_orientation.replace("_", "-"),
        )
    with metric_col_2:
        st.metric(
            "Score",
            (
                "NA"
                if selected_result.score == float("-inf")
                else f"{selected_result.score:.1f}"
            ),
        )
    with metric_col_3:
        st.metric("Overlap length", selected_result.overlap_length)
    with metric_col_4:
        st.metric("Identity", percent_text(selected_result.percent_identity))
    with metric_col_5:
        st.metric("Conflict columns", selected_result.conflict_count)

    if selected_result.aligned_left:
        st.subheader("Gapped assembly")
        st.code(format_assembly_block(selected_result), wrap_lines=False)

    conflict_rows = assembly_conflicts_to_rows(selected_result)
    selected_conflict_row: dict[str, object] | None = None
    if conflict_rows:
        st.subheader("Consensus support / conflict columns")
        st.dataframe(conflict_rows, hide_index=True, width="stretch")
        selected_conflict_index = cast(
            int,
            st.selectbox(
                "Center chromatograms on conflict",
                options=list(range(len(conflict_rows))),
                format_func=lambda index: _conflict_option_label(conflict_rows[index]),
                key=_SELECTED_CONFLICT_WIDGET_KEY,
            ),
        )
        selected_conflict_row = conflict_rows[selected_conflict_index]

    left_view = build_chromatogram_view(left_raw_record, left_trim_result)
    right_view = build_chromatogram_view(right_raw_record, right_trim_result)

    if left_view.is_renderable and right_view.is_renderable:
        st.subheader("Chromatograms")
        left_figure = build_chromatogram_figure(left_view, theme_type=theme_type)
        right_figure = build_chromatogram_figure(right_view, theme_type=theme_type)

        left_trace_x = (
            None
            if selected_conflict_row is None
            else selected_conflict_row.get("left_trace_x")
        )
        right_trace_x = (
            None
            if selected_conflict_row is None
            else selected_conflict_row.get("right_trace_x")
        )
        if isinstance(left_trace_x, (int, float)):
            left_figure.update_xaxes(
                range=_centered_x_range(left_view, center=float(left_trace_x))
            )
        if isinstance(right_trace_x, (int, float)):
            right_figure.update_xaxes(
                range=_centered_x_range(right_view, center=float(right_trace_x))
            )

        left_figure.update_layout(
            height=420,
            margin={"l": 24, "r": 24, "t": 24, "b": 24},
        )
        right_figure.update_layout(
            height=420,
            margin={"l": 24, "r": 24, "t": 24, "b": 24},
        )

        left_plot_col, right_plot_col = st.columns(2)
        with left_plot_col:
            st.caption(f"Left: {selected_result.left_display_name}")
            st.plotly_chart(
                left_figure,
                width="stretch",
                config={"scrollZoom": False},
            )
        with right_plot_col:
            st.caption(f"Right: {selected_result.right_display_name}")
            st.plotly_chart(
                right_figure,
                width="stretch",
                config={"scrollZoom": False},
            )
