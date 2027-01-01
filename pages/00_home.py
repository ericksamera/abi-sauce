import re
from collections.abc import Mapping, Sequence

import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

from abi_sauce.alignment_state import (
    read_alignment_session_state,
    set_selected_alignment_id,
)
from abi_sauce.assembly_planning import split_filename
from abi_sauce.assembly_state import (
    read_assembly_session_state,
    set_selected_assembly_id,
)
from abi_sauce.demo_batch import can_load_demo_sample, load_demo_sample
from abi_sauce.file_drop import UPLOADER_SUFFIXES, add_dropped_files
from abi_sauce.kept_bars import kept_bars
from abi_sauce.home_samples import (
    FILTER_LABELS,
    STATUS_LABELS,
    NextStep,
    SampleRow,
    SampleStatus,
    StatusFilter,
    filter_rows,
    found_texts,
    mark_samples,
    next_step,
    read_status_marks,
    result_text,
    sample_statuses,
    status_counts,
    with_job_findings,
)
from abi_sauce.models import SequenceRecord, is_sequence_only
from abi_sauce.paste_sequence import file_stem, genbank_file, read_pasted
from abi_sauce.sequence_viewer import SOURCE_FORMAT_LABELS
from abi_sauce.services.batch_parse import ParsedBatch
from abi_sauce.services.batch_trim import PreparedBatch
from abi_sauce.streamlit_cache import (
    job_findings_for_samples,
    prepare_batch_for_trim_state,
    sample_rows_for_batch,
)
from abi_sauce.upload_state import get_active_parsed_batch
from abi_sauce.viewer_state import get_batch_trim_state, set_selected_record_name

_QC_METRICS: tuple[tuple[str, str], ...] = (
    ("trace_score", "Trace score"),
    ("pup_score", "PUP score"),
    ("crl_score", "CRL"),
)
_LENGTH_SERIES: tuple[tuple[str, str], ...] = (
    ("original_length", "Before trim"),
    ("trimmed_length", "After trim"),
)


def _annotation_number(record: SequenceRecord, key: str) -> float | None:
    value = record.annotations.get(key)
    if isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        return float(value)
    return None


def _build_record_rows(
    parsed_records: dict[str, SequenceRecord],
) -> list[dict[str, object]]:
    return [
        {
            "filename": filename,
            "record_id": record.record_id,
            "name": record.name,
            "sequence_length": len(record.sequence),
            "orientation": record.orientation,
            "has_trace_data": record.trace_data is not None,
            "quality_count": 0 if record.qualities is None else len(record.qualities),
            "trace_score": _annotation_number(record, "trace_score"),
            "pup_score": _annotation_number(record, "pup_score"),
            "crl_score": _annotation_number(record, "crl_score"),
        }
        for filename, record in parsed_records.items()
    ]


def _build_sequence_rows(
    sequence_records: dict[str, SequenceRecord],
) -> list[dict[str, object]]:
    return [
        {
            "filename": filename,
            "name": record.name,
            "format": SOURCE_FORMAT_LABELS.get(
                record.source_format, record.source_format
            ),
            "length": len(record.sequence),
            "topology": record.topology or "linear",
            "features": len(record.features),
        }
        for filename, record in sequence_records.items()
    ]


def _build_length_rows(
    parsed_records: dict[str, SequenceRecord],
    trimmed_lengths_by_filename: dict[str, int],
) -> list[dict[str, object]]:
    return [
        {
            "filename": filename,
            "record_id": record.record_id,
            "name": record.name,
            "original_length": len(record.sequence),
            "trimmed_length": trimmed_lengths_by_filename.get(
                filename,
                len(record.sequence),
            ),
        }
        for filename, record in parsed_records.items()
    ]


def _sample_label(row: dict[str, object]) -> str:
    for key in ("name", "filename", "record_id"):
        value = row.get(key)
        if isinstance(value, str) and value.strip():
            return value
    return "unknown sample"


def _metric_values(record_rows: list[dict[str, object]], key: str) -> list[float]:
    values: list[float] = []
    for row in record_rows:
        value = row.get(key)
        if isinstance(value, bool):
            continue
        if isinstance(value, (int, float)):
            values.append(float(value))
    return values


def _metric_points(
    record_rows: list[dict[str, object]],
    key: str,
) -> tuple[list[float], list[str]]:
    values: list[float] = []
    sample_labels: list[str] = []
    for row in record_rows:
        value = row.get(key)
        if isinstance(value, bool):
            continue
        if isinstance(value, (int, float)):
            values.append(float(value))
            sample_labels.append(_sample_label(row))
    return values, sample_labels


def _build_qc_distribution_figure(record_rows: list[dict[str, object]]) -> go.Figure:
    figure = make_subplots(
        rows=2,
        cols=len(_QC_METRICS),
        subplot_titles=[label for _, label in _QC_METRICS],
        shared_xaxes="columns",
        row_heights=[0.22, 0.78],
        horizontal_spacing=0.08,
        vertical_spacing=0.05,
    )

    for column_index, (key, label) in enumerate(_QC_METRICS, start=1):
        values, sample_labels = _metric_points(record_rows, key)
        if not values:
            continue

        figure.add_trace(
            go.Box(
                x=values,
                name=label,
                showlegend=False,
                orientation="h",
                boxpoints="outliers",
                marker={"size": 5},
                customdata=sample_labels,
                hovertemplate=(
                    f"sample=%{{customdata}}<br>{label}=%{{x}}<extra></extra>"
                ),
            ),
            row=1,
            col=column_index,
        )
        figure.add_trace(
            go.Histogram(
                x=values,
                name=label,
                showlegend=False,
                nbinsx=max(5, min(20, len(values))),
                hovertemplate=f"{label}=%{{x}}<br>count=%{{y}}<extra></extra>",
            ),
            row=2,
            col=column_index,
        )
        figure.update_xaxes(title_text=label, row=2, col=column_index)
        figure.update_yaxes(visible=False, row=1, col=column_index)
        figure.update_yaxes(title_text="Count", row=2, col=column_index)

    figure.update_xaxes(showticklabels=False, row=1)
    figure.update_layout(
        height=280,
        margin={"l": 16, "r": 16, "t": 44, "b": 16},
        bargap=0.1,
    )
    return figure


def _build_length_distribution_figure(
    length_rows: list[dict[str, object]],
) -> go.Figure:
    figure = make_subplots(
        rows=2,
        cols=1,
        shared_xaxes=True,
        row_heights=[0.22, 0.78],
        vertical_spacing=0.05,
    )
    nbins = max(10, min(40, len(length_rows)))

    for key, label in _LENGTH_SERIES:
        values, sample_labels = _metric_points(length_rows, key)
        if not values:
            continue

        figure.add_trace(
            go.Scatter(
                x=values,
                y=[label] * len(values),
                mode="markers",
                name=label,
                showlegend=False,
                legendgroup=key,
                marker={
                    "symbol": "line-ns-open",
                    "size": 18,
                    "line": {"width": 1.5},
                },
                customdata=sample_labels,
                hovertemplate=(
                    "sample=%{customdata}<br>"
                    f"state={label}<br>"
                    "length=%{x}<extra></extra>"
                ),
            ),
            row=1,
            col=1,
        )
        figure.add_trace(
            go.Histogram(
                x=values,
                name=label,
                showlegend=True,
                legendgroup=key,
                bingroup="sequence_length_distribution",
                nbinsx=nbins,
                opacity=0.7,
                hovertemplate=(
                    f"state={label}<br>length=%{{x}}<br>count=%{{y}}<extra></extra>"
                ),
            ),
            row=2,
            col=1,
        )

    figure.update_xaxes(showticklabels=False, row=1, col=1)
    figure.update_yaxes(
        title_text="",
        showgrid=False,
        zeroline=False,
        row=1,
        col=1,
    )
    figure.update_xaxes(title_text="Sequence length", row=2, col=1)
    figure.update_yaxes(title_text="Count", row=2, col=1)
    figure.update_layout(
        height=300,
        margin={"l": 16, "r": 16, "t": 24, "b": 16},
        barmode="overlay",
        hovermode="closest",
    )
    return figure


# --- Samples -----------------------------------------------------------------

# The chosen filter, kept apart from its widget so it survives a visit to
# another page (Streamlit drops a widget's state when its page isn't shown).
_FILTER_STORE_KEY = "abi_sauce.home.status_filter"
# Bumped to rebuild the filter widget from the stored filter.
_FILTER_NONCE_KEY = "abi_sauce.home.status_filter_nonce"
# Bumped to clear the table's selection when marked rows leave the view.
_TABLE_NONCE_KEY = "abi_sauce.home.samples_table_nonce"

_STATUS_COLORS: dict[str, str] = {
    STATUS_LABELS["to_check"]: "color: #d97706; font-weight: 600",
    STATUS_LABELS["ok"]: "color: #16a34a",
    STATUS_LABELS["excluded"]: "color: #9ca3af",
}
_MARK_BUTTONS: tuple[tuple[SampleStatus, str, str], ...] = (
    ("to_check", "To check", ":material/flag:"),
    ("ok", "OK", ":material/check:"),
    ("excluded", "Exclude", ":material/block:"),
)
_MARKDOWN_SPECIAL = re.compile(r"([\\`*_{}\[\]<>#|~$:])")


def _md(text: str) -> str:
    """``text`` with Markdown's special characters escaped (sample names)."""
    return _MARKDOWN_SPECIAL.sub(r"\\\1", text)


def _plural(count: int, noun: str) -> str:
    return f"{count} {noun}{'' if count == 1 else 's'}"


def _session_summary(
    *, read_count: int, sample_count: int, sequence_count: int, failed_count: int
) -> str:
    parts = []
    if read_count:
        parts.append(
            f"{_plural(read_count, 'read')} in {_plural(sample_count, 'sample')}"
        )
    if sequence_count:
        parts.append(_plural(sequence_count, "sequence"))
    if failed_count:
        parts.append(f"{_plural(failed_count, 'file')} didn't load")
    return " · ".join(parts)


def _current_filter() -> StatusFilter:
    value = st.session_state.get(_FILTER_STORE_KEY)
    return value if value in FILTER_LABELS else "all"


def _keep_filter(widget_key: str) -> None:
    value = st.session_state.get(widget_key)
    if value is None:
        # Clicking the chosen filter again unselects it: show it chosen again.
        st.session_state[_FILTER_NONCE_KEY] = (
            int(st.session_state.get(_FILTER_NONCE_KEY, 0)) + 1
        )
    else:
        st.session_state[_FILTER_STORE_KEY] = value


def _mark(samples: tuple[str, ...], status: SampleStatus) -> None:
    mark_samples(st.session_state, samples, status)
    if _current_filter() not in ("all", status):
        # The marked rows leave this view: a kept selection would point at
        # the rows that move up into their places.
        st.session_state[_TABLE_NONCE_KEY] = (
            int(st.session_state.get(_TABLE_NONCE_KEY, 0)) + 1
        )


def _open_read(filename: str) -> None:
    set_selected_record_name(st.session_state, filename)
    st.switch_page("pages/01_sequence_viewer.py")


def _select_job(step: NextStep) -> None:
    """Show the assembly or alignment the step's finding came from."""
    if step.finding is None or step.sample is None:
        return

    def holds_sample(filenames: Sequence[str]) -> bool:
        return any(split_filename(name).sample == step.sample for name in filenames)

    if step.action == "assembly":
        for assembly in read_assembly_session_state(
            st.session_state
        ).assemblies_by_id.values():
            named = step.finding.startswith(f"{assembly.name}: ")
            if (named or assembly.name == step.sample) and holds_sample(
                assembly.source_filenames
            ):
                set_selected_assembly_id(st.session_state, assembly.assembly_id)
                return
    else:
        for alignment in read_alignment_session_state(
            st.session_state
        ).alignments_by_id.values():
            reference = alignment.reference_name or ""
            named = step.finding.startswith(f"{reference}: ") or (
                step.finding == f"Not placed on {reference}"
            )
            if reference and named and holds_sample(alignment.source_filenames):
                set_selected_alignment_id(st.session_state, alignment.alignment_id)
                return


def _render_next(step: NextStep) -> None:
    with st.container(
        border=True,
        horizontal=True,
        vertical_alignment="center",
        gap="small",
        key="home_next",
    ):
        st.markdown(f"**Next** · {_md(step.text)}", width="stretch")
        if step.action == "open_read" and step.read is not None:
            if st.button(
                _md(step.button_label),
                type="primary",
                icon=":material/genetics:",
                key="home_next_open",
                help="Open its read in the Sequence Viewer.",
            ):
                _open_read(step.read)
        elif step.action == "assembly":
            if st.button(step.button_label, type="primary", key="home_next_go"):
                _select_job(step)
                st.switch_page("pages/03_assembly.py")
        elif step.action == "alignments":
            if st.button(step.button_label, type="primary", key="home_next_go"):
                _select_job(step)
                st.switch_page("pages/04_alignments.py")
        if step.sample is not None:
            for status, label, icon in _MARK_BUTTONS[1:]:
                st.button(
                    label,
                    icon=icon,
                    key=f"home_next_{status}",
                    on_click=_mark,
                    args=((step.sample,), status),
                    help=f"Mark {_md(step.sample)} {STATUS_LABELS[status]}.",
                )


def _names_caption(rows: Sequence[SampleRow]) -> tuple[str, bool]:
    """How the samples were told apart, and whether primers were found to do it."""
    example = next(
        (
            (read, row)
            for row in rows
            for read in row.reads
            if split_filename(read.filename).primer is not None
        ),
        None,
    )
    if example is None:
        return (
            "Samples come from the file names. No primer label was found in "
            "them, so each name is a sample of its own.",
            False,
        )
    read, row = example
    return (
        "Samples come from the file names: what comes before the primer. "
        f"`{read.filename}` is sample **{_md(row.sample)}**, read "
        f"**{_md(split_filename(read.filename).primer or read.label)}**.",
        True,
    )


def _samples_frame(
    rows: Sequence[SampleRow],
    statuses: dict[str, SampleStatus],
    findings: Mapping[str, tuple[str, ...]],
    *,
    longest: int,
    with_problems: bool,
) -> pd.DataFrame:
    return pd.DataFrame(
        {
            "sample": [row.sample for row in rows],
            "status": [STATUS_LABELS[statuses[row.sample]] for row in rows],
            # Only when some sample has a problem, whichever are shown.
            **(
                {"problems": [row.problems_text for row in rows]}
                if with_problems
                else {}
            ),
            "reads": [[read.summary for read in row.reads] for row in rows],
            "kept": [
                kept_bars(
                    [(read.kept_length, read.is_cut_short) for read in row.reads],
                    longest=longest,
                )
                for row in rows
            ],
            # Only once some job has found something.
            **(
                {"found": [found_texts(findings.get(row.sample, ())) for row in rows]}
                if findings
                else {}
            ),
        }
    )


def _render_mark_buttons(
    samples: tuple[str, ...], statuses: dict[str, SampleStatus]
) -> None:
    current = {statuses[sample] for sample in samples}
    st.markdown("Mark as", width="content")
    for status, label, icon in _MARK_BUTTONS:
        st.button(
            label,
            icon=icon,
            key=f"home_mark_{status}",
            on_click=_mark,
            args=(samples, status),
            disabled=current == {status},
        )


def _render_selection(
    picked: Sequence[SampleRow],
    statuses: dict[str, SampleStatus],
    findings: Mapping[str, tuple[str, ...]],
) -> None:
    if not picked:
        st.caption(
            "Select samples in the table to mark them, or one sample to open "
            "its reads in the Sequence Viewer."
        )
        return
    samples = tuple(row.sample for row in picked)
    with st.container(border=True, key="home_selection"):
        if len(picked) == 1:
            row = picked[0]
            st.markdown(
                f"**{_md(row.sample)}** · {STATUS_LABELS[statuses[row.sample]]} · "
                f"{_md(result_text(row, findings.get(row.sample, ())))}"
            )
        else:
            st.markdown(f"**{_plural(len(picked), 'sample')} selected**")
        with st.container(horizontal=True, vertical_alignment="center", gap="small"):
            if len(picked) == 1:
                for read in picked[0].reads:
                    if st.button(
                        f"Open {_md(read.label)}",
                        icon=":material/genetics:",
                        key=f"home_open_{read.filename}",
                        help=f"Open {_md(read.filename)} in the Sequence Viewer.",
                    ):
                        _open_read(read.filename)
                st.space("small")
            _render_mark_buttons(samples, statuses)


def _job_findings(
    parsed_batch: ParsedBatch, prepared_batch: PreparedBatch
) -> dict[str, tuple[str, ...]]:
    """What each sample's assemblies and alignments found (for these files only)."""
    assembly_state = read_assembly_session_state(st.session_state)
    alignment_state = read_alignment_session_state(st.session_state)
    assemblies = (
        tuple(assembly_state.assemblies_by_id.values())
        if assembly_state.batch_signature == parsed_batch.signature
        else ()
    )
    alignments = (
        tuple(alignment_state.alignments_by_id.values())
        if alignment_state.batch_signature == parsed_batch.signature
        else ()
    )
    if not assemblies and not alignments:
        return {}
    with st.spinner("Reading what the assemblies and alignments found…"):
        return job_findings_for_samples(
            prepared_batch, assemblies=assemblies, alignments=alignments
        )


def _render_samples(
    rows: Sequence[SampleRow],
    statuses: dict[str, SampleStatus],
    findings: Mapping[str, tuple[str, ...]],
) -> None:
    names, has_primers = _names_caption(rows)
    counts = status_counts(statuses)
    # The counts are in the labels, and the browser clears a segmented
    # control's choice when its labels change: so the key changes with them,
    # and each new widget starts from the stored filter.
    nonce = int(st.session_state.get(_FILTER_NONCE_KEY, 0))
    widget_key = "home_status_filter_{}_{}".format(
        nonce, "_".join(str(counts[value]) for value in FILTER_LABELS)
    )
    with st.container(
        horizontal=True, vertical_alignment="center", gap="medium", key="home_samples"
    ):
        st.subheader("Samples", width="content", help=names if has_primers else None)
        st.segmented_control(
            "Show",
            options=list(FILTER_LABELS),
            format_func=lambda value: f"{FILTER_LABELS[value]} {counts[value]}",
            default=_current_filter(),
            key=widget_key,
            on_change=_keep_filter,
            args=(widget_key,),
            label_visibility="collapsed",
        )
    status_filter = _current_filter()
    if not has_primers:
        # Nothing told samples from reads, so say so where it is seen.
        st.caption(names)

    shown = filter_rows(rows, statuses, status_filter)
    if not shown:
        st.info(f"No sample is marked {FILTER_LABELS[status_filter]}.")
        return
    longest = max((read.kept_length for row in rows for read in row.reads), default=0)
    frame = _samples_frame(
        shown,
        statuses,
        findings,
        longest=longest,
        with_problems=any(row.problems_text for row in rows),
    )
    nonce = int(st.session_state.get(_TABLE_NONCE_KEY, 0))
    event = st.dataframe(
        frame.style.map(lambda value: _STATUS_COLORS.get(value, ""), subset=["status"]),
        key=f"home_samples_{status_filter}_{nonce}",
        on_select="rerun",
        selection_mode="multi-row",
        hide_index=True,
        width="stretch",
        height="auto" if len(shown) <= 10 else 15 * 35 + 38,
        column_config={
            "sample": st.column_config.TextColumn("Sample", pinned=True),
            "status": st.column_config.TextColumn("Status"),
            "reads": st.column_config.ListColumn(
                "Reads",
                help="Each read: its primer, bases kept after trimming, mean "
                "quality of those bases, and its flags.",
                width=300,
            ),
            "kept": st.column_config.ImageColumn(
                "Kept",
                help="Bases kept of each read, one bar per read, against the "
                "longest read here. Amber: short, or nothing kept.",
                width="small",
            ),
            "problems": st.column_config.TextColumn(
                "Problems",
                help="What is wrong with the sample's reads, or what its "
                "assemblies and alignments disagree on. Blank: nothing.",
                width="medium",
            ),
            "found": st.column_config.ListColumn(
                "Found",
                help="What this sample's assemblies and alignments on a reference "
                "found. ⚠ is worth a look.",
                width="large",
            ),
        },
    )
    picked = [
        shown[index] for index in event["selection"]["rows"] if index < len(shown)
    ]
    _render_selection(picked, statuses, findings)


# --- Splash (before any files) -------------------------------------------------

# Bumped after a drop, so the drop zones come back empty.
_DROP_NONCE_KEY = "abi_sauce.home.drop_nonce"
_PASTE_NAME_KEY = "home_paste_name"
_PASTE_TEXT_KEY = "home_paste_text"
_PASTE_SHAPE_KEY = "home_paste_shape"
# Two common naming styles: sample_primer_…, and well_sample_date.
_NAME_EXAMPLES: tuple[str, ...] = (
    "Sample-12_27-F_KitA_G2_20240312.ab1",
    "A2_Sample-7_20240312_154803.ab1",
)
_TASKS: tuple[tuple[str, str, str], ...] = (
    (
        ":material/genetics:",
        "Look at a trace",
        "Needs one .ab1 file. The Sequence Viewer draws the trace, trims the "
        "weak ends and flags mixed peaks.",
    ),
    (
        ":material/account_tree:",
        "Check reads against a reference",
        "Needs reads and a reference: a FASTA, GenBank or ApE file, or pasted. "
        "Alignments places each read and lists the differences to confirm.",
    ),
    (
        ":material/merge_type:",
        "Assemble each sample",
        "Needs two or more reads per sample, named sample_primer. Assembly "
        "joins each sample's reads into one consensus.",
    ),
    (
        ":material/edit_note:",
        "Annotate a sequence",
        "Needs a FASTA, GenBank or ApE file. The Sequence Viewer adds and edits "
        "features, and exports GenBank.",
    ),
)


def _drop_nonce() -> int:
    return int(st.session_state.get(_DROP_NONCE_KEY, 0))


def _clear_paste() -> None:
    for key in (_PASTE_NAME_KEY, _PASTE_TEXT_KEY, _PASTE_SHAPE_KEY):
        st.session_state.pop(key, None)


@st.dialog("Paste a sequence", width="medium")
def _paste_dialog() -> None:
    name = st.text_input(
        "Name",
        key=_PASTE_NAME_KEY,
        placeholder="From the FASTA header, if it has one",
    )
    text = st.text_area(
        "Sequence, plain or FASTA",
        key=_PASTE_TEXT_KEY,
        height=200,
        placeholder=">pET-GFP\nATGAGCAAAGGAGAAGAACTTTTCACTGGAGTTGTCCCAATTCTTG…",
    )
    shape = st.segmented_control(
        "Shape",
        options=["linear", "circular"],
        format_func=str.capitalize,
        default="linear",
        key=_PASTE_SHAPE_KEY,
    )
    pasted = read_pasted(text)
    problem = pasted.problem
    rules = "Spaces, numbers and line breaks are taken out, and U is read as T."
    if problem is not None:
        st.error(problem)
    elif pasted.sequence:
        st.caption(f"{len(pasted.sequence):,} bp. {rules}")
    else:
        st.caption(rules)
    with st.container(horizontal=True, horizontal_alignment="right", gap="small"):
        if st.button("Cancel", key="home_paste_cancel"):
            _clear_paste()
            st.rerun()
        if st.button(
            "Add to session",
            type="primary",
            key="home_paste_add",
            disabled=not pasted.sequence or problem is not None,
        ):
            batch = get_active_parsed_batch(st.session_state)
            taken = () if batch is None else [u.filename for u in batch.uploads]
            stem = file_stem(name or pasted.header_name or "", taken=taken)
            add_dropped_files(
                st.session_state,
                [genbank_file(stem, pasted.sequence, circular=shape == "circular")],
            )
            _clear_paste()
            st.rerun()


def _name_example(filename: str) -> str:
    parts = split_filename(filename)
    primer = (
        f"primer **{_md(parts.primer)}**" if parts.primer is not None else "no primer"
    )
    return f"`{filename}` → sample **{_md(parts.sample)}** · {primer}"


def _render_splash() -> None:
    st.title("ABI Sauce")
    st.caption(
        "Look at traces and trim them, check reads against a reference, "
        "assemble each sample's reads, and annotate sequences for GenBank."
    )

    nonce = _drop_nonce()
    with st.container(border=True, key="home_drop"):
        files_column, folder_column = st.columns([3, 2], gap="medium")
        with files_column:
            files = st.file_uploader(
                "Drop files or a .zip",
                type=list(UPLOADER_SUFFIXES),
                accept_multiple_files=True,
                key=f"home_drop_files_{nonce}",
            )
        with folder_column:
            # No type filter: what the folder holds besides traces and
            # sequences is skipped here and listed, not hidden by the picker.
            folder = st.file_uploader(
                "Or choose a folder",
                accept_multiple_files="directory",
                key=f"home_drop_folder_{nonce}",
            )
        st.caption(
            "Traces (.ab1) and sequences (FASTA, GenBank, ApE) are kept. Anything "
            "else in a folder or .zip, such as .seq, .txt or PDF files, is "
            "skipped and listed."
        )
        if st.button(
            "Paste a sequence…",
            icon=":material/content_paste:",
            key="home_paste_open",
        ):
            _paste_dialog()

    dropped = [*(files or []), *(folder or [])]
    if dropped:
        with st.spinner("Reading the files…"):
            add_dropped_files(st.session_state, dropped)
        st.session_state[_DROP_NONCE_KEY] = nonce + 1
        st.rerun()

    st.caption(
        "Reloading the page clears the session. Once files are in, Add on the "
        "left adds more, and the Sequence Viewer, Alignments and Assembly "
        "appear at the top."
    )

    # Without the demo trace (an install that left it out), its card isn't shown.
    if can_load_demo_sample():
        demo_column, names_column = st.columns(2)
        with demo_column, st.container(border=True, height="stretch"):
            st.markdown("**Try the demo**")
            st.caption("One ABI trace, to try the Sequence Viewer.")
            if st.button("Open the demo trace", key="home_demo"):
                load_demo_sample(st.session_state)
                st.rerun()
    else:
        (names_column,) = st.columns(1)
    with names_column, st.container(border=True, height="stretch"):
        st.markdown("**File names become samples**")
        st.markdown("  \n".join(_name_example(filename) for filename in _NAME_EXAMPLES))
        st.caption(
            "What comes before the primer is the sample, so a sample's reads are "
            "grouped on Home and assembled together. Run dates, a plate well and "
            "anything after the primer are left out."
        )

    for column, (icon, title, text) in zip(st.columns(4), _TASKS):
        with column, st.container(border=True, height="stretch"):
            st.markdown(f"{icon} **{title}**")
            st.caption(text)


st.set_page_config(page_title="ABI Sauce", layout="wide")

parsed_batch = get_active_parsed_batch(st.session_state)
if parsed_batch is None:
    _render_splash()
    st.stop()


prepared_batch = prepare_batch_for_trim_state(
    parsed_batch,
    get_batch_trim_state(st.session_state),
)

# Reads (traces) and plain sequences are summarised separately: samples,
# trimming, length distributions and ABI QC scores only make sense for reads.
read_records = {
    filename: record
    for filename, record in parsed_batch.parsed_records.items()
    if not is_sequence_only(record)
}
sequence_records = {
    filename: record
    for filename, record in parsed_batch.parsed_records.items()
    if is_sequence_only(record)
}
sample_rows = sample_rows_for_batch(prepared_batch) if read_records else ()
# What the jobs found decides the statuses too, so it is read first.
findings = _job_findings(parsed_batch, prepared_batch) if sample_rows else {}
sample_rows = with_job_findings(sample_rows, findings)
statuses = sample_statuses(sample_rows, read_status_marks(st.session_state))

summary = _session_summary(
    read_count=len(read_records),
    sample_count=len(sample_rows),
    sequence_count=len(sequence_records),
    failed_count=len(parsed_batch.parse_errors),
)
step = next_step(sample_rows, statuses)
with st.container(
    horizontal=True, vertical_alignment="center", gap="medium", key="home_header"
):
    with st.container(width="content", gap=None, key="home_title"):
        st.subheader("This session")
        if summary:
            st.caption(summary)
    if step is not None:
        _render_next(step)

if sample_rows:
    _render_samples(sample_rows, statuses, findings)

if sequence_records:
    st.subheader("Sequences")
    st.caption(
        "FASTA, GenBank and ApE files have no trace, so they are not trimmed. "
        "They open in the Sequence Viewer and are offered as references on the "
        "Alignments page."
    )
    st.dataframe(
        _build_sequence_rows(sequence_records),
        hide_index=True,
        width="stretch",
        column_config={
            "filename": st.column_config.TextColumn("File"),
            "name": st.column_config.TextColumn("Name"),
            "format": st.column_config.TextColumn("Format"),
            "length": st.column_config.NumberColumn("Length (bp)", format="localized"),
            "topology": st.column_config.TextColumn("Topology"),
            "features": st.column_config.NumberColumn("Features", format="%d"),
        },
    )
    st.page_link(
        "pages/01_sequence_viewer.py",
        label="Open in the Sequence Viewer",
        icon=":material/genetics:",
    )

if read_records:
    record_rows = _build_record_rows(read_records)
    length_rows = _build_length_rows(
        read_records,
        {
            filename: trim_result.trimmed_length
            for filename, trim_result in prepared_batch.trim_results.items()
        },
    )
    qc_rows_present = any(_metric_values(record_rows, key) for key, _ in _QC_METRICS)
    with st.expander("Lengths, ABI QC scores and every read"):
        st.markdown("**Sequence length distribution**")
        st.caption(
            "Original and trimmed lengths are overlaid so you can compare how "
            "the current trim settings shift the length distribution across "
            "all loaded reads."
        )
        st.plotly_chart(
            _build_length_distribution_figure(length_rows),
            width="stretch",
            config={"scrollZoom": False, "displayModeBar": False},
        )
        if qc_rows_present:
            st.markdown("**ABI QC score distributions**")
            st.caption(
                "Each panel uses a top marginal boxplot over a histogram so you "
                "can see both spread and shape. Missing ABI QC values are "
                "excluded metric-by-metric."
            )
            st.plotly_chart(
                _build_qc_distribution_figure(record_rows),
                width="stretch",
                config={"scrollZoom": False, "displayModeBar": False},
            )
        st.markdown("**Reads**")
        st.dataframe(
            record_rows,
            hide_index=True,
            width="stretch",
            column_order=(
                "filename",
                "name",
                "sequence_length",
                "orientation",
                *(key for key, _ in _QC_METRICS),
            ),
            column_config={
                "filename": st.column_config.TextColumn("File"),
                "name": st.column_config.TextColumn("ABI sample name"),
                "orientation": st.column_config.TextColumn("Orientation"),
                "trace_score": st.column_config.NumberColumn(
                    "Trace score",
                    format="%.0f",
                ),
                "pup_score": st.column_config.NumberColumn(
                    "PUP score",
                    format="%.0f",
                ),
                "crl_score": st.column_config.NumberColumn(
                    "CRL",
                    format="localized",
                ),
                "sequence_length": st.column_config.NumberColumn(
                    "Length (bp)", format="localized"
                ),
            },
        )

if parsed_batch.parse_errors:
    with st.expander("Files that failed to parse"):
        for filename, message in parsed_batch.parse_errors.items():
            st.error(f"{filename}: {message}")
