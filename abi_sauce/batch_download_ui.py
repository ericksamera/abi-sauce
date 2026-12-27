from __future__ import annotations

from typing import cast

import streamlit as st

from abi_sauce.batch import ExportFormat
from abi_sauce.exceptions import ExportError
from abi_sauce.read_list_text import left_out_text
from abi_sauce.services.batch_export import prepare_batch_download
from abi_sauce.services.batch_trim import PreparedBatch


def _reads(count: int) -> str:
    return f"{count:,} read{'' if count == 1 else 's'}"


def render_batch_download_controls(
    *,
    prepared_batch: PreparedBatch,
    key_prefix: str,
    default_filename_stem: str = "",
    button_label: str | None = None,
) -> None:
    """The controls for downloading the trimmed reads.

    ``button_label`` is "Download 18 reads" when left out.
    """
    export_format = cast(
        ExportFormat,
        st.selectbox(
            "Format",
            options=["fasta", "fastq"],
            format_func=str.upper,
            key=f"{key_prefix}.export_format",
        ),
    )

    concatenate_batch = st.checkbox(
        "All reads in one file",
        value=True,
        key=f"{key_prefix}.concatenate_batch",
    )
    if not concatenate_batch:
        st.caption("One file per read, in a .zip.")

    filename_stem = st.text_input(
        "File name",
        value=default_filename_stem,
        key=f"{key_prefix}.filename_stem",
    )
    exclude_failed_min_length = st.checkbox(
        "Leave out reads that are too short",
        key=f"{key_prefix}.exclude_failed_min_length",
        value=True,
    )

    try:
        download_artifact = prepare_batch_download(
            prepared_batch,
            export_format=export_format,
            concatenate_batch=bool(concatenate_batch),
            filename_stem=filename_stem,
            require_min_length=bool(exclude_failed_min_length),
        )
    except ExportError as exc:
        st.warning(str(exc))
        return

    count = len(download_artifact.eligible_records)
    left_out = download_artifact.ineligible_reasons
    reasons_by_name = {
        filename: (
            "nothing kept"
            if not prepared_batch.trim_results[filename].trimmed_length
            else ", ".join(reasons)
        )
        for filename, reasons in left_out
    }
    summary = left_out_text(reasons_by_name)
    st.caption(f"{_reads(count)} · {summary}" if summary else _reads(count))

    if not download_artifact.is_downloadable:
        st.warning("No read can be exported with these choices.")
        return

    @st.fragment
    def _download_fragment() -> None:
        st.download_button(
            label=button_label or f"Download {_reads(count)}",
            type="primary",
            data=download_artifact.data,
            file_name=download_artifact.filename,
            mime=download_artifact.mime,
            key=f"{key_prefix}.download_button",
        )

    _download_fragment()
