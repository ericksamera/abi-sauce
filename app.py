from __future__ import annotations

from collections.abc import Sequence
from urllib.parse import quote

import streamlit as st

from abi_sauce.batch_download_ui import render_batch_download_controls
from abi_sauce.models import is_sequence_only
from abi_sauce.streamlit_cache import prepare_batch_for_trim_state
from abi_sauce.viewer_state import get_batch_trim_state
from abi_sauce.services.batch_export import prepare_batch_download
from abi_sauce.file_drop import UPLOADER_SUFFIXES, add_dropped_files
from abi_sauce.services.batch_parse import UploadedFileLike
from abi_sauce.upload_notices import show_upload_notices
from abi_sauce.upload_state import (
    clear_active_batch,
    get_active_parsed_batch,
)
from abi_sauce.viewer_state import clear_viewer_session_state
from abi_sauce.assembly_state import (
    clear_assembly_session_state,
    read_assembly_session_state,
)
from abi_sauce.alignment_state import (
    clear_alignment_session_state,
    read_alignment_session_state,
)
from abi_sauce.reference_library_state import (
    clear_reference_library_state,
    list_stored_references,
)
from abi_sauce.home_samples import clear_status_marks

_UPLOADER_NONCE_SESSION_KEY = "abi_sauce.uploader_nonce"
_UPLOADER_KEY_PREFIX = "abi_sauce.active_batch_uploads"


# The 🍎 is the logo's too. Each page names its tab after what it shows.
st.set_page_config(page_title="ABI Sauce", page_icon="🍎", layout="wide")


def _active_uploader_key() -> str:
    uploader_nonce = int(st.session_state.get(_UPLOADER_NONCE_SESSION_KEY, 0))
    return f"{_UPLOADER_KEY_PREFIX}.{uploader_nonce}"


def _bump_uploader_nonce() -> None:
    st.session_state[_UPLOADER_NONCE_SESSION_KEY] = (
        int(st.session_state.get(_UPLOADER_NONCE_SESSION_KEY, 0)) + 1
    )


def _clear_active_batch_and_uploader() -> None:
    clear_active_batch(st.session_state)
    clear_viewer_session_state(st.session_state)
    clear_assembly_session_state(st.session_state)
    clear_alignment_session_state(st.session_state)
    clear_reference_library_state(st.session_state)
    clear_status_marks(st.session_state)
    _bump_uploader_nonce()


def _count(count: int, noun: str) -> str:
    plural = {"assembly": "assemblies"}.get(noun, f"{noun}s")
    return f"{count:,} {noun if count == 1 else plural}"


def _session_contents() -> list[str]:
    """What clearing the session takes away, one line each."""
    batch = get_active_parsed_batch(st.session_state)
    records = () if batch is None else tuple(batch.parsed_records.values())
    sequences = [record.name for record in records if is_sequence_only(record)]
    reads = len(records) - len(sequences)
    # Loaded sequences are in the library too, once Alignments has been open.
    references = len(sequences) + sum(
        reference.name not in sequences
        for reference in list_stored_references(st.session_state)
    )
    alignments = len(read_alignment_session_state(st.session_state).alignments_by_id)
    assemblies = len(read_assembly_session_state(st.session_state).assemblies_by_id)
    loaded = [
        _count(number, noun)
        for number, noun in ((reads, "read"), (references, "reference"))
        if number
    ]
    jobs = [
        _count(number, noun)
        for number, noun in ((alignments, "alignment"), (assemblies, "assembly"))
        if number
    ]
    return [
        *([" and ".join(loaded)] if loaded else []),
        *([" and ".join(jobs)] if jobs else []),
        "your trims, edited calls, feature changes and sample marks",
    ]


@st.dialog(
    "Clear session",
    width="small",
    on_dismiss="rerun",
)
def _clear_session_dialog() -> None:
    st.markdown(
        "This removes everything in this session:\n"
        + "\n".join(f"- {line}" for line in _session_contents())
    )
    st.caption("It can't be undone. Your own files aren't touched.")

    confirm_col, cancel_col = st.columns(2)

    with confirm_col:
        confirm_clicked = st.button(
            "Clear session",
            type="primary",
            width="stretch",
            key="confirm_clear_session",
        )

    with cancel_col:
        cancel_clicked = st.button(
            "Cancel", width="stretch", key="cancel_clear_session"
        )

    if cancel_clicked:
        st.rerun()

    if confirm_clicked:
        _clear_active_batch_and_uploader()
        st.rerun()


def _activate_uploaded_files(uploaded_files: Sequence[UploadedFileLike]) -> None:
    with st.spinner("Reading uploaded files..."):
        # Opens folders and .zip files, and queues the notices.
        add_dropped_files(st.session_state, uploaded_files)
    _bump_uploader_nonce()


@st.dialog(
    "Add files",
    width="small",
    on_dismiss="rerun",
)
def _upload_batch_dialog() -> None:
    st.caption(
        "Traces (.ab1) and sequences (FASTA, GenBank, ApE). Anything else in a "
        "folder or .zip is skipped and listed. A file with the name of one "
        "already here replaces it."
    )
    picked_files = st.file_uploader(
        "Drop files or a .zip",
        type=list(UPLOADER_SUFFIXES),
        accept_multiple_files=True,
        key=_active_uploader_key(),
    )
    # No type filter: the rest of the folder is skipped and listed on loading.
    picked_folder = st.file_uploader(
        "Or choose a folder",
        accept_multiple_files="directory",
        key=f"{_active_uploader_key()}_folder",
    )
    uploaded_files = [*(picked_files or []), *(picked_folder or [])]
    # if uploaded_files:
    #     st.write(
    #         {
    #             "selected_files": len(uploaded_files),
    #             "filenames": [uploaded_file.name for uploaded_file in uploaded_files],
    #         }
    #     )

    load_col, cancel_col = st.columns(2)
    with load_col:
        load_clicked = st.button(
            "Add to session",
            type="primary",
            use_container_width=True,
            disabled=not uploaded_files,
        )
    with cancel_col:
        cancel_clicked = st.button("Cancel", use_container_width=True)

    if cancel_clicked:
        _bump_uploader_nonce()
        st.rerun()

    if load_clicked:
        if not uploaded_files:
            st.warning("Choose one or more files to load.")
            return
        _activate_uploaded_files(uploaded_files)
        st.rerun()


def _prepare_active_batch():
    parsed_batch = get_active_parsed_batch(st.session_state)
    if parsed_batch is None or not parsed_batch.parsed_records:
        return None

    return prepare_batch_for_trim_state(
        parsed_batch,
        get_batch_trim_state(st.session_state),
    )


def _build_blast_url() -> str | None:
    prepared_batch = _prepare_active_batch()
    if prepared_batch is None:
        return None

    artifact = prepare_batch_download(
        prepared_batch,
        export_format="fasta",
        concatenate_batch=True,
        filename_stem="abi-sauce-batch",
        require_min_length=True,
        fasta_line_width=None,
    )
    if not artifact.is_downloadable or not isinstance(artifact.data, str):
        return None

    query_text = artifact.data.strip()
    return (
        "https://blast.ncbi.nlm.nih.gov/Blast.cgi"
        "?PROGRAM=blastn"
        "&PAGE_TYPE=BlastSearch"
        "&LINK_LOC=blasthome"
        f"&QUERY={quote(query_text, safe='')}"
    )


@st.dialog("Export reads", width="small")
def _export_dialog() -> None:
    prepared_batch = _prepare_active_batch()
    if prepared_batch is None:
        st.caption("Nothing to export yet.")
        return
    sequences = sum(
        is_sequence_only(record) for record in prepared_batch.parsed_records.values()
    )
    if sequences:
        st.caption(
            "The trimmed reads. References and plasmids download from the "
            "Sequence Viewer."
        )
    render_batch_download_controls(
        prepared_batch=prepared_batch,
        key_prefix="abi_sauce.sidebar_download",
        default_filename_stem="abi-sauce-trim",
    )


active_parsed_batch = get_active_parsed_batch(st.session_state)

has_loaded_files = active_parsed_batch is not None and bool(
    active_parsed_batch.parsed_records
)
pages = [
    st.Page("pages/00_home.py", title="Home", icon=":material/home:"),
    # One viewer for traces and plain sequences. Its tab shows once files are
    # loaded. Until then it stays registered but hidden, so a reload or a saved
    # link to it opens its own file picker instead of "Page not found".
    st.Page(
        "pages/01_sequence_viewer.py",
        title="Sequence Viewer",
        icon=":material/genetics:",
        visibility="visible" if has_loaded_files else "hidden",
    ),
]

# Alignments and Assembly need loaded files, so they are listed only then.
# With every other page hidden, Streamlit shows no page tabs at all.
if has_loaded_files:
    pages.extend(
        [
            st.Page(
                "pages/04_alignments.py",
                title="Alignments",
                icon=":material/account_tree:",
            ),
            st.Page(
                "pages/03_assembly.py",
                title="Assembly",
                icon=":material/merge_type:",
            ),
        ]
    )

current_page = st.navigation(
    pages,
    position="top",
)

st.logo("🍎", size="large")

# The viewers fill the window down to 12 px above its bottom (FILL_GAP in the
# viewer's JS), so trim Streamlit's padding under the last element (160 px) to
# match, and the sides and top with it; 8 px on the left puts the rail's icons
# under the logo. These are Streamlit's own test ids, not a public API: check
# this still applies after a Streamlit upgrade.
st.html("""
<style>
[data-testid='stMainBlockContainer'] {padding: 68px 24px 12px 8px}
/* The rail: each tool's name under its icon. */
.st-key-session_rail :is(button, a) {width: 52px; min-height: 46px; padding: 4px 0}
.st-key-session_rail :is(button, a) > div,
.st-key-session_rail :is(button, a) > div > span
  {display: flex; flex-direction: column; align-items: center; gap: 1px}
.st-key-session_rail p {font-size: 12px}
</style>
""")

rail_and_page = st.container(horizontal=True, gap="small")
with rail_and_page:
    # The session tools: a rail of named icons beside every page.
    with st.container(
        width=52, gap="xsmall", horizontal_alignment="center", key="session_rail"
    ):
        if st.button(
            "Add",
            icon=":material/add:",
            help="Add files",
            type="tertiary",
            key="rail_add_files",
        ):
            _upload_batch_dialog()
        # The reads' export and BLAST, on every page; an assembly's are in the
        # Assembly page's ⋯ menu.
        if has_loaded_files:
            if st.button(
                "Export",
                icon=":material/download:",
                help="Export reads",
                type="tertiary",
                key="rail_export",
            ):
                _export_dialog()
            blast_url = _build_blast_url()
            if blast_url is not None and len(blast_url) <= 60_000:
                st.link_button(
                    "BLAST",
                    blast_url,
                    icon=":material/travel_explore:",
                    help="BLAST the trimmed reads",
                    type="tertiary",
                )
        if st.button(
            "Clear",
            type="tertiary",
            key="clear_batch",
            icon=":material/delete_sweep:",
            help="Clear the session…",
            disabled=active_parsed_batch is None,
        ):
            _clear_session_dialog()
    page_area = st.container()

with page_area:
    show_upload_notices(st.session_state)
    current_page.run()
