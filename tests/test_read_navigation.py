from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path
from typing import Any

import pytest
from streamlit.testing.v1 import AppTest

from abi_sauce.alignment_state import create_alignment_definition
from abi_sauce.alignment_viewer import (
    build_alignment_viewer_payload,
    grid_from_reference_single,
    read_on_strand,
)
from abi_sauce.models import SequenceOrientation, SequenceRecord, SequenceUpload
from abi_sauce.orientation import orient_sequence, reverse_complement_sequence
from abi_sauce.read_navigation import (
    OpenReadRequest,
    ReadStrand,
    TrimReadRequest,
    clear_read_arrival,
    keep_arrival_orientation_only,
    keep_window_for_trim,
    orientation_on_strand,
    parse_open_read_request,
    parse_trim_read_request,
    read_alignment_focus,
    read_read_arrival,
    shown_orientation,
    store_alignment_focus,
    store_read_arrival,
)
from abi_sauce.services.batch_parse import parse_uploads
from abi_sauce.services.batch_trim import apply_trim_configs
from abi_sauce.services.reference_alignment import compute_reference_alignment
from abi_sauce.trace_viewer import display_trim_windows, trim_config_for_display_window
from abi_sauce.trimming import TrimConfig, trim_sequence_record
from abi_sauce.upload_state import set_active_parsed_batch
from tests.test_trace_viewer import _make_record

_ROOT = Path(__file__).resolve().parents[1]
_SEQUENCE_VIEWER_PAGE = str(_ROOT / "pages" / "01_sequence_viewer.py")
_ALIGNMENTS_PAGE = str(_ROOT / "pages" / "04_alignments.py")
_CONFIG = TrimConfig(quality_trim_enabled=True)


# ---- requests ---------------------------------------------------------------------


def test_open_read_requests_carry_the_base_and_where_it_came_from() -> None:
    request = parse_open_read_request(
        {
            "source": "a.ab1",
            "strand": "reverse_complement",
            "index": 92,
            "column": 851,
            "position": 852,
            "where": "Reference 852",
            "call": "A (Q11)",
        }
    )
    assert request == OpenReadRequest(
        source="a.ab1",
        index=92,
        strand="reverse_complement",
        column=851,
        position=852,
        where="Reference 852",
        call="A (Q11)",
    )
    # Odd values are dropped rather than trusted.
    loose = parse_open_read_request(
        {"source": "a.ab1", "strand": "up", "index": -1, "position": 0, "call": 3}
    )
    assert loose == OpenReadRequest(source="a.ab1")
    assert parse_open_read_request({"source": "a.ab1", "index": True}) == (
        OpenReadRequest(source="a.ab1")
    )


def test_trim_read_requests_need_a_read_a_strand_a_base_and_a_side() -> None:
    value = {"source": "a.ab1", "strand": "forward", "index": 5, "side": "after"}
    assert parse_trim_read_request(value) == TrimReadRequest(
        source="a.ab1", strand="forward", index=5, side="after"
    )
    for broken in (
        None,
        {**value, "source": ""},
        {**value, "strand": "both"},
        {**value, "index": -2},
        {**value, "index": 1.5},
        {**value, "side": "middle"},
    ):
        assert parse_trim_read_request(broken) is None


@pytest.mark.parametrize(
    ("strand", "side", "expected"),
    [
        # Displayed read of 100 bases keeping 10..90; the base is strand index 40.
        ("forward", "before", (40, 90)),
        ("forward", "after", (10, 41)),
        # Strand index 40 is displayed base 59; the read runs the other way.
        ("reverse_complement", "before", (10, 60)),
        ("reverse_complement", "after", (59, 90)),
    ],
)
def test_trims_follow_the_alignments_reading_direction(
    strand: ReadStrand, side: str, expected: tuple[int, int]
) -> None:
    request = TrimReadRequest(source="a", strand=strand, index=40, side=side)  # type: ignore[arg-type]
    assert (
        keep_window_for_trim(request, length=100, keep_start=10, keep_end=90)
        == expected
    )


def test_trims_that_change_nothing_or_miss_the_read_are_refused() -> None:
    def window(index: int, side: str) -> tuple[int, int] | None:
        request = TrimReadRequest(source="a", strand="forward", index=index, side=side)  # type: ignore[arg-type]
        return keep_window_for_trim(request, length=100, keep_start=10, keep_end=90)

    assert window(10, "before") is None  # already the first kept base
    assert window(89, "after") is None  # already the last kept base
    assert window(5, "before") is None  # outside the kept window
    assert window(120, "after") is None  # outside the read


def test_orientation_on_strand() -> None:
    assert orientation_on_strand("forward", "forward") == "forward"
    assert orientation_on_strand("forward", "reverse_complement") == (
        "reverse_complement"
    )
    assert orientation_on_strand("reverse_complement", "reverse_complement") == (
        "forward"
    )


# ---- coordinates against real alignments ------------------------------------------


def _record(orientation: SequenceOrientation) -> SequenceRecord:
    return _make_record(length=160, orientation=orientation, seed=11)


def _single_alignment(
    record: SequenceRecord, *, reverse_reference: bool
) -> tuple[Any, Any, dict[str, Any]]:
    """Align a record's displayed, trimmed bases against a reference that holds
    them with flanks, on either strand; return the prepared batch, the grid
    and the viewer payload."""
    batch = parse_uploads(
        [SequenceUpload("r.ab1", b"x")], parse_upload=lambda _upload: record
    )
    prepared = apply_trim_configs(batch, default_trim_config=_CONFIG)
    trimmed = trim_sequence_record(record, _CONFIG).record
    shown = orient_sequence(trimmed.sequence, record.orientation)
    reference = "GATTACAGATTACAGATTAC" + shown + "CATTAGCATTAGCATTAGCA"
    if reverse_reference:
        reference = reverse_complement_sequence(reference)
    computed = compute_reference_alignment(
        prepared,
        source_filename="r.ab1",
        reference_text=f">ref\n{reference}",
        reference_name="ref",
    )
    grid = grid_from_reference_single(
        computed.alignment_result, source_filename="r.ab1"
    )
    (row,) = grid.rows
    payload = build_alignment_viewer_payload(
        grid,
        alignment_id="aln",
        title="aln",
        row_reads={
            "r.ab1": read_on_strand(
                prepared.parsed_records["r.ab1"],
                prepared.trim_results["r.ab1"],
                strand=row.strand,
            )
        },
    )
    return prepared, grid, payload


@pytest.mark.parametrize("orientation", ["forward", "reverse_complement"])
@pytest.mark.parametrize("reverse_reference", [False, True])
def test_a_rows_bases_are_the_bases_the_sequence_viewer_shows(
    orientation: SequenceOrientation, reverse_reference: bool
) -> None:
    record = _record(orientation)
    _prepared, grid, payload = _single_alignment(
        record, reverse_reference=reverse_reference
    )
    (row,) = grid.rows
    assert row.strand == ("reverse_complement" if reverse_reference else "forward")
    (payload_row,) = payload["rows"]
    read = payload_row["read"]
    first = payload_row["query"]["first"]
    assert read["length"] == 160

    # The Sequence Viewer opens the read the way round the alignment has it.
    shown = orient_sequence(
        record.sequence, orientation_on_strand(record.orientation, row.strand)
    )
    checked = 0
    query = first
    for base in row.bases:
        if base in " -":
            continue
        assert shown[read["kept"][0] + query] == base
        query += 1
        checked += 1
    assert checked == read["kept"][1] - read["kept"][0]
    assert read["window"][0] <= read["kept"][0] < read["kept"][1] <= read["window"][1]


@pytest.mark.parametrize("orientation", ["forward", "reverse_complement"])
@pytest.mark.parametrize("reverse_reference", [False, True])
@pytest.mark.parametrize("side", ["before", "after"])
def test_a_trim_from_the_alignment_keeps_up_to_that_base(
    orientation: SequenceOrientation, reverse_reference: bool, side: str
) -> None:
    record = _record(orientation)
    prepared, grid, payload = _single_alignment(
        record, reverse_reference=reverse_reference
    )
    (row,) = grid.rows
    read = payload["rows"][0]["read"]
    index = read["kept"][0] + 30  # strand index of a base well inside the read
    request = TrimReadRequest(
        source="r.ab1", strand=row.strand, index=index, side=side  # type: ignore[arg-type]
    )
    result = prepared.trim_results["r.ab1"]
    windows = display_trim_windows(result, orientation=record.orientation)
    window = keep_window_for_trim(
        request,
        length=result.original_length,
        keep_start=windows.keep_start,
        keep_end=windows.keep_end,
    )
    assert window is not None
    config = trim_config_for_display_window(
        _CONFIG,
        result,
        orientation=record.orientation,
        keep_start=window[0],
        keep_end=window[1],
    )
    after = read_on_strand(
        record, trim_sequence_record(record, config), strand=row.strand
    )
    if side == "before":
        assert after["kept"] == [index, read["kept"][1]]
    else:
        assert after["kept"] == [read["kept"][0], index + 1]


# ---- arrival and focus in session state ---------------------------------------------


def test_an_arrival_shows_the_read_as_the_alignment_has_it_until_dropped() -> None:
    state: dict[str, Any] = {}
    request = OpenReadRequest(
        source="b.ab1", index=20, strand="reverse_complement", column=7, position=8
    )
    arrival = store_read_arrival(
        state,
        request,
        record_orientation="forward",
        alignment_id="aln",
        alignment_name="Both",
    )
    assert read_read_arrival(state) == arrival
    assert arrival.orientation == "reverse_complement"
    assert arrival.base == 20
    assert (
        shown_orientation(state, record_name="b.ab1", record_orientation="forward")
        == "reverse_complement"
    )
    assert (
        shown_orientation(state, record_name="a.ab1", record_orientation="forward")
        == "forward"
    )

    keep_arrival_orientation_only(state)
    kept = read_read_arrival(state)
    assert kept is not None and kept.orientation is None and kept.base is None
    assert kept.alignment_id == "aln"
    assert (
        shown_orientation(state, record_name="b.ab1", record_orientation="forward")
        == "forward"
    )

    store_alignment_focus(state, kept)
    focus = read_alignment_focus(state)
    assert focus is not None
    assert (focus["alignment_id"], focus["column"], focus["position"]) == (
        "aln",
        7,
        8,
    )
    clear_read_arrival(state)
    assert read_read_arrival(state) is None


def _two_read_state() -> dict[str, Any]:
    records = {
        "a.ab1": _make_record(length=60, seed=1),
        "b.ab1": _make_record(length=60, seed=2),
    }
    batch = parse_uploads(
        [SequenceUpload(name, b"x") for name in records],
        parse_upload=lambda upload: records[upload.filename],
    )
    state: dict[str, Any] = {}
    set_active_parsed_batch(state, batch)
    return state


def _component_payload(app: AppTest, name: str) -> dict[str, Any]:
    (component,) = [
        element
        for element in app.main
        if element.type == "bidi_component"
        and element.proto.component_name == name  # type: ignore[attr-defined]
    ]
    return json.loads(component.proto.json)  # type: ignore[attr-defined]


def test_the_sequence_viewer_opens_the_read_at_the_base_with_a_way_back() -> None:
    state = _two_read_state()
    arrival = store_read_arrival(
        state,
        OpenReadRequest(
            source="b.ab1",
            index=20,
            strand="reverse_complement",
            where="Reference 852",
            call="A (Q11)",
        ),
        record_orientation="forward",
        alignment_id="aln",
        alignment_name="hisG_reads",
    )
    state["abi_sauce.viewer.selected_record_name"] = "b.ab1"
    app = AppTest.from_file(_SEQUENCE_VIEWER_PAGE, default_timeout=30)
    for key, value in state.items():
        app.session_state[key] = value
    app.run()

    assert not app.exception
    payload = _component_payload(app, "abi_sauce_trace_viewer")
    assert payload["record"] == "b.ab1"
    assert payload["orientation"] == "reverse_complement"
    assert payload["focus"] == {"record": "b.ab1", "base": 20, "nonce": arrival.nonce}
    assert app.button(key="sample_viewer.arrival_back").label == "Back to alignment"
    bar = " ".join(markdown.value for markdown in app.markdown)
    assert r"From **hisG\_reads**, reference 852" in bar
    assert "shown reverse-complemented, as in the alignment" in bar
    # The record itself keeps its own orientation.
    assert app.session_state["abi_sauce.viewer.selected_record_name"] == "b.ab1"
    batch = app.session_state["abi_sauce.active_parsed_batch"]
    assert batch.parsed_records["b.ab1"].orientation == "forward"

    # Another sample: the bar goes, and so does the flip.
    app.button(key="sample_viewer.previous_sample").click().run()
    assert not app.exception
    assert read_read_arrival(app.session_state) is None
    assert not [button for button in app.button if button.label == "Back to alignment"]


def test_the_alignments_page_centres_the_column_a_read_was_opened_at() -> None:
    from tests.test_alignment_viewer import _alignment_batch

    batch, reference = _alignment_batch()
    state: dict[str, Any] = {}
    set_active_parsed_batch(state, batch)
    app = AppTest.from_file(_ALIGNMENTS_PAGE, default_timeout=30)
    for key, value in state.items():
        app.session_state[key] = value
    app.run()
    first = create_alignment_definition(
        app.session_state,
        name="first",
        source_filenames=("a.ab1", "b.ab1"),
        engine_kind="reference_multi",
        reference_name="ref",
        reference_text=f">ref\n{reference}",
    )
    create_alignment_definition(
        app.session_state,
        name="second",
        source_filenames=("a.ab1",),
        engine_kind="reference_single",
        reference_name="ref",
        reference_text=f">ref\n{reference}",
    )
    app.run()
    assert _component_payload(app, "abi_sauce_alignment_viewer")["title"] == "second"

    arrival = replace(
        store_read_arrival(
            app.session_state,
            OpenReadRequest(source="b.ab1", index=3, column=40, position=41),
            record_orientation="forward",
            alignment_id=first.alignment_id,
            alignment_name="first",
        )
    )
    store_alignment_focus(app.session_state, arrival)
    app.run()

    assert not app.exception
    payload = _component_payload(app, "abi_sauce_alignment_viewer")
    assert payload["title"] == "first"
    assert payload["focus"]["column"] == 40
    assert payload["focus"]["position"] == 41
    assert read_alignment_focus(app.session_state) is None
    rows = {row["source"]: row for row in payload["rows"]}
    assert rows["a.ab1"]["read"]["kept"][1] > rows["a.ab1"]["read"]["kept"][0]
    assert rows["a.ab1"]["query"] == {"first": 0}


def test_an_arrival_remembers_the_page_it_came_from() -> None:
    state: dict[str, Any] = {}
    request = OpenReadRequest(source="a.ab1", index=3)
    store_read_arrival(
        state,
        request,
        record_orientation="forward",
        alignment_id="assembly-1",
        alignment_name="EM3",
        page="assembly",
    )
    arrival = read_read_arrival(state)
    assert arrival is not None and arrival.page == "assembly"
    # Stored before pages were recorded: back to the Alignments page.
    del state["abi_sauce.read_navigation.arrival"]["page"]
    arrival = read_read_arrival(state)
    assert arrival is not None and arrival.page == "alignments"
    state["abi_sauce.read_navigation.arrival"]["page"] = "elsewhere"
    assert read_read_arrival(state) is None
