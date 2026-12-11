from __future__ import annotations

import json
from pathlib import Path

from streamlit.testing.v1 import AppTest

from abi_sauce.models import SequenceUpload
from abi_sauce.orientation_state import set_shown_orientation
from abi_sauce.parsers.sequence_files import parse_sequence_upload
from abi_sauce.services.batch_parse import parse_uploads
from abi_sauce.upload_state import set_active_parsed_batch
from tests.test_trace_viewer import _make_record

_PAGE = str(Path(__file__).resolve().parents[1] / "pages" / "01_sequence_viewer.py")


def _sample_viewer() -> AppTest:
    uploads = (SequenceUpload("a.ab1", b"a"), SequenceUpload("b.ab1", b"bb"))
    batch = parse_uploads(
        uploads,
        parse_upload=lambda upload: _make_record(seed=upload.size_bytes),
    )
    state: dict[str, object] = {}
    set_active_parsed_batch(state, batch)

    app = AppTest.from_file(_PAGE, default_timeout=30)
    for key, value in state.items():
        app.session_state[key] = value
    return app


def _elements_of_type(app: AppTest, element_type: str) -> list[object]:
    return [element for element in app.main if element.type == element_type]


def test_sample_viewer_mounts_trace_viewer_by_default() -> None:
    app = _sample_viewer().run()

    assert not app.exception
    components = _elements_of_type(app, "bidi_component")
    assert len(components) == 1
    assert not _elements_of_type(app, "plotly_chart")

    proto = components[0].proto  # type: ignore[attr-defined]
    assert proto.component_name == "abi_sauce_trace_viewer"
    payload = json.loads(proto.json)
    assert payload["record"] == "a.ab1"
    assert len(payload["bases"]) == 60
    # Default batch trim: Mott quality trimming removes the low-quality ends.
    assert payload["trim"]["quality_trimmed"] is True
    assert (payload["trim"]["keep_start"], payload["trim"]["keep_end"]) == (6, 51)


def test_trace_header_has_no_toggles_and_offers_the_viewer_switch() -> None:
    app = _sample_viewer().run()

    assert not app.exception
    # Reverse-complement moved into the viewer's toolbar; Classic chart is gone.
    assert not app.toggle
    assert not _elements_of_type(app, "plotly_chart")
    (component,) = _elements_of_type(app, "bidi_component")
    payload = json.loads(component.proto.json)  # type: ignore[attr-defined]
    assert payload["ui"]["can_orient"] is True


def test_sample_viewer_payload_follows_reverse_complement() -> None:
    app = _sample_viewer()
    # What the viewer's switch does (through set_shown_orientation).
    assert set_shown_orientation(
        app.session_state, record_name="a.ab1", orientation="reverse_complement"
    )
    app.run()

    assert not app.exception
    (component,) = _elements_of_type(app, "bidi_component")
    payload = json.loads(component.proto.json)  # type: ignore[attr-defined]
    assert payload["orientation"] == "reverse_complement"
    # Raw keeps 6..51 of 60; displayed reverse-complemented that is 9..54.
    assert (payload["trim"]["keep_start"], payload["trim"]["keep_end"]) == (9, 54)


def test_sample_viewer_lists_kept_length_in_sample_labels() -> None:
    app = _sample_viewer().run()

    (selectbox,) = app.selectbox
    # The synthetic traces are random noise, so every kept base is a mixed peak.
    assert list(selectbox.options) == [
        "a.ab1  ·  ⚠ 45 mixed peaks  ·  45 bp kept, mean Q40",
        "b.ab1  ·  ⚠ 45 mixed peaks  ·  45 bp kept, mean Q40",
    ]
    (component,) = _elements_of_type(app, "bidi_component")
    payload = json.loads(component.proto.json)  # type: ignore[attr-defined]
    assert payload["ui"] == {"can_undo": False, "can_redo": False, "can_orient": True}
    assert payload["qc"]["flags"] == []
    assert len(payload["second_base"]) == 60


def test_sample_viewer_next_button_selects_the_next_sample() -> None:
    app = _sample_viewer().run()
    app.button(key="sample_viewer.next_sample").click().run()

    assert not app.exception
    (component,) = _elements_of_type(app, "bidi_component")
    assert json.loads(component.proto.json)["record"] == "b.ab1"  # type: ignore[attr-defined]
    assert app.button(key="sample_viewer.next_sample").disabled


def _mixed_batch_app(page: str = _PAGE) -> AppTest:
    from tests.test_sequence_files import _GENBANK

    uploads = (
        SequenceUpload("a.ab1", b"a"),
        SequenceUpload("b.ab1", b"bb"),
        SequenceUpload("plasmid.gb", _GENBANK.encode()),
    )
    batch = parse_uploads(
        uploads,
        parse_upload=lambda upload: (
            parse_sequence_upload(upload)
            if upload.suffix == "gb"
            else _make_record(seed=upload.size_bytes)
        ),
    )
    state: dict[str, object] = {}
    set_active_parsed_batch(state, batch)
    app = AppTest.from_file(page, default_timeout=30)
    for key, value in state.items():
        app.session_state[key] = value
    return app


def test_sample_viewer_shows_sequence_view_for_plain_sequences() -> None:
    app = _mixed_batch_app().run()
    (selectbox,) = app.selectbox
    assert selectbox.options[2] == (
        "plasmid.gb  ·  GenBank  ·  60 bp  ·  circular  ·  4 features"
    )
    selectbox.select("plasmid.gb").run()

    assert not app.exception
    (component,) = _elements_of_type(app, "bidi_component")
    proto = component.proto  # type: ignore[attr-defined]
    assert proto.component_name == "abi_sauce_sequence_viewer"
    payload = json.loads(proto.json)
    assert payload["topology"] == "circular"
    assert [feature["name"] for feature in payload["features"]] == [
        "P test",
        "fwd CDS",
        "rev gene",
        "misc feature",
    ]
    assert payload["mode"] == "viewer"
    assert payload["select"] is None
    # No trace: no classic chart toggle and no trimming controls, but a button
    # for the map and features dialog.
    assert [toggle.label for toggle in app.toggle] == ["Reverse-complement"]
    assert not app.number_input
    assert app.button(key="sample_viewer.features_button").label == (
        "Map and features (4)"
    )


def test_alignments_page_offers_plain_sequences_as_references_only() -> None:
    alignments_page = str(Path(_PAGE).with_name("04_alignments.py"))
    app = _mixed_batch_app(alignments_page).run()

    assert not app.exception
    references = app.session_state["abi_sauce.reference_library.references_by_id"]
    assert [
        (reference.name, len(reference.reference_text))
        for reference in references.values()
    ] == [("TESTPLASMID", len(">TESTPLASMID\n") + 60)]
