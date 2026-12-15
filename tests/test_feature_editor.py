"""The Sequence Viewer's feature editor: dialogs, viewer requests, Undo, ORFs."""

from __future__ import annotations

import json
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import pytest
import streamlit as st
from streamlit.testing.v1 import AppTest

from abi_sauce import feature_editor
from abi_sauce.models import SequenceFeature, SequenceRecord, SequenceUpload
from abi_sauce.services.batch_parse import parse_uploads
from abi_sauce.upload_state import (
    add_uploaded_files_to_active_batch,
    get_active_parsed_batch,
    set_active_parsed_batch,
    update_active_parsed_record,
)
from tests.test_sequence_files import _GENBANK

_PAGE = str(Path(__file__).resolve().parents[1] / "pages" / "01_sequence_viewer.py")
_REQUEST_KEY = "sample_viewer.feature_editor.request"
_SELECTION_KEY = "sample_viewer.feature_selection"
_ORF = "ATG" + "GCTGAAAAACTG" * 30 + "TAA"
_SEQUENCE = "CCCCC" + _ORF + "GGGGG"  # the ORF is 6..371
_FASTA = f">insert\n{_SEQUENCE}\n".encode()
_LINEAR_GENBANK = _GENBANK.replace("circular", "linear  ")


def _app(*uploads: SequenceUpload) -> AppTest:
    app = AppTest.from_file(_PAGE, default_timeout=30)
    state: dict[str, object] = {}
    set_active_parsed_batch(state, parse_uploads(uploads))
    for key, value in state.items():
        app.session_state[key] = value
    return app


def _record(app: AppTest, name: str) -> SequenceRecord:
    batch = get_active_parsed_batch(
        {
            "abi_sauce.active_parsed_batch": app.session_state[
                "abi_sauce.active_parsed_batch"
            ]
        }
    )
    assert batch is not None
    return batch.parsed_records[name]


def _payloads(app: AppTest) -> list[dict[str, object]]:
    return [
        json.loads(element.proto.json)  # type: ignore[attr-defined]
        for element in app.main
        if element.type == "bidi_component"
    ]


def _button(app: AppTest, label: str) -> Any:
    (button,) = [button for button in app.button if button.label == label]
    return button


def _dialog_add_button(app: AppTest) -> Any:
    # The toolbar's Add feature has a key; the dialog's does not.
    return next(
        button
        for button in app.button
        if button.label == "Add feature" and button.key is None
    )


def test_adding_a_cds_from_the_dialog_then_undoing_it() -> None:
    app = _app(SequenceUpload("insert.fasta", _FASTA))
    app.session_state[_REQUEST_KEY] = {
        "mode": "add",
        "location": "6..371",
        "record": "insert.fasta",
        "nonce": 7,
    }
    app.run()
    assert not app.exception
    assert app.text_input(key="sample_viewer.feature_editor.7.location").value == (
        "6..371"
    )
    # A new feature starts as a region with no direction; CDS takes one.
    assert app.selectbox(key="sample_viewer.feature_editor.7.kind").value == (
        "misc_feature"
    )
    app.text_input(key="sample_viewer.feature_editor.7.name").input("hisD")
    app.selectbox(key="sample_viewer.feature_editor.7.kind").select("CDS").run()
    assert not app.exception
    (direction,) = app.get("button_group")
    assert direction.value == "forward"  # type: ignore[union-attr]
    assert "121 codons, no stop inside" in app.markdown[-1].value
    # Clicking the chosen direction again keeps it chosen.
    direction.set_value(None).run()  # type: ignore[union-attr]
    assert app.get("button_group")[0].value == "forward"  # type: ignore[union-attr]
    assert not app.error

    _dialog_add_button(app).click().run()

    assert not app.exception
    (feature,) = _record(app, "insert.fasta").features
    assert (feature.name, feature.kind, feature.strand, feature.parts) == (
        "hisD",
        "CDS",
        1,
        ((5, 371),),
    )
    assert feature.translation_table == 11
    assert app.session_state[_SELECTION_KEY]["feature"] == 0
    (payload,) = _payloads(app)
    assert payload["editable"] is True
    features = payload["features"]
    assert isinstance(features, list)
    assert [item["name"] for item in features] == ["hisD"]
    # The viewer's status bar says so (nothing follows the viewer on the page).
    assert payload["unsaved"] == (
        "Features changed here: download GenBank to keep them"
    )

    _button(app, "Undo").click().run()
    assert not app.exception
    assert _record(app, "insert.fasta").features == ()
    assert not [button for button in app.button if button.label == "Undo"]


def test_a_cds_needs_a_direction() -> None:
    app = _app(SequenceUpload("insert.fasta", _FASTA))
    app.session_state[_REQUEST_KEY] = {
        "mode": "add",
        "location": "6..371",
        "kind": "CDS",
        "direction": "none",
        "record": "insert.fasta",
        "nonce": 3,
    }
    app.run()

    assert not app.exception
    assert [error.value for error in app.error] == [
        "A CDS reads one way: pick Forward or Reverse."
    ]
    assert _dialog_add_button(app).disabled


def test_add_feature_from_the_toolbar_waits_for_a_location() -> None:
    app = _app(SequenceUpload("insert.fasta", _FASTA)).run()
    app.button(key="sample_viewer.add_feature_button").click().run()

    assert not app.exception
    (location,) = [text for text in app.text_input if text.label == "Location"]
    assert location.value == ""
    assert not app.error
    assert _dialog_add_button(app).disabled
    location.input("6..371").run()
    assert not app.error
    assert not _dialog_add_button(app).disabled
    location.input("371..6").run()
    assert [error.value for error in app.error] == [
        "371 comes after 6: give the lower position first."
    ]


def test_a_search_match_keeps_its_strand_when_the_type_changes() -> None:
    app = _app(SequenceUpload("insert.fasta", _FASTA))
    app.session_state[_REQUEST_KEY] = {
        "mode": "add",
        "location": "6..25",
        "direction": "reverse",
        "record": "insert.fasta",
        "nonce": 4,
    }
    app.run()
    app.text_input(key="sample_viewer.feature_editor.4.name").input("hisD-R")
    # A primer would start forward, but the match was on the other strand.
    app.selectbox(key="sample_viewer.feature_editor.4.kind").select("primer_bind").run()
    assert app.get("button_group")[0].value == "reverse"  # type: ignore[union-attr]
    _dialog_add_button(app).click().run()

    assert not app.exception
    (feature,) = _record(app, "insert.fasta").features
    assert (feature.name, feature.kind, feature.strand, feature.parts) == (
        "hisD-R",
        "primer_bind",
        -1,
        ((5, 25),),
    )


def test_a_feature_at_every_search_match_in_one_change() -> None:
    app = _app(SequenceUpload("insert.fasta", _FASTA))
    app.session_state[_REQUEST_KEY] = {
        "mode": "add",
        "matches": [
            {"location": "6..11", "direction": "forward"},
            {"location": "18..23", "direction": "reverse"},
            {"location": "30..35", "direction": "none"},
        ],
        "record": "insert.fasta",
        "nonce": 5,
    }
    app.run()
    assert not app.exception
    assert "**3 matches**, each on the strand it was found on" in [
        markdown.value for markdown in app.markdown
    ]
    assert not [text for text in app.text_input if text.label == "Location"]
    app.text_input(key="sample_viewer.feature_editor.5.name").input("site")
    _button(app, "Add 3 features").click().run()

    assert not app.exception
    features = _record(app, "insert.fasta").features
    assert [(f.name, f.strand, f.parts) for f in features] == [
        ("site", 1, ((5, 11),)),
        ("site", -1, ((17, 23),)),
        ("site", 0, ((29, 35),)),
    ]
    assert app.session_state[_SELECTION_KEY]["feature"] == 0
    _button(app, "Undo").click().run()
    assert _record(app, "insert.fasta").features == ()


def test_a_cds_cannot_go_on_matches_that_read_both_ways() -> None:
    app = _app(SequenceUpload("insert.fasta", _FASTA))
    app.session_state[_REQUEST_KEY] = {
        "mode": "add",
        "kind": "CDS",
        "matches": [
            {"location": "6..11", "direction": "forward"},
            {"location": "30..35", "direction": "none"},
        ],
        "record": "insert.fasta",
        "nonce": 6,
    }
    app.run()

    assert [error.value for error in app.error] == [
        "A CDS reads one way, but 1 of these matches read the same on both strands."
    ]
    assert _button(app, "Add 2 features").disabled


def test_editing_a_feature_from_a_file_keeps_its_place() -> None:
    app = _app(SequenceUpload("gene.gb", _LINEAR_GENBANK.encode()))
    app.session_state[_REQUEST_KEY] = {
        "mode": "edit",
        "index": 3,
        "record": "gene.gb",
        "nonce": 2,
    }
    app.run()
    assert not app.exception
    assert app.text_input(key="sample_viewer.feature_editor.2.location").value == (
        "50..55"
    )
    assert app.text_input(key="sample_viewer.feature_editor.2.note").value == "unnamed"
    app.text_input(key="sample_viewer.feature_editor.2.name").input("GC stretch")
    app.get("button_group")[0].set_value("none")  # type: ignore[union-attr]
    _button(app, "Save changes").click().run()

    assert not app.exception
    features = _record(app, "gene.gb").features
    assert len(features) == 4
    assert (features[3].name, features[3].strand, features[3].note) == (
        "GC stretch",
        0,
        "unnamed",
    )


def test_find_orfs_opens_add_feature_with_the_orf_filled_in() -> None:
    app = _app(SequenceUpload("insert.fasta", _FASTA)).run()
    app.button(key="sample_viewer.find_orfs_button").click().run()

    assert not app.exception
    assert "121 aa · 366 bp" in [markdown.value for markdown in app.markdown]
    _button(app, "Add as CDS").click().run()

    assert not app.exception
    (location,) = [text for text in app.text_input if text.label == "Location"]
    assert location.value == "6..371"
    (name,) = [text for text in app.text_input if text.label == "Name"]
    assert name.value == "ORF 121 aa"
    (kind,) = [box for box in app.selectbox if box.label == "Type"]
    assert kind.value == "CDS"


# ---- requests from the viewer ------------------------------------------------------


@pytest.fixture
def state(monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    session: dict[str, Any] = {}
    monkeypatch.setattr(st, "session_state", session)
    set_active_parsed_batch(
        session, parse_uploads((SequenceUpload("gene.gb", _LINEAR_GENBANK.encode()),))
    )
    return session


def _trigger(monkeypatch: pytest.MonkeyPatch, request: dict[str, Any] | None) -> None:
    monkeypatch.setattr(feature_editor, "read_edit_request", lambda key: request)
    feature_editor.handle_edit_trigger("gene.gb", "viewer", _SELECTION_KEY)


def _features(state: dict[str, Any]) -> tuple[SequenceFeature, ...]:
    batch = get_active_parsed_batch(state)
    assert batch is not None
    return batch.parsed_records["gene.gb"].features


def test_viewer_requests_open_the_editor_or_delete(
    state: dict[str, Any], monkeypatch: pytest.MonkeyPatch
) -> None:
    _trigger(monkeypatch, {"action": "add", "start": 20, "end": 30})
    request = feature_editor.take_feature_editor_request("gene.gb")
    assert request is not None
    assert (request["mode"], request["location"]) == ("add", "20..30")
    assert "direction" not in request
    # It opens once.
    assert feature_editor.take_feature_editor_request("gene.gb") is None

    # A search match brings its strand; all matches come as a list.
    _trigger(
        monkeypatch, {"action": "add", "start": 20, "end": 30, "direction": "reverse"}
    )
    request = feature_editor.take_feature_editor_request("gene.gb")
    assert request is not None and request["direction"] == "reverse"
    _trigger(
        monkeypatch,
        {"action": "add", "matches": [(2, 7, "forward"), (40, 45, "none")]},
    )
    request = feature_editor.take_feature_editor_request("gene.gb")
    assert request is not None
    assert request["matches"] == [
        {"location": "2..7", "direction": "forward"},
        {"location": "40..45", "direction": "none"},
    ]

    _trigger(monkeypatch, {"action": "edit", "id": 1})
    assert feature_editor.take_feature_editor_request("other.gb") is None
    _trigger(monkeypatch, {"action": "edit", "id": 1})
    request = feature_editor.take_feature_editor_request("gene.gb")
    assert request is not None and request["index"] == 1

    names = [feature.name for feature in _features(state)]
    _trigger(monkeypatch, {"action": "delete", "ids": [1]})
    assert [feature.name for feature in _features(state)] == names[:1] + names[2:]
    assert state["sample_viewer.feature_editor.notice"] == "Deleted fwd CDS."
    _trigger(monkeypatch, {"action": "delete", "ids": [9]})  # gone: ignored
    assert len(_features(state)) == 3

    feature_editor.undo_feature_change("gene.gb")
    assert [feature.name for feature in _features(state)] == names
    assert state["sample_viewer.feature_editor.notice"] == "Undone: deleted fwd CDS."
    _trigger(monkeypatch, None)  # not a request: nothing happens
    assert [feature.name for feature in _features(state)] == names

    # The features under a selection go in one change, and come back in one.
    _trigger(monkeypatch, {"action": "delete", "ids": [0, 2, 9]})
    assert [feature.name for feature in _features(state)] == [names[1], names[3]]
    assert state["sample_viewer.feature_editor.notice"] == "Deleted 2 features."
    feature_editor.undo_feature_change("gene.gb")
    assert [feature.name for feature in _features(state)] == names


# ---- edits survive adding more files ------------------------------------------------


@dataclass
class _UploadedFile:
    name: str
    content: bytes

    def getvalue(self) -> bytes:
        return self.content


def test_edited_features_survive_adding_more_files() -> None:
    state: dict[str, object] = {}
    add_uploaded_files_to_active_batch(state, [_UploadedFile("insert.fasta", _FASTA)])
    batch = get_active_parsed_batch(state)
    assert batch is not None
    record = batch.parsed_records["insert.fasta"]
    added = SequenceFeature("hisD", "CDS", 1, ((5, 371),))
    update_active_parsed_record(
        state, source_filename="insert.fasta", record=replace(record, features=(added,))
    )

    add_uploaded_files_to_active_batch(
        state, [_UploadedFile("other.fa", b">o\nACGT\n")]
    )

    batch = get_active_parsed_batch(state)
    assert batch is not None
    assert batch.parsed_records["insert.fasta"].features == (added,)
    # Loading the file again under its name starts from the file.
    add_uploaded_files_to_active_batch(
        state, [_UploadedFile("insert.fasta", _FASTA + b">second\nACGT\n")]
    )
    batch = get_active_parsed_batch(state)
    assert batch is not None
    assert all(not record.features for record in batch.parsed_records.values())
