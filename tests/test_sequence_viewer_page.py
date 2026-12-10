"""The Sequence Viewer page with plain sequences (FASTA, GenBank, ApE)."""

from __future__ import annotations

import json
from pathlib import Path

from streamlit.testing.v1 import AppTest

from abi_sauce.models import SequenceUpload
from abi_sauce.services.batch_parse import parse_uploads
from abi_sauce.upload_state import set_active_parsed_batch
from tests.test_sequence_files import _GENBANK

_PAGE = str(Path(__file__).resolve().parents[1] / "pages" / "01_sequence_viewer.py")
_FASTA = b">insert some description\nACGTACGTACGTAAACCCGGGTTT\n"
_LINEAR_GENBANK = _GENBANK.replace("circular", "linear  ")
_SELECTION_KEY = "sample_viewer.feature_selection"


def _sequence_viewer(*uploads: SequenceUpload) -> AppTest:
    app = AppTest.from_file(_PAGE, default_timeout=30)
    if uploads:
        state: dict[str, object] = {}
        set_active_parsed_batch(state, parse_uploads(uploads))
        for key, value in state.items():
            app.session_state[key] = value
    return app


def _payloads(app: AppTest) -> list[dict[str, object]]:
    return [
        json.loads(element.proto.json)  # type: ignore[attr-defined]
        for element in app.main
        if element.type == "bidi_component"
    ]


def test_sequence_viewer_offers_a_file_picker_when_nothing_is_loaded() -> None:
    app = _sequence_viewer().run()

    assert not app.exception
    assert [heading.value for heading in app.subheader] == ["Sequence Viewer"]
    assert "FASTA, GenBank and ApE" in app.markdown[0].value
    assert len(app.get("file_uploader")) == 1
    assert not _payloads(app)
    assert not app.selectbox


def test_plain_fasta_has_no_features_button() -> None:
    app = _sequence_viewer(
        SequenceUpload("insert.fasta", _FASTA),
        SequenceUpload("plasmid.gb", _GENBANK.encode()),
    ).run()

    assert not app.exception
    assert list(app.selectbox[0].options) == [
        "insert.fasta  ·  FASTA  ·  24 bp",
        "plasmid.gb  ·  GenBank  ·  60 bp  ·  circular  ·  4 features",
    ]
    (payload,) = _payloads(app)
    assert (payload["record"], payload["mode"]) == ("insert.fasta", "viewer")
    assert not [
        button for button in app.button if button.label.startswith(("Map", "Features"))
    ]


def test_linear_record_gets_a_features_button() -> None:
    app = _sequence_viewer(SequenceUpload("gene.gb", _LINEAR_GENBANK.encode())).run()

    assert not app.exception
    assert app.button(key="sample_viewer.features_button").label == "Features (4)"


def test_feature_picked_in_the_dialog_is_selected_in_the_viewer() -> None:
    app = _sequence_viewer(
        SequenceUpload("insert.fasta", _FASTA),
        SequenceUpload("plasmid.gb", _GENBANK.encode()),
    )
    app.session_state["abi_sauce.viewer.selected_record_name"] = "plasmid.gb"
    app.session_state[_SELECTION_KEY] = {
        "record": "plasmid.gb",
        "feature": 2,
        "nonce": 3,
        "close": True,
    }
    app.run()

    assert not app.exception
    (payload,) = _payloads(app)
    assert payload["record"] == "plasmid.gb"
    assert payload["select"] == {"id": 2, "nonce": 3}
    # The close request is used up, so the dialog opens normally next time.
    assert app.session_state[_SELECTION_KEY]["close"] is False

    # The request is for that record only.
    app.selectbox[0].select("insert.fasta").run()
    (payload,) = _payloads(app)
    assert payload["select"] is None


def test_reverse_complement_keeps_the_record_and_flips_its_sequence() -> None:
    app = _sequence_viewer(SequenceUpload("plasmid.gb", _GENBANK.encode())).run()
    (payload,) = _payloads(app)
    forward_sequence = payload["sequence"]

    app.toggle(key="sample_viewer.orientation_is_reverse_complement").set_value(
        True
    ).run()

    assert not app.exception
    (payload,) = _payloads(app)
    assert payload["orientation"] == "reverse_complement"
    assert payload["sequence"] != forward_sequence
    assert len(payload["features"]) == 4  # type: ignore[arg-type]


def _all_payloads(app: AppTest) -> list[dict[str, object]]:
    found: list[dict[str, object]] = []

    def walk(node: object) -> None:
        children = getattr(node, "children", None) or {}
        for child in children.values() if isinstance(children, dict) else children:
            if getattr(child, "type", None) == "bidi_component":
                found.append(json.loads(child.proto.json))
            walk(child)

    walk(app._tree)
    return found


def test_features_button_opens_the_map_and_feature_table_in_a_dialog() -> None:
    app = _sequence_viewer(SequenceUpload("plasmid.gb", _GENBANK.encode())).run()
    app.button(key="sample_viewer.features_button").click().run()

    assert not app.exception
    viewer, dialog = _all_payloads(app)
    assert (viewer["mode"], dialog["mode"]) == ("viewer", "features")
    assert dialog["record"] == "plasmid.gb"
    assert dialog["topology"] == "circular"
    assert dialog["selected_id"] is None
    assert "Click a feature to show it in the sequence." in [
        caption.value for caption in app.caption
    ]
