"""The Sequence Viewer page with plain sequences (FASTA, GenBank, ApE)."""

from __future__ import annotations

import json
from pathlib import Path

from streamlit.testing.v1 import AppTest

from abi_sauce.models import SequenceUpload
from abi_sauce.orientation_state import set_shown_orientation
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


def test_the_view_fills_the_window_with_its_tools_in_the_header() -> None:
    app = _sequence_viewer(SequenceUpload("gene.gb", _LINEAR_GENBANK.encode())).run()

    assert not app.exception
    # The map, the circular map and the feature table are the viewer's tabs;
    # its tools end the header row; nothing follows the viewer.
    (payload,) = _payloads(app)
    assert (payload["panes"], payload["can_orient"]) == (True, True)
    assert payload["unsaved"] is None
    assert list(app.main)[-1].type == "bidi_component"
    assert not app.toggle
    assert not app.caption[1:]
    labels = [button.label for button in app.button]
    assert {"Add feature", "Find ORFs"} <= set(labels)
    assert not [label for label in labels if label.startswith(("Map", "Features"))]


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

    # What the viewer's switch does (through set_shown_orientation).
    assert set_shown_orientation(
        app.session_state, record_name="plasmid.gb", orientation="reverse_complement"
    )
    app.run()

    assert not app.exception
    (payload,) = _payloads(app)
    assert payload["orientation"] == "reverse_complement"
    assert payload["sequence"] != forward_sequence
    assert len(payload["features"]) == 4  # type: ignore[arg-type]
