from __future__ import annotations

from collections.abc import Callable
import json
from pathlib import Path

from streamlit.testing.v1 import AppTest

from abi_sauce.models import SequenceUpload
from abi_sauce.parsers.sequence_files import parse_sequence_upload
from abi_sauce.services.batch_parse import (
    ParsedUpload,
    parse_upload_by_suffix,
    parse_uploads,
)
from abi_sauce.upload_state import set_active_parsed_batch
from tests.test_sequence_files import _GENBANK
from tests.test_trace_viewer import _make_record

_PAGE = str(Path(__file__).resolve().parents[1] / "pages" / "05_sequence_viewer.py")
_FASTA = b">insert some description\nACGTACGTACGTAAACCCGGGTTT\n"


def _sequence_viewer(
    *uploads: SequenceUpload,
    parse_upload: Callable[[SequenceUpload], ParsedUpload] = parse_upload_by_suffix,
) -> AppTest:
    app = AppTest.from_file(_PAGE, default_timeout=30)
    if uploads:
        state: dict[str, object] = {}
        set_active_parsed_batch(
            state, parse_uploads(uploads, parse_upload=parse_upload)
        )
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
    assert "FASTA, GenBank or ApE" in app.markdown[0].value
    assert not _payloads(app)
    assert not app.selectbox


def test_sequence_viewer_shows_the_first_sequence_without_any_trace() -> None:
    app = _sequence_viewer(
        SequenceUpload("insert.fasta", _FASTA),
        SequenceUpload("plasmid.gb", _GENBANK.encode()),
    ).run()

    assert not app.exception
    selectbox = app.selectbox[0]
    assert selectbox.label == "Sequence"
    assert selectbox.options == [
        "insert.fasta  ·  FASTA  ·  24 bp",
        "plasmid.gb  ·  GenBank  ·  60 bp  ·  circular  ·  4 features",
    ]
    (payload,) = _payloads(app)
    assert payload["record"] == "insert.fasta"
    assert payload["format"] == "FASTA"


def test_sequence_viewer_switches_sequence_and_reverse_complements() -> None:
    app = _sequence_viewer(
        SequenceUpload("insert.fasta", _FASTA),
        SequenceUpload("plasmid.gb", _GENBANK.encode()),
    ).run()

    app.button(key="sequence_viewer.next_sequence").click().run()
    assert not app.exception
    (payload,) = _payloads(app)
    assert payload["record"] == "plasmid.gb"
    assert payload["topology"] == "circular"
    assert len(payload["features"]) == 4  # type: ignore[arg-type]
    forward_sequence = payload["sequence"]

    app.toggle(key="sequence_viewer.orientation_is_reverse_complement").set_value(
        True
    ).run()
    assert not app.exception
    (payload,) = _payloads(app)
    assert payload["record"] == "plasmid.gb"
    assert payload["sequence"] != forward_sequence
    assert payload["orientation"] == "reverse_complement"

    # The other sequence keeps its own orientation.
    app.selectbox[0].select("insert.fasta").run()
    (payload,) = _payloads(app)
    assert payload["record"] == "insert.fasta"
    assert payload["orientation"] == "forward"


def test_sequence_viewer_lists_only_plain_sequences_and_unreadable_files() -> None:
    def parse(upload: SequenceUpload) -> ParsedUpload:
        if upload.suffix == "ab1":
            return _make_record(seed=1)
        return parse_sequence_upload(upload)

    app = _sequence_viewer(
        SequenceUpload("read.ab1", b"a"),
        SequenceUpload("insert.fasta", _FASTA),
        SequenceUpload("broken.gb", b"LOCUS       broken\nnot a record\n"),
        parse_upload=parse,
    ).run()

    assert not app.exception
    assert app.selectbox[0].options == ["insert.fasta  ·  FASTA  ·  24 bp"]
    assert [expander.label for expander in app.expander] == [
        "1 sequence file could not be read"
    ]
    assert "broken.gb" in app.error[0].value
