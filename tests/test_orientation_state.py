from __future__ import annotations

from typing import Any

import pytest

from abi_sauce.models import SequenceUpload
from abi_sauce.orientation_state import set_shown_orientation
from abi_sauce.read_navigation import (
    OpenReadRequest,
    read_read_arrival,
    shown_orientation,
    store_read_arrival,
)
from abi_sauce.services.batch_parse import parse_uploads
from abi_sauce.trace_viewer import OrientationRequest, parse_orientation_request
from abi_sauce.upload_state import get_active_parsed_batch, set_active_parsed_batch
from tests.test_trace_viewer import _make_record


def _state() -> dict[str, Any]:
    records = {"a.ab1": _make_record(length=60, seed=1)}
    batch = parse_uploads(
        [SequenceUpload(name, b"x") for name in records],
        parse_upload=lambda upload: records[upload.filename],
    )
    state: dict[str, Any] = {}
    set_active_parsed_batch(state, batch)
    return state


def _orientation(state: dict[str, Any]) -> str:
    batch = get_active_parsed_batch(state)
    assert batch is not None
    return batch.parsed_records["a.ab1"].orientation


def test_parse_orientation_request() -> None:
    assert parse_orientation_request(
        {"record": "a.ab1", "reverse_complement": True, "at": 1}
    ) == OrientationRequest("a.ab1", "reverse_complement")
    assert parse_orientation_request(
        {"record": "a.ab1", "reverse_complement": False}
    ) == OrientationRequest("a.ab1", "forward")


@pytest.mark.parametrize(
    "value",
    [
        None,
        True,
        "reverse_complement",
        {"record": "a.ab1"},
        {"record": "a.ab1", "reverse_complement": 1},
        {"record": "", "reverse_complement": True},
        {"reverse_complement": True},
    ],
)
def test_parse_orientation_request_rejects_malformed_values(value: object) -> None:
    assert parse_orientation_request(value) is None


def test_set_shown_orientation_saves_it_with_the_record() -> None:
    state = _state()

    assert set_shown_orientation(
        state, record_name="a.ab1", orientation="reverse_complement"
    )
    assert _orientation(state) == "reverse_complement"
    # Asking again changes nothing; an unknown record is ignored.
    assert not set_shown_orientation(
        state, record_name="a.ab1", orientation="reverse_complement"
    )
    assert not set_shown_orientation(
        state, record_name="missing.ab1", orientation="forward"
    )
    assert set_shown_orientation(state, record_name="a.ab1", orientation="forward")
    assert _orientation(state) == "forward"


def test_choosing_an_orientation_ends_the_alignments_one_but_keeps_the_way_back() -> (
    None
):
    state = _state()
    store_read_arrival(
        state,
        OpenReadRequest(source="a.ab1", index=20, strand="reverse_complement"),
        record_orientation="forward",
        alignment_id="aln",
        alignment_name="hisD",
    )
    assert (
        shown_orientation(state, record_name="a.ab1", record_orientation="forward")
        == "reverse_complement"
    )

    # Shown reverse-complemented for the alignment; the switch says forward.
    assert not set_shown_orientation(state, record_name="a.ab1", orientation="forward")

    arrival = read_read_arrival(state)
    assert arrival is not None
    assert (arrival.alignment_id, arrival.orientation, arrival.base) == (
        "aln",
        None,
        None,
    )
    assert (
        shown_orientation(state, record_name="a.ab1", record_orientation="forward")
        == "forward"
    )


def test_the_sequence_viewers_switch_is_read_like_the_trace_viewers(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    import streamlit as st

    from abi_sauce.sequence_viewer_component import read_sequence_orientation_request

    monkeypatch.setattr(
        st,
        "session_state",
        {
            "viewer": {
                "orientation": {
                    "record": "p.gb",
                    "reverse_complement": True,
                    "at": 1,
                }
            },
            "other": {"orientation": {"record": "", "reverse_complement": True}},
        },
    )
    assert read_sequence_orientation_request("viewer") == OrientationRequest(
        "p.gb", "reverse_complement"
    )
    assert read_sequence_orientation_request("other") is None
    assert read_sequence_orientation_request("missing") is None
