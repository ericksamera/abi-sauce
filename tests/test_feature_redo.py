"""Undo and redo of feature changes on a plain sequence."""

from __future__ import annotations

from dataclasses import replace
from typing import Any

import pytest
import streamlit as st

from abi_sauce import feature_editor
from abi_sauce.feature_editing import (
    last_feature_change,
    last_undone_feature_change,
    pop_feature_change,
    pop_undone_feature_change,
    record_feature_change,
)
from abi_sauce.models import SequenceFeature, SequenceRecord, SequenceUpload
from abi_sauce.services.batch_parse import parse_uploads
from abi_sauce.upload_state import (
    get_active_parsed_batch,
    set_active_parsed_batch,
    update_active_parsed_record,
)

NAME = "demo.fasta"
SITE = SequenceFeature(name="site", kind="misc_feature", strand=0, parts=((2, 8),))
GENE = SequenceFeature(name="gene", kind="gene", strand=1, parts=((10, 19),))


def _record(*features: SequenceFeature) -> SequenceRecord:
    batch = parse_uploads((SequenceUpload(NAME, b">demo\nACGTACGTACGTACGTACGTACGT\n"),))
    (record,) = batch.parsed_records.values()
    return replace(record, features=features)


def _names(record: SequenceRecord) -> list[str]:
    return [feature.name for feature in record.features]


def test_an_undone_change_can_be_redone_and_undone_again() -> None:
    session: dict[str, Any] = {}
    full, shorter = _record(SITE, GENE), _record(GENE)
    record_feature_change(session, record_name=NAME, label="Deleted site", before=full)

    undone = pop_feature_change(session, shorter, NAME)
    assert undone is not None and undone.features == full.features
    assert last_feature_change(session, full, NAME) is None

    redone = pop_undone_feature_change(session, full, NAME)
    assert redone is not None and redone.features == shorter.features
    assert redone.label == "Deleted site"
    assert last_undone_feature_change(session, shorter, NAME) is None

    again = pop_feature_change(session, shorter, NAME)
    assert again is not None and again.features == full.features


def test_a_new_change_ends_what_could_be_redone() -> None:
    session: dict[str, Any] = {}
    full = _record(SITE, GENE)
    record_feature_change(session, record_name=NAME, label="Deleted site", before=full)
    pop_feature_change(session, _record(GENE), NAME)
    assert last_undone_feature_change(session, full, NAME) is not None

    record_feature_change(session, record_name=NAME, label="Deleted gene", before=full)
    assert last_undone_feature_change(session, full, NAME) is None


def test_redo_never_crosses_to_other_bases() -> None:
    session: dict[str, Any] = {}
    full = _record(SITE)
    record_feature_change(session, record_name=NAME, label="Deleted site", before=full)
    pop_feature_change(session, _record(), NAME)

    other = replace(full, sequence=full.sequence[::-1])
    assert last_undone_feature_change(session, other, NAME) is None
    assert pop_undone_feature_change(session, other, NAME) is None


def test_the_editor_steps_back_and_forth(monkeypatch: pytest.MonkeyPatch) -> None:
    session: dict[str, Any] = {}
    monkeypatch.setattr(st, "session_state", session)
    batch = parse_uploads((SequenceUpload(NAME, b">demo\nACGTACGTACGTACGTACGTACGT\n"),))
    set_active_parsed_batch(session, batch)
    (name,) = batch.parsed_records
    update_active_parsed_record(
        session, source_filename=name, record=_record(SITE, GENE)
    )

    def current() -> SequenceRecord:
        parsed = get_active_parsed_batch(session)
        assert parsed is not None
        return parsed.parsed_records[name]

    feature_editor.delete_features(name, [0])
    feature_editor.delete_features(name, [0])
    assert _names(current()) == []

    feature_editor.undo_feature_change(name)
    assert _names(current()) == ["gene"]
    tools = feature_editor.feature_tools_for_viewer(name, current())
    assert tools["undo_label"] == "Undo: Deleted site"
    assert tools["redo"] == feature_editor.REDO_BUTTON_KEY
    assert tools["redo_label"] == "Redo: Deleted gene"

    feature_editor.undo_feature_change(name)
    assert _names(current()) == ["site", "gene"]
    feature_editor.redo_feature_change(name)
    feature_editor.redo_feature_change(name)
    assert _names(current()) == []
    # Nothing left to redo: no change.
    feature_editor.redo_feature_change(name)
    assert _names(current()) == []
    assert feature_editor.feature_tools_for_viewer(name, current())["redo"] is None
