"""Removing a read from an alignment or assembly, from the menu on its name."""

from __future__ import annotations

from typing import Any

import pytest
import streamlit as st

import abi_sauce.alignment_viewer_actions as actions
from abi_sauce.alignment_state import (
    create_alignment_definition,
    read_alignment_session_state,
    update_alignment_definition,
)
from abi_sauce.assembly_state import (
    create_assembly_definition,
    read_assembly_session_state,
)
from abi_sauce.assembly_types import AssemblyConfig
from tests.test_assembly_page import _assembly_app
from tests.test_read_navigation import _component_payload


@pytest.fixture
def state(monkeypatch: pytest.MonkeyPatch) -> dict[str, Any]:
    session: dict[str, Any] = {}
    monkeypatch.setattr(st, "session_state", session)
    return session


def _remove(monkeypatch: pytest.MonkeyPatch, source: str | None, **kwargs: Any) -> None:
    monkeypatch.setattr(actions, "read_remove_read_request", lambda key: source)
    actions.apply_remove_read("viewer", notice_key="notice", **kwargs)


def test_a_read_comes_out_of_an_alignment_and_back(
    state: dict[str, Any], monkeypatch: pytest.MonkeyPatch
) -> None:
    alignment = create_alignment_definition(
        state,
        name="Run · hisD",
        source_filenames=("a.ab1", "b.ab1", "c.ab1"),
        engine_kind="reference_multi",
        reference_name="hisD",
        reference_text=">hisD\nACGT",
    )

    def current():
        return read_alignment_session_state(state).alignments_by_id[
            alignment.alignment_id
        ]

    _remove(
        monkeypatch,
        "b.ab1",
        page="alignments",
        item_id=alignment.alignment_id,
        labels={"b.ab1": "EM8_R"},
    )
    assert current().source_filenames == ("a.ab1", "c.ab1")
    assert current().engine_kind == "reference_multi"
    assert current().reference_text == ">hisD\nACGT"
    notice = actions.removal_notice("notice", alignment.alignment_id)
    assert notice is not None
    assert (notice["label"], notice["item_name"]) == ("EM8_R", "Run · hisD")

    # Down to one read: a single-read alignment.
    _remove(monkeypatch, "c.ab1", page="alignments", item_id=alignment.alignment_id)
    assert current().source_filenames == ("a.ab1",)
    assert current().engine_kind == "reference_single"
    # The last read stays.
    _remove(monkeypatch, "a.ab1", page="alignments", item_id=alignment.alignment_id)
    assert current().source_filenames == ("a.ab1",)

    # Undo puts back the last removal.
    actions.undo_remove_read("notice")
    assert current().source_filenames == ("a.ab1", "c.ab1")
    assert current().engine_kind == "reference_multi"
    assert "notice" not in state


def test_joining_two_reads_keeps_both(
    state: dict[str, Any], monkeypatch: pytest.MonkeyPatch
) -> None:
    alignment = create_alignment_definition(
        state, name="pair", source_filenames=("a.ab1", "b.ab1"), engine_kind="pairwise"
    )
    _remove(monkeypatch, "a.ab1", page="alignments", item_id=alignment.alignment_id)
    current = read_alignment_session_state(state).alignments_by_id[
        alignment.alignment_id
    ]
    assert current.source_filenames == ("a.ab1", "b.ab1")
    assert "notice" not in state


def test_reads_aligned_with_each_other_come_down_to_a_joined_pair(
    state: dict[str, Any], monkeypatch: pytest.MonkeyPatch
) -> None:
    alignment = create_alignment_definition(
        state,
        name="clones",
        source_filenames=("a.ab1", "b.ab1", "c.ab1"),
        engine_kind="msa",
    )

    def current():
        return read_alignment_session_state(state).alignments_by_id[
            alignment.alignment_id
        ]

    _remove(monkeypatch, "b.ab1", page="alignments", item_id=alignment.alignment_id)
    assert current().source_filenames == ("a.ab1", "c.ab1")
    assert current().engine_kind == "pairwise" and current().reference_text is None
    # Two reads are the least that can be joined.
    _remove(monkeypatch, "a.ab1", page="alignments", item_id=alignment.alignment_id)
    assert current().source_filenames == ("a.ab1", "c.ab1")
    actions.undo_remove_read("notice")
    assert current().source_filenames == ("a.ab1", "b.ab1", "c.ab1")
    assert current().engine_kind == "msa"


def test_an_assembly_keeps_its_strand_when_its_first_read_goes(
    state: dict[str, Any], monkeypatch: pytest.MonkeyPatch
) -> None:
    assembly = create_assembly_definition(
        state,
        name="TBG-15",
        source_filenames=("r1.ab1", "r2.ab1", "r3.ab1"),
        config=AssemblyConfig(),
        engine_kind="multi",
    )

    def current():
        return read_assembly_session_state(state).assemblies_by_id[assembly.assembly_id]

    # r1 reads forward, so the assembly does; r2, next, is shown reversed.
    strands = {"r1.ab1": "forward", "r2.ab1": "reverse_complement", "r3.ab1": "forward"}
    _remove(
        monkeypatch,
        "r1.ab1",
        page="assembly",
        item_id=assembly.assembly_id,
        display_strands=strands,
    )
    assert current().source_filenames == ("r2.ab1", "r3.ab1")
    assert current().engine_kind == "pairwise"
    # Now on r2's strand; flipped, so it still shows as it did.
    assert current().reverse_complement

    # Two reads: an assembly needs both.
    _remove(monkeypatch, "r3.ab1", page="assembly", item_id=assembly.assembly_id)
    assert current().source_filenames == ("r2.ab1", "r3.ab1")

    actions.undo_remove_read("notice")
    assert current().source_filenames == ("r1.ab1", "r2.ab1", "r3.ab1")
    assert current().engine_kind == "multi"
    assert not current().reverse_complement


def test_a_notice_goes_once_the_reads_change(
    state: dict[str, Any], monkeypatch: pytest.MonkeyPatch
) -> None:
    alignment = create_alignment_definition(
        state,
        name="Run",
        source_filenames=("a.ab1", "b.ab1", "c.ab1"),
        engine_kind="reference_multi",
        reference_text=">r\nACGT",
    )
    _remove(monkeypatch, "b.ab1", page="alignments", item_id=alignment.alignment_id)
    assert actions.removal_notice("notice", alignment.alignment_id) is not None
    assert actions.removal_notice("notice", "another") is None
    update_alignment_definition(
        state,
        alignment_id=alignment.alignment_id,
        name="Run",
        source_filenames=("a.ab1",),
        engine_kind="reference_single",
        reference_text=">r\nACGT",
    )
    assert actions.removal_notice("notice", alignment.alignment_id) is None
    assert "notice" not in state


def test_the_assembly_page_removes_a_read_and_undoes_it(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    app = _assembly_app()
    app.session_state["abi_sauce.assembly.auto_prompted_signature"] = "skip"
    app.run()
    reads = (
        "C1_EM6_F_20211013_183745.ab1",
        "D1_EM6_mid-F_20211013_183746.ab1",
        "E1_EM6_R_20211013_183747.ab1",
    )
    em6 = create_assembly_definition(
        app.session_state,
        name="EM6",
        source_filenames=reads,
        config=AssemblyConfig(),
        engine_kind="multi",
    )
    app.run()
    assert not app.exception
    payload = _component_payload(app, "abi_sauce_alignment_viewer")
    assert payload["remove"] == {
        "label": "Remove from assembly",
        "note": "rebuilds the consensus",
        "min_reads": 2,
    }

    # The menu on EM6_R's name: Remove from assembly.
    monkeypatch.setattr(st, "session_state", app.session_state)
    monkeypatch.setattr(actions, "read_remove_read_request", lambda key: reads[2])
    actions.apply_remove_read(
        f"assembly.viewer.{em6.assembly_id}",
        page="assembly",
        item_id=em6.assembly_id,
        notice_key="assembly.remove_notice",
        labels={reads[2]: "EM6_R"},
    )
    monkeypatch.undo()
    app.run()
    assert not app.exception
    definition = read_assembly_session_state(app.session_state).assemblies_by_id[
        em6.assembly_id
    ]
    assert definition.source_filenames == reads[:2]
    assert definition.engine_kind == "pairwise"
    texts = " ".join(str(item.value) for item in app.success)
    assert "Removed EM6_R from EM6: the consensus is rebuilt from 2 reads." in texts

    app.button(key="assembly.remove_notice.undo").click().run()
    assert not app.exception
    definition = read_assembly_session_state(app.session_state).assemblies_by_id[
        em6.assembly_id
    ]
    assert definition.source_filenames == reads
    assert definition.engine_kind == "multi"
    assert "Removed EM6_R" not in " ".join(str(item.value) for item in app.success)
