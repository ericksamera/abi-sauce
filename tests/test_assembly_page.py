"""The Assembly page: the New assembly dialog and which assembly it shows."""

from __future__ import annotations

import random
from pathlib import Path

from streamlit.testing.v1 import AppTest

from abi_sauce.assembly_state import (
    create_assembly_definition,
    read_assembly_session_state,
)
from abi_sauce.assembly_types import AssemblyConfig
from abi_sauce.models import SequenceUpload
from abi_sauce.read_navigation import (
    OpenReadRequest,
    read_alignment_focus,
    store_alignment_focus,
    store_read_arrival,
)
from abi_sauce.services.batch_parse import parse_uploads
from abi_sauce.upload_state import set_active_parsed_batch
from tests.test_alignment_viewer import _read
from tests.test_read_navigation import _SEQUENCE_VIEWER_PAGE, _component_payload

_ASSEMBLY_PAGE = str(Path(__file__).resolve().parents[1] / "pages" / "03_assembly.py")
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _reverse(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def _assembly_app() -> AppTest:
    rng = random.Random(7)
    template = "".join(rng.choice("ACGT") for _ in range(900))
    records = {
        "A1_CL3_F_20211013_183743.ab1": _read("CL3_F", template[0:400]),
        "B1_CL3_R_20211013_183744.ab1": _read("CL3_R", _reverse(template[250:650])),
        # A walk: C overlaps B but not A, the longest read.
        "C1_CL6_F_20211013_183745.ab1": _read("CL6_F", template[0:450]),
        "D1_CL6_mid-F_20211013_183746.ab1": _read("CL6_midF", template[350:750]),
        "E1_CL6_R_20211013_183747.ab1": _read("CL6_R", _reverse(template[650:900])),
        "F1_CL5_F_20211013_183748.ab1": _read("CL5_F", template[0:400]),
        # CL7's reads disagree at two neighbouring bases (template 120-121).
        "G1_CL7_F_20211013_183749.ab1": _read(
            "CL7_F", template[0:120] + "AA" + template[122:400]
        ),
        "H1_CL7_R_20211013_183750.ab1": _read("CL7_R", _reverse(template[60:500])),
    }
    batch = parse_uploads(
        [SequenceUpload(name, b"x") for name in records],
        parse_upload=lambda upload: records[upload.filename],
    )
    state: dict[str, object] = {}
    set_active_parsed_batch(state, batch)
    app = AppTest.from_file(_ASSEMBLY_PAGE, default_timeout=30)
    for key, value in state.items():
        app.session_state[key] = value
    return app


def test_new_assembly_makes_one_assembly_per_sample() -> None:
    app = _assembly_app()
    app.run()  # no assemblies yet: the dialog opens by itself
    assert not app.exception
    assert not [box for box in app.selectbox if box.label == "Engine"]
    text = " ".join(str(markdown.value) for markdown in app.markdown)
    assert "**CL3**: 2 reads joined (CL3_F, CL3_R)" in text
    assert "**CL6**: 3 reads joined (CL6_F, CL6_mid-F, CL6_R)" in text
    assert "likely be left out" not in text
    [create] = [button for button in app.button if button.label.startswith("Create")]
    assert create.label == "Create 3 assemblies"
    create.click().run()
    assert not app.exception

    state = read_assembly_session_state(app.session_state)
    by_name = {
        definition.name: definition for definition in state.assemblies_by_id.values()
    }
    assert set(by_name) == {"CL3", "CL6", "CL7"}
    assert by_name["CL3"].engine_kind == "pairwise"
    assert by_name["CL3"].source_filenames == (
        "A1_CL3_F_20211013_183743.ab1",
        "B1_CL3_R_20211013_183744.ab1",
    )
    assert by_name["CL6"].engine_kind == "multi"
    assert len(by_name["CL6"].source_filenames) == 3
    # The first is shown, and the dialog opens fresh next time.
    assert state.selected_assembly_id == by_name["CL3"].assembly_id
    assert app.selectbox(key="assembly.selected_assembly_widget").value == (
        by_name["CL3"].assembly_id
    )
    assert "assembly.dialog.new.per_sample" not in app.session_state


def _summary(app: AppTest) -> tuple[str, str]:
    """The header's summary line and its tooltip."""
    for caption in app.caption:
        text = str(caption.value)
        if "joined" in text:
            return text, str(caption.proto.help)  # type: ignore[attr-defined]
    raise AssertionError("no summary line")


def _open_details(app: AppTest) -> None:
    [details] = [button for button in app.button if button.label == "Details…"]
    details.click().run()
    assert not app.exception


def _created(app: AppTest, name: str, reads: tuple[str, ...]) -> str:
    definition = create_assembly_definition(
        app.session_state,
        name=name,
        source_filenames=reads,
        config=AssemblyConfig(),
        engine_kind="pairwise" if len(reads) == 2 else "multi",
    )
    return definition.assembly_id


def test_the_viewer_shows_an_assemblys_reads_as_one_sample() -> None:
    app = _assembly_app()
    app.session_state["abi_sauce.assembly.auto_prompted_signature"] = "skip"
    app.run()
    _created(
        app,
        "CL6",
        (
            "C1_CL6_F_20211013_183745.ab1",
            "D1_CL6_mid-F_20211013_183746.ab1",
            "E1_CL6_R_20211013_183747.ab1",
        ),
    )
    app.run()
    assert not app.exception
    payload = _component_payload(app, "abi_sauce_alignment_viewer")
    # The walk's last read doesn't overlap the longest: it joins through the middle one.
    assert payload["kind"] == "assembly"
    assert payload["reference"] is None
    # The viewer fills the window, with the reads as a tab of its bottom pane;
    # nothing follows it on the page.
    assert payload["panes"] is True
    [reads] = payload["tables"]
    assert (reads["id"], reads["label"]) == ("reads", "Reads")
    assert [row["source"] for row in reads["rows"]] == [
        "C1_CL6_F_20211013_183745.ab1",
        "D1_CL6_mid-F_20211013_183746.ab1",
        "E1_CL6_R_20211013_183747.ab1",
    ]
    assert [row["muted"] for row in reads["rows"]] == [False, False, False]
    assert list(app.main)[-1].type == "bidi_component"
    assert not app.dataframe
    assert not app.success
    assert [row["name"] for row in payload["rows"]] == ["CL6_F", "CL6_midF", "CL6_R"]
    assert payload["samples"] == [{"name": "CL6", "rows": [0, 1, 2]}]
    assert payload["disagreements"] == []
    assert not app.warning
    assert _summary(app)[0].startswith("3 of 3 reads joined · consensus ")

    _created(
        app, "CL7", ("G1_CL7_F_20211013_183749.ab1", "H1_CL7_R_20211013_183750.ab1")
    )
    app.run()
    assert not app.exception
    payload = _component_payload(app, "abi_sauce_alignment_viewer")
    assert payload["kind"] == "pairwise"
    assert payload["samples"] == [{"name": "CL7", "rows": [0, 1]}]
    # Two good reads disagree and neither leads by Q20: the consensus is N.
    [conflict] = payload["disagreements"]
    assert (conflict["kind"], conflict["start"], conflict["end"]) == (
        "unresolved",
        120,
        121,
    )
    assert conflict["why"].startswith("No base leads by only Q")
    summary, tooltip = _summary(app)
    assert summary.startswith("2 reads joined, overlapping ")
    assert summary.endswith(" · 2 N")
    assert "N: the reads disagree there" in tooltip


def test_a_read_opened_from_an_assembly_comes_back_to_it() -> None:
    app = _assembly_app()
    app.session_state["abi_sauce.assembly.auto_prompted_signature"] = "skip"
    app.run()
    em7 = _created(
        app, "CL7", ("G1_CL7_F_20211013_183749.ab1", "H1_CL7_R_20211013_183750.ab1")
    )
    _created(
        app, "CL3", ("A1_CL3_F_20211013_183743.ab1", "B1_CL3_R_20211013_183744.ab1")
    )
    app.run()
    assert _component_payload(app, "abi_sauce_alignment_viewer")["title"] == "CL3"

    arrival = store_read_arrival(
        app.session_state,
        OpenReadRequest(source="G1_CL7_F_20211013_183749.ab1", index=120, column=120),
        record_orientation="forward",
        alignment_id=em7,
        alignment_name="CL7",
        page="assembly",
    )
    # The Sequence Viewer offers the way back to the assembly.
    viewer = AppTest.from_file(_SEQUENCE_VIEWER_PAGE, default_timeout=30)
    for key in (
        "abi_sauce.active_parsed_batch",
        "abi_sauce.read_navigation.arrival",
    ):
        viewer.session_state[key] = app.session_state[key]
    viewer.session_state["abi_sauce.viewer.selected_record_name"] = arrival.record
    viewer.run()
    assert not viewer.exception
    assert viewer.button(key="sample_viewer.arrival_back").label == "Back to assembly"

    # Going back selects that assembly and centres the column.
    store_alignment_focus(app.session_state, arrival)
    app.run()
    assert not app.exception
    payload = _component_payload(app, "abi_sauce_alignment_viewer")
    assert payload["title"] == "CL7"
    assert payload["focus"]["column"] == 120
    assert read_alignment_focus(app.session_state) is None


def test_the_dialog_can_take_the_ticked_reads_trims_off() -> None:
    from abi_sauce.batch_retrim import NO_TRIM_CONFIG
    from abi_sauce.trim_history import can_undo
    from abi_sauce.viewer_state import get_batch_trim_state

    app = _assembly_app()
    app.run()  # the dialog opens by itself
    app.radio(key="assembly.dialog.new.trim_mode").set_value("none").run()
    assert not app.exception
    caption = " ".join(str(item.value) for item in app.caption)
    assert "Applied to the 8 ticked reads when you create" in caption
    [create] = [button for button in app.button if button.label.startswith("Create")]
    create.click().run()
    assert not app.exception

    trims = get_batch_trim_state(app.session_state)
    assert trims.trim_scope == "selected"
    assert len(trims.trim_configs_by_record) == 8
    assert set(trims.trim_configs_by_record.values()) == {NO_TRIM_CONFIG}
    assert can_undo(app.session_state, trims)
    # Said once, after the dialog closes.
    assert "Trims taken off 8 reads (whole reads)" in str(app.toast[0].value)


def test_samples_can_come_from_abi_names_instead_of_file_names() -> None:
    app = _assembly_app()
    app.run()
    text = " ".join(str(markdown.value) for markdown in app.markdown)
    # File names: CL5_F's file is sample CL5.
    assert "CL5_F: the only read of sample CL5:" in text
    app.radio(key="assembly.dialog.new.samples_from").set_value("abi").run()
    assert not app.exception
    text = " ".join(str(markdown.value) for markdown in app.markdown)
    # ABI names: a lone CL5_F keeps its name; F/R pairs still pair.
    assert "CL5_F: the only read of sample CL5_F:" in text
    assert "**CL3**: 2 reads joined (CL3_F, CL3_R)" in text


def test_reads_shorter_than_the_minimum_length_start_unticked() -> None:
    rng = random.Random(9)
    template = "".join(rng.choice("ACGT") for _ in range(400))
    records = {
        "A1_CL9_F_20211013_183743.ab1": _read("CL9_F", template[0:20]),  # < 25
        "B1_CL9_R_20211013_183744.ab1": _read("CL9_R", _reverse(template[50:400])),
        "C1_CL2_F_20211013_183745.ab1": _read("CL2_F", template[0:300]),
        "D1_CL2_R_20211013_183746.ab1": _read("CL2_R", _reverse(template[100:400])),
    }
    batch = parse_uploads(
        [SequenceUpload(name, b"x") for name in records],
        parse_upload=lambda upload: records[upload.filename],
    )
    state: dict[str, object] = {}
    set_active_parsed_batch(state, batch)
    app = AppTest.from_file(_ASSEMBLY_PAGE, default_timeout=30)
    for key, value in state.items():
        app.session_state[key] = value
    app.run()
    assert not app.exception
    text = " ".join(str(markdown.value) for markdown in app.markdown)
    assert "**CL2**: 2 reads joined (CL2_F, CL2_R)" in text
    # CL9_F keeps 20 bases: unticked, so CL9_R has nothing to join.
    assert "CL9_R: the only read of sample CL9" in text
    assert "CL9_F" not in text


def test_an_assembly_can_be_reverse_complemented_from_the_page() -> None:
    app = _assembly_app()
    app.session_state["abi_sauce.assembly.auto_prompted_signature"] = "skip"
    app.run()
    em7 = _created(
        app, "CL7", ("G1_CL7_F_20211013_183749.ab1", "H1_CL7_R_20211013_183750.ab1")
    )
    app.run()
    assert not app.exception
    before = _component_payload(app, "abi_sauce_alignment_viewer")
    assert "On the strand of CL7_F, its first read." in _summary(app)[1]
    # The downloads are in the header's ⋯ menu.
    labels = [getattr(button, "label", "") for button in app.get("download_button")]
    assert labels == ["Consensus FASTA", "Consensus FASTQ", "Alignment FASTA"]

    app.toggle(key=f"assembly.reverse_complement.{em7}").set_value(True).run()
    assert not app.exception
    definition = read_assembly_session_state(app.session_state).assemblies_by_id[em7]
    assert definition.reverse_complement
    after = _component_payload(app, "abi_sauce_alignment_viewer")
    complement = str.maketrans("ACGTN", "TGCAN")
    assert after["consensus"] == before["consensus"].translate(complement)[::-1]
    assert [row["strand"] for row in after["rows"]] == [
        "reverse_complement" if row["strand"] == "forward" else "forward"
        for row in before["rows"]
    ]
    summary, tooltip = _summary(app)
    assert summary.endswith(" · reverse-complemented")
    assert "Reverse-complemented: on the other strand from CL7_F" in tooltip


def test_new_assemblies_can_be_made_reverse_complemented() -> None:
    app = _assembly_app()
    app.run()  # the dialog opens by itself
    app.checkbox(key="assembly.dialog.new.reverse_complement").check().run()
    [create] = [button for button in app.button if button.label.startswith("Create")]
    create.click().run()
    assert not app.exception
    definitions = read_assembly_session_state(app.session_state).assemblies_by_id
    assert definitions
    assert all(definition.reverse_complement for definition in definitions.values())


def test_new_assemblies_join_on_good_bases_and_trim_their_consensus_ends() -> None:
    app = _assembly_app()
    app.run()  # the dialog opens by itself
    assert not app.exception
    assert app.number_input(key="assembly.dialog.new.overlap").value == 30
    assert app.number_input(key="assembly.dialog.new.identity").value == 80.0
    assert app.checkbox(key="assembly.dialog.new.identity_good_only").value
    assert app.number_input(key="assembly.dialog.new.identity_min_quality").value == 20
    assert app.checkbox(key="assembly.dialog.new.trim_ends").value
    assert app.number_input(key="assembly.dialog.new.trim_run").value == 20
    assert app.number_input(key="assembly.dialog.new.trim_quality").value == 20
    assert not app.checkbox(key="assembly.dialog.new.trim_single_read").value
    # "No trimming" is a tip, not the default.
    assert app.radio(key="assembly.dialog.new.trim_mode").value != "none"
    captions = " ".join(str(caption.value) for caption in app.caption)
    assert "**No trimming** usually gets the most sequence through" in captions

    app.checkbox(key="assembly.dialog.new.trim_single_read").check().run()
    [create] = [button for button in app.button if button.label.startswith("Create")]
    create.click().run()
    assert not app.exception
    definitions = read_assembly_session_state(app.session_state).assemblies_by_id
    configs = {definition.config for definition in definitions.values()}
    assert configs == {
        AssemblyConfig(
            min_overlap_length=30,
            min_percent_identity=80.0,
            identity_min_quality=20,
            consensus_trim_single_read=True,
        )
    }


def test_the_trimmed_consensus_ends_can_be_hidden_or_downloaded() -> None:
    app = _assembly_app()
    app.session_state["abi_sauce.assembly.auto_prompted_signature"] = "skip"
    app.run()
    # CL7_F covers template 0-400 and CL7_R 60-500: trimmed to what both cover.
    create_assembly_definition(
        app.session_state,
        name="CL7",
        source_filenames=(
            "G1_CL7_F_20211013_183749.ab1",
            "H1_CL7_R_20211013_183750.ab1",
        ),
        config=AssemblyConfig(consensus_trim_single_read=True),
        engine_kind="pairwise",
    )
    app.run()
    assert not app.exception
    summary, tooltip = _summary(app)
    assert "consensus 340 bp kept (positions 61–400)" in summary
    assert "(60 at the start and 100 at the end)" in tooltip
    assert "starts at position 61" in tooltip

    shown = _component_payload(app, "abi_sauce_alignment_viewer")
    assert shown["kept"] is not None
    assert shown["position_offset"] == 0
    # The reads' disagreement at template 120-121 is in the kept part.
    assert len(shown["disagreements"]) == 1

    # The consensus is in the details dialog, from the header's ⋯ menu.
    assert not app.code
    _open_details(app)
    [fasta] = [block for block in app.code if str(block.value).startswith(">CL7")]
    assert len(str(fasta.value).splitlines()[1]) == 340
    app.checkbox(key="assembly.downloads.include_trimmed_ends").check().run()
    _open_details(app)
    [fasta] = [block for block in app.code if str(block.value).startswith(">CL7")]
    assert len(str(fasta.value).splitlines()[1]) == 500

    app.toggle(key="assembly.show_trimmed_ends").set_value(False).run()
    assert not app.exception
    cropped = _component_payload(app, "abi_sauce_alignment_viewer")
    assert cropped["position_offset"] == 60
    assert cropped["length"] < shown["length"]
    assert cropped["consensus"].replace("-", "") == (
        shown["consensus"].replace("-", "").replace(" ", "")[60:400]
    )


def test_new_assemblies_can_call_mixed_bases() -> None:
    app = _assembly_app()
    app.run()  # the dialog opens by itself
    assert not app.exception
    assert (
        app.number_input(key="assembly.dialog.new.disagreement_min_quality").value == 20
    )
    assert not app.checkbox(key="assembly.dialog.new.call_mixed_bases").value
    agreement = app.number_input(key="assembly.dialog.new.mixed_agreement")
    assert (agreement.value, agreement.disabled) == (80.0, True)
    assert app.number_input(key="assembly.dialog.new.mixed_min_reads").value == 2

    app.checkbox(key="assembly.dialog.new.call_mixed_bases").check().run()
    assert not app.number_input(key="assembly.dialog.new.mixed_agreement").disabled
    app.number_input(key="assembly.dialog.new.mixed_agreement").set_value(70.0).run()
    [create] = [button for button in app.button if button.label.startswith("Create")]
    create.click().run()
    assert not app.exception
    definitions = read_assembly_session_state(app.session_state).assemblies_by_id
    assert definitions
    for definition in definitions.values():
        assert definition.config.call_mixed_bases
        assert definition.config.mixed_agreement == 70.0
        assert definition.config.disagreement_min_quality == 20


def test_the_header_is_one_row_and_the_menu_holds_the_rest() -> None:
    app = _assembly_app()
    app.session_state["abi_sauce.assembly.auto_prompted_signature"] = "skip"
    app.run()
    _created(
        app,
        "CL6",
        (
            "C1_CL6_F_20211013_183745.ab1",
            "D1_CL6_mid-F_20211013_183746.ab1",
            "E1_CL6_R_20211013_183747.ab1",
        ),
    )
    app.run()
    assert not app.exception
    # No title, description, banner for what worked, or headings; no sidebar.
    assert not app.title
    assert not app.subheader
    assert not app.success
    assert not app.sidebar.children
    picker = app.selectbox(key="assembly.selected_assembly_widget")
    assert "COLLAPSED" in str(picker.label_visibility)
    assert {"New", "Edit", "Delete", "Details…", "Export all assemblies…"} <= {
        button.label for button in app.button
    }
    # (Show trimmed ends joins them when the consensus ends are trimmed.)
    assert {toggle.label for toggle in app.toggle} == {"Reverse-complement"}

    _open_details(app)
    assert [tab.label for tab in app.tabs] == [
        "Consensus",
        "Gapped reads",
        "Consensus columns",
    ]
    assert len(app.dataframe) == 2

    [export] = [b for b in app.button if b.label == "Export all assemblies…"]
    export.click().run()
    assert not app.exception
    [download] = [
        button
        for button in app.get("download_button")
        if getattr(button, "label", "") == "Download"
    ]
    assert download is not None


def test_reads_that_join_each_other_but_not_the_rest_get_their_own_assembly() -> None:
    app = _assembly_app()
    app.session_state["abi_sauce.assembly.auto_prompted_signature"] = "skip"
    app.run()
    walk_end = ("D1_CL6_mid-F_20211013_183746.ab1", "E1_CL6_R_20211013_183747.ab1")
    # Three reads of the template's start, and two that reach none of them.
    start = (
        "A1_CL3_F_20211013_183743.ab1",
        "F1_CL5_F_20211013_183748.ab1",
        "G1_CL7_F_20211013_183749.ab1",
    )
    first = create_assembly_definition(
        app.session_state,
        name="mixed",
        source_filenames=start + walk_end,
        config=AssemblyConfig(min_overlap_length=60),
        engine_kind="multi",
    )
    app.run()
    assert not app.exception
    assert any("Left out: CL6_midF" in str(item.value) for item in app.warning)
    [apart] = [b for b in app.button if b.label == "Assemble them on their own"]
    apart.click().run()
    assert not app.exception

    state = read_assembly_session_state(app.session_state)
    [created] = [
        item
        for item in state.assemblies_by_id.values()
        if item.assembly_id != first.assembly_id
    ]
    assert created.source_filenames == walk_end
    assert created.engine_kind == "pairwise"
    assert state.selected_assembly_id == created.assembly_id
