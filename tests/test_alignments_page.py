"""The Alignments page: which alignment it shows."""

from __future__ import annotations

import json

from streamlit.testing.v1 import AppTest

from abi_sauce.alignment_state import create_alignment_definition
from abi_sauce.upload_state import set_active_parsed_batch
from tests.test_alignment_viewer import _ALIGNMENTS_PAGE, _alignment_batch


def test_a_new_alignment_is_shown_once_created() -> None:
    batch, reference = _alignment_batch()
    state: dict[str, object] = {}
    set_active_parsed_batch(state, batch)
    app = AppTest.from_file(_ALIGNMENTS_PAGE, default_timeout=30)
    for key, value in state.items():
        app.session_state[key] = value
    app.run()

    def shown_title() -> str:
        (viewer,) = [
            element
            for element in app.main
            if element.type == "bidi_component"
            and element.proto.component_name == "abi_sauce_alignment_viewer"  # type: ignore[attr-defined]
        ]
        return str(json.loads(viewer.proto.json)["title"])  # type: ignore[attr-defined]

    for name, reads in (("first", ("a.ab1", "b.ab1")), ("second", ("a.ab1",))):
        create_alignment_definition(
            app.session_state,
            name=name,
            source_filenames=reads,
            engine_kind="reference_multi" if len(reads) > 1 else "reference_single",
            reference_name="ref",
            reference_text=f">ref\n{reference}",
        )
        app.run()
        assert not app.exception
        # Before, the picker kept showing the first alignment.
        assert shown_title() == name

    # Picking from the selectbox still works.
    app.selectbox(key="alignments.selected_alignment_widget").select_index(0).run()
    assert shown_title() == "first"


def test_new_alignment_places_reads_on_every_reference_they_fit() -> None:
    import random

    from abi_sauce.alignment_state import read_alignment_session_state
    from abi_sauce.models import SequenceRecord, SequenceUpload
    from abi_sauce.services.batch_parse import parse_uploads
    from tests.test_alignment_viewer import _read

    rng = random.Random(5)
    operon = "".join(rng.choice("ACGT") for _ in range(1400))
    gene_a, gene_b = operon[:800], operon[600:]  # 200 bases shared

    def fasta(name: str, sequence: str) -> SequenceRecord:
        return SequenceRecord(
            record_id=name,
            name=name,
            description="",
            sequence=sequence,
            source_format="fasta",
            qualities=None,
            trace_data=None,
        )

    records = {
        "F4_EM8_20211013_192006.ab1": _read("EM8", gene_a[50:450]),
        "H4_EM10_20211013_192008.ab1": _read("EM10", operon[400:750]),
        "geneA.fasta": fasta("geneA", gene_a),
        "geneB.fasta": fasta("geneB", gene_b),
    }
    batch = parse_uploads(
        [SequenceUpload(name, b"x") for name in records],
        parse_upload=lambda upload: records[upload.filename],
    )
    state: dict[str, object] = {}
    set_active_parsed_batch(state, batch)
    app = AppTest.from_file(_ALIGNMENTS_PAGE, default_timeout=30)
    for key, value in state.items():
        app.session_state[key] = value
    app.run()
    [new] = [button for button in app.button if button.label == "New alignment"]
    new.click().run()
    assert not app.exception
    # No engine to pick; both references are picked because the reads fit them.
    assert not [box for box in app.selectbox if box.label == "Engine"]
    assert app.text_input(key="alignments.dialog.new.name").value == "Run 2021-10-13"
    [create] = [button for button in app.button if button.label.startswith("Create")]
    assert create.label == "Create 2 alignments"
    create.click().run()
    assert not app.exception

    definitions = read_alignment_session_state(app.session_state).alignments_by_id
    by_name = {definition.name: definition for definition in definitions.values()}
    assert set(by_name) == {"Run 2021-10-13 · geneA", "Run 2021-10-13 · geneB"}
    gene_a_alignment = by_name["Run 2021-10-13 · geneA"]
    # EM10's read runs from gene A into the stretch both genes share: it is on both.
    assert gene_a_alignment.source_filenames == (
        "F4_EM8_20211013_192006.ab1",
        "H4_EM10_20211013_192008.ab1",
    )
    assert gene_a_alignment.engine_kind == "reference_multi"
    assert gene_a_alignment.assembly_config.min_percent_identity == 90.0
    assert gene_a_alignment.assembly_config.min_overlap_length == 50
    gene_b_alignment = by_name["Run 2021-10-13 · geneB"]
    assert gene_b_alignment.source_filenames == ("H4_EM10_20211013_192008.ab1",)
    assert gene_b_alignment.engine_kind == "reference_single"
    # The first is shown, and the dialog opens fresh next time.
    assert (
        read_alignment_session_state(app.session_state).selected_alignment_id
        == gene_a_alignment.alignment_id
    )
    assert "alignments.dialog.new.name" not in app.session_state


def test_the_dialog_can_retrim_the_ticked_reads() -> None:
    from abi_sauce.trimming import TrimConfig
    from abi_sauce.viewer_state import get_batch_trim_state

    batch, _reference = _alignment_batch()
    state: dict[str, object] = {}
    set_active_parsed_batch(state, batch)
    app = AppTest.from_file(_ALIGNMENTS_PAGE, default_timeout=30)
    for key, value in state.items():
        app.session_state[key] = value
    app.run()
    [new] = [button for button in app.button if button.label == "New alignment"]
    new.click().run()
    app.radio(key="alignments.dialog.new.trim_mode").set_value("retrim").run()
    app.number_input(key="alignments.dialog.new.trim_cutoff").set_value(0.0005).run()
    assert not app.exception
    app.radio(key="alignments.dialog.new.mode").set_value(False).run()
    [create] = [button for button in app.button if button.label.startswith("Create")]
    create.click().run()
    assert not app.exception

    strict = TrimConfig(
        quality_trim_enabled=True, error_probability_cutoff=0.0005, min_length=25
    )
    trims = get_batch_trim_state(app.session_state).trim_configs_by_record
    assert trims == {"a.ab1": strict, "b.ab1": strict}


def test_alignments_judge_which_differences_are_worth_a_look() -> None:
    import random

    from abi_sauce.alignment_state import read_alignment_session_state
    from abi_sauce.models import SequenceRecord, SequenceUpload
    from abi_sauce.services.batch_parse import parse_uploads
    from tests.test_alignment_viewer import _read
    from tests.test_read_navigation import _component_payload

    rng = random.Random(8)
    gene = "".join(rng.choice("ACGT") for _ in range(700))
    changed = list(gene[50:450])
    changed[100] = "ACGT"[("ACGT".index(changed[100]) + 1) % 4]
    records = {
        # EM8 has one weak (Q12) call that differs from the gene; EM10 doesn't.
        "F4_EM8_20211013_192006.ab1": _read(
            "EM8", "".join(changed), low=frozenset({100})
        ),
        "H4_EM10_20211013_192008.ab1": _read("EM10", gene[60:500]),
        "gene.fasta": SequenceRecord(
            record_id="gene",
            name="gene",
            description="",
            sequence=gene,
            source_format="fasta",
            qualities=None,
            trace_data=None,
        ),
    }
    batch = parse_uploads(
        [SequenceUpload(name, b"x") for name in records],
        parse_upload=lambda upload: records[upload.filename],
    )
    state: dict[str, object] = {}
    set_active_parsed_batch(state, batch)
    app = AppTest.from_file(_ALIGNMENTS_PAGE, default_timeout=30)
    for key, value in state.items():
        app.session_state[key] = value
    app.run()
    [new] = [button for button in app.button if button.label == "New alignment"]
    new.click().run()
    worth = app.number_input(key="alignments.dialog.new.disagreement_min_quality")
    assert worth.value == 20
    worth.set_value(25).run()
    [create] = [button for button in app.button if button.label.startswith("Create")]
    create.click().run()
    assert not app.exception

    [definition] = read_alignment_session_state(
        app.session_state
    ).alignments_by_id.values()
    assert definition.assembly_config.disagreement_min_quality == 25
    payload = _component_payload(app, "abi_sauce_alignment_viewer")
    assert payload["judged"] == 25
    # The menu on a read's name can remove it, down to the last read.
    assert payload["remove"]["label"] == "Remove from alignment"
    assert payload["remove"]["min_reads"] == 1
    [weak] = payload["disagreements"]
    assert weak["kind"] == "outvoted"
    assert "Q12, below Q25" in weak["why"]


def test_without_a_reference_three_reads_or_more_make_a_multiple_alignment(
    monkeypatch,
) -> None:
    import random

    from abi_sauce.alignment_state import read_alignment_session_state
    from abi_sauce.models import SequenceUpload
    from abi_sauce.msa import MAFFT_ENV
    from abi_sauce.services.batch_parse import parse_uploads
    from tests.test_alignment_viewer import _read

    # The built-in aligner, whether or not MAFFT is installed here.
    monkeypatch.setenv(MAFFT_ENV, "0")
    rng = random.Random(8)
    amplicon = "".join(rng.choice("ACGT") for _ in range(500))
    changed = amplicon[:250] + ("A" if amplicon[250] != "A" else "C") + amplicon[251:]
    records = {
        "EM2_F.ab1": _read("EM2", amplicon[10:490]),
        "EM3_F.ab1": _read("EM3", changed[0:470]),
        "EM4_F.ab1": _read("EM4", amplicon[20:500]),
        "junk.ab1": _read("junk", "".join(rng.choice("ACGT") for _ in range(300))),
    }
    batch = parse_uploads(
        [SequenceUpload(name, b"x") for name in records],
        parse_upload=lambda upload: records[upload.filename],
    )
    state: dict[str, object] = {}
    set_active_parsed_batch(state, batch)
    app = AppTest.from_file(_ALIGNMENTS_PAGE, default_timeout=30)
    for key, value in state.items():
        app.session_state[key] = value
    app.run()
    [new] = [button for button in app.button if button.label == "New alignment"]
    new.click().run()
    app.radio(key="alignments.dialog.new.mode").set_value(False).run()
    assert not app.exception
    plan = " ".join(markdown.value for markdown in app.markdown)
    assert "reads aligned with each other, no reference, 4 reads" in plan
    warnings = [warning.value for warning in app.warning]
    assert any(text.startswith("junk shares too little sequence") for text in warnings)
    assert any(
        "MAFFT is turned off" in caption.value and "built-in aligner" in caption.value
        for caption in app.caption
    )
    [create] = [button for button in app.button if button.label.startswith("Create")]
    assert create.label == "Create alignment"
    create.click().run()
    assert not app.exception

    (definition,) = read_alignment_session_state(
        app.session_state
    ).alignments_by_id.values()
    assert definition.engine_kind == "msa" and definition.reference_text is None
    assert len(definition.source_filenames) == 4

    (viewer,) = [
        element
        for element in app.main
        if element.type == "bidi_component"
        and element.proto.component_name == "abi_sauce_alignment_viewer"  # type: ignore[attr-defined]
    ]
    data = json.loads(viewer.proto.json)  # type: ignore[attr-defined]
    assert data["kind"] == "msa" and data["reference"] is None and data["panes"]
    assert [row["name"] for row in data["rows"]] == ["EM2", "EM3", "EM4"]
    # EM3's change is the one disagreement; the junk read is in the Reads tab,
    # dimmed, with why it was left out.
    assert [item["start"] for item in data["disagreements"]] == [250]
    (reads,) = data["tables"]
    assert [row["source"] for row in reads["rows"]] == list(records)
    junk = reads["rows"][-1]
    assert junk["muted"] and junk["cells"][-1].startswith("left out:")
    assert data["remove"]["min_reads"] == 2
    summaries = [caption.value for caption in app.caption]
    assert "3 of 4 reads aligned with the built-in aligner" in " ".join(summaries)
    assert any(
        warning.value.startswith("junk was left out:") for warning in app.warning
    )


def test_a_new_alignment_can_make_each_read_its_own_sample(monkeypatch) -> None:
    import random

    from abi_sauce.alignment_state import read_alignment_session_state
    from abi_sauce.models import SequenceUpload
    from abi_sauce.msa import MAFFT_ENV
    from abi_sauce.services.batch_parse import parse_uploads
    from tests.test_alignment_viewer import _read

    monkeypatch.setenv(MAFFT_ENV, "0")
    rng = random.Random(9)
    amplicon = "".join(rng.choice("ACGT") for _ in range(500))
    # One specimen read with two COI primers, and another specimen.
    records = {
        "HyB-48_LCO.ab1": _read("HyB-48-A-SK_LCO1490", amplicon[10:490]),
        "HyB-48_HCO.ab1": _read("HyB-48-A-SK_HCO2198", amplicon[0:470]),
        "Ath-02_LCO.ab1": _read("Ath-02-A-BC_LCO1490", amplicon[20:500]),
    }
    batch = parse_uploads(
        [SequenceUpload(name, b"x") for name in records],
        parse_upload=lambda upload: records[upload.filename],
    )
    state: dict[str, object] = {}
    set_active_parsed_batch(state, batch)
    app = AppTest.from_file(_ALIGNMENTS_PAGE, default_timeout=30)
    for key, value in state.items():
        app.session_state[key] = value
    app.run()
    [new] = [button for button in app.button if button.label == "New alignment"]
    new.click().run()
    app.radio(key="alignments.dialog.new.mode").set_value(False).run()
    plan = " ".join(markdown.value for markdown in app.markdown)
    # The two primers' reads are one sample, as on the Assembly page.
    assert "3 reads from 2 samples (HyB-48-A-SK, Ath-02-A-BC_LCO1490)" in plan
    app.radio(key="alignments.dialog.new.group_by_name").set_value(False).run()
    plan = " ".join(markdown.value for markdown in app.markdown)
    assert "3 reads each its own sample" in plan
    [create] = [button for button in app.button if button.label.startswith("Create")]
    create.click().run()
    assert not app.exception
    (definition,) = read_alignment_session_state(
        app.session_state
    ).alignments_by_id.values()
    assert definition.group_by_name is False
