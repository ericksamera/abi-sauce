from __future__ import annotations

import random

from abi_sauce.alignment_viewer import (
    build_alignment_viewer_payload,
    grid_from_reference_multi,
    grid_from_reference_single,
)
from abi_sauce.assembly_types import AssemblyConfig
from abi_sauce.circular import (
    CircularFrame,
    align_on_circle,
    choose_offset,
    crosses,
    wrapped_position,
)
from abi_sauce.models import SequenceFeature, SequenceRecord, TraceData
from abi_sauce.orientation import reverse_complement_sequence
from abi_sauce.reference_alignment import align_trimmed_read_to_reference, build_aligner
from abi_sauce.reference_alignment_multi import align_trimmed_reads_to_reference
from abi_sauce.trimming import TrimConfig, trim_sequence_record

LENGTH = 3000


def _plasmid(seed: int = 7) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(LENGTH))


PLASMID = _plasmid()


def _read(name: str, sequence: str) -> SequenceRecord:
    positions = list(range(5, 5 + 10 * len(sequence), 10))
    trace_length = positions[-1] + 10
    return SequenceRecord(
        record_id=name,
        name=name,
        description="synthetic read",
        sequence=sequence,
        source_format="abi",
        qualities=[40] * len(sequence),
        trace_data=TraceData(
            channels={
                "DATA9": [0] * trace_length,
                "DATA10": [0] * trace_length,
                "DATA11": [0] * trace_length,
                "DATA12": [0] * trace_length,
            },
            base_positions=positions,
            channel_order="GATC",
        ),
    )


def _inputs(reads: dict[str, str]):
    records = {f"{name}.ab1": _read(name, sequence) for name, sequence in reads.items()}
    trims = {
        filename: trim_sequence_record(record, TrimConfig())
        for filename, record in records.items()
    }
    return records, trims


# Across the origin: the last 250 bases and the first 350.
ACROSS = PLASMID[-250:] + PLASMID[:350]
INSIDE = PLASMID[1200:1800]


# ---- the frame ---------------------------------------------------------------


def test_positions_keep_the_references_numbering() -> None:
    frame = CircularFrame(length=100, offset=90)
    assert frame.position(0) == 91
    assert frame.position(9) == 100
    assert frame.position(10) == 1
    assert frame.rotate("A" * 90 + "C" * 10) == "C" * 10 + "A" * 90
    assert wrapped_position(101, 100) == 1
    assert wrapped_position(101, None) == 101


def test_no_read_across_the_origin_keeps_the_origin() -> None:
    assert choose_offset([(10, 50), (60, 30)], 100) == (0, ())


def test_the_frame_starts_where_the_reads_across_the_origin_start() -> None:
    # 80..109 crosses; 85..94 joins it; 20..39 is apart.
    offset, split = choose_offset([(80, 30), (85, 10), (20, 20)], 100)
    assert offset == 80
    assert split == ()
    assert not any(crosses(offset, s, n, 100) for s, n in [(80, 30), (85, 10)])


def test_a_whole_circle_is_cut_where_fewest_reads_cross() -> None:
    # 0..59 and 50..109 overlap and cover everything; 90..129 crosses the origin.
    spans = [(0, 60), (50, 60), (90, 40)]
    offset, split = choose_offset(spans, 100)
    assert len(split) == 1
    assert all(
        (index in split) == crosses(offset, *spans[index], 100)
        for index in range(len(spans))
    )


def test_a_read_across_the_origin_aligns_whole() -> None:
    aligner = build_aligner()
    frame, frame_sequence, (moved,) = align_on_circle(
        reference_sequence=PLASMID,
        queries=[(ACROSS, None)],
        aligner=aligner,
        allowed_strands=("forward", "reverse_complement"),
    )
    assert frame.offset == LENGTH - 250
    assert frame_sequence == PLASMID[-250:] + PLASMID[:-250]
    assert moved is not None
    assert moved.score == len(ACROSS)
    pairs = [
        (int(t), int(q))
        for t, q in zip(moved.alignment.indices[0], moved.alignment.indices[1])
    ]
    aligned = [(t, q) for t, q in pairs if t >= 0 and q >= 0]
    assert aligned[0] == (0, 0) and aligned[-1] == (len(ACROSS) - 1, len(ACROSS) - 1)
    assert len([t for t, _q in pairs if t >= 0]) == LENGTH


# ---- one read ----------------------------------------------------------------


def test_one_read_across_the_origin_is_placed_whole() -> None:
    records, trims = _inputs({"across": reverse_complement_sequence(ACROSS)})
    linear = align_trimmed_read_to_reference(
        raw_record=records["across.ab1"],
        trim_result=trims["across.ab1"],
        reference_text=f">pTEST\n{PLASMID}",
    )
    circular = align_trimmed_read_to_reference(
        raw_record=records["across.ab1"],
        trim_result=trims["across.ab1"],
        reference_text=f">pTEST\n{PLASMID}",
        circular=True,
    )
    assert linear.insertion_count >= 250
    assert circular.circular and not circular.split
    assert circular.strand == "reverse_complement"
    assert circular.origin_offset == LENGTH - 250
    assert (circular.mismatch_count, circular.insertion_count) == (0, 0)
    # The rest of the plasmid is the only "deletion", as for any read.
    assert circular.deletion_count == LENGTH - len(ACROSS)
    placed = [column.ref_pos for column in circular.columns if column.query_pos]
    assert placed[0] == LENGTH - 249 and placed[-1] == 350
    assert placed[249:251] == [LENGTH, 1]

    grid = grid_from_reference_single(circular, source_filename="across.ab1")
    assert grid.circular_length == LENGTH
    positions = grid.reference_positions()
    assert positions[0] == LENGTH - 249
    assert positions[249:251] == [LENGTH, 1]
    assert sorted(p for p in positions if p is not None) == list(range(1, LENGTH + 1))


# ---- several reads -------------------------------------------------------------


def test_reads_across_the_origin_share_one_frame() -> None:
    reads = {
        "across": ACROSS,
        "inside": reverse_complement_sequence(INSIDE),
        "start": PLASMID[100:500],
    }
    records, trims = _inputs(reads)
    names = tuple(records)
    linear = align_trimmed_reads_to_reference(
        source_filenames=names,
        raw_records_by_source_filename=records,
        trim_results_by_source_filename=trims,
        reference_text=f">pTEST\n{PLASMID}",
        config=AssemblyConfig(),
    )
    circular = align_trimmed_reads_to_reference(
        source_filenames=names,
        raw_records_by_source_filename=records,
        trim_results_by_source_filename=trims,
        reference_text=f">pTEST\n{PLASMID}",
        config=AssemblyConfig(),
        circular=True,
    )
    linear_across = next(m for m in linear.members if m.display_name == "across")
    circular_across = next(m for m in circular.members if m.display_name == "across")
    assert (linear_across.insertion_count or 0) >= 250
    assert circular_across.included
    assert (circular_across.insertion_count, circular_across.mismatch_count) == (0, 0)
    assert circular.circular and circular.origin_offset == LENGTH - 250
    assert circular.split_member_indices == ()
    assert circular.reference_sequence == PLASMID[-250:] + PLASMID[:-250]
    reference_columns = [c for c in circular.columns if c.anchor_kind == "reference"]
    assert [c.ref_pos for c in reference_columns[:2]] == [LENGTH - 249, LENGTH - 248]
    assert reference_columns[250].ref_pos == 1
    # Every read agrees with the reference, so the consensus is the reference
    # wherever a read is.
    assert all(
        c.consensus_base == c.ref_base
        for c in reference_columns
        if c.non_gap_member_count
    )

    grid = grid_from_reference_multi(circular)
    assert grid.circular_length == LENGTH
    across_row = next(row for row in grid.rows if row.name == "across")
    assert across_row.span == (0, len(ACROSS) - 1)


def test_linear_references_are_unchanged() -> None:
    records, trims = _inputs({"inside": INSIDE, "start": PLASMID[100:500]})
    names = tuple(records)
    plain = align_trimmed_reads_to_reference(
        source_filenames=names,
        raw_records_by_source_filename=records,
        trim_results_by_source_filename=trims,
        reference_text=f">pTEST\n{PLASMID}",
    )
    circular = align_trimmed_reads_to_reference(
        source_filenames=names,
        raw_records_by_source_filename=records,
        trim_results_by_source_filename=trims,
        reference_text=f">pTEST\n{PLASMID}",
        circular=True,
    )
    # No read runs across the origin, so the frame starts at 1 as before.
    assert circular.origin_offset == 0
    assert circular.gapped_reference == plain.gapped_reference
    assert circular.aligned_member_sequences == plain.aligned_member_sequences
    assert [c.ref_pos for c in circular.columns] == [c.ref_pos for c in plain.columns]


def test_reads_round_the_whole_circle_split_one() -> None:
    reads = {
        f"r{index}": (PLASMID + PLASMID)[start : start + 900]
        for index, start in enumerate(range(0, LENGTH, 700))
    }
    records, trims = _inputs(reads)
    result = align_trimmed_reads_to_reference(
        source_filenames=tuple(records),
        raw_records_by_source_filename=records,
        trim_results_by_source_filename=trims,
        reference_text=f">pTEST\n{PLASMID}",
        circular=True,
    )
    assert result.accepted
    assert len(result.split_member_indices) == 1


def test_the_viewer_numbers_round_the_origin_and_keeps_features_whole() -> None:
    records, trims = _inputs(
        {"across": ACROSS, "other": PLASMID[-200:] + PLASMID[:100]}
    )
    result = align_trimmed_reads_to_reference(
        source_filenames=tuple(records),
        raw_records_by_source_filename=records,
        trim_results_by_source_filename=trims,
        reference_text=f">pTEST\n{PLASMID}",
        circular=True,
    )
    reference = SequenceRecord(
        record_id="pTEST",
        name="pTEST",
        description="",
        sequence=PLASMID,
        source_format="genbank",
        topology="circular",
        features=(
            # Across the origin in the file: two parts.
            SequenceFeature(
                kind="misc_feature",
                name="ori-spanning",
                parts=((LENGTH - 100, LENGTH), (0, 100)),
                strand=1,
            ),
            # Across the frame's ends (it starts at LENGTH - 250): one part.
            SequenceFeature(
                kind="misc_feature",
                name="cut-spanning",
                parts=((LENGTH - 400, LENGTH - 200),),
                strand=1,
            ),
        ),
    )
    grid = grid_from_reference_multi(result)
    payload = build_alignment_viewer_payload(
        grid, alignment_id="a", title="t", reference_record=reference
    )
    assert payload["reference"]["circular"] == LENGTH
    assert payload["reference"]["start"] == LENGTH - 249
    features = {feature["name"]: feature for feature in payload["features"]}
    for feature in features.values():
        assert all(first <= last for first, last in feature["parts"])
    # The origin-spanning feature runs on in one stretch of columns.
    ori = sorted(features["ori-spanning"]["parts"])
    assert ori[0][1] + 1 == ori[1][0]
    # The one across the frame's ends is drawn at both ends.
    cut = sorted(features["cut-spanning"]["parts"])
    assert cut[0][0] == 0 and cut[-1][1] == grid.length - 1


# ---- what the rest of the app keeps ---------------------------------------------


def test_the_span_summary_and_exports_use_the_references_numbering() -> None:
    from abi_sauce.reference_alignment_exports import format_reference_alignment_fasta
    from abi_sauce.reference_alignment_presenters import covered_span_summary

    records, trims = _inputs({"across": ACROSS})
    result = align_trimmed_read_to_reference(
        raw_record=records["across.ab1"],
        trim_result=trims["across.ab1"],
        reference_text=f">pTEST\n{PLASMID}",
        circular=True,
    )
    summary = covered_span_summary(result)
    assert f"reference {LENGTH - 249:,}–350 (across the origin)" in summary
    assert "100.0% identity over 600 bp" in summary
    header = format_reference_alignment_fasta(result).splitlines()[0]
    assert header == f">pTEST circular, rotated to start at position {LENGTH - 249}"


def test_a_deletion_just_past_the_origin_is_named_there() -> None:
    # Both reads lack the reference's base 5.
    deleted = PLASMID[-250:] + PLASMID[:4] + PLASMID[5:350]
    records, trims = _inputs({"one": deleted, "two": deleted[20:]})
    result = align_trimmed_reads_to_reference(
        source_filenames=tuple(records),
        raw_records_by_source_filename=records,
        trim_results_by_source_filename=trims,
        reference_text=f">pTEST\n{PLASMID}",
        circular=True,
    )
    grid = grid_from_reference_multi(result)
    payload = build_alignment_viewer_payload(grid, alignment_id="a", title="t")
    [item] = [d for d in payload["disagreements"] if d["kind"] == "variant"]
    run = item["run"]
    positions = grid.reference_positions()
    # The deleted base and any run it shifts along both sit just past the origin.
    assert 1 <= run["first"] <= 5 <= run["last"] <= 10
    assert positions[run["columns"][0]] == run["first"]
    assert positions[run["columns"][1]] == run["last"]


def test_stored_references_keep_their_topology() -> None:
    from abi_sauce.reference_library_state import (
        list_stored_references,
        store_reference,
    )

    state: dict[str, object] = {}
    linear = store_reference(state, name="pTEST", reference_text=">pTEST\nACGT")
    circular = store_reference(
        state, name="pTEST", reference_text=">pTEST\nACGT", circular=True
    )
    # The same reference, now circular, under the same id.
    assert circular.reference_id == linear.reference_id
    assert [r.circular for r in list_stored_references(state)] == [True]
    # A FASTA file doesn't say, so storing it again keeps the topology.
    again = store_reference(state, name="pTEST", reference_text=">pTEST\nACGT")
    assert again.circular
    unticked = store_reference(
        state, name="pTEST", reference_text=">pTEST\nACGT", circular=False
    )
    assert not unticked.circular


def test_circular_references_screen_words_across_the_origin() -> None:
    from abi_sauce.alignment_planning import PlanReference, plan_with_references

    reference = PlanReference(
        key="p", name="pTEST", reference_text="", sequence=PLASMID, circular=True
    )
    assert reference.screen_sequence == PLASMID + PLASMID[:14]
    across = PLASMID[-20:] + PLASMID[:20]
    plan = plan_with_references(
        reads=["x.ab1"], kept={"x.ab1": across}, picked=[reference], base_name="b"
    )
    [planned] = plan.alignments
    assert planned.reference == reference


def test_definitions_keep_circular_only_with_a_reference() -> None:
    from abi_sauce.alignment_state import create_alignment_definition

    state: dict[str, object] = {}
    with_reference = create_alignment_definition(
        state,
        name="a",
        source_filenames=("a.ab1",),
        engine_kind="reference_single",
        reference_name="pTEST",
        reference_text=f">pTEST\n{PLASMID}",
        reference_circular=True,
    )
    without = create_alignment_definition(
        state,
        name="b",
        source_filenames=("a.ab1", "b.ab1"),
        engine_kind="pairwise",
        reference_circular=True,
    )
    assert with_reference.reference_circular
    assert not without.reference_circular


def test_the_new_alignment_dialog_keeps_a_genbank_plasmid_circular() -> None:
    from streamlit.testing.v1 import AppTest

    from abi_sauce.alignment_state import read_alignment_session_state
    from abi_sauce.models import SequenceUpload
    from abi_sauce.services.batch_parse import parse_uploads
    from abi_sauce.upload_state import set_active_parsed_batch
    from tests.test_alignment_viewer import _ALIGNMENTS_PAGE

    plasmid = SequenceRecord(
        record_id="pTEST",
        name="pTEST",
        description="",
        sequence=PLASMID,
        source_format="genbank",
        topology="circular",
    )
    records = {
        "A1_ori_F.ab1": _read("ori_F", ACROSS),
        "A2_ori_R.ab1": _read("ori_R", reverse_complement_sequence(PLASMID[-300:])),
        "pTEST.gb": plasmid,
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
    [references] = [box for box in app.multiselect if box.label == "References"]
    assert references.format_func(references.value[0]) == (
        f"pTEST ({LENGTH:,} bp, circular)"
    )
    [plan_line] = [
        item.value for item in app.markdown if "is circular" in str(item.value)
    ]
    assert "pTEST is circular, so reads across its origin stay whole" in plan_line
    [create] = [button for button in app.button if button.label.startswith("Create")]
    create.click().run()
    assert not app.exception

    [definition] = read_alignment_session_state(
        app.session_state
    ).alignments_by_id.values()
    assert definition.reference_circular
    assert definition.engine_kind == "reference_multi"
    [viewer] = [
        element
        for element in app.main
        if element.type == "bidi_component"
        and element.proto.component_name == "abi_sauce_alignment_viewer"  # type: ignore[attr-defined]
    ]
    import json

    payload = json.loads(viewer.proto.json)  # type: ignore[attr-defined]
    assert payload["reference"]["circular"] == LENGTH
    assert payload["reference"]["start"] == LENGTH - 299
    rows = {row["name"]: row for row in payload["rows"]}
    assert set(rows) == {"ori_F", "ori_R"}

    # Edit: the loaded plasmid is the existing reference, ticked circular;
    # unticking it makes the reads split at the origin again.
    [edit] = [button for button in app.button if button.label == "Edit"]
    edit.click().run()
    assert not app.exception
    assert (
        app.selectbox(
            key=f"alignments.dialog.edit.reference_source.{definition.alignment_id}"
        ).value
        == "existing"
    )
    [circular] = [box for box in app.checkbox if box.label == "Circular (a plasmid)"]
    assert circular.value is True
    circular.uncheck().run()
    [save] = [button for button in app.button if button.label == "Save changes"]
    save.click().run()
    assert not app.exception
    [edited] = read_alignment_session_state(app.session_state).alignments_by_id.values()
    assert not edited.reference_circular
