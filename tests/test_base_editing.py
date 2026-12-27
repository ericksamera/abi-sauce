"""Editing the bases of a plain sequence: features, marks, undo, copies."""

from __future__ import annotations

import random
from dataclasses import replace
from typing import Any

import pytest

from abi_sauce.base_editing import (
    BaseEdit,
    BaseEditError,
    EditRun,
    describe_run,
    edit_bases,
    extend_run,
    shown_sequence,
    variation_for,
)
from abi_sauce.feature_editing import (
    pop_feature_change,
    pop_undone_feature_change,
    record_base_change,
    record_feature_change,
    stored_dna,
)
from abi_sauce.file_drop import DroppedFile
from abi_sauce.models import (
    BaseEdits,
    GenBankDetails,
    GenBankReference,
    SequenceFeature,
    SequenceRecord,
)
from abi_sauce.orientation import reverse_complement_sequence
from abi_sauce.sequence_viewer import build_sequence_viewer_payload, codon_letters
from abi_sauce.sequence_viewer_component import parse_base_edits_request
from abi_sauce.upload_state import (
    add_uploaded_files_to_active_batch,
    get_active_parsed_batch,
    update_active_parsed_record,
)

CDS = "ATGACTTTTGGGAAATAA"  # M T F G K *


def _record(sequence: str = f"CCCCC{CDS}GGGGG", **changes: Any) -> SequenceRecord:
    values: dict[str, Any] = {
        "record_id": "r",
        "name": "r",
        "description": "",
        "sequence": sequence,
        "source_format": "genbank",
        "topology": "linear",
        "features": (
            SequenceFeature("cds", "CDS", 1, ((5, 23),), translation_table=11),
        ),
    }
    return SequenceRecord(**{**values, **changes})


def _parts(record: SequenceRecord) -> list[tuple[tuple[int, int], ...]]:
    return [feature.parts for feature in record.features]


@pytest.mark.parametrize(
    ("edit", "parts"),
    [
        (BaseEdit(0, 0, "AA"), ((7, 25),)),  # before: moves
        (BaseEdit(5, 5, "AA"), ((7, 25),)),  # at its start: outside
        (BaseEdit(23, 23, "AA"), ((5, 23),)),  # at its end: outside
        (BaseEdit(8, 8, "AAA"), ((5, 26),)),  # inside: grows
        (BaseEdit(8, 11, ""), ((5, 20),)),  # inside: shrinks
        (BaseEdit(2, 8, ""), ((2, 17),)),  # across its start
        (BaseEdit(20, 26, ""), ((5, 20),)),  # across its end
        (BaseEdit(22, 23, "G"), ((5, 23),)),  # its last base changed
        (BaseEdit(3, 7, "GGGG"), ((5, 23),)),  # changed one for one
    ],
)
def test_features_follow_the_bases(
    edit: BaseEdit, parts: tuple[tuple[int, int], ...]
) -> None:
    assert _parts(edit_bases(_record(), edit).record) == [parts]


def test_a_feature_goes_with_all_its_bases() -> None:
    edited = edit_bases(_record(), BaseEdit(4, 24, ""))
    assert edited.record.features == ()
    assert edited.places == (None,)


def test_typing_where_parts_meet_or_at_the_origin_stays_inside() -> None:
    joined = _record(features=(SequenceFeature("j", "CDS", 1, ((5, 10), (10, 23))),))
    assert _parts(edit_bases(joined, BaseEdit(10, 10, "A")).record) == [
        ((5, 11), (11, 24))
    ]
    ring = _record(
        topology="circular",
        features=(SequenceFeature("o", "gene", 1, ((20, 28), (0, 4))),),
    )
    for edge in (0, 28):
        edited = edit_bases(ring, BaseEdit(edge, edge, "TT")).record
        dna = stored_dna(edited.sequence, 1, edited.features[0].parts)
        assert len(dna) == 14
        assert "TT" in dna


def test_edits_on_the_reverse_complement_are_the_same_edit() -> None:
    rng = random.Random(4)
    sequence = "".join(rng.choice("ACGT") for _ in range(60))
    features = (
        SequenceFeature("a", "CDS", 1, ((3, 21),)),
        SequenceFeature("b", "gene", -1, ((40, 55), (24, 33))),
    )
    for _ in range(200):
        start = rng.randrange(0, 61)
        end = min(60, start + rng.choice([0, 0, 1, 5, 20]))
        text = "".join(rng.choice("ACGT") for _ in range(rng.choice([0, 1, 3, 8])))
        if start == end and not text:
            continue
        record = _record(sequence, features=features)
        forward = edit_bases(record, BaseEdit(start, end, text)).record
        turned = replace(record, orientation="reverse_complement")
        reverse = edit_bases(
            turned,
            BaseEdit(60 - end, 60 - start, reverse_complement_sequence(text)),
        ).record
        assert reverse.sequence == forward.sequence
        assert _parts(reverse) == _parts(forward)
        assert reverse.base_edits == forward.base_edits
        assert shown_sequence(forward) == sequence[:start] + text + sequence[end:]
        for feature in forward.features:
            assert all(0 <= a < b <= len(forward.sequence) for a, b in feature.parts)


def test_marks_show_what_was_typed_and_cut_and_go_when_it_is_back() -> None:
    record = _record()
    typed = edit_bases(record, BaseEdit(8, 8, "AA")).record
    assert typed.base_edits == BaseEdits(record.sequence, typed=((8, 10),))
    # Deleting what was typed leaves no mark.
    assert edit_bases(typed, BaseEdit(8, 10, "")).record.base_edits is None
    cut = edit_bases(typed, BaseEdit(1, 3, "")).record
    assert cut.base_edits is not None
    assert (cut.base_edits.typed, cut.base_edits.cuts) == (((6, 8),), (1,))
    payload = build_sequence_viewer_payload(
        replace(cut, orientation="reverse_complement"), record_name="r"
    )
    length = len(cut.sequence)
    assert payload["typed"] == [[length - 7, length - 6]]
    assert payload["cuts"] == [length - 1]


def test_genbank_details_and_the_files_translation() -> None:
    record = _record(
        features=(
            SequenceFeature("cds", "CDS", 1, ((5, 23),), file_translation="MTFGK"),
            SequenceFeature("far", "CDS", 1, ((23, 28),), file_translation="G"),
        ),
        genbank=GenBankDetails(references=(GenBankReference(parts=((0, 28),)),)),
    )
    edited = edit_bases(record, BaseEdit(28, 28, "AA")).record
    assert edited.genbank is not None
    assert edited.genbank.references[0].parts == ((0, 30),)
    assert [item.file_translation for item in edited.features] == ["MTFGK", "G"]
    inside = edit_bases(record, BaseEdit(8, 9, "C")).record
    assert [item.file_translation for item in inside.features] == [None, "G"]


@pytest.mark.parametrize(
    "edit", [BaseEdit(0, 0, "X"), BaseEdit(3, 3, ""), BaseEdit(0, 28, "")]
)
def test_edits_that_cannot_be_made(edit: BaseEdit) -> None:
    with pytest.raises(BaseEditError):
        edit_bases(_record(), edit)


def _runs(record: SequenceRecord, *edits: BaseEdit) -> tuple[EditRun, SequenceRecord]:
    run = None
    for edit in edits:
        edited = edit_bases(record, edit)
        run = extend_run(run, group="g", record=record, edit=edit, places=edited.places)
        record = edited.record
    assert run is not None
    return run, record


@pytest.mark.parametrize(
    ("edits", "label", "effect"),
    [
        (
            [BaseEdit(8, 8, "A"), BaseEdit(9, 9, "C")],
            "Typed 2 bases at 9",
            "cds goes out of frame",
        ),
        ([BaseEdit(9, 10, "T")], "Changed C to T at 10", "cds: T2I"),
        ([BaseEdit(10, 11, "C")], "Changed T to C at 11", "cds: same protein"),
        (
            [BaseEdit(10, 11, ""), BaseEdit(9, 10, ""), BaseEdit(8, 9, "")],
            "Deleted 3 bases at 9",
            "cds is 1 codon shorter",
        ),
        ([BaseEdit(5, 23, "")], "Deleted 18 bases at 6", "cds is deleted"),
    ],
)
def test_a_run_says_what_it_did(edits: list[BaseEdit], label: str, effect: str) -> None:
    run, record = _runs(_record(), *edits)
    assert run.label == label
    assert [item.text for item in describe_run(run, record)] == [effect]


def test_marking_a_change_as_a_feature() -> None:
    run, record = _runs(_record(), BaseEdit(9, 10, "T"))
    feature = variation_for(run, record)
    assert (feature.name, feature.kind, feature.note) == ("C→T", "variation", "was C")
    assert feature.parts == ((9, 10),)
    run, record = _runs(_record(), BaseEdit(9, 12, ""))
    feature = variation_for(run, record)
    assert (feature.name, feature.parts) == ("−CTT", ((8, 10),))


def test_undo_and_redo_go_through_bases_and_features_in_order() -> None:
    state: dict[str, Any] = {}
    first = _record()

    def base_change(before: SequenceRecord, edit: BaseEdit, group: str) -> Any:
        after = edit_bases(before, edit).record
        record_base_change(
            state,
            record_name="r",
            label="typed",
            before=before,
            after=after,
            group=group,
        )
        return after

    one = base_change(first, BaseEdit(8, 8, "A"), "g1")
    two = base_change(one, BaseEdit(9, 9, "C"), "g1")
    record_feature_change(state, record_name="r", label="gone", before=two)
    three = replace(two, features=())
    four = base_change(three, BaseEdit(0, 1, ""), "g2")

    record = four
    seen = []
    while (change := pop_feature_change(state, record, "r")) is not None:
        record = change.applied_to(record)
        seen.append(record)
    assert seen == [three, two, first]  # g1's two keys are one step
    seen = []
    while (change := pop_undone_feature_change(state, record, "r")) is not None:
        record = change.applied_to(record)
        seen.append(record)
    assert seen == [two, three, four]


def test_edited_bases_survive_adding_other_files() -> None:
    state: dict[str, Any] = {}
    fasta = DroppedFile("a.fasta", b">a\nACGTACGTAC\n")
    add_uploaded_files_to_active_batch(state, [fasta])
    batch = get_active_parsed_batch(state)
    assert batch is not None
    edited = edit_bases(batch.parsed_records["a.fasta"], BaseEdit(2, 2, "TT")).record
    update_active_parsed_record(state, source_filename="a.fasta", record=edited)
    add_uploaded_files_to_active_batch(state, [DroppedFile("b.fasta", b">b\nACGT\n")])
    batch = get_active_parsed_batch(state)
    assert batch is not None
    assert batch.parsed_records["a.fasta"].sequence == "ACTTGTACGTAC"
    assert batch.parsed_records["a.fasta"].base_edits == edited.base_edits
    # The file loaded again starts from the file.
    add_uploaded_files_to_active_batch(
        state, [DroppedFile("a.fasta", b">a\nACGTACGTACG\n")]
    )
    batch = get_active_parsed_batch(state)
    assert batch is not None
    assert batch.parsed_records["a.fasta"].sequence == "ACGTACGTACG"


def test_codon_letters_are_in_tcag_order() -> None:
    letters = codon_letters(11)
    assert letters is not None
    assert (len(letters), letters[0], letters[35]) == (64, "F", "M")
    assert codon_letters(999) is None


def test_edits_request_is_checked() -> None:
    edit = {"seq": 1, "group": 1, "start": 0, "end": 0, "length": 5, "text": "A"}
    good = {"record": "r", "client": "c", "edits": [edit]}
    assert parse_base_edits_request({**good, "nonce": 1}) == good
    for bad in ({**good, "edits": []}, {**good, "edits": [{**edit, "start": True}]}):
        assert parse_base_edits_request(bad) is None
