from __future__ import annotations

from dataclasses import dataclass, replace

from abi_sauce.models import SequenceUpload
from abi_sauce.services.batch_parse import parse_uploads
from abi_sauce.upload_notices import build_upload_notices, queue_upload_notices
from abi_sauce.upload_state import (
    UploadOutcome,
    add_uploaded_files_to_active_batch,
    get_active_parsed_batch,
    set_active_parsed_batch,
    update_active_parsed_record,
)


@dataclass
class _UploadedFile:
    name: str
    content: bytes

    def getvalue(self) -> bytes:
        return self.content


_FASTA = b">a\nACGTACGTACGT\n>b\nTTTTGGGGCCCC\n"


def test_adding_files_reports_new_records_and_failures() -> None:
    state: dict[str, object] = {}

    outcome = add_uploaded_files_to_active_batch(
        state,
        [
            _UploadedFile("refs.fasta", _FASTA),
            _UploadedFile("one.fa", b">one\nACGT\n"),
            _UploadedFile("broken.gb", b"LOCUS       broken\nnot a record\n"),
        ],
    )

    assert outcome.changed
    assert outcome.added_record_names == ("one.fa", "refs.fasta › a", "refs.fasta › b")
    assert [filename for filename, _ in outcome.errors_by_filename] == ["broken.gb"]
    batch = get_active_parsed_batch(state)
    assert batch is not None
    assert list(batch.parsed_records) == list(outcome.added_record_names)

    # The same files again change nothing.
    assert (
        add_uploaded_files_to_active_batch(
            state, [_UploadedFile("one.fa", b">one\nACGT\n")]
        )
        == UploadOutcome()
    )


def test_adding_files_keeps_the_orientation_of_records_already_loaded() -> None:
    state: dict[str, object] = {}
    set_active_parsed_batch(
        state, parse_uploads([SequenceUpload("one.fa", b">one\nAACCGG\n")])
    )
    batch = get_active_parsed_batch(state)
    assert batch is not None
    update_active_parsed_record(
        state,
        source_filename="one.fa",
        record=replace(
            batch.parsed_records["one.fa"], orientation="reverse_complement"
        ),
    )

    outcome = add_uploaded_files_to_active_batch(
        state, [_UploadedFile("two.fa", b">two\nACGT\n")]
    )

    assert outcome.added_record_names == ("two.fa",)
    batch = get_active_parsed_batch(state)
    assert batch is not None
    assert batch.parsed_records["one.fa"].orientation == "reverse_complement"
    assert batch.parsed_records["two.fa"].orientation == "forward"

    # A re-uploaded file is new content, so it starts forward again.
    add_uploaded_files_to_active_batch(
        state, [_UploadedFile("one.fa", b">one\nAACCGGTT\n")]
    )
    batch = get_active_parsed_batch(state)
    assert batch is not None
    assert batch.parsed_records["one.fa"].orientation == "forward"


def test_upload_notices_name_failures_and_point_to_the_sequence_viewer() -> None:
    outcome = UploadOutcome(
        changed=True,
        added_record_names=("read.ab1", "ref.gb"),
        errors_by_filename=(
            ("bad.ape", "Could not read bad.ape as GenBank: truncated"),
            ("odd.gb", "no records"),
        ),
    )

    assert build_upload_notices(outcome, sequence_record_names={"ref.gb"}) == [
        ("error", "Could not read bad.ape as GenBank: truncated"),
        ("error", "Could not read odd.gb: no records"),
        (
            "success",
            "Added 1 trace and 1 sequence. Sequences open in the Sequence Viewer.",
        ),
    ]
    assert build_upload_notices(
        UploadOutcome(changed=True, added_record_names=("a.ab1", "b.ab1")),
        sequence_record_names=set(),
    ) == [("success", "Added 2 traces.")]


def test_queueing_notices_stores_them_for_the_next_run() -> None:
    state: dict[str, object] = {}
    outcome = add_uploaded_files_to_active_batch(
        state, [_UploadedFile("one.fa", b">one\nACGT\n")]
    )
    queue_upload_notices(state, outcome)
    queue_upload_notices(state, UploadOutcome())

    assert state["abi_sauce.upload_notices"] == [
        ("success", "Added 1 sequence. Sequences open in the Sequence Viewer.")
    ]
