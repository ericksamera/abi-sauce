from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass, replace
from typing import Any, Final, TypeAlias

from abi_sauce.call_editing import apply_call_edits, base_calls_of, can_edit_calls
from abi_sauce.models import SequenceRecord, SequenceUpload
from abi_sauce.natural_order import natural_name_key
from abi_sauce.services.batch_parse import (
    BatchSignature,
    ParsedBatch,
    UploadedFileLike,
    build_batch_signature,
    normalize_uploaded_files,
    parse_uploads,
    replace_parsed_batch_record,
)

_ACTIVE_UPLOADS_SESSION_KEY: Final[str] = "abi_sauce.active_uploads"
_ACTIVE_PARSED_BATCH_SESSION_KEY: Final[str] = "abi_sauce.active_parsed_batch"


SessionStateReader: TypeAlias = Any
SessionStateWriter: TypeAlias = Any


@dataclass(frozen=True, slots=True)
class ActiveBatchState:
    """Session-scoped active uploads plus their parsed batch, if available."""

    uploads: tuple[SequenceUpload, ...] = ()
    parsed_batch: ParsedBatch | None = None

    @property
    def signature(self) -> BatchSignature | None:
        """Return the current batch signature, if one can be resolved."""
        if self.parsed_batch is not None:
            return self.parsed_batch.signature
        if not self.uploads:
            return None
        return build_batch_signature(self.uploads)


def read_active_batch_state(
    session_state: SessionStateReader,
) -> ActiveBatchState:
    """Read the current active-batch session state into one pure dataclass."""
    parsed_batch = get_active_parsed_batch(session_state)
    uploads = (
        parsed_batch.uploads
        if parsed_batch is not None
        else _coerce_uploads_tuple(session_state.get(_ACTIVE_UPLOADS_SESSION_KEY))
    )
    return ActiveBatchState(
        uploads=uploads,
        parsed_batch=parsed_batch,
    )


def get_active_uploads(
    session_state: SessionStateReader,
) -> tuple[SequenceUpload, ...]:
    """Return the current active normalized uploads from session state."""
    return read_active_batch_state(session_state).uploads


def get_active_parsed_batch(
    session_state: SessionStateReader,
) -> ParsedBatch | None:
    """Return the current active parsed batch from session state, if any."""
    parsed_batch = session_state.get(_ACTIVE_PARSED_BATCH_SESSION_KEY)
    return parsed_batch if isinstance(parsed_batch, ParsedBatch) else None


def get_active_batch_signature(
    session_state: SessionStateReader,
) -> BatchSignature | None:
    """Return the signature for the active batch stored in session state."""
    return read_active_batch_state(session_state).signature


def set_active_uploads(
    session_state: SessionStateWriter,
    uploads: Iterable[SequenceUpload],
    *,
    parsed_batch: ParsedBatch | None = None,
) -> None:
    """Persist one active normalized upload batch into session state."""
    uploads_tuple = tuple(uploads)
    if parsed_batch is not None and parsed_batch.uploads != uploads_tuple:
        raise ValueError("parsed_batch.uploads must match uploads")

    session_state[_ACTIVE_UPLOADS_SESSION_KEY] = uploads_tuple
    session_state[_ACTIVE_PARSED_BATCH_SESSION_KEY] = parsed_batch


def set_active_parsed_batch(
    session_state: SessionStateWriter,
    parsed_batch: ParsedBatch,
) -> None:
    """Persist one active parsed batch and its normalized uploads."""
    set_active_uploads(
        session_state,
        parsed_batch.uploads,
        parsed_batch=parsed_batch,
    )


def update_active_parsed_record(
    session_state: SessionStateWriter,
    *,
    source_filename: str,
    record: SequenceRecord,
) -> ParsedBatch:
    """Replace one parsed record inside the active parsed batch and persist it."""
    parsed_batch = get_active_parsed_batch(session_state)
    if parsed_batch is None:
        raise ValueError("No active parsed batch is available.")

    updated_parsed_batch = replace_parsed_batch_record(
        parsed_batch,
        source_filename=source_filename,
        record=record,
    )
    set_active_parsed_batch(session_state, updated_parsed_batch)
    return updated_parsed_batch


def merge_uploads(
    existing_uploads: Iterable[SequenceUpload],
    incoming_uploads: Iterable[SequenceUpload],
) -> tuple[SequenceUpload, ...]:
    """Return a deterministic filename-keyed merge of existing and incoming uploads."""
    uploads_by_filename = {upload.filename: upload for upload in existing_uploads}
    for upload in incoming_uploads:
        uploads_by_filename[upload.filename] = upload

    return tuple(
        uploads_by_filename[filename]
        for filename in sorted(uploads_by_filename, key=natural_name_key)
    )


@dataclass(frozen=True, slots=True)
class UploadOutcome:
    """What adding one set of files to the session batch did."""

    changed: bool = False
    added_record_names: tuple[str, ...] = ()
    errors_by_filename: tuple[tuple[str, str], ...] = ()


def _carry_over(
    record: SequenceRecord,
    previous: SequenceRecord | None,
) -> SequenceRecord:
    """Freshly parsed ``record`` with what was chosen for it before, if it is
    the same read: its orientation, its edited features, calls and bases."""
    if previous is None:
        return record
    if previous.call_edits is not None:
        base = previous.base_caller
        if base is None or not can_edit_calls(record) or base_calls_of(record) != base:
            return record
        record = apply_call_edits(record, previous.call_edits)
    elif previous.base_edits is not None:
        if previous.base_edits.loaded != record.sequence:
            return record
        return replace(
            record,
            sequence=previous.sequence,
            orientation=previous.orientation,
            features=previous.features,
            genbank=previous.genbank,
            base_edits=previous.base_edits,
        )
    elif previous.sequence != record.sequence:
        return record
    if (
        previous.orientation == record.orientation
        and previous.features == record.features
    ):
        return record
    return replace(
        record,
        orientation=previous.orientation,
        features=previous.features,
    )


def add_uploaded_files_to_active_batch(
    session_state: SessionStateWriter,
    uploaded_files: Iterable[UploadedFileLike],
) -> UploadOutcome:
    """Merge uploaded files into the session batch, parse it and say what happened.

    New filenames are appended and a repeated filename replaces its entry.
    """
    incoming = normalize_uploaded_files(uploaded_files)
    uploads = merge_uploads(get_active_uploads(session_state), incoming)
    if build_batch_signature(uploads) == get_active_batch_signature(session_state):
        return UploadOutcome()

    previous_batch = get_active_parsed_batch(session_state)
    previous_records = {} if previous_batch is None else previous_batch.parsed_records
    incoming_filenames = tuple(upload.filename for upload in incoming)

    def is_incoming(record_name: str) -> bool:
        return any(
            record_name == filename or record_name.startswith(f"{filename} › ")
            for filename in incoming_filenames
        )

    parsed_batch = parse_uploads(uploads)
    # The whole batch is parsed again, so carry over the orientation chosen,
    # the features edited and the calls edited for the records that were not
    # part of this upload.
    parsed_batch = replace(
        parsed_batch,
        parsed_records={
            record_name: (
                record
                if is_incoming(record_name)
                else _carry_over(record, previous_records.get(record_name))
            )
            for record_name, record in parsed_batch.parsed_records.items()
        },
    )
    set_active_parsed_batch(session_state, parsed_batch)

    return UploadOutcome(
        changed=True,
        added_record_names=tuple(
            record_name
            for record_name in parsed_batch.parsed_records
            if is_incoming(record_name)
        ),
        errors_by_filename=tuple(
            (filename, message)
            for filename, message in parsed_batch.parse_errors.items()
            if filename in incoming_filenames
        ),
    )


def clear_active_batch(session_state: SessionStateWriter) -> None:
    """Remove all active upload/parse state from the session mapping."""
    session_state.pop(_ACTIVE_UPLOADS_SESSION_KEY, None)
    session_state.pop(_ACTIVE_PARSED_BATCH_SESSION_KEY, None)


def _coerce_uploads_tuple(value: object) -> tuple[SequenceUpload, ...]:
    if not isinstance(value, tuple | list):
        return ()

    uploads: list[SequenceUpload] = []
    for item in value:
        if not isinstance(item, SequenceUpload):
            return ()
        uploads.append(item)

    return tuple(uploads)
