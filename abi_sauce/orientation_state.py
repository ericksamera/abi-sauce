"""Which way round the Sequence Viewer shows (and keeps) a record."""

from __future__ import annotations

from dataclasses import replace
from typing import Any

from abi_sauce.models import SequenceOrientation
from abi_sauce.read_navigation import keep_arrival_orientation_only
from abi_sauce.upload_state import get_active_parsed_batch, update_active_parsed_record


def set_shown_orientation(
    session_state: Any,
    *,
    record_name: str,
    orientation: SequenceOrientation,
) -> bool:
    """Show and keep ``record_name`` the given way round; return whether it changed.

    The orientation is saved with the record, so exports, BLAST and alignments
    use it too. A read opened from an alignment may be shown the other way
    round for that visit; choosing an orientation ends that, while keeping the
    way back to the alignment.
    """
    batch = get_active_parsed_batch(session_state)
    if batch is None:
        return False
    record = batch.parsed_records.get(record_name)
    if record is None:
        return False
    keep_arrival_orientation_only(session_state)
    if record.orientation == orientation:
        return False
    update_active_parsed_record(
        session_state,
        source_filename=record_name,
        record=replace(record, orientation=orientation),
    )
    return True


__all__ = ["set_shown_orientation"]
