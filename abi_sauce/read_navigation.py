"""Opening a read from an alignment in the Sequence Viewer, and going back.

A read row in the alignment viewer is the read on the alignment's strand: for
strand ``"forward"`` the record as it is displayed (``record.orientation``), for
``"reverse_complement"`` the reverse complement of that. Requests from the
viewer name a base by ``index``, a 0-based base index of the whole, untrimmed
read on that strand. When the Sequence Viewer shows the read the same way
round, that is also the index of the base it shows, so the base numbers in the
alignment's menu are the ones the Sequence Viewer shows.

The alignment page stores a ``ReadArrival`` before switching pages; the
Sequence Viewer shows the read that way round, selects the base and offers a
way back. Going back stores an alignment focus, which the alignment viewer
centres on.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import asdict, dataclass
from typing import Any, Final, Literal, cast

from abi_sauce.models import SequenceOrientation

ReadStrand = Literal["forward", "reverse_complement"]
TrimSide = Literal["before", "after"]
# The page a read was opened from, which "Back" returns to.
ViewerPage = Literal["alignments", "assembly"]

_ARRIVAL_SESSION_KEY: Final[str] = "abi_sauce.read_navigation.arrival"
_FOCUS_SESSION_KEY: Final[str] = "abi_sauce.read_navigation.alignment_focus"
_NONCE_SESSION_KEY: Final[str] = "abi_sauce.read_navigation.nonce"
_STRANDS: Final[tuple[str, ...]] = ("forward", "reverse_complement")


def _optional_int(value: object, *, minimum: int = 0) -> int | None:
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        return None
    return value


def _optional_text(value: object, *, limit: int = 200) -> str | None:
    if not isinstance(value, str) or not value.strip():
        return None
    return value.strip()[:limit]


# ---- requests from the alignment viewer -----------------------------------------


@dataclass(frozen=True, slots=True)
class OpenReadRequest:
    """Open one read in the Sequence Viewer, at a base when ``index`` is given.

    ``column`` and ``position`` (the column's 1-based reference or consensus
    position, when it has one) say where in the alignment the request came
    from; ``where`` ("Reference 852") and ``call`` ("A (Q11)") describe it.
    """

    source: str
    index: int | None = None
    strand: ReadStrand = "forward"
    column: int | None = None
    position: int | None = None
    where: str | None = None
    call: str | None = None


def parse_open_read_request(value: object) -> OpenReadRequest | None:
    """Validate the viewer's ``open_read`` trigger; None if it names no read."""
    if not isinstance(value, Mapping):
        return None
    source = value.get("source")
    if not isinstance(source, str) or not source:
        return None
    strand = value.get("strand", "forward")
    if strand not in _STRANDS:
        strand = "forward"
    return OpenReadRequest(
        source=source,
        index=_optional_int(value.get("index")),
        strand=cast(ReadStrand, strand),
        column=_optional_int(value.get("column")),
        position=_optional_int(value.get("position"), minimum=1),
        where=_optional_text(value.get("where")),
        call=_optional_text(value.get("call"), limit=40),
    )


@dataclass(frozen=True, slots=True)
class TrimReadRequest:
    """Trim one read before or after a base, in the alignment's reading direction."""

    source: str
    strand: ReadStrand
    index: int
    side: TrimSide


def parse_trim_read_request(value: object) -> TrimReadRequest | None:
    """Validate the viewer's ``trim_read`` trigger; None if malformed."""
    if not isinstance(value, Mapping):
        return None
    source = value.get("source")
    strand = value.get("strand")
    index = _optional_int(value.get("index"))
    side = value.get("side")
    if (
        not isinstance(source, str)
        or not source
        or strand not in _STRANDS
        or index is None
        or side not in ("before", "after")
    ):
        return None
    return TrimReadRequest(
        source=source,
        strand=cast(ReadStrand, strand),
        index=index,
        side=cast(TrimSide, side),
    )


# ---- coordinates ------------------------------------------------------------------


def flip_orientation(orientation: SequenceOrientation) -> SequenceOrientation:
    return "forward" if orientation == "reverse_complement" else "reverse_complement"


def orientation_on_strand(
    record_orientation: SequenceOrientation,
    strand: ReadStrand,
) -> SequenceOrientation:
    """The orientation that shows a record the way round the alignment has it."""
    return (
        record_orientation
        if strand == "forward"
        else flip_orientation(record_orientation)
    )


def display_index(index: int, *, strand: ReadStrand, length: int) -> int:
    """A strand base index as a base index of the record as displayed."""
    return index if strand == "forward" else length - 1 - index


def strand_window(
    start: int,
    end: int,
    *,
    strand: ReadStrand,
    length: int,
) -> tuple[int, int]:
    """A displayed half-open window ``[start, end)`` on the alignment's strand."""
    return (start, end) if strand == "forward" else (length - end, length - start)


def keep_window_for_trim(
    request: TrimReadRequest,
    *,
    length: int,
    keep_start: int,
    keep_end: int,
) -> tuple[int, int] | None:
    """The displayed window ``[start, end)`` a trim request keeps.

    ``keep_start`` and ``keep_end`` are the read's current kept window as
    displayed. "Before" and "after" follow the alignment's reading direction,
    so on the reverse strand they are after and before as displayed. Returns
    None when the base is outside the kept window or nothing would change.
    """
    if not 0 <= request.index < length:
        return None
    index = display_index(request.index, strand=request.strand, length=length)
    if not keep_start <= index < keep_end:
        return None
    keeps_from_base = (request.side == "before") == (request.strand == "forward")
    window = (index, keep_end) if keeps_from_base else (keep_start, index + 1)
    return None if window == (keep_start, keep_end) else window


# ---- arrival in the Sequence Viewer -----------------------------------------------


@dataclass(frozen=True, slots=True)
class ReadArrival:
    """A read opened from an alignment, as the Sequence Viewer should show it.

    ``orientation`` is the way round to show the read (None: as the record is
    displayed); ``base`` is the base index to select in that orientation.
    """

    record: str
    alignment_id: str  # the alignment's or assembly's id
    alignment_name: str
    nonce: int
    orientation: SequenceOrientation | None = None
    base: int | None = None
    column: int | None = None
    position: int | None = None
    where: str | None = None
    call: str | None = None
    page: ViewerPage = "alignments"  # where "Back" goes


def _next_nonce(session_state: Any) -> int:
    nonce = int(session_state.get(_NONCE_SESSION_KEY, 0)) + 1
    session_state[_NONCE_SESSION_KEY] = nonce
    return nonce


def arrival_for_request(
    request: OpenReadRequest,
    *,
    record_orientation: SequenceOrientation,
    alignment_id: str,
    alignment_name: str,
    nonce: int,
    page: ViewerPage = "alignments",
) -> ReadArrival:
    return ReadArrival(
        record=request.source,
        alignment_id=alignment_id,
        alignment_name=alignment_name,
        nonce=nonce,
        page=page,
        orientation=orientation_on_strand(record_orientation, request.strand),
        base=request.index,
        column=request.column,
        position=request.position,
        where=request.where,
        call=request.call,
    )


def store_read_arrival(
    session_state: Any,
    request: OpenReadRequest,
    *,
    record_orientation: SequenceOrientation,
    alignment_id: str,
    alignment_name: str,
    page: ViewerPage = "alignments",
) -> ReadArrival:
    arrival = arrival_for_request(
        request,
        record_orientation=record_orientation,
        alignment_id=alignment_id,
        alignment_name=alignment_name,
        nonce=_next_nonce(session_state),
        page=page,
    )
    session_state[_ARRIVAL_SESSION_KEY] = asdict(arrival)
    return arrival


def read_read_arrival(session_state: Any) -> ReadArrival | None:
    value = session_state.get(_ARRIVAL_SESSION_KEY)
    if not isinstance(value, Mapping):
        return None
    try:
        arrival = ReadArrival(**value)
    except TypeError:
        return None
    if arrival.orientation not in (None, *_STRANDS):
        return None
    if arrival.page not in ("alignments", "assembly"):
        return None
    return arrival


def clear_read_arrival(session_state: Any) -> None:
    session_state.pop(_ARRIVAL_SESSION_KEY, None)


def keep_arrival_orientation_only(session_state: Any) -> None:
    """Show the read as the record is displayed again; keep the way back."""
    arrival = read_read_arrival(session_state)
    if arrival is not None:
        session_state[_ARRIVAL_SESSION_KEY] = {
            **asdict(arrival),
            "orientation": None,
            "base": None,
        }


def shown_orientation(
    session_state: Any,
    *,
    record_name: str,
    record_orientation: SequenceOrientation,
) -> SequenceOrientation:
    """The orientation the Sequence Viewer shows a record in."""
    arrival = read_read_arrival(session_state)
    if arrival is not None and arrival.record == record_name and arrival.orientation:
        return arrival.orientation
    return record_orientation


# ---- back to the alignment ----------------------------------------------------------


def store_alignment_focus(session_state: Any, arrival: ReadArrival) -> None:
    session_state[_FOCUS_SESSION_KEY] = {
        "alignment_id": arrival.alignment_id,
        "column": arrival.column,
        "position": arrival.position,
        "nonce": _next_nonce(session_state),
    }


def read_alignment_focus(session_state: Any) -> dict[str, Any] | None:
    value = session_state.get(_FOCUS_SESSION_KEY)
    if not isinstance(value, Mapping) or not isinstance(value.get("alignment_id"), str):
        return None
    return dict(value)


def clear_alignment_focus(session_state: Any) -> None:
    session_state.pop(_FOCUS_SESSION_KEY, None)


__all__ = [
    "OpenReadRequest",
    "ReadArrival",
    "ReadStrand",
    "TrimReadRequest",
    "ViewerPage",
    "arrival_for_request",
    "clear_alignment_focus",
    "clear_read_arrival",
    "display_index",
    "flip_orientation",
    "keep_arrival_orientation_only",
    "keep_window_for_trim",
    "orientation_on_strand",
    "parse_open_read_request",
    "parse_trim_read_request",
    "read_alignment_focus",
    "read_read_arrival",
    "shown_orientation",
    "store_alignment_focus",
    "store_read_arrival",
    "strand_window",
]
