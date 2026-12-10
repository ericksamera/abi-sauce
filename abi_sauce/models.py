from __future__ import annotations

from array import array
from collections.abc import Sequence
from dataclasses import dataclass, field
import hashlib
from pathlib import Path
from typing import Any, Literal

SequenceOrientation = Literal["forward", "reverse_complement"]


@dataclass(frozen=True, slots=True)
class SequenceUpload:
    """Framework-agnostic uploaded sequence file."""

    filename: str
    content: bytes

    @property
    def suffix(self) -> str:
        """Return the lowercase file extension without the leading dot."""
        return Path(self.filename).suffix.lower().lstrip(".")

    @property
    def size_bytes(self) -> int:
        """Return the upload size in bytes."""
        return len(self.content)


@dataclass(slots=True)
class TraceData:
    """Chromatogram-level information for trace-based formats such as ABI.

    Trace arrays are treated as immutable once constructed: ``content_digest``
    memoizes its result, so mutate a copy rather than the arrays in place.
    """

    channels: dict[str, list[int]]
    base_positions: list[int] = field(default_factory=list)
    channel_order: str | None = None
    _content_digest: str | None = field(
        default=None,
        init=False,
        repr=False,
        compare=False,
    )

    def content_digest(self) -> str:
        """Return a memoized digest of the channel order, peaks, and signals."""
        if self._content_digest is None:
            hasher = hashlib.blake2b(digest_size=16)
            hasher.update(repr(self.channel_order).encode("utf-8"))
            hasher.update(b"\x00base_positions\x00")
            hasher.update(encode_int_sequence(self.base_positions))
            for channel_name in sorted(self.channels):
                hasher.update(f"\x00{channel_name}\x00".encode("utf-8"))
                hasher.update(encode_int_sequence(self.channels[channel_name]))
            self._content_digest = hasher.hexdigest()
        return self._content_digest


def encode_int_sequence(values: Sequence[int]) -> bytes:
    """Return a compact byte encoding of an integer sequence for hashing.

    Packs values as signed 64-bit integers; anything that does not fit falls back
    to a tagged ``repr`` so distinct inputs never share an encoding.
    """
    try:
        return b"q" + array("q", values).tobytes()
    except (OverflowError, TypeError):
        return b"r" + repr(list(values)).encode("utf-8")


@dataclass(slots=True)
class SequenceRecord:
    """Normalized application-level sequence record."""

    record_id: str
    name: str
    description: str
    sequence: str
    source_format: str
    orientation: SequenceOrientation = "forward"
    qualities: list[int] | None = None
    trace_data: TraceData | None = None
    annotations: dict[str, Any] = field(default_factory=dict)
