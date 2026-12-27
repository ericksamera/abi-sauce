from __future__ import annotations

from array import array
from collections.abc import Sequence
from dataclasses import dataclass, field
import hashlib
from pathlib import Path
from typing import Any, Literal

SequenceOrientation = Literal["forward", "reverse_complement"]
SequenceTopology = Literal["linear", "circular"]

# Records loaded from these formats are plain sequences (references, plasmids,
# expected products): they have no trace and are never trimmed.
SEQUENCE_ONLY_FORMATS: frozenset[str] = frozenset({"fasta", "genbank"})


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


@dataclass(frozen=True, slots=True)
class SequenceFeature:
    """One annotated feature of a sequence record (for example from GenBank).

    ``parts`` are 0-based half-open ``(start, end)`` intervals on the record's
    stored (forward) sequence, in biological order: ascending for the forward
    strand, descending for the reverse strand.

    ``strand`` is 1 (forward), -1 (reverse) or 0 for a feature with no
    direction, such as a region or an allele site; one with no direction reads
    like a forward one wherever bases are needed. ``note`` is the one note
    shown and edited here, and ``qualifiers`` keeps the file's other
    qualifiers, so that a GenBank download writes them back unchanged.
    """

    name: str
    kind: str
    strand: int
    parts: tuple[tuple[int, int], ...]
    colour: str | None = None
    codon_start: int = 1
    translation_table: int = 1
    file_translation: str | None = None
    note: str | None = None
    qualifiers: tuple[tuple[str, str], ...] = ()


# A GenBank annotation value as kept here: Biopython's str, int or list of str.
GenBankValue = str | int | tuple[str, ...]


@dataclass(frozen=True, slots=True)
class GenBankReference:
    """One REFERENCE block of a GenBank record.

    ``parts`` are the 0-based half-open ranges after "bases", on the stored
    (forward) sequence; empty when the block names no bases.
    """

    parts: tuple[tuple[int, int], ...] = ()
    authors: str = ""
    consrtm: str = ""
    title: str = ""
    journal: str = ""
    medline_id: str = ""
    pubmed_id: str = ""
    comment: str = ""


@dataclass(frozen=True, slots=True)
class GenBankDetails:
    """What a GenBank file says about the whole record, kept for its download.

    The app shows none of it, but a GenBank download writes it back: the
    molecule type and division, accessions and version, KEYWORDS, SOURCE and
    ORGANISM with the taxonomy, the REFERENCE blocks, COMMENT and structured
    comments, DBLINK, and the ``source`` feature's qualifiers (organism,
    mol_type, strain, db_xref…), which is not listed among the features.
    """

    # Biopython's record annotations other than topology, date, references and
    # the structured comment, in the file's order.
    annotations: tuple[tuple[str, GenBankValue], ...] = ()
    references: tuple[GenBankReference, ...] = ()
    structured_comment: tuple[tuple[str, tuple[tuple[str, str], ...]], ...] = ()
    dbxrefs: tuple[str, ...] = ()
    # The source feature's qualifiers, and its ranges when it doesn't cover
    # the whole record; None when the file has no source feature.
    source_qualifiers: tuple[tuple[str, tuple[str, ...]], ...] | None = None
    source_parts: tuple[tuple[int, int], ...] = ()


@dataclass(frozen=True, slots=True)
class BaseCalls:
    """An ABI read's calls as its base caller made them (PBAS2, PCON2, PLOC2).

    Kept on a read once its calls are edited, so that every edit can be shown
    against the call it replaced and undone.
    """

    sequence: str
    qualities: tuple[int, ...] | None
    positions: tuple[int, ...]


@dataclass(frozen=True, slots=True)
class CallEdits:
    """How a read's calls differ from its base caller's (``BaseCalls``).

    ``changed`` and ``removed`` name the base caller's calls by index;
    ``added`` calls are placed by their trace position (sample), between the
    calls either side. All three are sorted, so equal edits compare equal.
    """

    changed: tuple[tuple[int, str], ...] = ()
    removed: tuple[int, ...] = ()
    added: tuple[tuple[int, str], ...] = ()

    @property
    def is_empty(self) -> bool:
        return not (self.changed or self.removed or self.added)

    @property
    def count(self) -> int:
        return len(self.changed) + len(self.removed) + len(self.added)


@dataclass(frozen=True, slots=True)
class BaseEdits:
    """How a plain sequence's bases differ from its file's.

    ``loaded`` is the file's sequence. ``typed`` are the ranges (0-based
    half-open, on the sequence as it is now) typed or pasted here, and
    ``cuts`` the places, by the number of bases before them, where some of the
    file's bases were deleted. Both are sorted.
    """

    loaded: str
    typed: tuple[tuple[int, int], ...] = ()
    cuts: tuple[int, ...] = ()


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
    features: tuple[SequenceFeature, ...] = ()
    topology: SequenceTopology | None = None
    # Record-level GenBank details, for records read from a GenBank file.
    genbank: GenBankDetails | None = None
    # An ABI read whose calls were edited here: the edits, and the base
    # caller's calls they were made against (``abi_sauce.call_editing``).
    call_edits: CallEdits | None = None
    base_caller: BaseCalls | None = None
    # A plain sequence whose bases were edited here (``abi_sauce.base_editing``).
    base_edits: BaseEdits | None = None


def is_sequence_only(record: SequenceRecord) -> bool:
    """Return whether a record is a plain sequence rather than a trace read."""
    return record.source_format in SEQUENCE_ONLY_FORMATS
