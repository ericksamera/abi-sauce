"""Adding, changing and removing the features of a plain sequence.

Locations here are what the person sees: 1-based inclusive positions on the
shown strand, so a record shown reverse-complemented is mirrored, and a
direction relative to that strand. They become the record's stored
coordinates (0-based half-open parts in biological order, see
``SequenceFeature``) only when a feature is saved.

Also here: finding open reading frames, the checks shown for a coding
sequence, and the per-record undo and redo history of feature changes.
"""

from __future__ import annotations

import hashlib
import re
from dataclasses import dataclass, replace
from typing import Any, Final, Literal, TypeAlias

from Bio.Data.CodonTable import unambiguous_dna_by_id

from abi_sauce.models import (
    BaseEdits,
    GenBankDetails,
    SequenceFeature,
    SequenceRecord,
)
from abi_sauce.orientation import reverse_complement_sequence

Direction: TypeAlias = Literal["forward", "reverse", "none"]
SessionState: TypeAlias = Any

DIRECTIONS: Final[tuple[Direction, ...]] = ("forward", "reverse", "none")
DIRECTION_LABELS: Final[dict[Direction, str]] = {
    "forward": "→ Forward",
    "reverse": "← Reverse",
    "none": "No direction",
}

# The types offered first; any other INSDC key can be typed in.
FEATURE_TYPES: Final[tuple[str, ...]] = (
    "CDS",
    "gene",
    "primer_bind",
    "promoter",
    "terminator",
    "RBS",
    "rep_origin",
    "protein_bind",
    "variation",
    "misc_feature",
)
FEATURE_TYPE_HINTS: Final[dict[str, str]] = {
    "CDS": "coding sequence",
    "primer_bind": "primer site",
    "RBS": "ribosome binding site",
    "rep_origin": "origin of replication",
    "protein_bind": "protein binding site",
    "variation": "allele or variant site",
    "misc_feature": "region or note",
}
# Types that start with no direction; everything else takes the selection's.
UNDIRECTED_TYPES: Final[frozenset[str]] = frozenset(
    {"variation", "misc_feature", "misc_difference", "repeat_region", "region"}
)
# Types that cannot be saved without a direction.
DIRECTED_TYPES: Final[frozenset[str]] = frozenset({"CDS"})

TRANSLATION_TABLES: Final[dict[int, str]] = {
    table_id: table.names[0] for table_id, table in unambiguous_dna_by_id.items()
}
DEFAULT_TRANSLATION_TABLE: Final[int] = 11
ORF_STARTS: Final[dict[str, tuple[str, ...]]] = {
    "ATG": ("ATG",),
    "ATG, GTG, TTG": ("ATG", "GTG", "TTG"),
}

_HISTORY_KEY: Final[str] = "sample_viewer.feature_history"
_REDO_KEY: Final[str] = "sample_viewer.feature_redo"
_HISTORY_LIMIT: Final[int] = 50
_RANGE_PATTERN: Final[re.Pattern[str]] = re.compile(
    r"^[<>]?(\d+)(?:\s*(?:\.\.|-|–|—|to)\s*[<>]?(\d+))?$"
)


class LocationError(ValueError):
    """A typed location that cannot be used, with a message to show."""


def default_direction(kind: str) -> Direction:
    """The direction a new feature of this type starts with."""
    return "none" if kind in UNDIRECTED_TYPES else "forward"


def feature_type_label(kind: str) -> str:
    """A type as offered in the editor, with a short hint for the less obvious."""
    hint = FEATURE_TYPE_HINTS.get(kind)
    return f"{kind} ({hint})" if hint else kind


def translation_table_label(table_id: int) -> str:
    """A translation table's number and name."""
    return f"{table_id} · {TRANSLATION_TABLES.get(table_id, 'Unknown')}"


# ---- locations ---------------------------------------------------------------


def parse_location(
    text: str, *, length: int, circular: bool
) -> tuple[tuple[int, int], ...]:
    """Read a typed location as shown parts, 1-based inclusive, in typed order.

    Takes ``215..1519`` or ``215-1519``, a single base such as ``1103``, and
    parts separated by commas: ``215..600, 701..1519``. GenBank's ``join(…)``
    and ``complement(…)`` wrappers are ignored, since the direction is chosen
    separately. On a circular sequence a part may run past the end and on from
    the start (``1400..100``).
    """
    cleaned = re.sub(r"(?i)\b(?:join|order|complement)\s*\(", " ", text)
    cleaned = cleaned.replace("(", " ").replace(")", " ")
    pieces = [piece.strip() for piece in re.split(r"[,;]", cleaned)]
    pieces = [piece for piece in pieces if piece]
    if not pieces:
        raise LocationError("Type a location, such as 215..1519.")

    parts: list[tuple[int, int]] = []
    for piece in pieces:
        match = _RANGE_PATTERN.match(piece)
        if match is None:
            raise LocationError(
                f"“{piece}” is not a location: use start..end, such as 215..1519."
            )
        start = int(match.group(1))
        end = int(match.group(2)) if match.group(2) is not None else start
        for position in (start, end):
            if not 1 <= position <= length:
                raise LocationError(
                    f"{position:,} is outside the sequence (1–{length:,})."
                )
        if start <= end:
            parts.append((start, end))
        elif circular:
            parts.extend(((start, length), (1, end)))
        else:
            raise LocationError(
                f"{start:,} comes after {end:,}: give the lower position first."
            )
    return tuple(parts)


def format_location(parts: tuple[tuple[int, int], ...]) -> str:
    """Shown parts as typed: ``215..600, 701..1519``."""
    return ", ".join(
        f"{start}" if start == end else f"{start}..{end}" for start, end in parts
    )


def stored_geometry(
    shown_parts: tuple[tuple[int, int], ...],
    direction: Direction,
    *,
    length: int,
    reverse: bool,
) -> tuple[int, tuple[tuple[int, int], ...]]:
    """Turn shown parts and a shown direction into a stored strand and parts.

    ``shown_parts`` are read left to right on the shown strand. A forward
    feature reads its parts in that order and a reverse one the other way.
    """
    shown_strand = {"forward": 1, "reverse": -1, "none": 0}[direction]
    strand = -shown_strand if reverse else shown_strand
    mapped = [
        (length - end, length - start + 1) if reverse else (start - 1, end)
        for start, end in shown_parts
    ]
    left_to_right = mapped[::-1] if reverse else mapped
    parts = left_to_right[::-1] if strand == -1 else left_to_right
    return strand, tuple(parts)


def shown_geometry(
    feature: SequenceFeature, *, length: int, reverse: bool
) -> tuple[Direction, tuple[tuple[int, int], ...]]:
    """A feature's shown direction and its shown parts, left to right.

    The inverse of ``stored_geometry``.
    """
    left_to_right = (
        list(feature.parts)[::-1] if feature.strand == -1 else list(feature.parts)
    )
    mapped = [
        (length - end + 1, length - start) if reverse else (start + 1, end)
        for start, end in left_to_right
    ]
    shown_parts = tuple(mapped[::-1] if reverse else mapped)
    shown_strand = -feature.strand if reverse else feature.strand
    direction: Direction = (
        "forward" if shown_strand == 1 else "reverse" if shown_strand == -1 else "none"
    )
    return direction, shown_parts


def stored_dna(sequence: str, strand: int, parts: tuple[tuple[int, int], ...]) -> str:
    """The bases of stored parts, read in the feature's own direction."""
    return "".join(
        (
            reverse_complement_sequence(sequence[start:end])
            if strand == -1
            else sequence[start:end]
        )
        for start, end in parts
    )


# ---- the record's feature list ---------------------------------------------


def _leftmost(feature: SequenceFeature) -> int:
    return min(start for start, _end in feature.parts)


def insert_feature(
    features: tuple[SequenceFeature, ...], feature: SequenceFeature
) -> tuple[tuple[SequenceFeature, ...], int]:
    """Add a feature before the first one that starts after it; return its index."""
    index = next(
        (
            position
            for position, existing in enumerate(features)
            if _leftmost(existing) > _leftmost(feature)
        ),
        len(features),
    )
    return (*features[:index], feature, *features[index:]), index


def replace_feature(
    features: tuple[SequenceFeature, ...], index: int, feature: SequenceFeature
) -> tuple[SequenceFeature, ...]:
    """Swap one feature, keeping its place in the list."""
    if not 0 <= index < len(features):
        raise IndexError(index)
    return (*features[:index], feature, *features[index + 1 :])


def remove_feature(
    features: tuple[SequenceFeature, ...], index: int
) -> tuple[SequenceFeature, ...]:
    """Drop one feature."""
    if not 0 <= index < len(features):
        raise IndexError(index)
    return (*features[:index], *features[index + 1 :])


def edited_feature(
    original: SequenceFeature | None,
    *,
    name: str,
    kind: str,
    strand: int,
    parts: tuple[tuple[int, int], ...],
    colour: str | None,
    note: str | None,
    translation_table: int,
    codon_start: int,
) -> SequenceFeature:
    """A new or changed feature from the editor's fields.

    A changed feature keeps its other file qualifiers. The file's translation
    is kept only while the bases it was made from are the same.
    """
    name = " ".join(name.split()) or kind.replace("_", " ")
    note = note.strip() if note and note.strip() else None
    if original is None:
        return SequenceFeature(
            name=name,
            kind=kind,
            strand=strand,
            parts=parts,
            colour=colour,
            codon_start=codon_start,
            translation_table=translation_table,
            note=note,
        )
    same_bases = (
        original.parts == parts
        and original.strand == strand
        and original.codon_start == codon_start
    )
    return replace(
        original,
        name=name,
        kind=kind,
        strand=strand,
        parts=parts,
        colour=colour,
        codon_start=codon_start,
        translation_table=translation_table,
        note=note,
        file_translation=original.file_translation if same_bases else None,
    )


# ---- coding sequence checks ---------------------------------------------------


@dataclass(frozen=True, slots=True)
class CodingCheck:
    """One line of the coding-sequence checks: passed, or something to look at."""

    ok: bool
    text: str


def check_coding_sequence(
    dna: str, *, table: int, codon_start: int = 1
) -> tuple[CodingCheck, ...]:
    """Check a CDS's bases: start codon, a stop at the end and none inside,
    and a length that is a whole number of codons."""
    codon_table = unambiguous_dna_by_id.get(table)
    reading = dna.upper()[codon_start - 1 :]
    if codon_table is None or len(reading) < 3:
        return ()
    stops = set(codon_table.stop_codons)
    checks: list[CodingCheck] = []

    first = reading[:3]
    if codon_start != 1:
        pass  # A CDS that starts mid-codon is partial: no start to check.
    elif first == "ATG":
        checks.append(CodingCheck(True, "Starts with ATG"))
    elif first in codon_table.start_codons:
        checks.append(
            CodingCheck(True, f"Starts with {first}, a start codon in table {table}")
        )
    else:
        checks.append(CodingCheck(False, f"Starts with {first}, not a start codon"))

    extra = len(reading) % 3
    whole = reading[: len(reading) - extra]
    codons = [whole[index : index + 3] for index in range(0, len(whole), 3)]
    if extra:
        checks.append(
            CodingCheck(
                False,
                f"{len(reading):,} bp is not a whole number of codons "
                f"({extra} base{'' if extra == 1 else 's'} over)",
            )
        )
    last = codons[-1]
    if last in stops:
        checks.append(CodingCheck(True, f"Ends with a stop, {last}"))
    else:
        checks.append(
            CodingCheck(False, f"No stop at the end: the last codon is {last}")
        )

    inside = codons[:-1] if last in stops else codons
    first_stop = next(
        (index for index, codon in enumerate(inside) if codon in stops), None
    )
    if first_stop is None:
        checks.append(CodingCheck(True, f"{len(inside):,} codons, no stop inside"))
    else:
        before_end = 3 * (len(codons) - first_stop - 1) + extra
        checks.append(
            CodingCheck(
                False,
                f"Stop codon {inside[first_stop]} at codon {first_stop + 1:,}, "
                f"{before_end:,} bp before the end",
            )
        )
    return tuple(checks)


# ---- open reading frames ------------------------------------------------------


@dataclass(frozen=True, slots=True)
class OpenReadingFrame:
    """One ORF on the stored sequence: start codon to stop codon, inclusive."""

    strand: int
    frame: int
    parts: tuple[tuple[int, int], ...]
    codons: int
    start_codon: str

    @property
    def length(self) -> int:
        return sum(end - start for start, end in self.parts)


def find_orfs(
    sequence: str,
    *,
    min_codons: int = 100,
    starts: tuple[str, ...] = ("ATG",),
    table: int = DEFAULT_TRANSLATION_TABLE,
    circular: bool = False,
    limit: int = 50,
) -> tuple[OpenReadingFrame, ...]:
    """Open reading frames on both strands, longest first.

    Each runs from the first start codon after the previous stop in its frame
    to the next stop, which it includes; ``codons`` leaves the stop out. On a
    circular sequence an ORF may run across the origin. One that never reaches
    a stop is not listed.
    """
    codon_table = unambiguous_dna_by_id.get(table)
    if codon_table is None:
        raise ValueError(f"Unknown translation table {table}")
    stops = frozenset(codon_table.stop_codons)
    start_set = frozenset(starts)
    length = len(sequence)
    found: list[OpenReadingFrame] = []
    if length < 6:
        return ()

    for strand in (1, -1):
        strand_sequence = (
            sequence.upper()
            if strand == 1
            else reverse_complement_sequence(sequence.upper())
        )
        # On a circular sequence, read on past the origin far enough to finish
        # any ORF that starts before it (an ORF is shorter than the sequence).
        searched = strand_sequence + strand_sequence if circular else strand_sequence
        for frame in range(3):
            open_at: int | None = None
            for position in range(frame, len(searched) - 2, 3):
                codon = searched[position : position + 3]
                if open_at is None:
                    if position < length and codon in start_set:
                        open_at = position
                    continue
                if position + 3 - open_at > length:
                    open_at = None  # longer than the sequence: no stop at all
                    continue
                if codon in stops:
                    codons = (position - open_at) // 3
                    if codons >= min_codons:
                        found.append(
                            OpenReadingFrame(
                                strand=strand,
                                frame=frame + 1,
                                parts=_orf_parts(open_at, position + 3, length, strand),
                                codons=codons,
                                start_codon=searched[open_at : open_at + 3],
                            )
                        )
                    open_at = None
                if position >= length and open_at is None:
                    break
    # Reading a circular sequence from the origin can also find a stop's ORF
    # from a start codon inside it: keep the longest ORF for each stop.
    longest: dict[tuple[int, int], OpenReadingFrame] = {}
    for orf in found:
        last_start, last_end = orf.parts[-1]
        key = (orf.strand, last_end if orf.strand == 1 else last_start)
        if key not in longest or orf.codons > longest[key].codons:
            longest[key] = orf
    ordered = sorted(
        longest.values(),
        key=lambda orf: (-orf.codons, min(start for start, _ in orf.parts)),
    )
    return tuple(ordered[:limit])


def _orf_parts(
    start: int, end: int, length: int, strand: int
) -> tuple[tuple[int, int], ...]:
    """Stored parts, biological order, for a span read on one strand."""
    if strand == 1:
        if end <= length:
            return ((start, end),)
        return ((start, length), (0, end - length))
    if end <= length:
        return ((length - end, length - start),)
    return ((0, length - start), (2 * length - end, length))


def orf_feature(orf: OpenReadingFrame, *, table: int, name: str) -> SequenceFeature:
    """A CDS for an ORF."""
    return SequenceFeature(
        name=name,
        kind="CDS",
        strand=orf.strand,
        parts=orf.parts,
        translation_table=table,
    )


def matching_feature(
    features: tuple[SequenceFeature, ...], orf: OpenReadingFrame
) -> SequenceFeature | None:
    """A feature already covering exactly this ORF on its strand, if any."""
    return next(
        (
            feature
            for feature in features
            if feature.strand == orf.strand and feature.parts == orf.parts
        ),
        None,
    )


def record_translation_table(record: SequenceRecord) -> int:
    """The table a new CDS on this record starts with: its CDSs' table, if any."""
    tables = [
        feature.translation_table
        for feature in record.features
        if feature.kind == "CDS" and feature.translation_table in TRANSLATION_TABLES
    ]
    return max(set(tables), key=tables.count) if tables else DEFAULT_TRANSLATION_TABLE


# ---- undo ----------------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class BasesState:
    """What a change to the bases changes on a record, besides its features."""

    sequence: str
    genbank: GenBankDetails | None
    edits: BaseEdits | None


def _bases_state(record: SequenceRecord) -> BasesState:
    return BasesState(record.sequence, record.genbank, record.base_edits)


@dataclass(frozen=True, slots=True)
class FeatureChange:
    """A record's features on the other side of one change: as they were before
    it, to undo it, or as they were after it, to redo it."""

    record_name: str
    label: str
    features: tuple[SequenceFeature, ...]
    # The bases the change can be taken back (or made again) on.
    sequence_digest: str
    # For a change to the bases: them too, on its other side.
    bases: BasesState | None = None
    # Edits typed in one place are one change: which run of typing this is.
    group: str | None = None

    def applied_to(self, record: SequenceRecord) -> SequenceRecord:
        """The record as it is on the change's other side."""
        if self.bases is None:
            return replace(record, features=self.features)
        return replace(
            record,
            features=self.features,
            sequence=self.bases.sequence,
            genbank=self.bases.genbank,
            base_edits=self.bases.edits,
        )


def sequence_digest(record: SequenceRecord) -> str:
    """A short fingerprint of a record's bases, so undo never crosses a reload."""
    return hashlib.blake2b(record.sequence.encode("utf-8"), digest_size=8).hexdigest()


def _stacks(session_state: SessionState, key: str) -> dict[str, list[FeatureChange]]:
    stacks = session_state.get(key)
    return stacks if isinstance(stacks, dict) else {}


def _push(
    session_state: SessionState, key: str, change: FeatureChange, digest: str
) -> None:
    """Add a change to a record's stack.

    ``digest`` is of the bases before it. The changes under it are kept only
    if the last of them led to those bases: they were made on other bases
    otherwise (the file was loaded again, say).
    """
    stacks = dict(_stacks(session_state, key))
    kept = stacks.get(change.record_name, [])
    if kept and kept[-1].sequence_digest != digest:
        kept = []
    stacks[change.record_name] = [*kept, change][-_HISTORY_LIMIT:]
    session_state[key] = stacks


def _last(
    session_state: SessionState, key: str, record: SequenceRecord, record_name: str
) -> FeatureChange | None:
    changes = _stacks(session_state, key).get(record_name, [])
    if changes and changes[-1].sequence_digest == sequence_digest(record):
        return changes[-1]
    return None


def _pop(
    session_state: SessionState, key: str, record: SequenceRecord, record_name: str
) -> FeatureChange | None:
    change = _last(session_state, key, record, record_name)
    stacks = dict(_stacks(session_state, key))
    if record_name in stacks:
        if change is None:
            stacks.pop(record_name)  # left over from other bases
        else:
            stacks[record_name] = stacks[record_name][:-1]
        session_state[key] = stacks
    return change


def _step(
    session_state: SessionState,
    record: SequenceRecord,
    record_name: str,
    *,
    source: str,
    target: str,
) -> FeatureChange | None:
    """Take the last change off one stack and put its other side on the other."""
    change = _pop(session_state, source, record, record_name)
    if change is not None:
        digest = sequence_digest(record)
        other_side = replace(
            change,
            features=record.features,
            bases=None if change.bases is None else _bases_state(record),
            sequence_digest=sequence_digest(change.applied_to(record)),
            group=None,
        )
        _push(session_state, target, other_side, digest)
    return change


def record_feature_change(
    session_state: SessionState,
    *,
    record_name: str,
    label: str,
    before: SequenceRecord,
) -> None:
    """Remember a record's features before a change, for Undo.

    A new change ends what could be redone.
    """
    _push(
        session_state,
        _HISTORY_KEY,
        FeatureChange(
            record_name=record_name,
            label=label,
            features=before.features,
            sequence_digest=sequence_digest(before),
        ),
        sequence_digest(before),
    )
    _end_redo(session_state, record_name)


def _end_redo(session_state: SessionState, record_name: str) -> None:
    redo = dict(_stacks(session_state, _REDO_KEY))
    if redo.pop(record_name, None) is not None:
        session_state[_REDO_KEY] = redo


def record_base_change(
    session_state: SessionState,
    *,
    record_name: str,
    label: str,
    before: SequenceRecord,
    after: SequenceRecord,
    group: str,
) -> None:
    """Remember a record before a change to its bases, for Undo.

    A change with the last one's ``group`` joins it, as one step to undo.
    """
    last = _last(session_state, _HISTORY_KEY, before, record_name)
    if last is not None and last.group == group and last.bases is not None:
        stacks = dict(_stacks(session_state, _HISTORY_KEY))
        joined = replace(last, label=label, sequence_digest=sequence_digest(after))
        stacks[record_name] = [*stacks[record_name][:-1], joined]
        session_state[_HISTORY_KEY] = stacks
    else:
        _push(
            session_state,
            _HISTORY_KEY,
            FeatureChange(
                record_name=record_name,
                label=label,
                features=before.features,
                sequence_digest=sequence_digest(after),
                bases=_bases_state(before),
                group=group,
            ),
            sequence_digest(before),
        )
    _end_redo(session_state, record_name)


def last_feature_change(
    session_state: SessionState, record: SequenceRecord, record_name: str
) -> FeatureChange | None:
    """The change Undo would take back for this record, if any."""
    return _last(session_state, _HISTORY_KEY, record, record_name)


def last_undone_feature_change(
    session_state: SessionState, record: SequenceRecord, record_name: str
) -> FeatureChange | None:
    """The undone change Redo would make again for this record, if any."""
    return _last(session_state, _REDO_KEY, record, record_name)


def pop_feature_change(
    session_state: SessionState, record: SequenceRecord, record_name: str
) -> FeatureChange | None:
    """Undo: the last change, whose features the record goes back to.

    It is kept for Redo, with the features the record has now.
    """
    return _step(
        session_state, record, record_name, source=_HISTORY_KEY, target=_REDO_KEY
    )


def pop_undone_feature_change(
    session_state: SessionState, record: SequenceRecord, record_name: str
) -> FeatureChange | None:
    """Redo: the change last undone, whose features the record takes again.

    It can then be undone again.
    """
    return _step(
        session_state, record, record_name, source=_REDO_KEY, target=_HISTORY_KEY
    )


def has_feature_changes(
    session_state: SessionState, record: SequenceRecord, record_name: str
) -> bool:
    """Whether this record's features were changed here (and not all undone)."""
    return last_feature_change(session_state, record, record_name) is not None


__all__ = [
    "DEFAULT_TRANSLATION_TABLE",
    "DIRECTED_TYPES",
    "DIRECTIONS",
    "DIRECTION_LABELS",
    "FEATURE_TYPES",
    "FEATURE_TYPE_HINTS",
    "ORF_STARTS",
    "TRANSLATION_TABLES",
    "UNDIRECTED_TYPES",
    "BasesState",
    "CodingCheck",
    "Direction",
    "FeatureChange",
    "LocationError",
    "OpenReadingFrame",
    "check_coding_sequence",
    "default_direction",
    "edited_feature",
    "feature_type_label",
    "find_orfs",
    "format_location",
    "has_feature_changes",
    "insert_feature",
    "last_feature_change",
    "last_undone_feature_change",
    "matching_feature",
    "orf_feature",
    "parse_location",
    "pop_feature_change",
    "pop_undone_feature_change",
    "record_base_change",
    "record_feature_change",
    "record_translation_table",
    "remove_feature",
    "replace_feature",
    "sequence_digest",
    "shown_geometry",
    "stored_dna",
    "stored_geometry",
    "translation_table_label",
]
