"""Parse FASTA and GenBank (including ApE) files into sequence records."""

from __future__ import annotations

import re
import warnings
from dataclasses import dataclass
from io import StringIO
from typing import Any, Final

from Bio import BiopythonWarning, SeqIO
from Bio.SeqFeature import SeqFeature
from Bio.SeqRecord import SeqRecord as BioSeqRecord

from abi_sauce.exceptions import SequenceFileParseError
from abi_sauce.models import (
    GenBankDetails,
    GenBankReference,
    GenBankValue,
    SequenceFeature,
    SequenceRecord,
    SequenceTopology,
    SequenceUpload,
)

FASTA_SUFFIXES: Final[tuple[str, ...]] = ("fasta", "fa", "fna", "fas", "ffn")
GENBANK_SUFFIXES: Final[tuple[str, ...]] = ("gb", "gbk", "genbank", "ape")
SEQUENCE_FILE_SUFFIXES: Final[tuple[str, ...]] = FASTA_SUFFIXES + GENBANK_SUFFIXES

_NUCLEOTIDE_PATTERN: Final[re.Pattern[str]] = re.compile(r"^[ACGTURYKMSWBDHVN]+$")
_COLOUR_PATTERN: Final[re.Pattern[str]] = re.compile(
    r"^(#[0-9a-fA-F]{3}|#[0-9a-fA-F]{6}|[a-zA-Z]{3,20})$"
)
_COLOUR_QUALIFIERS: Final[tuple[str, ...]] = (
    "ApEinfo_fwdcolor",
    "ApEinfo_revcolor",
    "color",
    "colour",
)
_NAME_QUALIFIERS: Final[tuple[str, ...]] = ("label", "gene", "product", "standard_name")
# Kept on the feature itself rather than with its other qualifiers.
_MODELLED_QUALIFIERS: Final[frozenset[str]] = frozenset(
    {*_COLOUR_QUALIFIERS, "label", "codon_start", "transl_table", "translation"}
)
NO_DIRECTION_NOTE: Final[str] = "no direction"
_SKIPPED_FEATURE_KINDS: Final[frozenset[str]] = frozenset({"source"})
_LOCUS_MOLECULE_PATTERN: Final[re.Pattern[str]] = re.compile(
    r"^(ss-|ds-|ms-)?([a-z]{0,2}(?:DNA|RNA))$", re.IGNORECASE
)
_LOCUS_DATE_PATTERN: Final[re.Pattern[str]] = re.compile(r"^\d{1,2}-[A-Za-z]{3}-\d{4}$")
_PLAIN_SEQUENCE_PATTERN: Final[re.Pattern[str]] = re.compile(
    r"^[ACGTURYKMSWBDHVNacgturykmswbdhvn\s\d\-.*]+$"
)


def parse_sequence_upload(upload: SequenceUpload) -> tuple[SequenceRecord, ...]:
    """Parse one FASTA or GenBank upload into one record per sequence in it."""
    if upload.suffix in GENBANK_SUFFIXES:
        file_format = "genbank"
    elif upload.suffix in FASTA_SUFFIXES:
        file_format = "fasta"
    else:
        raise SequenceFileParseError(
            f"Unsupported sequence file type: .{upload.suffix or '?'}"
        )

    try:
        text = upload.content.decode("utf-8-sig")
    except UnicodeDecodeError:
        text = upload.content.decode("latin-1")
    # Files from Windows and classic Mac OS (older ApE versions) end lines with
    # CR LF or a bare CR; Biopython only reads LF.
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    if not text.strip():
        raise SequenceFileParseError(f"{upload.filename} is empty.")

    # Go by what the file holds rather than its extension alone: ApE and other
    # editors also save FASTA or bare sequence text under either kind of name.
    file_format = _sniff_format(text, default=file_format)
    if file_format == "plain":
        # Bare bases, possibly with the position numbers and spacing of a listing.
        bases = re.sub(r"[\s\d]", "", text)
        text = f">{_fallback_name(upload, 0, 1)}\n{bases}"
        file_format = "fasta"

    # ApE (and other editors) write LOCUS lines that are not laid out in GenBank's
    # fixed columns, and Biopython refuses many of them outright. The line is read
    # here instead, and a strictly laid out one is handed to Biopython if needed.
    loci = _read_locus_lines(text) if file_format == "genbank" else ()
    try:
        bio_records = _parse_records(text, file_format)
    except Exception as exc:  # Biopython raises several unrelated error types.
        try:
            if not loci:
                raise
            bio_records = _parse_records(_with_strict_locus_lines(text), file_format)
        except Exception:
            raise SequenceFileParseError(
                f"Could not read {upload.filename} as "
                f"{_FORMAT_LABELS[file_format]}: {exc}"
            ) from exc
    if not bio_records:
        raise SequenceFileParseError(
            f"No {_FORMAT_LABELS[file_format]} records found in {upload.filename}."
        )
    if len(loci) != len(bio_records):
        loci = ()

    return tuple(
        _to_sequence_record(
            bio_record,
            upload=upload,
            file_format=file_format,
            fallback_name=_fallback_name(upload, index, len(bio_records)),
            locus=loci[index] if loci else None,
            is_only_record=len(bio_records) == 1,
        )
        for index, bio_record in enumerate(bio_records)
    )


_FORMAT_LABELS: Final[dict[str, str]] = {"genbank": "GenBank", "fasta": "FASTA"}


def _sniff_format(text: str, *, default: str) -> str:
    """Return "genbank", "fasta" or "plain" from how the text starts."""
    head = text.lstrip()
    if head.startswith("LOCUS"):
        return "genbank"
    if head.startswith(">"):
        return "fasta"
    if _PLAIN_SEQUENCE_PATTERN.match(head) and re.search(r"[A-Za-z]", head):
        return "plain"
    return default


def _parse_records(text: str, file_format: str) -> list[BioSeqRecord]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", BiopythonWarning)
        return list(SeqIO.parse(StringIO(text), file_format))


@dataclass(frozen=True, slots=True)
class _Locus:
    """What one LOCUS line says, read without relying on its column layout."""

    name: str
    length: str
    strand: str = ""
    molecule: str = "DNA"
    topology: SequenceTopology | None = None
    date: str = ""

    def strict_line(self) -> str:
        """Return the line in GenBank's fixed columns, which Biopython accepts."""
        # Name and length share 28 columns; the full name is restored afterwards.
        name = self.name[: max(1, 27 - len(self.length))]
        return (
            f"LOCUS       {name:<16} {self.length:>11} bp "
            f"{self.strand:<3}{self.molecule:<6}  {self.topology or '':<8} "
            f"UNK {self.date}"
        ).rstrip()


def _read_locus_line(line: str) -> _Locus | None:
    tokens = line.split()[1:]
    size_index = next(
        (
            index
            for index in range(1, len(tokens))
            if tokens[index].lower() == "bp" and tokens[index - 1].isdigit()
        ),
        None,
    )
    if size_index is None:
        return None

    strand, molecule = "", "DNA"
    topology: SequenceTopology | None = None
    date = ""
    for token in tokens[size_index + 1 :]:
        if molecule_match := _LOCUS_MOLECULE_PATTERN.match(token):
            strand = (molecule_match.group(1) or "").lower()
            molecule = molecule_match.group(2)
        elif token.lower() in ("circular", "linear"):
            topology = _coerce_topology(token.lower())
        elif _LOCUS_DATE_PATTERN.match(token):
            date = token.upper().zfill(11)
    return _Locus(
        # A name with spaces is not valid GenBank, but editors write it anyway.
        name="_".join(tokens[: size_index - 1]) or "unnamed",
        length=tokens[size_index - 1],
        strand=strand,
        molecule=molecule,
        topology=topology,
        date=date,
    )


def _read_locus_lines(text: str) -> tuple[_Locus, ...]:
    """Read every LOCUS line of a GenBank file, or nothing if one is unreadable."""
    loci = [
        _read_locus_line(line) for line in text.splitlines() if line.startswith("LOCUS")
    ]
    return tuple(locus for locus in loci if locus is not None) if all(loci) else ()


def _with_strict_locus_lines(text: str) -> str:
    return "\n".join(
        (
            locus.strict_line()
            if line.startswith("LOCUS")
            and (locus := _read_locus_line(line)) is not None
            else line
        )
        for line in text.splitlines()
    )


def _fallback_name(upload: SequenceUpload, index: int, count: int) -> str:
    stem = upload.filename.rsplit(".", 1)[0] or upload.filename
    return stem if count == 1 else f"{stem}_{index + 1}"


def _to_sequence_record(
    bio_record: BioSeqRecord,
    *,
    upload: SequenceUpload,
    file_format: str,
    fallback_name: str,
    locus: _Locus | None = None,
    is_only_record: bool = True,
) -> SequenceRecord:
    try:
        sequence = str(bio_record.seq).upper()
    except Exception as exc:  # e.g. a GenBank record with no sequence
        raise SequenceFileParseError(
            f"{upload.filename} has a record without sequence data."
        ) from exc
    sequence = re.sub(r"[\s\-.*]", "", sequence)
    if not sequence:
        raise SequenceFileParseError(f"{upload.filename} has an empty sequence.")
    if not _NUCLEOTIDE_PATTERN.match(sequence):
        raise SequenceFileParseError(
            f"{upload.filename} does not look like a DNA or RNA sequence."
        )

    if file_format == "fasta":
        raw_name = bio_record.id
    else:
        raw_name = locus.name if locus is not None else bio_record.name
    name = (
        raw_name
        if raw_name
        and raw_name not in ("<unknown name>", "<unknown id>", "Exported", "unnamed")
        else ""
    )
    if not name or (is_only_record and _is_cut_off_file_name(name, fallback_name)):
        name = fallback_name
    description = bio_record.description or ""
    if description == "<unknown description>":
        description = ""

    topology = bio_record.annotations.get("topology")
    return SequenceRecord(
        record_id=(
            bio_record.id
            if bio_record.id and bio_record.id != "<unknown id>"
            # Not the cut-off LOCUS name the file name has just replaced.
            and not (name == fallback_name and bio_record.id == raw_name)
            else name
        ),
        name=name,
        description=description,
        sequence=sequence.replace("U", "T"),
        source_format=file_format,
        qualities=None,
        trace_data=None,
        features=tuple(
            feature
            for bio_feature in bio_record.features
            if (feature := _to_feature(bio_feature, len(sequence))) is not None
        ),
        topology=_coerce_topology(topology)
        or (locus.topology if locus is not None else None),
        genbank=(
            genbank_details(bio_record, len(sequence))
            if file_format == "genbank"
            else None
        ),
    )


# Annotations kept in fields of their own, or written fresh on download.
_DETAILS_SKIPPED: Final[frozenset[str]] = frozenset(
    {"topology", "date", "references", "structured_comment"}
)


def _parts(location: Any, length: int) -> tuple[tuple[int, int], ...]:
    try:
        return tuple(
            (max(int(part.start), 0), min(int(part.end), length))
            for part in location.parts
            if int(part.end) > int(part.start)
        )
    except (AttributeError, TypeError, ValueError):  # unknown positions
        return ()


def _annotation_value(value: object) -> GenBankValue | None:
    if isinstance(value, bool):
        return None
    if isinstance(value, (str, int)):
        return value
    if isinstance(value, (list, tuple)) and all(isinstance(v, str) for v in value):
        return tuple(value)
    return None


def _references(bio_record: BioSeqRecord) -> list[Any]:
    value: Any = bio_record.annotations.get("references")
    return list(value) if isinstance(value, list) else []


def genbank_details(bio_record: BioSeqRecord, length: int) -> GenBankDetails:
    """The record-level details of a GenBank record (see ``GenBankDetails``)."""
    annotations = tuple(
        (key, kept)
        for key, value in bio_record.annotations.items()
        if key not in _DETAILS_SKIPPED
        and (kept := _annotation_value(value)) is not None
    )
    references = tuple(
        GenBankReference(
            parts=tuple(
                part
                for location in (getattr(reference, "location", None) or ())
                for part in _parts(location, length)
            ),
            authors=str(getattr(reference, "authors", "") or ""),
            consrtm=str(getattr(reference, "consrtm", "") or ""),
            title=str(getattr(reference, "title", "") or ""),
            journal=str(getattr(reference, "journal", "") or ""),
            medline_id=str(getattr(reference, "medline_id", "") or ""),
            pubmed_id=str(getattr(reference, "pubmed_id", "") or ""),
            comment=str(getattr(reference, "comment", "") or ""),
        )
        for reference in _references(bio_record)
    )
    structured: Any = bio_record.annotations.get("structured_comment") or {}
    structured_comment = (
        tuple(
            (str(heading), tuple((str(k), str(v)) for k, v in fields.items()))
            for heading, fields in structured.items()
            if isinstance(fields, dict)
        )
        if isinstance(structured, dict)
        else ()
    )
    source = next(
        (feature for feature in bio_record.features if feature.type == "source"),
        None,
    )
    source_qualifiers = None
    source_parts: tuple[tuple[int, int], ...] = ()
    if source is not None:
        source_qualifiers = tuple(
            (str(key), tuple(str(value) for value in values))
            for key, values in source.qualifiers.items()
        )
        parts = _parts(source.location, length)
        if parts != ((0, length),):
            source_parts = parts
    return GenBankDetails(
        annotations=annotations,
        references=references,
        structured_comment=structured_comment,
        dbxrefs=tuple(str(xref) for xref in bio_record.dbxrefs),
        source_qualifiers=source_qualifiers,
        source_parts=source_parts,
    )


def _is_cut_off_file_name(locus_name: str, file_stem: str) -> bool:
    """Whether a LOCUS name is just the start of the file's own, longer name.

    ApE keeps at most 16 characters of the name in the LOCUS line, so files such
    as "hisD gene.ape" and "hisG gene.ape" from one project can share one LOCUS
    name. The file name tells them apart.
    """
    stem = re.sub(r"\s+", "_", file_stem.strip())
    return len(stem) > len(locus_name) and stem.lower().startswith(locus_name.lower())


def _coerce_topology(value: object) -> SequenceTopology | None:
    if value == "circular":
        return "circular"
    if value == "linear":
        return "linear"
    return None


def _first(qualifiers: dict[str, Any], key: str) -> str | None:
    value = qualifiers.get(key)
    if isinstance(value, list):
        value = value[0] if value else None
    return str(value) if value not in (None, "") else None


def _to_feature(
    bio_feature: SeqFeature, sequence_length: int
) -> SequenceFeature | None:
    kind = bio_feature.type
    if kind in _SKIPPED_FEATURE_KINDS or bio_feature.location is None:
        return None
    try:
        parts = tuple(
            (int(part.start), int(part.end)) for part in bio_feature.location.parts
        )
    except (TypeError, ValueError):  # unknown positions
        return None
    parts = tuple(
        (max(start, 0), min(end, sequence_length))
        for start, end in parts
        if end > start
    )
    if not parts or any(end <= start for start, end in parts):
        return None

    qualifiers = bio_feature.qualifiers
    notes = [str(value) for value in qualifiers.get("note") or ()]
    undirected = any(is_no_direction_note(value) for value in notes)
    notes = [value for value in notes if not is_no_direction_note(value)]
    if bio_feature.location.strand == -1:
        strand = -1
    else:
        # GenBank has no way to say "no direction": the GenBank download here
        # writes such a feature forward, with a note that brings it back.
        strand = 0 if undirected else 1
    colour = next(
        (
            value
            for key in _COLOUR_QUALIFIERS
            if (value := _first(qualifiers, key)) and _COLOUR_PATTERN.match(value)
        ),
        None,
    )
    note = next((value for value in notes if value.strip()), None)
    other_qualifiers: list[tuple[str, str]] = []
    note_taken = False
    for key, values in qualifiers.items():
        if key in _MODELLED_QUALIFIERS:
            continue
        for value in values if isinstance(values, list) else [values]:
            text = "" if value is None else str(value)
            if key == "note":
                if is_no_direction_note(text):
                    continue
                if not note_taken and text == note:
                    note_taken = True
                    continue
            other_qualifiers.append((key, text))
    return SequenceFeature(
        name=_feature_name(kind, qualifiers),
        kind=kind,
        strand=strand,
        parts=parts,
        colour=colour,
        codon_start=_int_qualifier(qualifiers, "codon_start", default=1, low=1, high=3),
        translation_table=_int_qualifier(
            qualifiers, "transl_table", default=1, low=1, high=33
        ),
        file_translation=_first(qualifiers, "translation"),
        note=note,
        qualifiers=tuple(other_qualifiers),
    )


def is_no_direction_note(value: str) -> bool:
    """Whether a /note is the one that marks a feature with no direction."""
    return value.strip().lower() == NO_DIRECTION_NOTE


def feature_name_from_qualifiers(
    kind: str, qualifiers: dict[str, Any] | tuple[tuple[str, str], ...]
) -> str:
    """The name a feature of this kind gets from these qualifiers when read."""
    if isinstance(qualifiers, tuple):
        grouped: dict[str, list[str]] = {}
        for key, value in qualifiers:
            grouped.setdefault(key, []).append(value)
        return _feature_name(kind, grouped)
    return _feature_name(kind, qualifiers)


def _feature_name(kind: str, qualifiers: dict[str, Any]) -> str:
    number = _first(qualifiers, "number")
    if kind in ("exon", "intron") and number:
        return f"{kind} {number}"
    for key in _NAME_QUALIFIERS:
        value = _first(qualifiers, key)
        if not value:
            continue
        value = value.replace("\\", " ").strip()
        if key == "gene" and kind != "gene":
            return f"{value} {kind.replace('_', ' ')}"
        return value
    return kind.replace("_", " ")


def _int_qualifier(
    qualifiers: dict[str, Any],
    key: str,
    *,
    default: int,
    low: int,
    high: int,
) -> int:
    value = _first(qualifiers, key)
    try:
        number = int(value) if value is not None else default
    except ValueError:
        return default
    return number if low <= number <= high else default


__all__ = [
    "genbank_details",
    "FASTA_SUFFIXES",
    "GENBANK_SUFFIXES",
    "NO_DIRECTION_NOTE",
    "SEQUENCE_FILE_SUFFIXES",
    "feature_name_from_qualifiers",
    "is_no_direction_note",
    "parse_sequence_upload",
]
