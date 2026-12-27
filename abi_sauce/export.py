from __future__ import annotations

from collections.abc import Iterable
from datetime import date, datetime
from io import BytesIO, StringIO
import re
import warnings
from typing import Literal
import zipfile

from Bio import BiopythonWarning, SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, Reference, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord as BioSeqRecord

from abi_sauce.exceptions import ExportError
from abi_sauce.models import GenBankDetails, SequenceFeature, SequenceRecord
from abi_sauce.orientation import materialize_oriented_record
from abi_sauce.parsers.sequence_files import (
    NO_DIRECTION_NOTE,
    feature_name_from_qualifiers,
)
from abi_sauce.sequence_viewer import feature_colour

# Said on every GenBank file with a name over 16 letters or ApE's qualifiers.
# Both are written in full and read back the same.
for _message in (
    "Increasing length of locus line to allow long name",
    "Feature qualifier key '.*' is longer than maximum length",
):
    warnings.filterwarnings("ignore", message=_message, category=BiopythonWarning)


def to_fasta(record: SequenceRecord, *, line_width: int | None = 80) -> str:
    """Serialize a sequence record as FASTA text."""
    if line_width is not None and line_width <= 0:
        raise ValueError("line_width must be > 0")

    oriented_record = materialize_oriented_record(record)
    header = _header_for_record(oriented_record)
    wrapped_sequence = _wrap_sequence(oriented_record.sequence, line_width)

    return f">{header}\n{wrapped_sequence}\n"


def to_fastq(record: SequenceRecord) -> str:
    """Serialize a sequence record as FASTQ text using PHRED+33 encoding."""
    oriented_record = materialize_oriented_record(record)
    header = _header_for_record(oriented_record)
    qualities = oriented_record.qualities

    if qualities is None:
        raise ExportError("FASTQ export requires per-base qualities.")

    if len(qualities) != len(oriented_record.sequence):
        raise ExportError(
            "FASTQ export requires sequence and qualities to have the same length."
        )

    quality_string = "".join(_encode_phred_quality(score) for score in qualities)
    return f"@{header}\n{oriented_record.sequence}\n+\n{quality_string}\n"


def to_genbank(record: SequenceRecord, *, today: date | None = None) -> str:
    """Serialize a sequence record and its features as GenBank text.

    The record is written as it is shown (reverse-complemented if so). Each
    feature keeps its file qualifiers, gets ``/label`` for its name and ApE's
    colour qualifiers for its colour. A feature with no direction is written
    forward with ``/note="no direction"``, which reads back as undirected.

    A record read from a GenBank file gets its record-level details back
    (``GenBankDetails``): molecule type, division, ACCESSION and VERSION,
    KEYWORDS, SOURCE, ORGANISM, the REFERENCE blocks, COMMENT, DBLINK and the
    source feature. The date is the download's, as an editor's save sets it.
    """
    oriented_record = materialize_oriented_record(record)
    header = _header_for_record(oriented_record)
    locus = re.sub(r"[^A-Za-z0-9_.-]", "_", header)[:60] or "sequence"
    details = record.genbank
    record_id = record.record_id.strip()
    bio_record = BioSeqRecord(
        Seq(oriented_record.sequence),
        # The file's accession.version, when it had one to keep.
        id=(
            record_id
            if details is not None and record_id and not re.search(r"\s", record_id)
            else locus
        ),
        name=locus,
        description=" ".join(oriented_record.description.split()) or header,
    )
    when = today or datetime.now().astimezone().date()
    annotations: dict[str, object] = {"molecule_type": "DNA"}
    if details is not None:
        annotations.update(
            (key, list(value) if isinstance(value, tuple) else value)
            for key, value in details.annotations
        )
    annotations["topology"] = oriented_record.topology or "linear"
    annotations["date"] = when.strftime("%d-%b-%Y").upper()
    length = len(oriented_record.sequence)
    flipped = record.orientation != "forward"
    features = [_bio_feature(feature) for feature in oriented_record.features]
    if details is not None:
        _add_genbank_details(
            bio_record, annotations, features, details, length=length, flipped=flipped
        )
    # Biopython's own annotation type is narrower than what its writer reads.
    bio_record.annotations = annotations  # type: ignore[assignment]
    bio_record.features = features
    handle = StringIO()
    SeqIO.write(bio_record, handle, "genbank")
    return handle.getvalue()


def _shown_parts(
    parts: tuple[tuple[int, int], ...], *, length: int, flipped: bool
) -> list[tuple[int, int]]:
    """Stored ranges as written: clamped, and mirrored on a flipped record."""
    clamped = [
        (max(0, start), min(end, length))
        for start, end in parts
        if min(end, length) > max(0, start)
    ]
    if not flipped:
        return clamped
    return [(length - end, length - start) for start, end in reversed(clamped)]


def _add_genbank_details(
    bio_record: BioSeqRecord,
    annotations: dict[str, object],
    features: list[SeqFeature],
    details: GenBankDetails,
    *,
    length: int,
    flipped: bool,
) -> None:
    references = []
    for kept in details.references:
        reference = Reference()
        reference.location = [
            SimpleLocation(start, end)
            for start, end in _shown_parts(kept.parts, length=length, flipped=flipped)
        ]
        reference.authors = kept.authors
        reference.consrtm = kept.consrtm
        reference.title = kept.title
        reference.journal = kept.journal
        reference.medline_id = kept.medline_id
        reference.pubmed_id = kept.pubmed_id
        reference.comment = kept.comment
        references.append(reference)
    if references:
        annotations["references"] = references
    if details.structured_comment:
        annotations["structured_comment"] = {
            heading: dict(fields) for heading, fields in details.structured_comment
        }
    bio_record.dbxrefs = list(details.dbxrefs)
    if details.source_qualifiers is not None:
        parts = (
            _shown_parts(details.source_parts, length=length, flipped=flipped)
            if details.source_parts
            else [(0, length)]
        ) or [(0, length)]
        locations = [SimpleLocation(start, end, strand=1) for start, end in parts]
        features.insert(
            0,
            SeqFeature(
                (
                    locations[0]
                    if len(locations) == 1
                    else CompoundLocation(locations, "join")
                ),
                type="source",
                qualifiers={
                    key: list(values) for key, values in details.source_qualifiers
                },
            ),
        )


def genbank_file_name(record_name: str) -> str:
    """A ``.gb`` file name for a record, from the name it is listed under."""
    pieces = [piece.strip() for piece in record_name.split(" › ") if piece.strip()]
    if not pieces:
        return "sequence.gb"
    first = pieces[0]
    stem, dot, suffix = first.rpartition(".")
    if dot and stem and suffix.isalnum() and len(suffix) <= 8:
        pieces[0] = stem
    name = _safe_filename(" ".join(pieces))
    return f"{name or 'sequence'}.gb"


def _bio_feature(feature: SequenceFeature) -> SeqFeature:
    strand = -1 if feature.strand == -1 else 1
    locations = [
        SimpleLocation(start, end, strand=strand) for start, end in feature.parts
    ]
    location = (
        locations[0] if len(locations) == 1 else CompoundLocation(locations, "join")
    )
    qualifiers: dict[str, list[str | None]] = {}

    def add(key: str, value: str | None) -> None:
        qualifiers.setdefault(key, []).append(value)

    # A name that the file's own qualifiers already give needs no /label.
    if (
        not feature.qualifiers
        or feature_name_from_qualifiers(feature.kind, feature.qualifiers)
        != feature.name
    ):
        add("label", feature.name)
    if feature.note:
        add("note", feature.note)
    for key, value in feature.qualifiers:
        if key == "ApEinfo_label":
            value = feature.name
        add(key, value if value != "" else None)
    if feature.kind == "CDS" or feature.codon_start != 1:
        add("codon_start", str(feature.codon_start))
    if feature.kind == "CDS" or feature.translation_table != 1:
        add("transl_table", str(feature.translation_table))
    if feature.file_translation:
        add("translation", feature.file_translation)
    if feature.strand == 0:
        add("note", NO_DIRECTION_NOTE)
    colour = feature_colour(feature)
    add("ApEinfo_fwdcolor", colour)
    add("ApEinfo_revcolor", colour)
    return SeqFeature(location, type=feature.kind, qualifiers=qualifiers)


def to_fasta_batch(
    records: Iterable[SequenceRecord],
    *,
    line_width: int | None = 80,
) -> str:
    """Serialize multiple sequence records into one FASTA string."""
    return "".join(to_fasta(record, line_width=line_width) for record in records)


def to_fastq_batch(records: Iterable[SequenceRecord]) -> str:
    """Serialize multiple sequence records into one FASTQ string."""
    return "".join(to_fastq(record) for record in records)


def to_zip_batch(
    records: Iterable[SequenceRecord],
    *,
    export_format: Literal["fasta", "fastq"],
    line_width: int | None = 80,
) -> bytes:
    """Serialize records into a ZIP of per-record FASTA/FASTQ files."""
    with BytesIO() as file_buffer:
        with zipfile.ZipFile(
            file_buffer,
            mode="w",
            compression=zipfile.ZIP_DEFLATED,
        ) as zip_file:
            for index, record in enumerate(records, start=1):
                basename = _safe_filename(_header_for_record(record))
                if not basename:
                    basename = f"sequence_{index:03d}"

                zip_file.writestr(
                    f"{index:03d}_{basename}.{_extension_for_format(export_format)}",
                    _serialize_record(
                        record,
                        export_format=export_format,
                        line_width=line_width,
                    ),
                )

        return file_buffer.getvalue()


def _header_for_record(record: SequenceRecord) -> str:
    """Build a stable single-line export header for a sequence record."""
    header = record.name or record.record_id or "sequence"
    return " ".join(header.split()) or "sequence"


def _serialize_record(
    record: SequenceRecord,
    *,
    export_format: Literal["fasta", "fastq"],
    line_width: int | None = 80,
) -> str:
    """Serialize a single record in the requested format."""
    if export_format == "fasta":
        return to_fasta(record, line_width=line_width)
    if export_format == "fastq":
        return to_fastq(record)

    raise ExportError(f"Unsupported export format: {export_format}")


def _extension_for_format(export_format: Literal["fasta", "fastq"]) -> str:
    """Return the file extension for an export format."""
    return export_format


def _safe_filename(value: str) -> str:
    """Convert a record header into a filesystem-safe stem."""
    collapsed = "_".join(value.split())
    return "".join(
        char for char in collapsed if char.isalnum() or char in {"-", "_", "."}
    ).strip("._-")


def _wrap_sequence(sequence: str, line_width: int | None) -> str:
    """Wrap a sequence string to a fixed width for FASTA output."""
    if not sequence:
        return ""

    if line_width is None:
        return sequence

    return "\n".join(
        sequence[index : index + line_width]
        for index in range(0, len(sequence), line_width)
    )


def _encode_phred_quality(score: int) -> str:
    """Convert a PHRED score to a single FASTQ quality character."""
    if not 0 <= score <= 93:
        raise ExportError(
            f"FASTQ export requires PHRED scores between 0 and 93, got: {score}"
        )

    return chr(score + 33)
