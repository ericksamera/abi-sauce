"""Data for the Sample Viewer's sequence view (FASTA/GenBank records).

Renderer-neutral: builds the JSON payload the browser component draws as a
map, a feature table and annotated sequence lines. Coordinates in the payload
are 1-based inclusive positions on the *displayed* strand, so a record shown
reverse-complemented has its features mirrored and their strands flipped.
"""

from __future__ import annotations

from typing import Any, Final

from Bio.Seq import Seq

from abi_sauce.models import SequenceFeature, SequenceRecord
from abi_sauce.orientation import reverse_complement_sequence

SEQUENCE_VIEWER_PAYLOAD_VERSION: Final[int] = 1

_DEFAULT_FEATURE_COLOUR: Final[str] = "#9ca3af"
_FEATURE_COLOURS: Final[dict[str, str]] = {
    "CDS": "#e8c15a",
    "gene": "#4ade80",
    "mRNA": "#60a5fa",
    "exon": "#93c5fd",
    "intron": "#94a3b8",
    "prim_transcript": "#a78bfa",
    "promoter": "#34d399",
    "terminator": "#f87171",
    "rep_origin": "#c4b5fd",
    "primer_bind": "#f472b6",
    "protein_bind": "#fb923c",
    "regulatory": "#34d399",
    "RBS": "#2dd4bf",
    "sig_peptide": "#fbbf24",
    "mat_peptide": "#facc15",
    "misc_RNA": "#60a5fa",
    "tRNA": "#38bdf8",
    "rRNA": "#38bdf8",
    "ncRNA": "#38bdf8",
    "repeat_region": "#a8a29e",
    "LTR": "#a8a29e",
    "enhancer": "#86efac",
    "polyA_signal": "#f472b6",
    "polyA_site": "#f472b6",
    "TATA_signal": "#f472b6",
    "variation": "#fb7185",
}
SOURCE_FORMAT_LABELS: Final[dict[str, str]] = {"genbank": "GenBank", "fasta": "FASTA"}


def format_sequence_label(display_label: str, record: SequenceRecord) -> str:
    """Return a one-line sample label for a plain sequence record."""
    parts = [
        display_label,
        SOURCE_FORMAT_LABELS.get(record.source_format, record.source_format),
        f"{len(record.sequence):,} bp",
    ]
    if record.topology is not None:
        parts.append(record.topology)
    if record.features:
        count = len(record.features)
        parts.append(f"{count} feature{'' if count == 1 else 's'}")
    return "  ·  ".join(parts)


def feature_dna(record: SequenceRecord, feature: SequenceFeature) -> str:
    """Return a feature's DNA in its own 5'->3' direction, parts joined."""
    pieces = [
        (
            record.sequence[start:end]
            if feature.strand == 1
            else reverse_complement_sequence(record.sequence[start:end])
        )
        for start, end in feature.parts
    ]
    return "".join(pieces)


def translate_feature(
    record: SequenceRecord,
    feature: SequenceFeature,
) -> dict[str, Any] | None:
    """Translate a coding feature and compare it with what the file says.

    A CDS is always translated. Any other feature is translated only when it
    reads as a complete open reading frame (ATG ... stop, no stop in between):
    ApE and similar editors mark genes as ``misc_feature`` rather than ``CDS``.
    """
    is_cds = feature.kind == "CDS"
    dna = feature_dna(record, feature)
    if not is_cds and (len(dna) % 3 or len(dna) < 6 or not dna.startswith("ATG")):
        return None
    dna = dna[feature.codon_start - 1 :]
    dna = dna[: len(dna) - len(dna) % 3]
    if not dna:
        return None
    try:
        protein = str(Seq(dna).translate(table=feature.translation_table))
    except Exception:  # unknown table or symbols Biopython cannot translate
        return None

    note: str | None = None
    tone = "ok"
    body = protein[:-1] if protein.endswith("*") else protein
    first_stop = body.find("*")
    if not is_cds:
        if first_stop >= 0 or not protein.endswith("*"):
            return None
        return {
            "protein": protein,
            "codon_start": feature.codon_start,
            "amino_acids": len(body),
            "note": "Reads as an open reading frame",
            "tone": "info",
        }
    if feature.file_translation is not None:
        if body == feature.file_translation.rstrip("*"):
            note = "Matches the translation in the file"
        else:
            note, tone = "Differs from the translation in the file", "warning"
    elif first_stop >= 0:
        bases_before_end = 3 * (len(protein) - 1 - first_stop)
        note = f"Stop codon {bases_before_end} bp before the annotated end"
        tone = "warning"
    elif not protein.endswith("*"):
        note, tone = "No stop codon at the annotated end", "info"
    return {
        "protein": protein,
        "codon_start": feature.codon_start,
        "amino_acids": len(body if first_stop < 0 else body[:first_stop]),
        "note": note,
        "tone": tone,
    }


def build_sequence_viewer_payload(
    record: SequenceRecord,
    *,
    record_name: str,
) -> dict[str, Any]:
    """Return the JSON-ready payload for one plain sequence record."""
    length = len(record.sequence)
    reverse = record.orientation == "reverse_complement"
    sequence = (
        reverse_complement_sequence(record.sequence) if reverse else record.sequence
    )

    features = []
    for index, feature in enumerate(record.features):
        if reverse:
            parts = [[length - end + 1, length - start] for start, end in feature.parts]
            strand = -feature.strand
        else:
            parts = [[start + 1, end] for start, end in feature.parts]
            strand = feature.strand
        features.append(
            {
                "id": index,
                "name": feature.name,
                "type": feature.kind,
                "strand": strand,
                "parts": parts,
                "start": min(part[0] for part in parts),
                "end": max(part[1] for part in parts),
                "length": sum(end - start for start, end in feature.parts),
                "colour": feature.colour
                or _FEATURE_COLOURS.get(feature.kind, _DEFAULT_FEATURE_COLOUR),
                "translation": translate_feature(record, feature),
            }
        )

    return {
        "version": SEQUENCE_VIEWER_PAYLOAD_VERSION,
        "record": record_name,
        "name": record.name,
        "description": record.description,
        "format": SOURCE_FORMAT_LABELS.get(record.source_format, record.source_format),
        "orientation": record.orientation,
        "topology": record.topology or "linear",
        "length": length,
        "sequence": sequence,
        "features": features,
    }


__all__ = [
    "SOURCE_FORMAT_LABELS",
    "SEQUENCE_VIEWER_PAYLOAD_VERSION",
    "build_sequence_viewer_payload",
    "feature_dna",
    "format_sequence_label",
    "translate_feature",
]
