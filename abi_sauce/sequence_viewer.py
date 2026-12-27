"""Data for the Sequence Viewer's view of plain sequences (FASTA/GenBank records).

Renderer-neutral: builds the JSON payload the browser component draws as an
overview map and annotated sequence lines, or as a map and feature table in the
Features dialog. Coordinates in the payload are 1-based inclusive positions on
the *displayed* strand, so a record shown reverse-complemented has its features
mirrored and their strands flipped.
"""

from __future__ import annotations

import hashlib
from collections.abc import Mapping
from typing import Any, Final

from Bio.Data.CodonTable import unambiguous_dna_by_id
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


def feature_colour(feature: SequenceFeature) -> str:
    """The feature's own colour (from ApE, say), else one for its kind."""
    return feature.colour or type_colour(feature.kind)


def type_colour(kind: str) -> str:
    """The colour a feature of this type gets when it has none of its own."""
    return _FEATURE_COLOURS.get(kind, _DEFAULT_FEATURE_COLOUR)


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
            if feature.strand != -1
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


def codon_letters(table: int) -> str | None:
    """A translation table as 64 letters, for TTT, TTC, TTA… (bases in the
    order TCAG)."""
    codon_table = unambiguous_dna_by_id.get(table)
    if codon_table is None:
        return None
    return "".join(
        codon_table.forward_table.get(a + b + c, "*")
        for a in "TCAG"
        for b in "TCAG"
        for c in "TCAG"
    )


def _shown_typed(record: SequenceRecord) -> list[list[int]]:
    """Ranges typed here, 1-based inclusive on the shown strand."""
    if record.base_edits is None:
        return []
    length = len(record.sequence)
    if record.orientation == "reverse_complement":
        return [
            [length - end + 1, length - start]
            for start, end in reversed(record.base_edits.typed)
        ]
    return [[start + 1, end] for start, end in record.base_edits.typed]


def _shown_cuts(record: SequenceRecord) -> list[int]:
    """Edges where bases were deleted here, on the shown strand."""
    if record.base_edits is None:
        return []
    if record.orientation == "reverse_complement":
        length = len(record.sequence)
        return [length - cut for cut in reversed(record.base_edits.cuts)]
    return list(record.base_edits.cuts)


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
                "colour": feature_colour(feature),
                "note": feature.note,
                "translation": translate_feature(record, feature),
                "table": feature.translation_table,
                "codon_start": feature.codon_start,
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
        # The codes the coding features use, for a translation drawn as the
        # bases are typed.
        "codes": {
            str(table): letters
            for table in sorted({item.translation_table for item in record.features})
            if (letters := codon_letters(table)) is not None
        },
        # What was edited here: ranges typed, and edges where bases were cut.
        "typed": _shown_typed(record),
        "cuts": _shown_cuts(record),
        "sequence_key": hashlib.blake2b(
            f"{record.base_edits is not None}{sequence}".encode(), digest_size=8
        ).hexdigest(),
        # Changes whenever a feature does, so the view redraws after an edit.
        "features_key": hashlib.blake2b(
            repr(record.features).encode("utf-8"), digest_size=8
        ).hexdigest(),
    }


def features_dialog_title(record: SequenceRecord) -> str | None:
    """Title of the dialog that lists a record's features, or None if it has none.

    A circular record also gets its circular map there, so it is offered even
    without features.
    """
    if record.topology == "circular":
        return "Map and features"
    if record.features:
        return "Features"
    return None


def features_button_label(record: SequenceRecord) -> str | None:
    """Label of the button that opens the features dialog, or None for no button."""
    title = features_dialog_title(record)
    if title is None:
        return None
    return f"{title} ({len(record.features)})" if record.features else title


def parse_feature_request(value: object) -> int | None:
    """Return the feature id the dialog sent, or None if the value is not one."""
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        return None
    return value


def request_feature_selection(
    previous: object,
    *,
    record_name: str,
    feature_id: int,
) -> dict[str, Any]:
    """Return the session value that asks the main view to select a feature.

    The nonce changes on every request, so picking the same feature again still
    scrolls to it; ``close`` asks the open dialog to close itself.
    """
    nonce = 0
    if isinstance(previous, Mapping):
        try:
            nonce = int(previous.get("nonce", 0))
        except (TypeError, ValueError):
            nonce = 0
    return {
        "record": record_name,
        "feature": feature_id,
        "nonce": nonce + 1,
        "close": True,
    }


def feature_selection_for(
    selection: object,
    record_name: str,
) -> dict[str, int] | None:
    """Return ``{"id", "nonce"}`` for the main view, if the request is for this record.

    None when there is no request or it is for another record.
    """
    if not isinstance(selection, Mapping) or selection.get("record") != record_name:
        return None
    feature_id = parse_feature_request(selection.get("feature"))
    nonce = selection.get("nonce")
    if feature_id is None or isinstance(nonce, bool) or not isinstance(nonce, int):
        return None
    return {"id": feature_id, "nonce": nonce}


__all__ = [
    "SOURCE_FORMAT_LABELS",
    "SEQUENCE_VIEWER_PAYLOAD_VERSION",
    "build_sequence_viewer_payload",
    "codon_letters",
    "feature_colour",
    "feature_dna",
    "feature_selection_for",
    "features_button_label",
    "features_dialog_title",
    "format_sequence_label",
    "parse_feature_request",
    "request_feature_selection",
    "translate_feature",
]
