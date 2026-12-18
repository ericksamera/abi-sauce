"""A sequence pasted as text, added to the session as a small GenBank file.

The text is plain bases or one FASTA record. Spaces, numbers and line breaks
are taken out, so NCBI's numbered layout (``1 acgtacgtac gtacgt...``) and a
GenBank ORIGIN block paste as they are; U is read as T. Anything else that
isn't an IUPAC base is named, not dropped, since a stray letter in a reference
would shift every position after it.

The sequence joins the batch as ``{name}.gb`` with its topology on the LOCUS
line, so it is parsed, kept and exported like an uploaded file.
"""

from __future__ import annotations

import re
from collections.abc import Collection
from dataclasses import dataclass
from datetime import date
from typing import Final

from abi_sauce.file_drop import DroppedFile

DEFAULT_NAME: Final[str] = "pasted_sequence"
_BASES: Final[frozenset[str]] = frozenset("ACGTRYKMSWBDHVN")
_IGNORED: Final[re.Pattern[str]] = re.compile(r"[\s\d/]+")
_NAME_CHARACTERS: Final[re.Pattern[str]] = re.compile(r"[^A-Za-z0-9._-]+")
_MAX_NAME: Final[int] = 60


@dataclass(frozen=True, slots=True)
class PastedSequence:
    """What a paste reads as."""

    sequence: str
    # The first word of the FASTA header, if there is one.
    header_name: str | None
    # Characters that aren't bases, in the order they first appear.
    unknown: str
    # How many FASTA headers the text has.
    records: int

    @property
    def problem(self) -> str | None:
        """Why the paste can't be added, or None."""
        if self.records > 1:
            return (
                f"This has {self.records} FASTA headers. Paste one sequence at a "
                "time."
            )
        if self.unknown:
            shown = " ".join(self.unknown[:10])
            return (
                f"Not DNA letters: {shown}. Take them out, or paste the sequence "
                "alone."
            )
        return None


def read_pasted(text: str) -> PastedSequence:
    """Read pasted text as one sequence."""
    lines = text.strip().splitlines()
    headers = [line for line in lines if line.lstrip().startswith(">")]
    header_name = None
    if headers:
        words = headers[0].lstrip()[1:].split()
        header_name = words[0] if words else None
    body = "".join(line for line in lines if not line.lstrip().startswith(">"))
    # GenBank's ORIGIN block pastes as it is: drop the word itself.
    body = re.sub(r"(?i)\bORIGIN\b", "", body)
    sequence = _IGNORED.sub("", body).upper().replace("U", "T")
    unknown = "".join(dict.fromkeys(base for base in sequence if base not in _BASES))
    return PastedSequence(
        sequence=sequence,
        header_name=header_name,
        unknown=unknown,
        records=len(headers),
    )


def file_stem(name: str, *, taken: Collection[str] = ()) -> str:
    """A file name stem for ``name``, not one of ``taken``'s stems.

    Spaces and other characters a file name or LOCUS line can't hold become
    underscores; an empty name is ``pasted_sequence``. A stem already taken
    gets ``_2``, ``_3``…
    """
    stem = _NAME_CHARACTERS.sub("_", name.strip()).strip("._-")[:_MAX_NAME]
    stem = stem or DEFAULT_NAME
    taken_stems = {item.rsplit(".", 1)[0].casefold() for item in taken}
    candidate, number = stem, 2
    while candidate.casefold() in taken_stems:
        candidate = f"{stem}_{number}"
        number += 1
    return candidate


def genbank_file(
    stem: str, sequence: str, *, circular: bool, today: date | None = None
) -> DroppedFile:
    """``{stem}.gb``: the sequence as a GenBank record with no features."""
    day = (today or date.today()).strftime("%d-%b-%Y").upper()
    topology = "circular" if circular else "linear"
    lowered = sequence.lower()
    origin = "\n".join(
        f"{start + 1:>9} "
        + " ".join(
            lowered[chunk : chunk + 10]
            for chunk in range(start, min(start + 60, len(lowered)), 10)
        )
        for start in range(0, len(lowered), 60)
    )
    text = (
        f"LOCUS       {stem} {len(sequence)} bp    DNA     {topology} UNK {day}\n"
        f"DEFINITION  {stem}, pasted.\n"
        f"ACCESSION   {stem}\n"
        f"VERSION     {stem}\n"
        "KEYWORDS    .\n"
        "SOURCE      .\n"
        "  ORGANISM  .\n"
        "FEATURES             Location/Qualifiers\n"
        f"ORIGIN\n{origin}\n//\n"
    )
    return DroppedFile(f"{stem}.gb", text.encode())


__all__ = [
    "DEFAULT_NAME",
    "PastedSequence",
    "file_stem",
    "genbank_file",
    "read_pasted",
]
