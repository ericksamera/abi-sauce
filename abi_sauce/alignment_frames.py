"""Reading frames and protein effects on alignment columns.

Renderer-neutral helpers for the alignment viewer. A *sequence* here is one
character per alignment column (a read row or the consensus): a base, ``"-"``
for a gap, or ``" "`` where the sequence has no cell. Given a coding feature of
the reference, :func:`translate_in_frame` walks the feature's columns in reading
order and translates the sequence in its *own* frame: an insertion or deletion
shifts the codons off the reference's codon grid until another indel puts them
back, and translation stops at the first stop codon. The result says, codon by
codon, whether the sequence is still in the reference's frame, and names the
change to the protein the way HGVS does at the protein level (``Arg299Glyfs*4``,
``Ala295_Ala298delinsGlyHisArg``, ``Gln300*``, ``Ala175Val``).

Columns are 0-based; reference positions and codon numbers are 1-based.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from functools import lru_cache
from typing import Final, Literal

from Bio.Seq import Seq
from Bio.SeqUtils import seq3

from abi_sauce.models import SequenceFeature, SequenceRecord
from abi_sauce.sequence_viewer import translate_feature

CodonState = Literal["in", "shift", "changed", "stop", "unknown"]
OutcomeStatus = Literal[
    "same", "synonymous", "missense", "nonsense", "frameshift", "in_frame"
]

_DNA: Final[frozenset[str]] = frozenset("ACGT")
_COMPLEMENT: Final[dict[str, str]] = {"A": "T", "C": "G", "G": "C", "T": "A"}
_NO_CELL: Final[str] = " "
_UNKNOWN: Final[str] = "X"


@dataclass(frozen=True, slots=True)
class CodingFeature:
    """A reference feature that translates, with its codons' reference positions."""

    index: int
    feature: SequenceFeature
    protein: str  # one letter per codon, "*" for a stop
    codons: tuple[tuple[int, int, int], ...]  # 1-based positions, reading order

    @property
    def reference_length(self) -> int:
        """Amino acids in the reference protein, without the stop."""
        return len(self.protein.rstrip("*"))


def coding_positions(feature: SequenceFeature) -> list[int]:
    """1-based reference positions of a feature in reading order."""
    positions: list[int] = []
    for start, end in feature.parts:
        if feature.strand == -1:
            positions.extend(range(end, start, -1))
        else:
            positions.extend(range(start + 1, end + 1))
    return positions[feature.codon_start - 1 :]


def coding_features(record: SequenceRecord) -> list[CodingFeature]:
    """The record's features that translate, in record order."""
    coding: list[CodingFeature] = []
    for index, feature in enumerate(record.features):
        translation = translate_feature(record, feature)
        if translation is None:
            continue
        positions = coding_positions(feature)
        protein = str(translation["protein"])
        codons = tuple(
            (positions[3 * i], positions[3 * i + 1], positions[3 * i + 2])
            for i in range(min(len(protein), len(positions) // 3))
        )
        coding.append(CodingFeature(index, feature, protein, codons))
    return coding


def translate_codon(bases: str, *, strand: int, table: int) -> str | None:
    """One amino acid for three bases in reading order, or None if not ACGT."""
    return _translate_codon(bases, strand, table)


@lru_cache(maxsize=4096)
def _translate_codon(bases: str, strand: int, table: int) -> str | None:
    if strand == -1:
        bases = "".join(_COMPLEMENT.get(base, "N") for base in bases)
    if len(bases) != 3 or any(base not in _DNA for base in bases):
        return None
    return str(Seq(bases).translate(table=table))


def amino_acid_name(letter: str) -> str:
    """Three-letter name, with ``*`` for a stop as in ``Gln300*``."""
    return "*" if letter == "*" else seq3(letter)


@dataclass(frozen=True, slots=True)
class FrameCodon:
    """One codon of a sequence translated in its own frame."""

    first: int  # lowest column of its three bases
    last: int  # highest column
    aa: str  # "X" when a base is not A, C, G or T
    state: CodonState
    on_grid: bool  # its bases are exactly one of the reference's codons


@dataclass(frozen=True, slots=True)
class ProteinOutcome:
    """What a sequence does to a coding feature's protein, over what it covers."""

    name: str
    status: OutcomeStatus
    length: int | None  # amino acids, assuming uncovered parts match
    reference_length: int
    first_codon: int
    last_codon: int
    complete: bool  # covers the feature from codon 1 to its stop
    detail: str
    indels: tuple[tuple[int, int], ...]  # column runs of indels, reading order
    # Bases changed on the reference's codon grid, as (column, reference base,
    # base): in codons whose amino acid changed (or became a stop), or, for a
    # synonymous outcome with no indel, the silent ones.
    substitutions: tuple[tuple[int, str, str], ...] = ()


@dataclass(frozen=True, slots=True)
class FeatureFrame:
    codons: tuple[FrameCodon, ...]
    after: tuple[int, int] | None  # columns past a new stop, still in the feature
    changed: bool  # out of the reference's frame somewhere, or a new stop
    outcome: ProteinOutcome


@dataclass(frozen=True, slots=True)
class _Entry:
    column: int
    cds_index: int | None  # None for an insertion column


@dataclass(frozen=True, slots=True)
class _Base:
    column: int
    cds_index: int | None
    base: str


def _transcript(
    item: CodingFeature,
    *,
    reference: str,
    column_of: Mapping[int, int],
) -> list[_Entry] | None:
    """The feature's columns in reading order, with insertion columns inside it."""
    positions = [position for codon in item.codons for position in codon]
    columns = [column_of.get(position) for position in positions]
    if not positions or any(column is None for column in columns):
        return None
    step = -1 if item.feature.strand == -1 else 1
    entries: list[_Entry] = []
    for index, (position, column) in enumerate(zip(positions, columns, strict=True)):
        assert column is not None
        entries.append(_Entry(column, index))
        if index + 1 >= len(positions) or abs(positions[index + 1] - position) != 1:
            continue
        following = columns[index + 1]
        assert following is not None
        for between in range(column + step, following, step):
            if reference[between] == "-":
                entries.append(_Entry(between, None))
    return entries


def translate_in_frame(
    sequence: str,
    item: CodingFeature,
    *,
    reference: str,
    column_of: Mapping[int, int],
) -> FeatureFrame | None:
    """Translate ``sequence`` across ``item`` in the sequence's own frame.

    Returns None when the sequence covers no whole codon of the feature.
    """
    entries = _transcript(item, reference=reference, column_of=column_of)
    if entries is None:
        return None
    covered = [
        i for i, entry in enumerate(entries) if sequence[entry.column] != _NO_CELL
    ]
    if not covered:
        return None
    first_index, last_index = covered[0], covered[-1]
    start = next(
        (
            i
            for i in range(first_index, last_index + 1)
            if entries[i].cds_index is not None
            and entries[i].cds_index % 3 == 0  # type: ignore[operator]
        ),
        None,
    )
    if start is None:
        return None

    strand = item.feature.strand
    table = item.feature.translation_table
    protein = item.protein
    first_codon = entries[start].cds_index // 3 + 1  # type: ignore[operator]

    bases: list[_Base] = []
    indel_columns: list[int] = []
    differs = False
    for entry in entries[start : last_index + 1]:
        base = sequence[entry.column]
        if entry.cds_index is None:
            if base not in ("-", _NO_CELL):
                bases.append(_Base(entry.column, None, base))
                indel_columns.append(entry.column)
                differs = True
            continue
        if base == "-":
            indel_columns.append(entry.column)
            differs = True
            continue
        if base == _NO_CELL:
            continue
        bases.append(_Base(entry.column, entry.cds_index, base))
        if base != reference[entry.column]:
            differs = True

    codons: list[FrameCodon] = []
    observed: list[str] = []
    grid: list[int | None] = []
    changed_bases: list[tuple[int, str, str]] = []
    silent_bases: list[tuple[int, str, str]] = []
    after: tuple[int, int] | None = None
    stopped_at: int | None = None  # index into bases of the stop codon's last base
    for j in range(len(bases) // 3):
        trio = bases[3 * j : 3 * j + 3]
        aligned = (
            trio[0].cds_index is not None
            and trio[0].cds_index % 3 == 0
            and trio[1].cds_index == trio[0].cds_index + 1
            and trio[2].cds_index == trio[0].cds_index + 2
        )
        anchor = next((b.cds_index for b in trio if b.cds_index is not None), None)
        reference_aa = protein[anchor // 3] if anchor is not None else ""
        aa = translate_codon("".join(b.base for b in trio), strand=strand, table=table)
        columns = [b.column for b in trio]
        if aa is None:
            state: CodonState = "unknown"
            aa = _UNKNOWN
        elif aa == "*" and not (aligned and reference_aa == "*"):
            state = "stop"
        elif aa == reference_aa:
            state = "in" if aligned else "shift"
        else:
            state = "changed"
        codons.append(FrameCodon(min(columns), max(columns), aa, state, aligned))
        if aligned and state in ("changed", "stop", "in"):
            differing = [
                (b.column, reference[b.column], b.base)
                for b in trio
                if b.base != reference[b.column]
            ]
            (silent_bases if state == "in" else changed_bases).extend(differing)
        observed.append(aa)
        grid.append(
            trio[0].cds_index // 3 + 1 if aligned else None  # type: ignore[operator]
        )
        if aa == "*":
            stopped_at = 3 * j + 2
            break

    if not codons:
        return None

    # Indels count only up to where translation ended.
    order = {entry.column: index for index, entry in enumerate(entries)}
    end_column_index = stopped_at if stopped_at is not None else len(codons) * 3 - 1
    end_position = order[bases[end_column_index].column]
    translated_indels = [
        column for column in indel_columns if order[column] <= end_position
    ]
    inserted = sum(1 for column in translated_indels if reference[column] == "-")
    deleted = len(translated_indels) - inserted

    if codons[-1].state == "stop" and stopped_at is not None:
        remaining = [
            entry.column
            for entry in entries[end_position + 1 : last_index + 1]
            if sequence[entry.column] != _NO_CELL
        ]
        if remaining:
            after = (min(remaining), max(remaining))

    outcome = _protein_outcome(
        observed,
        protein=protein,
        first_codon=first_codon,
        net_bases=inserted - deleted,
        new_stop=codons[-1].state == "stop",
        differs=differs,
        # From codon 1 to a stop, or to the end of the feature.
        complete=first_codon == 1
        and (codons[-1].aa == "*" or last_index == len(entries) - 1),
        indels=_runs(translated_indels, order),
        grid=grid,
        changed_bases=tuple(
            changed_bases or (silent_bases if not translated_indels else [])
        ),
    )
    return FeatureFrame(
        codons=tuple(codons),
        after=after,
        # Off the reference's codon grid anywhere, or a new stop: a frame lane
        # is worth drawing. Substitutions alone keep every codon on the grid.
        changed=any(not codon.on_grid or codon.state == "stop" for codon in codons),
        outcome=outcome,
    )


def _runs(
    columns: Sequence[int], order: Mapping[int, int]
) -> tuple[tuple[int, int], ...]:
    """Group indel columns that are next to each other in reading order."""
    if not columns:
        return ()
    ordered = sorted(columns, key=lambda column: order[column])
    runs: list[list[int]] = [[ordered[0]]]
    for column in ordered[1:]:
        if order[column] == order[runs[-1][-1]] + 1:
            runs[-1].append(column)
        else:
            runs.append([column])
    return tuple((min(run), max(run)) for run in runs)


def _same(observed: str, expected: str) -> bool:
    return observed == expected or _UNKNOWN in (observed, expected)


def _span_name(residues: str, first: int) -> str:
    if len(residues) == 1:
        return f"{amino_acid_name(residues)}{first}"
    return (
        f"{amino_acid_name(residues[0])}{first}_"
        f"{amino_acid_name(residues[-1])}{first + len(residues) - 1}"
    )


def _three(residues: Sequence[str]) -> str:
    return "".join(amino_acid_name(residue) for residue in residues)


def _protein_outcome(
    observed: Sequence[str],
    *,
    protein: str,
    first_codon: int,
    net_bases: int,
    new_stop: bool,
    differs: bool,
    complete: bool,
    indels: tuple[tuple[int, int], ...],
    grid: Sequence[int | None],
    changed_bases: tuple[tuple[int, str, str], ...] = (),
) -> ProteinOutcome:
    """Name what ``observed`` does to ``protein``.

    ``grid`` gives, for each observed codon, the reference codon number whose
    three bases it is exactly, or None when it is off the reference's grid.
    """
    reference = protein[first_codon - 1 :]
    reference_length = len(protein.rstrip("*"))
    n = len(observed)
    last_codon = first_codon + n - 1

    def outcome(
        name: str, status: OutcomeStatus, length: int | None, detail: str
    ) -> ProteinOutcome:
        return ProteinOutcome(
            name=name,
            status=status,
            length=length,
            reference_length=reference_length,
            first_codon=first_codon,
            last_codon=last_codon,
            complete=complete,
            detail=detail,
            indels=indels,
            substitutions=changed_bases,
        )

    first_change = next(
        (
            k
            for k in range(n)
            if k >= len(reference) or not _same(observed[k], reference[k])
        ),
        None,
    )
    if first_change is None and net_bases == 0:
        if differs:
            return outcome("Synonymous", "synonymous", reference_length, "same protein")
        return outcome("No change", "same", reference_length, "same as the reference")

    stop = next((k for k, aa in enumerate(observed) if aa == "*"), None)

    # The longest runs of on-grid codons, one reference codon after another, at
    # each end: what lies between them is what the indels changed, and a change
    # outside it is a substitution of its own (a miscall far from the site must
    # not stretch the name across the whole read).
    left = -1
    while left + 1 < n:
        here = grid[left + 1]
        if here is None or (left >= 0 and here != (grid[left] or 0) + 1):
            break
        left += 1
    right = n
    while right - 1 > left:
        here = grid[right - 1]
        if here is None or (right < n and here != (grid[right] or 0) - 1):
            break
        right -= 1

    def substitutions(indices: Sequence[int]) -> list[str]:
        changes = []
        for k in indices:
            codon = grid[k]
            if codon is None or codon > len(protein):
                continue
            if not _same(observed[k], protein[codon - 1]):
                changes.append(
                    f"{amino_acid_name(protein[codon - 1])}{codon}"
                    f"{amino_acid_name(observed[k])}"
                )
        return changes

    def joined(before: list[str], change: str, after: list[str]) -> str:
        others = len(before) + len(after)
        if others > 3:
            return f"{change}, +{others} other changes"
        return ", ".join([*before, change, *after])

    if net_bases % 3:
        i = next(
            (
                k
                for k in range(left + 1, n)
                if k >= len(reference) or not _same(observed[k], reference[k])
            ),
            n - 1,
        )
        position = first_codon + i
        before = f"{amino_acid_name(reference[i - 1])}{position - 1}" if i > 0 else None
        if observed[i] == "*":
            shift = f"{amino_acid_name(reference[i])}{position}*"
        else:
            stop_text = f"*{stop - i + 1}" if stop is not None else "*?"
            shift = (
                f"{amino_acid_name(reference[i])}{position}"
                f"{amino_acid_name(observed[i])}fs{stop_text}"
            )
        if stop is not None:
            detail = (
                f"out of frame after {before}, stop at codon {first_codon + stop}"
                if before
                else f"out of frame, stop at codon {first_codon + stop}"
            )
            length: int | None = first_codon + stop - 1
        else:
            detail = "out of frame to the end of the read"
            length = None
        name = joined(substitutions(range(i)), shift, [])
        return outcome(name, "frameshift", length, detail)

    codon_change = net_bases // 3
    i = first_change if first_change is not None else n
    if codon_change == 0 and not indels:
        changes = []
        for k in range(i, n):
            if k < len(reference) and not _same(observed[k], reference[k]):
                changes.append(
                    f"{amino_acid_name(reference[k])}{first_codon + k}"
                    f"{amino_acid_name(observed[k])}"
                )
        nonsense = new_stop
        length = (
            first_codon + stop - 1
            if nonsense and stop is not None
            else (reference_length)
        )
        shown = changes[:3] + (
            [f"+{len(changes) - 3} more"] if len(changes) > 3 else []
        )
        return outcome(
            ", ".join(shown) or "Synonymous",
            "nonsense" if nonsense else "missense" if changes else "synonymous",
            length,
            (
                f"stop at codon {first_codon + stop}"
                if nonsense and stop is not None
                else f"{len(changes)} amino acid{'' if len(changes) == 1 else 's'}"
                " changed"
            ),
        )

    # In frame overall, with insertions or deletions: one changed block, with
    # the reference's codons matching on both sides of it.
    resume_codon = grid[right] if right < n else None
    if resume_codon is not None:
        lost_from = (grid[left] or 0) if left >= 0 else first_codon - 1
        lost = protein[lost_from : resume_codon - 1]
        gained = list(observed[left + 1 : right])
        while lost and gained and _same(gained[0], lost[0]):
            lost, gained = lost[1:], gained[1:]
            lost_from += 1
        while lost and gained and _same(gained[-1], lost[-1]):
            lost, gained = lost[:-1], gained[:-1]
        position = lost_from + 1
        before_block = substitutions(range(left + 1))
        after_block = substitutions(range(right, n))
        resume_text = (
            f"{amino_acid_name(protein[resume_codon - 1])}{resume_codon}"
            if resume_codon <= len(protein)
            else None
        )
    else:
        # The changed stretch runs to the end of what was translated.
        i = next(
            (
                k
                for k in range(left + 1, n)
                if k >= len(reference) or not _same(observed[k], reference[k])
            ),
            n,
        )
        reference_end = n - codon_change
        tail = 0
        while (
            tail < n - i
            and reference_end - 1 - tail >= i
            and reference_end - 1 - tail < len(reference)
            and _same(observed[n - 1 - tail], reference[reference_end - 1 - tail])
        ):
            tail += 1
        lost = reference[i : reference_end - tail]
        gained = list(observed[i : n - tail])
        position = first_codon + i
        before_block = substitutions(range(i))
        after_block = []
        resume = reference_end - tail
        resume_text = (
            f"{amino_acid_name(reference[resume])}{first_codon + resume}"
            if resume < len(reference)
            else None
        )
    if not gained and not lost:
        block = "Synonymous"
    elif not gained:
        block = f"{_span_name(lost, position)}del"
    elif not lost:
        block = (
            f"{amino_acid_name(protein[position - 2])}{position - 1}_"
            f"{amino_acid_name(protein[position - 1])}{position}ins{_three(gained)}"
            if 1 < position <= len(protein)
            else f"ins{_three(gained)}"
        )
    else:
        block = f"{_span_name(lost, position)}delins{_three(gained)}"
    name = joined(before_block, block, after_block)
    shifted_between = any((run[1] - run[0] + 1) % 3 for run in indels)
    if new_stop and stop is not None:
        length = first_codon + stop - 1
        detail = f"stop at codon {first_codon + stop}"
    else:
        length = reference_length + codon_change
        if shifted_between and resume_text is not None:
            detail = f"the indels cancel out: back in frame from {resume_text}"
        else:
            detail = "in frame"
    return outcome(name, "in_frame", length, detail)


__all__ = [
    "CodingFeature",
    "FeatureFrame",
    "FrameCodon",
    "ProteinOutcome",
    "amino_acid_name",
    "coding_features",
    "coding_positions",
    "translate_codon",
    "translate_in_frame",
]
