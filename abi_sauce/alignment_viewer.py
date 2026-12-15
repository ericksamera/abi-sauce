"""Data for the Alignments page's alignment viewer (st.components.v2).

Renderer-neutral. The three alignment engines (pairwise, one read vs a
reference, many reads vs a reference) are first turned into one
``AlignmentGrid``: a row of reference bases (when there is a reference), a
consensus row and one row of cells per read, all on the same alignment columns.
The payload adds:

- per-read trace samples resampled onto the columns, so the browser can draw a
  small electropherogram above each read without the raw trace;
- disagreements: runs of columns where a read differs from the reference (or,
  in a pairwise alignment, from the other read), each called a variant, a read
  error, ambiguous, split (reads hold different alleles, each in clean bases),
  a difference (one read only) or a conflict (pairwise); an insertion or
  deletion inside a repeat carries the run it could slide along;
- the reference's features (from a loaded GenBank or ApE record with the same
  sequence) on columns, with codons for coding features;
- reading frames: where an indel or a new stop moves a coding feature off the
  reference's codon grid, the consensus (when every read makes the same
  protein) or each read (when they don't) translated in its own frame, and the
  protein each read makes, named as HGVS does (see ``alignment_frames``).
  Read errors are put right from the consensus before a read is translated;
- samples and their alleles: reads that share a sample name (the ABI file's
  sample name) are one sample, and at each site (a disagreement, widened to
  whole codons in a coding feature) every sample's allele is given from its
  own reads: bases, codon and amino acid, quality, strands, or that its reads
  disagree or don't reach the site. Unlike the consensus, this does not assume
  that every read comes from the same DNA.

Columns and rows are 0-based in the payload; reference positions are 1-based.
"""

from __future__ import annotations

import base64
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from itertools import pairwise
from pathlib import Path
from typing import Any, Final, Literal, cast

import numpy as np
from Bio.Seq import Seq

from abi_sauce.alignment_frames import (
    CodingFeature,
    FeatureFrame,
    ProteinOutcome,
    amino_acid_name,
    coding_features,
    translate_codon,
    translate_in_frame,
)
from abi_sauce.assembly_planning import guess_samples
from abi_sauce.assembly_trace import AssemblyTraceRowSource
from abi_sauce.assembly_types import AssemblyResult, MultiAssemblyResult
from abi_sauce.circular import wrapped_position
from abi_sauce.consensus_calling import MIXED_CODES, UNKNOWN_QUALITY
from abi_sauce.models import SequenceRecord, is_sequence_only
from abi_sauce.read_navigation import ReadStrand, strand_window
from abi_sauce.reference_alignment_types import (
    AlignmentResult,
    ReferenceMultiAlignmentResult,
)
from abi_sauce.sample_tree import TreeInput, TreeRow, build_sample_tree, tree_payload
from abi_sauce.sequence_viewer import feature_colour
from abi_sauce.services.alignment_compute import ComputedAlignment
from abi_sauce.services.assembly_compute import ComputedAssembly
from abi_sauce.trace_coordinates import oriented_trim_interval
from abi_sauce.trace_viewer import display_trim_windows
from abi_sauce.trimming import TrimResult

ALIGNMENT_VIEWER_PAYLOAD_VERSION: Final[int] = 12
TRACE_SAMPLES_PER_COLUMN: Final[int] = 10
LOW_QUALITY: Final[int] = 20
# One read at this quality (or two at LOW_QUALITY) is enough to count an allele
# as real when reads disagree with each other ("split").
HIGH_QUALITY: Final[int] = 30
# Trace samples are stored as 0..255, where 255 is TRACE_HEADROOM times the
# row's typical (95th percentile) called peak, so tall peaks are not clipped.
TRACE_HEADROOM: Final[float] = 1.25

AlignmentKind = Literal[
    "pairwise", "assembly", "msa", "reference_single", "reference_multi"
]
DisagreementKind = Literal[
    "variant",
    "unconfirmed",
    "read_error",
    "ambiguous",
    "split",
    "difference",
    "conflict",
    # Assemblies, judged from the consensus votes (AlignmentGrid.
    # disagreement_min_quality): stepped through...
    "unresolved",  # the consensus is N
    "mixed",  # the consensus is a mixed base (R, Y...)
    "possible_mixed",  # against, and the other base is on both strands
    "against",  # the voting reads against add up to the threshold or more
    # ...and only counted:
    "outvoted",  # the voting reads against add up to less
    "no_vote",  # only N or mixed-base calls differ
    "weak",  # a reference alignment: only calls below the threshold differ
]
# Disagreements the viewer counts but doesn't step through, once judged
# (AlignmentGrid.disagreement_min_quality).
SKIPPED_DISAGREEMENT_KINDS: Final[frozenset[str]] = frozenset(
    {"outvoted", "no_vote", "weak"}
)
# Reference kinds where the reads that differ are read errors: the consensus
# agrees with the reference there.
_READ_ERROR_KINDS: Final[frozenset[str]] = frozenset(
    {"read_error", "outvoted", "no_vote"}
)
FrameMode = Literal["none", "consensus", "reads"]

_NO_CELL: Final[str] = " "
# Calls that vote in an assembly's consensus (abi_sauce.consensus_calling).
_VOTING_CALLS: Final[frozenset[str]] = frozenset("ACGT-")
_READ_STRANDS: Final[tuple[str, ...]] = ("forward", "reverse_complement")
_STATE_CODES: Final[dict[str, str]] = {
    "in": "i",
    "shift": "s",
    "changed": "c",
    "stop": "x",
    "unknown": "u",
}
_SUBSCRIPT: Final[dict[int, int]] = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")


@dataclass(frozen=True, slots=True)
class AlignmentGridRow:
    """One read on the alignment columns.

    ``bases`` holds one character per column: a base, ``"-"`` for a gap inside
    the read, or ``" "`` outside the read.
    """

    name: str
    source_filename: str
    strand: str
    bases: str
    qualities: tuple[int | None, ...]
    query_indices: tuple[int | None, ...]

    @property
    def span(self) -> tuple[int, int] | None:
        covered = [index for index, base in enumerate(self.bases) if base != _NO_CELL]
        return (covered[0], covered[-1]) if covered else None


@dataclass(frozen=True, slots=True)
class AlignmentGrid:
    """Any alignment result as columns of reference, consensus and read cells.

    ``reference`` is None for a pairwise alignment; otherwise it has one
    character per column, ``"-"`` where reads have bases the reference lacks.
    ``consensus`` has ``" "`` where no read covers the column.
    """

    kind: AlignmentKind
    reference_name: str | None
    reference: str | None
    reference_start: int
    consensus: str
    rows: tuple[AlignmentGridRow, ...]
    # An assembly's consensus quality per column (abi_sauce.consensus_calling).
    consensus_qualities: tuple[int | None, ...] | None = None
    # An assembly's kept consensus once its ends are trimmed: first and last
    # columns. Disagreements outside it are only counted.
    kept_columns: tuple[int, int] | None = None
    # The rule for which disagreements are worth a look: the voting reads
    # against the consensus (an assembly) or the reference must add up to this
    # quality. None: no judging; every column where reads differ from each
    # other is a "conflict", and from a reference, as before.
    disagreement_min_quality: int | None = None
    # Reads, on both strands, that make a disagreement a possible mixed base.
    mixed_min_reads: int = 2
    # A circular reference's length (abi_sauce.circular): reference positions
    # count on from ``reference_start`` and round past this to 1.
    circular_length: int | None = None

    @property
    def length(self) -> int:
        return len(self.consensus)

    def reference_bounds(self) -> tuple[int, int] | None:
        """First and last column holding a reference base."""
        columns = [
            index for index, base in enumerate(self.reference or "") if base != "-"
        ]
        return (columns[0], columns[-1]) if columns else None

    def reference_positions(self) -> list[int | None]:
        """1-based reference position of each column (None for insertions)."""
        positions: list[int | None] = []
        position = self.reference_start - 1
        for base in self.reference or "":
            if base == "-":
                positions.append(None)
            else:
                position += 1
                positions.append(wrapped_position(position, self.circular_length))
        return positions

    def reference_index(self, position: int) -> int:
        """Where a reference position is in the reference as shown (0-based,
        gaps left out)."""
        index = position - self.reference_start
        return index % self.circular_length if self.circular_length else index

    def reference_position_at(self, index: int) -> int:
        """The reference position of the 0-based base ``index`` as shown."""
        return wrapped_position(self.reference_start + index, self.circular_length)


# ---- building grids ------------------------------------------------------------


def _row_from_cells(
    *,
    name: str,
    source_filename: str,
    strand: str,
    cells: Sequence[tuple[str, int | None, int | None]],
) -> AlignmentGridRow:
    """Build a row from (base, quality, query index) cells; ends outside the read."""
    bases = [base if base else "-" for base, _quality, _index in cells]
    covered = [index for index, base in enumerate(bases) if base != "-"]
    first, last = (covered[0], covered[-1]) if covered else (0, -1)
    bases = [
        base if first <= index <= last else _NO_CELL for index, base in enumerate(bases)
    ]
    return AlignmentGridRow(
        name=name,
        source_filename=source_filename,
        strand=strand,
        bases="".join(bases),
        qualities=tuple(
            quality if first <= index <= last and bases[index] != "-" else None
            for index, (_base, quality, _query_index) in enumerate(cells)
        ),
        query_indices=tuple(
            query_index if first <= index <= last and bases[index] != "-" else None
            for index, (_base, _quality, query_index) in enumerate(cells)
        ),
    )


def _consensus_from_rows(
    consensus: Sequence[str],
    rows: Sequence[AlignmentGridRow],
) -> str:
    """Blank the consensus where no read covers the column."""
    covered = [
        any(row.bases[index] != _NO_CELL for row in rows)
        for index in range(len(consensus))
    ]
    return "".join(
        (base or "-") if covered[index] else _NO_CELL
        for index, base in enumerate(consensus)
    )


def grid_from_reference_multi(result: ReferenceMultiAlignmentResult) -> AlignmentGrid:
    members = {member.member_index: member for member in result.members}
    rows = tuple(
        _row_from_cells(
            name=members[member_index].display_name,
            source_filename=members[member_index].source_filename,
            strand=members[member_index].chosen_strand,
            cells=[
                (
                    "-" if cell.is_gap else cell.base,
                    cell.qscore,
                    cell.query_index,
                )
                for cell in (column.member_cells[position] for column in result.columns)
            ],
        )
        for position, member_index in enumerate(result.included_member_indices)
    )
    return AlignmentGrid(
        kind="reference_multi",
        reference_name=result.reference_name,
        reference="".join(
            "-" if column.anchor_kind == "insertion" else column.ref_base
            for column in result.columns
        ),
        reference_start=_first_reference_position(
            column.ref_pos for column in result.columns
        ),
        consensus=_consensus_from_rows(
            [column.consensus_base for column in result.columns], rows
        ),
        rows=rows,
        circular_length=len(result.reference_sequence) if result.circular else None,
    )


def grid_from_reference_single(
    result: AlignmentResult,
    *,
    source_filename: str,
) -> AlignmentGrid:
    row = _row_from_cells(
        name=result.sample_name,
        source_filename=source_filename,
        strand=result.strand,
        cells=[
            (column.query_base, column.qscore, column.query_index)
            for column in result.columns
        ],
    )
    return AlignmentGrid(
        kind="reference_single",
        reference_name=result.reference_name,
        reference="".join(column.ref_base or "-" for column in result.columns),
        reference_start=_first_reference_position(
            column.ref_pos for column in result.columns
        ),
        # One read: where it has a base, the read is the consensus.
        consensus=_consensus_from_rows(
            [column.query_base for column in result.columns], (row,)
        ),
        rows=(row,),
        circular_length=(
            sum(column.ref_index is not None for column in result.columns)
            if result.circular
            else None
        ),
    )


def grid_from_pairwise(result: AssemblyResult) -> AlignmentGrid:
    rows = (
        _row_from_cells(
            name=result.left_display_name,
            source_filename=result.left_source_filename,
            strand="forward",
            cells=[
                (column.left_base, column.left_quality, column.left_query_index)
                for column in result.columns
            ],
        ),
        _row_from_cells(
            name=result.right_display_name,
            source_filename=result.right_source_filename,
            strand=result.chosen_right_orientation,
            cells=[
                (column.right_base, column.right_quality, column.right_query_index)
                for column in result.columns
            ],
        ),
    )
    return AlignmentGrid(
        kind="pairwise",
        reference_name=None,
        reference=None,
        reference_start=1,
        consensus=_consensus_from_rows(
            [column.consensus_base for column in result.columns], rows
        ),
        rows=rows,
        consensus_qualities=tuple(
            column.consensus_quality for column in result.columns
        ),
    )


def grid_from_multi_assembly(result: MultiAssemblyResult) -> AlignmentGrid:
    """A multi-read assembly: its included reads on the assembly's columns."""
    members = {member.member_index: member for member in result.members}
    rows = tuple(
        _row_from_cells(
            name=members[member_index].display_name,
            source_filename=members[member_index].source_filename,
            strand=members[member_index].chosen_orientation,
            cells=[
                ("-" if cell.is_gap else cell.base, cell.quality, cell.query_index)
                for cell in (column.member_cells[position] for column in result.columns)
            ],
        )
        for position, member_index in enumerate(result.included_member_indices)
    )
    return AlignmentGrid(
        kind="assembly",
        reference_name=None,
        reference=None,
        reference_start=1,
        consensus=_consensus_from_rows(
            [column.consensus_base for column in result.columns], rows
        ),
        rows=rows,
        consensus_qualities=tuple(
            column.consensus_quality for column in result.columns
        ),
    )


_GRID_COMPLEMENT: Final[dict[int, int]] = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def reverse_complement_grid(
    grid: AlignmentGrid, *, kept_lengths: Mapping[str, int]
) -> AlignmentGrid:
    """A grid with no reference, reverse-complemented: columns run the other
    way, bases are complemented and each read is on its other strand.

    ``kept_lengths`` gives each read's kept length: a row's query index counts
    bases of the kept read on its strand, so on the other strand it is counted
    from the other end.
    """
    if grid.reference is not None:
        raise ValueError("only a grid without a reference can be flipped")

    def flipped_row(row: AlignmentGridRow) -> AlignmentGridRow:
        length = kept_lengths.get(row.source_filename, 0)
        return AlignmentGridRow(
            name=row.name,
            source_filename=row.source_filename,
            strand=(
                "forward"
                if row.strand == "reverse_complement"
                else "reverse_complement"
            ),
            bases=row.bases.translate(_GRID_COMPLEMENT)[::-1],
            qualities=tuple(reversed(row.qualities)),
            query_indices=tuple(
                None if index is None else length - 1 - index
                for index in reversed(row.query_indices)
            ),
        )

    last_column = grid.length - 1
    return replace(
        grid,
        consensus=grid.consensus.translate(_GRID_COMPLEMENT)[::-1],
        rows=tuple(flipped_row(row) for row in grid.rows),
        consensus_qualities=(
            None
            if grid.consensus_qualities is None
            else tuple(reversed(grid.consensus_qualities))
        ),
        kept_columns=(
            None
            if grid.kept_columns is None
            else (
                last_column - grid.kept_columns[1],
                last_column - grid.kept_columns[0],
            )
        ),
    )


def with_kept_consensus(
    grid: AlignmentGrid, kept: tuple[int, int] | None
) -> AlignmentGrid:
    """``grid`` with its kept consensus marked, from ``[start, end)`` in the
    consensus's bases (as the assembly's consensus sequence counts them)."""
    if kept is None:
        return grid
    columns = [
        column
        for column, base in enumerate(grid.consensus)
        if base not in (_NO_CELL, "-")
    ]
    start, end = kept
    if not 0 <= start < end <= len(columns):
        return grid
    return replace(grid, kept_columns=(columns[start], columns[end - 1]))


def trimmed_disagreement_count(grid: AlignmentGrid) -> int:
    """Disagreements wholly outside ``grid``'s kept consensus."""
    if grid.kept_columns is None:
        return 0
    keep_from, keep_to = grid.kept_columns
    return sum(
        1
        for item in find_disagreements(grid)
        if item.end < keep_from or item.start > keep_to
    )


def crop_to_kept(grid: AlignmentGrid) -> tuple[AlignmentGrid, int]:
    """``grid`` cut to its kept consensus, and how many consensus bases lie
    before it (positions count the whole consensus). Nothing is left to mark
    as trimmed in it."""
    if grid.kept_columns is None:
        return grid, 0
    first, last = grid.kept_columns
    offset = sum(1 for base in grid.consensus[:first] if base not in (_NO_CELL, "-"))

    def cut(row: AlignmentGridRow) -> AlignmentGridRow:
        return replace(
            row,
            bases=row.bases[first : last + 1],
            qualities=row.qualities[first : last + 1],
            query_indices=row.query_indices[first : last + 1],
        )

    return (
        replace(
            grid,
            consensus=grid.consensus[first : last + 1],
            rows=tuple(cut(row) for row in grid.rows),
            consensus_qualities=(
                None
                if grid.consensus_qualities is None
                else grid.consensus_qualities[first : last + 1]
            ),
            kept_columns=None,
        ),
        offset,
    )


def grid_for_computed_assembly(computed: ComputedAssembly) -> AlignmentGrid | None:
    """The grid of a saved assembly's result, rejected ones included, if any."""
    result = computed.result
    if isinstance(result, MultiAssemblyResult) and result.columns:
        return grid_from_multi_assembly(result)
    if isinstance(result, AssemblyResult) and result.columns:
        return grid_from_pairwise(result)
    return None


def grid_for_computed_alignment(computed: ComputedAlignment) -> AlignmentGrid | None:
    """The grid of whichever result a saved alignment produced, if any."""
    if computed.reference_multi_alignment is not None:
        return grid_from_reference_multi(computed.reference_multi_alignment.result)
    if computed.reference_alignment is not None:
        return grid_from_reference_single(
            computed.reference_alignment.alignment_result,
            source_filename=computed.reference_alignment.source_filename,
        )
    assembly = computed.assembly
    if assembly is not None and isinstance(assembly.result, AssemblyResult):
        return grid_from_pairwise(assembly.result)
    if (
        assembly is not None
        and isinstance(assembly.result, MultiAssemblyResult)
        and assembly.result.columns
    ):
        # Reads aligned with each other, no reference: judged like an assembly.
        return replace(grid_from_multi_assembly(assembly.result), kind="msa")
    return None


def _first_reference_position(positions: Any) -> int:
    for position in positions:
        if position is not None:
            return int(position)
    return 1


# ---- disagreements ---------------------------------------------------------------


@dataclass(frozen=True, slots=True)
class Disagreement:
    """A run of columns where reads disagree with the reference or each other."""

    start: int
    end: int
    kind: DisagreementKind
    rows: tuple[int, ...]


def _column_disagreement(
    grid: AlignmentGrid,
    column: int,
    bounds: tuple[int, int] | None,
) -> tuple[DisagreementKind, tuple[int, ...]] | None:
    covering = [
        index for index, row in enumerate(grid.rows) if row.bases[column] != _NO_CELL
    ]
    if not covering:
        return None
    consensus = grid.consensus[column]

    if grid.reference is None:
        bases = {grid.rows[index].bases[column] for index in covering}
        if len(covering) < 2 or len(bases) < 2:
            return None
        differing = tuple(
            index for index in covering if grid.rows[index].bases[column] != consensus
        )
        if grid.disagreement_min_quality is None:
            return "conflict", differing or tuple(covering)
        return (
            _assembly_disagreement(grid, column, covering).kind,
            differing or tuple(covering),
        )

    if bounds is None or not bounds[0] <= column <= bounds[1]:
        # Read ends hanging past either end of the reference.
        return None
    reference = grid.reference[column]
    differing = tuple(
        index for index in covering if grid.rows[index].bases[column] != reference
    )
    if not differing:
        return None
    kind: DisagreementKind
    if grid.kind == "reference_single":
        kind = "difference"
    elif _is_split(grid, column, covering):
        kind = "split"
    elif consensus in ("N", _NO_CELL):
        kind = "ambiguous"
    elif consensus != reference:
        supporting = sum(
            1 for index in covering if grid.rows[index].bases[column] == consensus
        )
        kind = "variant" if supporting >= 2 else "unconfirmed"
    else:
        kind = "read_error"
    if grid.disagreement_min_quality is not None:
        kind = _judged_reference_kind(grid, column, kind, differing)
    return kind, differing


@dataclass(frozen=True, slots=True)
class _ReferenceVotes:
    weight: int  # the voting reads that differ from the reference, summed
    mixed: tuple[str, int] | None  # the best mixed-base call and its quality


def _reference_votes(
    grid: AlignmentGrid, column: int, differing: Sequence[int]
) -> _ReferenceVotes:
    weight = 0
    mixed: tuple[str, int] | None = None
    for index in differing:
        row = grid.rows[index]
        base = row.bases[column]
        quality = _call_quality(row, column)
        quality = UNKNOWN_QUALITY if quality is None else quality
        if base in _VOTING_CALLS:
            weight += quality
        elif base in MIXED_CODES and (mixed is None or quality > mixed[1]):
            mixed = (base, quality)
    return _ReferenceVotes(weight, mixed)


def _judged_reference_kind(
    grid: AlignmentGrid,
    column: int,
    kind: DisagreementKind,
    differing: Sequence[int],
) -> DisagreementKind:
    """Whether a difference from the reference is worth a look.

    Variants, splits and N are always worth a look. Otherwise the reads that
    differ from the reference must add up to the threshold: one good read, or
    a few fair ones. A mixed-base call that good is a possible mixed base.
    """
    if kind in ("variant", "split", "ambiguous"):
        return kind
    threshold = grid.disagreement_min_quality or 0
    votes = _reference_votes(grid, column, differing)
    if votes.weight >= threshold and votes.weight > 0:
        return kind
    if votes.mixed is not None and votes.mixed[1] >= threshold:
        return "possible_mixed"
    if votes.weight == 0:
        return "no_vote"
    return "outvoted" if kind == "read_error" else "weak"


@dataclass(frozen=True, slots=True)
class _AssemblyCall:
    kind: DisagreementKind
    weight: int  # the voting reads against the consensus, summed
    other: str  # the leading base against it ("" if none)
    other_reads: int


def _assembly_disagreement(
    grid: AlignmentGrid, column: int, covering: Sequence[int]
) -> _AssemblyCall:
    """How much an assembly column's disagreement matters, from its votes."""
    consensus = grid.consensus[column]
    against: dict[str, list[tuple[int, int]]] = {}
    for index in covering:
        row = grid.rows[index]
        base = row.bases[column]
        if base == consensus or base not in _VOTING_CALLS:
            continue
        quality = _call_quality(row, column)
        against.setdefault(base, []).append(
            (index, UNKNOWN_QUALITY if quality is None else quality)
        )
    weight = sum(quality for votes in against.values() for _, quality in votes)
    other = max(against, key=lambda base: sum(q for _, q in against[base]), default="")
    other_rows = [index for index, _ in against.get(other, [])]
    threshold = grid.disagreement_min_quality or 0

    def call(kind: DisagreementKind) -> _AssemblyCall:
        return _AssemblyCall(kind, weight, other, len(other_rows))

    if consensus in MIXED_CODES:
        return call("mixed")
    if consensus == "N":
        return call("unresolved")
    if weight >= threshold and against:
        strands = {grid.rows[index].strand for index in other_rows}
        if (
            other != "-"
            and len(other_rows) >= grid.mixed_min_reads
            and len(strands) >= 2
        ):
            return call("possible_mixed")
        return call("against")
    return call("outvoted" if against else "no_vote")


def _reference_why(grid: AlignmentGrid, item: Disagreement) -> str | None:
    """One line on why a difference from the reference is (or isn't) listed."""
    threshold = grid.disagreement_min_quality
    votes = _reference_votes(grid, item.start, item.rows)
    if item.kind == "read_error":
        return (
            f"The reads against the reference add up to Q{votes.weight}, though "
            "the consensus agrees with it: worth a look at the read"
        )
    if item.kind == "unconfirmed":
        return f"One read differs from the reference, at Q{votes.weight}"
    if item.kind == "difference":
        return f"The read differs from the reference at Q{votes.weight}"
    if item.kind == "possible_mixed" and votes.mixed is not None:
        code, quality = votes.mixed
        return (
            f"A mixed-base call, {code} ({' or '.join(MIXED_CODES[code])}), at "
            f"Q{quality}: possibly two templates"
        )
    if item.kind == "weak":
        return (
            f"Only weak calls differ from the reference: Q{votes.weight}, "
            f"below Q{threshold}"
        )
    if item.kind == "outvoted":
        return (
            f"Outvoted: the reads against the reference add up to only "
            f"Q{votes.weight}, below Q{threshold}, and the consensus agrees with it"
        )
    if item.kind == "no_vote":
        return "Only N or mixed-base calls differ, and they don't vote"
    return None


def _disagreement_why(grid: AlignmentGrid, item: Disagreement) -> str | None:
    """One line on why a disagreement is (or isn't) worth a look."""
    if grid.disagreement_min_quality is None:
        return None
    if grid.reference is not None:
        return _reference_why(grid, item)
    column = item.start
    covering = [
        index for index, row in enumerate(grid.rows) if row.bases[column] != _NO_CELL
    ]
    found = _assembly_disagreement(grid, column, covering)
    threshold = grid.disagreement_min_quality
    other = "a gap" if found.other == "-" else found.other
    consensus_quality = (
        None if grid.consensus_qualities is None else grid.consensus_qualities[column]
    )
    if item.kind == "mixed":
        code = grid.consensus[column]
        return (
            f"The reads hold both {' and '.join(MIXED_CODES[code])}: "
            f"the consensus calls {code}"
        )
    if item.kind == "unresolved":
        lead = "" if consensus_quality is None else f" by only Q{consensus_quality}"
        return f"No base leads{lead}: the consensus says N"
    if item.kind == "possible_mixed":
        return (
            f"The reads against add up to Q{found.weight}, and {other} is in "
            f"{found.other_reads} reads on both strands: possibly a mixed base"
        )
    if item.kind == "against":
        return (
            f"The reads against the consensus add up to Q{found.weight} "
            f"(Q{threshold} or more is worth a look)"
        )
    if item.kind == "outvoted":
        return (
            f"Outvoted: the reads against add up to only Q{found.weight}, "
            f"below Q{threshold}"
        )
    if item.kind == "no_vote":
        return "Only N or mixed-base calls differ, and they don't vote"
    return None


def _call_quality(row: AlignmentGridRow, column: int) -> int | None:
    """A base's quality; for a gap, the lower of the bases either side."""
    if row.bases[column] != "-":
        return row.qualities[column]
    flanks: list[int] = []
    for step in (-1, 1):
        index = column + step
        while 0 <= index < len(row.bases) and row.bases[index] == "-":
            index += step
        if not 0 <= index < len(row.bases) or row.bases[index] == _NO_CELL:
            return None
        quality = row.qualities[index]
        if quality is None:
            return None
        flanks.append(quality)
    return min(flanks)


def _is_split(grid: AlignmentGrid, column: int, covering: Sequence[int]) -> bool:
    """Do two or more alleles here each stand on clean calls?"""
    qualities_by_allele: dict[str, list[int]] = {}
    for index in covering:
        row = grid.rows[index]
        quality = _call_quality(row, column)
        qualities_by_allele.setdefault(row.bases[column], []).append(
            -1 if quality is None else quality
        )
    # Judged alignments don't count mixed-base calls as alleles: they don't vote.
    judged = grid.disagreement_min_quality is not None
    clean = [
        allele
        for allele, qualities in qualities_by_allele.items()
        if allele != "N"
        and not (judged and allele in MIXED_CODES)
        and (
            any(quality >= HIGH_QUALITY for quality in qualities)
            or sum(quality >= LOW_QUALITY for quality in qualities) >= 2
        )
    ]
    return len(clean) >= 2


def find_disagreements(grid: AlignmentGrid) -> list[Disagreement]:
    """Runs of neighbouring columns with the same call and the same reads."""
    found: list[Disagreement] = []
    bounds = grid.reference_bounds()
    for column in range(grid.length):
        call = _column_disagreement(grid, column, bounds)
        if call is None:
            continue
        kind, rows = call
        previous = found[-1] if found else None
        if (
            previous is not None
            and previous.end == column - 1
            and previous.kind == kind
            and previous.rows == rows
        ):
            found[-1] = Disagreement(previous.start, column, kind, rows)
        else:
            found.append(Disagreement(column, column, kind, rows))
    return found


# ---- features and codons -----------------------------------------------------------


def reference_record_for(
    reference_sequence: str,
    records: Mapping[str, SequenceRecord],
) -> SequenceRecord | None:
    """The loaded FASTA/GenBank record with exactly this sequence, if any."""
    wanted = reference_sequence.upper()
    for record in records.values():
        if is_sequence_only(record) and record.sequence.upper() == wanted:
            return record
    return None


def _consensus_codon(
    codon: tuple[int, int, int],
    *,
    consensus_by_position: Mapping[int, str],
) -> str:
    return "".join(consensus_by_position.get(position, "?") for position in codon)


# ---- traces -----------------------------------------------------------------------


def _row_trace(
    row: AlignmentGridRow,
    row_source: AssemblyTraceRowSource | None,
) -> dict[str, Any] | None:
    """Trace samples for each column of the read, scaled to 0..255."""
    span = row.span
    if row_source is None or not row_source.channels or span is None:
        return None
    spans = row_source.base_spans_by_full_index or {}
    first, last = span
    columns: list[int] = []
    lefts: list[float] = []
    rights: list[float] = []
    for column in range(first, last + 1):
        query_index = row.query_indices[column]
        if query_index is None:
            continue
        base_span = spans.get(row_source.trimmed_start + query_index)
        if base_span is None or base_span.right <= base_span.left:
            continue
        columns.append(column)
        lefts.append(base_span.left)
        rights.append(base_span.right)
    if not columns:
        return None

    samples = TRACE_SAMPLES_PER_COLUMN
    fractions = (np.arange(samples) + 0.5) / samples
    left = np.asarray(lefts)[:, None]
    right = np.asarray(rights)[:, None]
    positions = left + fractions[None, :] * (right - left)
    centres = (np.asarray(lefts) + np.asarray(rights)) / 2

    channels = {channel.base.upper(): channel for channel in row_source.channels}
    values = np.zeros((len(columns), samples, 4))
    peaks = np.zeros(len(columns))
    for k, base in enumerate("ACGT"):
        channel = channels.get(base)
        if channel is None or not channel.signal:
            continue
        signal = np.asarray(channel.signal, dtype=float)
        sample_index = np.arange(signal.size)
        values[:, :, k] = np.interp(positions, sample_index, signal)
        peaks = np.maximum(peaks, np.interp(centres, sample_index, signal))
    scale = float(np.percentile(peaks, 95)) if peaks.size else 1.0
    scale = max(scale, 1.0) * TRACE_HEADROOM

    data = np.zeros((last - first + 1, samples, 4), dtype=np.uint8)
    data[np.asarray(columns) - first] = np.clip(
        np.round(values / scale * 255), 0, 255
    ).astype(np.uint8)
    return {
        "first": first,
        "count": last - first + 1,
        "samples": samples,
        "b64": base64.b64encode(data.tobytes()).decode("ascii"),
    }


# ---- where read bases sit in the read ------------------------------------------------


def read_on_strand(
    record: SequenceRecord,
    trim_result: TrimResult,
    *,
    strand: str,
) -> dict[str, Any]:
    """The whole read on the alignment's strand: its length, kept window and the
    window quality trimming allows, both half-open and 0-based.

    A row's query index ``i`` is base ``kept[0] + i`` of the read on that strand
    (see ``abi_sauce.read_navigation``).
    """
    length = trim_result.original_length
    read_strand = cast(ReadStrand, strand if strand in _READ_STRANDS else "forward")
    kept = oriented_trim_interval(
        raw_record=record, trim_result=trim_result, strand=read_strand
    )
    windows = display_trim_windows(trim_result, orientation=record.orientation)
    window = strand_window(
        windows.quality_start,
        windows.quality_end,
        strand=read_strand,
        length=length,
    )
    return {"length": length, "kept": list(kept), "window": list(window)}


def _row_query(row: AlignmentGridRow) -> dict[str, Any] | None:
    """Query indices of a row's columns: the first, when they run on one by one
    as columns with bases go by, otherwise one int32 per column (-1 for none)."""
    indices = [index for index in row.query_indices if index is not None]
    if not indices:
        return None
    if all(b - a == 1 for a, b in zip(indices, indices[1:], strict=False)):
        return {"first": indices[0]}
    array = np.array(
        [-1 if index is None else index for index in row.query_indices],
        dtype="<i4",
    )
    return {"index": base64.b64encode(array.tobytes()).decode("ascii")}


# ---- payload ---------------------------------------------------------------------


def _identity_codes(grid: AlignmentGrid) -> str:
    """Per column: f all reads match the consensus, p most, l under half, n none."""
    codes: list[str] = []
    for column in range(grid.length):
        consensus = grid.consensus[column]
        covering = [
            row.bases[column] for row in grid.rows if row.bases[column] != _NO_CELL
        ]
        if not covering or consensus == _NO_CELL:
            codes.append("n")
            continue
        share = sum(base == consensus for base in covering) / len(covering)
        codes.append("f" if share == 1 else "p" if share >= 0.5 else "l")
    return "".join(codes)


def _lanes(spans: Sequence[tuple[int, int]]) -> list[int]:
    """Pack (first, last) column spans into lanes that never overlap."""
    lanes = [0] * len(spans)
    lane_ends: list[int] = []
    for index in sorted(range(len(spans)), key=lambda i: (spans[i][0], -spans[i][1])):
        first, last = spans[index]
        lane = next(
            (number for number, end in enumerate(lane_ends) if end < first), None
        )
        if lane is None:
            lane = len(lane_ends)
            lane_ends.append(last)
        else:
            lane_ends[lane] = last
        lanes[index] = lane
    return lanes


def _feature_payload(
    grid: AlignmentGrid,
    record: SequenceRecord,
    *,
    column_of: Mapping[int, int],
) -> tuple[list[dict[str, Any]], list[CodingFeature]]:
    consensus_by_position = {
        position: grid.consensus[column] for position, column in column_of.items()
    }
    coding = {item.index: item for item in coding_features(record)}
    features: list[dict[str, Any]] = []
    spans: list[tuple[int, int]] = []
    for index, feature in enumerate(record.features):
        parts = []
        for start, end in sorted(feature.parts):
            parts.extend(_part_columns(grid, start, end, column_of=column_of))
        if not parts:
            continue
        item = coding.get(index)
        codons: list[list[Any]] = []
        if item is not None:
            table = item.feature.translation_table
            for number, codon in enumerate(item.codons):
                columns = [column_of.get(position) for position in codon]
                if any(column is None for column in columns):
                    continue
                cols = [column for column in columns if column is not None]
                if _across_frame_ends(grid, codon, strand=feature.strand):
                    continue
                amino_acid = item.protein[number]
                observed = translate_codon(
                    _consensus_codon(
                        codon, consensus_by_position=consensus_by_position
                    ),
                    strand=feature.strand,
                    table=table,
                )
                codons.append(
                    [
                        min(cols),
                        max(cols),
                        cols[1],
                        amino_acid,
                        observed if observed and observed != amino_acid else "",
                        number + 1,
                    ]
                )
        features.append(
            {
                "id": index,
                "name": feature.name,
                "type": feature.kind.replace("_", " "),
                "strand": feature.strand,
                "colour": feature_colour(feature),
                "parts": parts,
                "codons": codons,
                "aa": len(item.protein.rstrip("*")) if item is not None else None,
            }
        )
        spans.append((min(part[0] for part in parts), max(part[1] for part in parts)))
    for entry, lane in zip(features, _lanes(spans), strict=True):
        entry["lane"] = lane
    return features, list(coding.values())


def _across_frame_ends(
    grid: AlignmentGrid, positions: Sequence[int], *, strand: int
) -> bool:
    """Whether positions in reading order run across a circular reference's
    frame ends (so their columns are at both ends of the alignment)."""
    if not grid.circular_length:
        return False
    indices = [grid.reference_index(position) for position in positions]
    step = -1 if strand == -1 else 1
    return any((b - a) * step < 0 for a, b in pairwise(indices))


def _part_columns(
    grid: AlignmentGrid,
    start: int,
    end: int,
    *,
    column_of: Mapping[int, int],
) -> list[list[int]]:
    """First and last columns of a feature part (0-based, half-open ``start``
    to ``end``): two stretches when it runs across a circular reference's
    frame ends, none when an end isn't shown."""
    first = column_of.get(start + 1)
    last = column_of.get(end)
    if first is None or last is None:
        return []
    if first <= last:
        return [[first, last]]
    # Across the frame's ends: from the part's start to the frame's last
    # reference column, and from its first to the part's end.
    frame_last = column_of.get(grid.reference_position_at(-1))
    frame_first = column_of.get(grid.reference_start)
    if frame_last is None or frame_first is None:
        return []
    return [[first, frame_last], [frame_first, last]]


def _neighbour_position(
    positions: Sequence[int | None],
    column: int,
    step: int,
) -> int | None:
    index = column + step
    while 0 <= index < len(positions):
        if positions[index] is not None:
            return positions[index]
        index += step
    return None


# ---- runs: where an insertion or deletion could equally sit -------------------------


def _subscript(number: int) -> str:
    return str(number).translate(_SUBSCRIPT)


def _smallest_period(unit: str) -> str:
    for size in range(1, len(unit) + 1):
        if len(unit) % size == 0 and unit[:size] * (len(unit) // size) == unit:
            return unit[:size]
    return unit


def _run_text(stretch: str, unit: str) -> str:
    period = _smallest_period(unit)
    if len(period) == 1:
        return stretch if len(stretch) <= 8 else f"{period}×{len(stretch)}"
    return f"({period}){_subscript(len(stretch) // len(period))}"


def indel_run(
    reference: str,
    *,
    kind: Literal["deletion", "insertion"],
    position: int,
    bases: str,
) -> tuple[int, int, str] | None:
    """The stretch of ``reference`` an indel could slide along, if any.

    ``position`` is 1-based: the first deleted base, or the base an insertion
    follows. Returns (first, last, text) in 1-based positions, e.g.
    ``(1107, 1109, "CCC")`` or ``(1092, 1099, "(CG)₄")``.
    """
    reference = reference.upper()
    bases = bases.upper()
    size = len(bases)
    if size == 0:
        return None

    def at(pos: int) -> str:
        return reference[pos - 1] if 1 <= pos <= len(reference) else ""

    if kind == "deletion":
        first, last = position, position + size - 1
        while at(first - 1) and at(first - 1) == at(first - 1 + size):
            first -= 1
        while at(last + 1) and at(last + 1) == at(last + 1 - size):
            last += 1
        if last - first + 1 <= size:
            return None
        stretch = reference[first - 1 : last]
        return first, last, _run_text(stretch, bases)

    left, unit = position, bases
    while at(left) and at(left) == unit[-1]:
        unit = unit[-1] + unit[:-1]
        left -= 1
    right, unit = position, bases
    while at(right + 1) and at(right + 1) == unit[0]:
        unit = unit[1:] + unit[0]
        right += 1
    if right <= left:
        return None
    stretch = reference[left:right]
    return left + 1, right, _run_text(stretch, bases)


def _disagreement_run(
    grid: AlignmentGrid,
    disagreement: Disagreement,
    *,
    positions: Sequence[int | None],
    ungapped_reference: str,
) -> dict[str, Any] | None:
    if grid.reference is None or not disagreement.rows:
        return None
    carrier = grid.rows[disagreement.rows[0]]
    columns = range(disagreement.start, disagreement.end + 1)
    deleted = [
        positions[column]
        for column in columns
        if positions[column] is not None and carrier.bases[column] == "-"
    ]
    inserted = "".join(
        carrier.bases[column]
        for column in columns
        if positions[column] is None and carrier.bases[column] not in ("-", _NO_CELL)
    )
    # indel_run counts 1-based along the reference as shown, which on a
    # circular reference starts at reference_start.
    run: tuple[int, int, str] | None = None
    if deleted and not inserted:
        first = next(p for p in deleted if p is not None)
        bases = "".join(
            ungapped_reference[grid.reference_index(p)]
            for p in deleted
            if p is not None
        )
        run = indel_run(
            ungapped_reference,
            kind="deletion",
            position=grid.reference_index(first) + 1,
            bases=bases,
        )
    elif inserted and not deleted:
        before = _neighbour_position(positions, disagreement.start, -1)
        if before is not None:
            run = indel_run(
                ungapped_reference,
                kind="insertion",
                position=grid.reference_index(before) + 1,
                bases=inserted,
            )
    if run is None:
        return None
    first, last, text = run
    first_position = grid.reference_position_at(first - 1)
    last_position = grid.reference_position_at(last - 1)
    column_of = {
        position: column
        for column, position in enumerate(positions)
        if position is not None
    }
    return {
        "first": first_position,
        "last": last_position,
        "text": text,
        "columns": [column_of[first_position], column_of[last_position]],
    }


# ---- frames and effects -----------------------------------------------------------


def _corrected_rows(
    grid: AlignmentGrid, disagreements: Sequence[Disagreement]
) -> list[str]:
    """Each read with its read errors replaced by the consensus."""
    rows = [list(row.bases) for row in grid.rows]
    for disagreement in disagreements:
        if disagreement.kind not in _READ_ERROR_KINDS:
            continue
        for index in disagreement.rows:
            for column in range(disagreement.start, disagreement.end + 1):
                consensus = grid.consensus[column]
                if consensus not in (_NO_CELL, "N"):
                    rows[index][column] = consensus
    return ["".join(row) for row in rows]


def _encode_codons(frame: FeatureFrame) -> dict[str, Any]:
    """Codons as [first, last, state, aa]; runs of in-frame codons merged."""
    encoded: list[list[Any]] = []
    for codon in frame.codons:
        code = _STATE_CODES[codon.state]
        if code == "i" and encoded and encoded[-1][2] == "i":
            encoded[-1][0] = min(encoded[-1][0], codon.first)
            encoded[-1][1] = max(encoded[-1][1], codon.last)
            continue
        encoded.append([codon.first, codon.last, code, "" if code == "i" else codon.aa])
    return {
        "codons": encoded,
        "after": list(frame.after) if frame.after is not None else None,
    }


def _columns_label(first: int, last: int, positions: Sequence[int | None]) -> str:
    placed = [p for p in positions[first : last + 1] if p is not None]
    if not placed:
        before = _neighbour_position(positions, first, -1)
        return f"insertion after {before:,}" if before is not None else "insertion"
    # In column order: on a circular reference they can run round past the end.
    low, high = placed[0], placed[-1]
    return f"{low:,}" if low == high else f"{low:,}–{high:,}"


@dataclass(frozen=True, slots=True)
class _FeatureFrames:
    item: CodingFeature
    consensus: FeatureFrame | None
    rows: tuple[FeatureFrame | None, ...]

    @property
    def mode(self) -> FrameMode:
        covering = [frame for frame in self.rows if frame is not None]
        rows_changed = any(frame.changed for frame in covering)
        names = {frame.outcome.name for frame in covering}
        consensus_changed = self.consensus is not None and self.consensus.changed
        if not rows_changed and not consensus_changed:
            return "none"
        if consensus_changed and len(names) <= 1:
            return "consensus"
        return "reads" if rows_changed else "consensus"


def _codon_number(item: CodingFeature, position: int) -> int | None:
    for number, codon in enumerate(item.codons, start=1):
        if position in codon:
            return number
    return None


def _site_effect(
    frame: FeatureFrame,
    item: CodingFeature,
    columns: range,
    positions: Sequence[int | None],
) -> str:
    """A substitution's effect on its own codon, if the read is in frame there."""
    names: list[str] = []
    for codon in frame.codons:
        if codon.last < columns.start or codon.first > columns.stop - 1:
            continue
        if not codon.on_grid:
            return frame.outcome.name
        position = next(
            (positions[c] for c in range(codon.first, codon.last + 1) if positions[c]),
            None,
        )
        number = _codon_number(item, position) if position is not None else None
        if number is None:
            continue
        expected = item.protein[number - 1]
        if codon.aa == expected:
            names.append(f"{amino_acid_name(expected)}{number}= (synonymous)")
        else:
            names.append(
                f"{amino_acid_name(expected)}{number}{amino_acid_name(codon.aa)}"
            )
    return ", ".join(names) or frame.outcome.name


def _disagreement_effects(
    grid: AlignmentGrid,
    disagreement: Disagreement,
    *,
    frames: Sequence[_FeatureFrames],
    positions: Sequence[int | None],
) -> dict[str, Any]:
    """The coding feature a disagreement falls in and what it does there."""
    columns = range(disagreement.start, disagreement.end + 1)
    touched = {positions[column] for column in columns}
    for column in columns:
        if positions[column] is None:
            touched.update(
                (
                    _neighbour_position(positions, column, -1),
                    _neighbour_position(positions, column, 1),
                )
            )
    touched.discard(None)
    for feature_frames in frames:
        item = feature_frames.item
        coding = {position for codon in item.codons for position in codon}
        if not touched & coding:
            continue
        result: dict[str, Any] = {
            "feature": item.feature.name,
            "effect": None,
            "with": [],
            "effects": None,
        }
        if disagreement.kind in _READ_ERROR_KINDS or disagreement.kind == "ambiguous":
            return result
        indel = any(
            positions[column] is None
            or any(grid.rows[row].bases[column] == "-" for row in disagreement.rows)
            for column in columns
        )
        by_name: dict[str, dict[str, Any]] = {}
        for row in disagreement.rows:
            frame = feature_frames.rows[row]
            if frame is None:
                continue
            name = (
                frame.outcome.name
                if indel
                else _site_effect(frame, item, columns, positions)
            )
            companions = (
                [
                    _columns_label(first, last, positions)
                    for first, last in frame.outcome.indels
                    if last < disagreement.start or first > disagreement.end
                ]
                if indel
                else []
            )
            entry = by_name.setdefault(name, {"rows": [], "name": name, "with": []})
            entry["rows"].append(row)
            for label in companions:
                if label not in entry["with"]:
                    entry["with"].append(label)
        if len(by_name) == 1:
            (entry,) = by_name.values()
            result["effect"] = entry["name"]
            result["with"] = entry["with"]
        elif by_name:
            result["effect"] = "Differs by read"
            result["effects"] = list(by_name.values())
        return result
    return {"feature": None, "effect": None, "with": [], "effects": None}


def _outcome_group(outcome: ProteinOutcome, rows: list[int]) -> dict[str, Any]:
    return {
        "rows": rows,
        "name": outcome.name,
        "status": outcome.status,
        "length": outcome.length,
        "reference_length": outcome.reference_length,
        "detail": outcome.detail,
        "complete": outcome.complete,
        "codons": [outcome.first_codon, outcome.last_codon],
    }


def _proteins_payload(
    frames: Sequence[_FeatureFrames],
    *,
    positions: Sequence[int | None],
) -> list[dict[str, Any]]:
    """Per coding feature: the reads grouped by the protein they make."""
    proteins = []
    for feature_frames in frames:
        groups: dict[str, dict[str, Any]] = {}
        for row, frame in enumerate(feature_frames.rows):
            if frame is None:
                continue
            outcome = frame.outcome
            group = groups.get(outcome.name)
            if group is None:
                group = groups[outcome.name] = _outcome_group(outcome, [])
                group["indels"] = [
                    _columns_label(first, last, positions)
                    for first, last in outcome.indels
                ]
            group["rows"].append(row)
        if not any(
            group["status"] not in ("same", "synonymous") for group in groups.values()
        ):
            continue
        proteins.append(
            {
                "feature": feature_frames.item.index,
                "name": feature_frames.item.feature.name,
                "reference_length": feature_frames.item.reference_length,
                "groups": list(groups.values()),
            }
        )
    return proteins


def _frames_payload(frames: Sequence[_FeatureFrames]) -> dict[str, Any]:
    features = []
    modes = set()
    for feature_frames in frames:
        feature_mode = feature_frames.mode
        if feature_mode == "none":
            continue
        modes.add(feature_mode)
        single = len(feature_frames.rows) == 1
        features.append(
            {
                "feature": feature_frames.item.index,
                "mode": feature_mode,
                "label": "Read frame" if single else "Consensus frame",
                "consensus": (
                    _encode_codons(feature_frames.consensus)
                    if feature_frames.consensus is not None
                    and feature_mode == "consensus"
                    else None
                ),
                "rows": (
                    [
                        _encode_codons(frame) if frame is not None else None
                        for frame in feature_frames.rows
                    ]
                    if feature_mode == "reads"
                    else None
                ),
                "groups": len(
                    {
                        frame.outcome.name
                        for frame in feature_frames.rows
                        if frame is not None
                    }
                ),
            }
        )
    mode: FrameMode = "reads" if "reads" in modes else "consensus" if modes else "none"
    return {"mode": mode, "features": features}


# ---- samples and their alleles -----------------------------------------------------
#
# Reads that share a name (the ABI file's sample name) come from one sample, so
# they are read together: what does each sample have at a site? A site is a
# disagreement, widened to whole codons when it falls in a coding feature, so
# that neighbouring changes in one codon (CTC -> TCC) read as one allele.


@dataclass(frozen=True, slots=True)
class SampleGroup:
    """The reads of one sample, by row index, in alignment order."""

    name: str
    rows: tuple[int, ...]


# Alignments with several samples on one set of columns: reads against a
# reference, or aligned with each other (including assemblies compared).
_TREE_KINDS: Final[frozenset[str]] = frozenset({"reference_multi", "msa"})


def sample_tree_for(
    grid: AlignmentGrid,
    samples: Sequence[SampleGroup],
    *,
    abouts: Sequence[str] | None = None,
) -> dict[str, Any] | None:
    """The Samples tab: a tree of the samples (and the reference), with how
    alike each pair is (see abi_sauce.sample_tree); None with fewer than
    three tips."""
    if grid.kind not in _TREE_KINDS:
        return None
    inputs = [
        TreeInput(
            name=sample.name,
            kind="sample",
            sample=index,
            rows=tuple(
                TreeRow(grid.rows[row].bases, grid.rows[row].qualities)
                for row in sample.rows
            ),
            about=(
                abouts[index]
                if abouts is not None
                else f"{len(sample.rows)} read{'' if len(sample.rows) == 1 else 's'}"
            ),
        )
        for index, sample in enumerate(samples)
    ]
    if grid.reference is not None:
        inputs.append(
            TreeInput(
                name=grid.reference_name or "reference",
                kind="reference",
                rows=(TreeRow(grid.reference, [None] * len(grid.reference)),),
                about="the reference",
            )
        )
    if len(inputs) < 3:
        return None
    tree = build_sample_tree(inputs, grid.length)
    return tree_payload(
        tree,
        positions=grid.reference_positions() if grid.reference is not None else None,
    )


def rows_as_samples(rows: Sequence[AlignmentGridRow]) -> list[SampleGroup]:
    """Each read its own sample; a name more than one read has is replaced by
    the read's file name (without its extension), as the viewer labels it."""
    counts: dict[str, int] = {}
    for row in rows:
        name = row.name.strip() or row.source_filename
        counts[name] = counts.get(name, 0) + 1
    out: list[SampleGroup] = []
    for index, row in enumerate(rows):
        name = row.name.strip() or row.source_filename
        out.append(
            SampleGroup(
                name if counts[name] == 1 else Path(row.source_filename).stem,
                (index,),
            )
        )
    return out


def row_sample_names(rows: Sequence[AlignmentGridRow]) -> list[str]:
    """Each read's sample, as the New assembly dialog guesses it from ABI
    sample names (abi_sauce.assembly_planning): the name, less a trailing
    primer label when that puts the read with another one, so
    ``HyB-48-A-SK_LCO1490`` and ``HyB-48-A-SK_HCO2198`` are ``HyB-48-A-SK``
    and ``TBG-56_27-F`` and ``TBG-56_1492-R`` are ``TBG-56``."""
    guessed = guess_samples(
        {
            str(index): row.name.strip() or row.source_filename
            for index, row in enumerate(rows)
        }
    )
    return [guessed[str(index)] for index in range(len(rows))]


def shared_name_count(rows: Sequence[AlignmentGridRow]) -> int:
    """How many samples (see ``row_sample_names``) have more than one read."""
    counts: dict[str, int] = {}
    for name in row_sample_names(rows):
        counts[name] = counts.get(name, 0) + 1
    return sum(count > 1 for count in counts.values())


def group_rows_by_sample(rows: Sequence[AlignmentGridRow]) -> list[SampleGroup]:
    """Group reads by sample (see ``row_sample_names``), in the order samples
    first appear."""
    grouped: dict[str, list[int]] = {}
    for index, name in enumerate(row_sample_names(rows)):
        grouped.setdefault(name, []).append(index)
    return [SampleGroup(name, tuple(indices)) for name, indices in grouped.items()]


@dataclass(frozen=True, slots=True)
class AlleleSite:
    """Columns read as one allele, and the coding feature's codons they hold."""

    start: int
    end: int
    disagreements: tuple[int, ...]
    feature: CodingFeature | None = None
    codons: tuple[int, ...] = ()  # 0-based codon numbers, in reading order


def _touched_positions(
    positions: Sequence[int | None], start: int, end: int
) -> set[int]:
    touched: set[int] = set()
    for column in range(start, end + 1):
        position = positions[column]
        if position is not None:
            touched.add(position)
            continue
        for step in (-1, 1):
            neighbour = _neighbour_position(positions, column, step)
            if neighbour is not None:
                touched.add(neighbour)
    return touched


def allele_sites(
    grid: AlignmentGrid,
    disagreements: Sequence[Disagreement],
    *,
    coding: Sequence[CodingFeature] = (),
    column_of: Mapping[int, int] | None = None,
) -> list[AlleleSite]:
    """One site per disagreement, widened to whole codons, overlaps merged."""
    column_of = column_of or {}
    positions = grid.reference_positions() if grid.reference is not None else []
    codon_of = [
        {
            position: number
            for number, codon in enumerate(item.codons)
            for position in codon
        }
        for item in coding
    ]
    sites: list[AlleleSite] = []
    for index, disagreement in enumerate(disagreements):
        start, end = disagreement.start, disagreement.end
        feature: CodingFeature | None = None
        codons: tuple[int, ...] = ()
        if positions:
            touched = _touched_positions(positions, start, end)
            for item, numbers in zip(coding, codon_of, strict=True):
                hit = sorted({numbers[p] for p in touched if p in numbers})
                columns = [
                    column_of.get(position)
                    for number in hit
                    for position in item.codons[number]
                ]
                if not hit or any(column is None for column in columns):
                    continue
                feature, codons = item, tuple(hit)
                cols = [column for column in columns if column is not None]
                start, end = min(start, *cols), max(end, *cols)
                break
        sites.append(AlleleSite(start, end, (index,), feature, codons))
    sites.sort(key=lambda site: (site.start, site.end))
    merged: list[AlleleSite] = []
    for site in sites:
        previous = merged[-1] if merged else None
        if previous is not None and site.start <= previous.end:
            feature, codons = previous.feature, previous.codons
            if feature is None:
                feature, codons = site.feature, site.codons
            elif site.feature is feature:
                # Codon numbers grow in reading order, on either strand.
                codons = tuple(sorted(set(codons) | set(site.codons)))
            merged[-1] = AlleleSite(
                previous.start,
                max(previous.end, site.end),
                previous.disagreements + site.disagreements,
                feature,
                codons,
            )
        else:
            merged.append(site)
    return merged


def _read_allele(
    row: AlignmentGridRow, start: int, end: int
) -> tuple[str, int | None] | None:
    """A read's cells over a site (``?`` past its ends) and its lowest quality."""
    cells = row.bases[start : end + 1]
    if all(cell == _NO_CELL for cell in cells):
        return None
    qualities = [
        quality
        for offset, cell in enumerate(cells)
        if cell != _NO_CELL
        and (quality := _call_quality(row, start + offset)) is not None
    ]
    text = cells.replace(_NO_CELL, "?")
    return text, (min(qualities) if qualities else None)


def _merge_texts(texts: Sequence[str]) -> str | None:
    """One allele from reads that agree wherever they both reach, else None."""
    merged = list(texts[0])
    for text in texts[1:]:
        for index, cell in enumerate(text):
            if cell == "?":
                continue
            if merged[index] == "?":
                merged[index] = cell
            elif merged[index] != cell:
                return None
    return "".join(merged)


def _coding_allele(text: str, reference: str, site: AlleleSite) -> dict[str, Any]:
    """Codons on the coding strand, amino acids and the change, for a site in a CDS."""
    item = site.feature
    if item is None or "?" in text:
        return {"codon": None, "aa": None, "change": None}
    strand = item.feature.strand
    table = item.feature.translation_table
    bases = text.replace("-", "")
    expected = len(reference.replace("-", ""))
    reading = bases[::-1] if strand == -1 else bases
    shown = str(Seq(bases).reverse_complement()) if strand == -1 else bases
    if len(shown) % 3 == 0:
        shown = " ".join(shown[index : index + 3] for index in range(0, len(shown), 3))
    if len(bases) != expected:
        shift = len(bases) - expected
        kind = "in-frame" if shift % 3 == 0 else "frameshift"
        sign = "+" if shift > 0 else "−"
        # Keep the gaps, so the lost or extra bases show where they are.
        gapped = str(Seq(text).reverse_complement()) if strand == -1 else text
        return {
            "codon": gapped,
            "aa": None,
            "change": f"{kind} ({sign}{abs(shift)})",
            "shift": shift,
        }
    letters = [
        translate_codon(reading[index : index + 3], strand=strand, table=table)
        for index in range(0, len(reading), 3)
    ]
    if any(letter is None for letter in letters):
        return {"codon": shown, "aa": None, "change": None}
    aa = "".join(letter for letter in letters if letter is not None)
    names = "-".join(
        "Stop" if letter == "*" else amino_acid_name(letter) for letter in aa
    )
    changes = []
    for number, letter in zip(site.codons, aa, strict=False):
        before = item.protein[number]
        if letter != before:
            changes.append(
                f"{amino_acid_name(before)}{number + 1}{amino_acid_name(letter)}"
            )
    if not changes and bases != reference.replace("-", ""):
        changes = [
            f"{amino_acid_name(item.protein[number])}{number + 1}="
            for number in site.codons[:1]
        ]
    return {"codon": shown, "aa": names, "change": "; ".join(changes) or None}


def sample_allele_payload(
    grid: AlignmentGrid,
    sites: Sequence[AlleleSite],
    samples: Sequence[SampleGroup],
) -> list[dict[str, Any]]:
    """Per site: the reference allele and what each sample holds there.

    Each sample's state is ``same`` or ``differs`` (from the reference),
    ``call`` (no reference), ``conflict`` (its reads disagree where both
    reach), ``partial`` (no read spans the whole site) or ``none``.
    """
    payload: list[dict[str, Any]] = []
    for site in sites:
        reference = (
            grid.reference[site.start : site.end + 1]
            if grid.reference is not None
            else None
        )
        entry: dict[str, Any] = {
            "start": site.start,
            "end": site.end,
            "disagreements": list(site.disagreements),
            "feature": site.feature.feature.name if site.feature is not None else None,
            "codons": [number + 1 for number in site.codons],
            "reference": None,
            "alleles": [],
        }
        if reference is not None:
            entry["reference"] = {
                "bases": reference,
                **(
                    _coding_allele(reference, reference, site)
                    if site.feature is not None
                    else {"codon": None, "aa": None, "change": None}
                ),
            }
        for sample in samples:
            reads: list[tuple[int, str, int | None]] = []
            for index in sample.rows:
                found = _read_allele(grid.rows[index], site.start, site.end)
                if found is not None:
                    reads.append((index, found[0], found[1]))
            allele: dict[str, Any] = {
                "state": "none",
                "bases": None,
                "q": None,
                "strands": [],
                "reads": [[index, text, quality] for index, text, quality in reads],
            }
            if reads:
                whole = [read for read in reads if "?" not in read[1]]
                pool = whole or reads
                text = _merge_texts([read[1] for read in pool])
                if text is None:
                    allele["state"] = "conflict"
                    best = max(
                        pool, key=lambda read: -1 if read[2] is None else read[2]
                    )
                    allele["bases"] = best[1]
                else:
                    qualities = [read[2] for read in pool if read[2] is not None]
                    allele["bases"] = text
                    allele["q"] = max(qualities) if qualities else None
                    allele["strands"] = sorted(
                        {grid.rows[read[0]].strand for read in pool}
                    )
                    if "?" in text:
                        allele["state"] = "partial"
                    elif reference is None:
                        allele["state"] = "call"
                    else:
                        allele["state"] = "same" if text == reference else "differs"
                    if site.feature is not None and reference is not None:
                        allele.update(_coding_allele(text, reference, site))
            entry["alleles"].append(allele)
        called = {
            allele["bases"]
            for allele in entry["alleles"]
            if allele["state"] in ("same", "differs", "call")
        }
        # Do the samples hold different alleles here, or only differ from the
        # reference all the same way?
        entry["varies"] = len(called) > 1 or any(
            allele["state"] == "conflict" for allele in entry["alleles"]
        )
        payload.append(entry)
    return payload


def _with_outcomes(
    sites: list[dict[str, Any]],
    disagreements: Sequence[Mapping[str, Any]],
    samples: Sequence[SampleGroup],
) -> list[dict[str, Any]]:
    """Add the protein each differing sample makes, from its disagreements.

    The name covers the whole protein (``Gln52Lysfs*27`` starts at the first
    changed amino acid), so it is given beside the site's own change.
    """
    for site in sites:
        for sample, allele in zip(samples, site["alleles"], strict=True):
            if allele["state"] not in ("differs", "conflict"):
                continue
            own = set(sample.rows)
            for index in site["disagreements"]:
                item = disagreements[index]
                groups = item.get("effects") or (
                    [{"rows": item["rows"], "name": item["effect"]}]
                    if item.get("effect")
                    else []
                )
                names = [
                    group["name"]
                    for group in groups
                    if group.get("name") and own & set(group["rows"])
                ]
                if names:
                    allele["outcome"] = names[0]
                    break
    return sites


def _sample_rows(
    grid: AlignmentGrid,
    corrected: Sequence[str],
    samples: Sequence[SampleGroup],
) -> list[str]:
    """Each sample's reads as one row: where they disagree, the better call wins.

    ``corrected`` are the reads with their read errors put right (see
    ``_corrected_rows``). A tie in quality leaves N.
    """
    merged: list[str] = []
    for sample in samples:
        if len(sample.rows) == 1:
            merged.append(corrected[sample.rows[0]])
            continue
        cells: list[str] = []
        for column in range(grid.length):
            calls = [
                (corrected[index][column], _call_quality(grid.rows[index], column))
                for index in sample.rows
                if corrected[index][column] != _NO_CELL
            ]
            if not calls:
                cells.append(_NO_CELL)
            elif len({base for base, _quality in calls}) == 1:
                cells.append(calls[0][0])
            else:
                ranked = sorted(calls, key=lambda call: -(call[1] or -1))
                best, runner_up = ranked[0], ranked[1]
                cells.append(best[0] if (best[1] or -1) > (runner_up[1] or -1) else "N")
        merged.append("".join(cells))
    return merged


def _encode_all_codons(frame: FeatureFrame) -> dict[str, Any]:
    """Every codon as [first, last, state, aa], in-frame ones too (no merging)."""
    return {
        "codons": [
            [codon.first, codon.last, _STATE_CODES[codon.state], codon.aa]
            for codon in frame.codons
        ],
        "after": list(frame.after) if frame.after is not None else None,
    }


_SampleFrames = list[tuple[CodingFeature, list[FeatureFrame | None]]]


def _sample_proteins_payload(
    sample_frames: _SampleFrames,
    *,
    positions: Sequence[int | None],
) -> list[dict[str, Any]]:
    """Per coding feature: the samples grouped by the protein each makes."""
    proteins = []
    for item, frames in sample_frames:
        groups: dict[str, dict[str, Any]] = {}
        # Per outcome: each change's label and its column, for the order.
        causes: dict[str, dict[str, int]] = {}
        for sample_index, frame in enumerate(frames):
            if frame is None:
                continue
            outcome = frame.outcome
            group = groups.get(outcome.name)
            if group is None:
                group = groups[outcome.name] = _outcome_group(outcome, [])
                del group["rows"]
                group["samples"] = []
                group["indels"] = [
                    _columns_label(first, last, positions)
                    for first, last in outcome.indels
                ]
                causes[outcome.name] = {}
            group["samples"].append(sample_index)
            for column, label in _change_labels(outcome, positions):
                causes[outcome.name].setdefault(label, column)
        for name, group in groups.items():
            group["causes"] = _listed(
                sorted(causes[name], key=lambda label: causes[name][label])
            )
        if groups:
            proteins.append(
                {
                    "feature": item.index,
                    "name": item.feature.name,
                    "reference_length": item.reference_length,
                    "groups": list(groups.values()),
                    "changed": any(
                        group["status"] not in ("same", "synonymous")
                        for group in groups.values()
                    ),
                }
            )
    return proteins


_MOST_CAUSES: Final[int] = 4


def _change_labels(
    outcome: ProteinOutcome, positions: Sequence[int | None]
) -> list[tuple[int, str]]:
    """What changed the protein, as (column, label): each indel, and each base
    changed on the reference's codon grid (``A→G at 450``)."""
    labels: list[tuple[int, str]] = []
    for first, last in outcome.indels:
        where = _columns_label(first, last, positions)
        placed = any(p is not None for p in positions[first : last + 1])
        labels.append((first, f"deletion at {where}" if placed else where))
    for column, reference_base, base in outcome.substitutions:
        position = positions[column]
        if position is not None:
            labels.append((column, f"{reference_base}→{base} at {position:,}"))
    return labels


def _listed(labels: Sequence[str]) -> list[str]:
    """At most a few labels, then how many more."""
    if len(labels) <= _MOST_CAUSES:
        return list(labels)
    return [*labels[: _MOST_CAUSES - 1], f"{len(labels) - _MOST_CAUSES + 1} more"]


def _indel_label(
    site: Mapping[str, Any],
    sample_rows: Sequence[int],
    disagreements: Sequence[Mapping[str, Any]],
    positions: Sequence[int | None],
) -> str:
    """Where a sample's indel in a site is: its disagreement's columns."""
    for index in site["disagreements"]:
        item = disagreements[index]
        if set(item["rows"]) & set(sample_rows):
            return _columns_label(item["start"], item["end"], positions)
    return _columns_label(site["start"], site["end"], positions)


def _with_sample_proteins(
    sites: list[dict[str, Any]],
    sample_frames: _SampleFrames,
    *,
    samples: Sequence[SampleGroup],
    disagreements: Sequence[Mapping[str, Any]],
    positions: Sequence[int | None],
) -> list[dict[str, Any]]:
    """Read each sample's changes in a feature together, not site by site.

    A differing sample's outcome is the protein it makes. Indels that only
    together keep the frame (−CG and −C eight bases apart) are named so:
    "−2 · in frame with 1,107" instead of two frameshifts.
    """
    outcomes = {
        item.feature.name: [frame.outcome if frame else None for frame in frames]
        for item, frames in sample_frames
    }
    for site in sites:
        made = outcomes.get(site["feature"]) if site["feature"] else None
        if made is None:
            continue
        for sample_index, allele in enumerate(site["alleles"]):
            outcome = made[sample_index]
            if outcome is not None and allele["state"] in ("differs", "conflict"):
                allele["outcome"] = outcome.name
    for feature in outcomes:
        indel_sites = [site for site in sites if site["feature"] == feature]
        for sample_index, sample in enumerate(samples):
            shifted = [
                (site, site["alleles"][sample_index])
                for site in indel_sites
                if site["alleles"][sample_index].get("shift")
                and site["alleles"][sample_index]["state"] == "differs"
            ]
            if len(shifted) < 2 or sum(a["shift"] for _s, a in shifted) % 3:
                continue
            for site, allele in shifted:
                others = ", ".join(
                    _indel_label(other, sample.rows, disagreements, positions)
                    for other, _allele in shifted
                    if other is not site
                )
                sign = "+" if allele["shift"] > 0 else "−"
                allele["change"] = (
                    f"{sign}{abs(allele['shift'])} · in frame with {others}"
                )
    return sites


def build_alignment_viewer_payload(
    grid: AlignmentGrid,
    *,
    alignment_id: str,
    title: str,
    row_sources: Mapping[str, AssemblyTraceRowSource | None] | None = None,
    reference_record: SequenceRecord | None = None,
    row_reads: Mapping[str, Mapping[str, Any]] | None = None,
    sample_name: str | None = None,
    position_offset: int = 0,
    hidden_disagreements: int = 0,
    sample_abouts: Sequence[str] | None = None,
    group_by_name: bool = True,
) -> dict[str, Any]:
    """Return the JSON-ready payload for the alignment viewer.

    ``row_reads`` gives, per source filename, where each read's bases sit in
    the whole read on the alignment's strand (see ``read_on_strand``), so that
    the browser can name base numbers and trims. ``sample_name`` makes every
    read one sample (an assembly's reads are one template, whatever their ABI
    sample names); otherwise reads are grouped by sample name.
    """
    row_sources = row_sources or {}
    row_reads = row_reads or {}
    positions = grid.reference_positions() if grid.reference is not None else []
    column_of = {
        position: column
        for column, position in enumerate(positions)
        if position is not None
    }
    ungapped_reference = (grid.reference or "").replace("-", "")

    features: list[dict[str, Any]] = []
    coding: list[CodingFeature] = []
    if reference_record is not None and grid.reference is not None:
        features, coding = _feature_payload(grid, reference_record, column_of=column_of)

    found = find_disagreements(grid)
    # Those in trimmed consensus ends are counted, not listed; a view cropped
    # to the kept consensus passes how many it left out.
    trimmed_disagreements = hidden_disagreements
    if grid.kept_columns is not None:
        keep_from, keep_to = grid.kept_columns
        kept_found = [
            item for item in found if item.end >= keep_from and item.start <= keep_to
        ]
        trimmed_disagreements += len(found) - len(kept_found)
        found = kept_found
    samples = (
        [SampleGroup(sample_name, tuple(range(len(grid.rows))))]
        if sample_name is not None
        else (
            group_rows_by_sample(grid.rows)
            if group_by_name
            else rows_as_samples(grid.rows)
        )
    )
    # Judged alignments compare samples only where a disagreement is worth a
    # look: weak, outvoted and non-voting calls don't make allele sites.
    sites = allele_sites(
        grid,
        (
            found
            if grid.disagreement_min_quality is None
            else [item for item in found if item.kind not in SKIPPED_DISAGREEMENT_KINDS]
        ),
        coding=coding,
        column_of=column_of,
    )
    frames: list[_FeatureFrames] = []
    sample_frames: _SampleFrames = []
    if grid.reference is not None and coding:
        corrected = _corrected_rows(grid, found)
        sample_bases = _sample_rows(grid, corrected, samples)
        for item in coding:
            sample_frames.append(
                (
                    item,
                    [
                        translate_in_frame(
                            bases, item, reference=grid.reference, column_of=column_of
                        )
                        for bases in sample_bases
                    ],
                )
            )
        for item in coding:
            frames.append(
                _FeatureFrames(
                    item=item,
                    consensus=translate_in_frame(
                        grid.consensus,
                        item,
                        reference=grid.reference,
                        column_of=column_of,
                    ),
                    rows=tuple(
                        translate_in_frame(
                            bases, item, reference=grid.reference, column_of=column_of
                        )
                        for bases in corrected
                    ),
                )
            )

    disagreements = []
    for disagreement in found:
        effects = (
            _disagreement_effects(
                grid, disagreement, frames=frames, positions=positions
            )
            if grid.reference is not None
            else {"feature": None, "effect": None, "with": [], "effects": None}
        )
        disagreements.append(
            {
                "start": disagreement.start,
                "end": disagreement.end,
                "kind": disagreement.kind,
                "why": _disagreement_why(grid, disagreement),
                "rows": list(disagreement.rows),
                **effects,
                "run": _disagreement_run(
                    grid,
                    disagreement,
                    positions=positions,
                    ungapped_reference=ungapped_reference,
                ),
            }
        )

    covered = [column for column, base in enumerate(grid.consensus) if base != _NO_CELL]
    return {
        "version": ALIGNMENT_VIEWER_PAYLOAD_VERSION,
        "id": alignment_id,
        "title": title,
        "kind": grid.kind,
        "length": grid.length,
        "reference": (
            None
            if grid.reference is None
            else {
                "name": grid.reference_name,
                "bases": grid.reference,
                "start": grid.reference_start,
                "length": len(column_of),
                # A circular reference's length: positions round past it to 1.
                "circular": grid.circular_length,
            }
        ),
        "consensus": grid.consensus,
        # The quality the reads against must add up to for a disagreement to
        # be worth a look; None when the alignment isn't judged.
        "judged": grid.disagreement_min_quality,
        "kept": None if grid.kept_columns is None else list(grid.kept_columns),
        "trimmed_disagreements": trimmed_disagreements,
        "position_offset": position_offset,
        "consensus_quals": (
            None
            if grid.consensus_qualities is None
            else base64.b64encode(
                bytes(
                    255 if quality is None else max(0, min(int(quality), 254))
                    for quality in grid.consensus_qualities
                )
            ).decode("ascii")
        ),
        "identity": _identity_codes(grid),
        "covered": [covered[0], covered[-1]] if covered else None,
        "rows": [
            {
                "name": row.name,
                "source": row.source_filename,
                "strand": row.strand,
                "bases": row.bases,
                "quals": base64.b64encode(
                    bytes(
                        255 if quality is None else max(0, min(int(quality), 254))
                        for quality in row.qualities
                    )
                ).decode("ascii"),
                "span": list(row.span) if row.span is not None else None,
                "trace": _row_trace(row, row_sources.get(row.source_filename)),
                "query": _row_query(row),
                "read": (
                    dict(row_reads[row.source_filename])
                    if row.source_filename in row_reads
                    else None
                ),
            }
            for row in grid.rows
        ],
        "disagreements": disagreements,
        "samples": [
            {"name": sample.name, "rows": list(sample.rows)} for sample in samples
        ],
        "sites": _with_sample_proteins(
            _with_outcomes(
                sample_allele_payload(grid, sites, samples), disagreements, samples
            ),
            sample_frames,
            samples=samples,
            disagreements=disagreements,
            positions=positions,
        ),
        "sample_proteins": _sample_proteins_payload(sample_frames, positions=positions),
        "sample_frames": [
            {
                "feature": item.index,
                "samples": [
                    _encode_all_codons(frame) if frame is not None else None
                    for frame in frames
                ],
            }
            for item, frames in sample_frames
            if any(frame is not None for frame in frames)
        ],
        "features": features,
        "frames": _frames_payload(frames),
        "proteins": _proteins_payload(frames, positions=positions),
        "low_quality": LOW_QUALITY,
        "tree": sample_tree_for(grid, samples, abouts=sample_abouts),
        # How reads became samples: by their sample name, or each on its own;
        # how many samples have more than one read (when none, the two are
        # the same); and how many tips each read on its own would make, so
        # that the Samples tab can offer that when the samples are too few
        # for a tree.
        "grouping": {
            "by": "name" if group_by_name else "read",
            "shared_names": shared_name_count(grid.rows),
            "read_tips": (
                len(grid.rows) + (grid.reference is not None)
                if sample_name is None and grid.kind in _TREE_KINDS
                else 0
            ),
        },
    }


__all__ = [
    "ALIGNMENT_VIEWER_PAYLOAD_VERSION",
    "SKIPPED_DISAGREEMENT_KINDS",
    "AlignmentGrid",
    "AlignmentGridRow",
    "AlignmentKind",
    "AlleleSite",
    "Disagreement",
    "SampleGroup",
    "TRACE_SAMPLES_PER_COLUMN",
    "allele_sites",
    "build_alignment_viewer_payload",
    "find_disagreements",
    "indel_run",
    "grid_for_computed_alignment",
    "grid_for_computed_assembly",
    "grid_from_multi_assembly",
    "crop_to_kept",
    "trimmed_disagreement_count",
    "reverse_complement_grid",
    "with_kept_consensus",
    "grid_from_pairwise",
    "grid_from_reference_multi",
    "grid_from_reference_single",
    "group_rows_by_sample",
    "row_sample_names",
    "rows_as_samples",
    "shared_name_count",
    "read_on_strand",
    "reference_record_for",
    "sample_allele_payload",
]
