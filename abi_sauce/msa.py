"""Align reads with each other, with no reference: a multiple alignment (MSA).

Every read gets a row on shared columns, and an insertion that several reads
share is one column. Two routes give the same result type
(``MultiAssemblyResult``), so the consensus, the viewer and the exports are
those of an assembly:

- **MAFFT**, when ``mafft`` is on the PATH: ``mafft --auto --adjustdirection``
  aligns all the reads at once. Reads go in by number rather than by name, and
  MAFFT marks a read it reverse-complemented with ``_R_``.
- **Built-in**, otherwise (or when MAFFT fails): the Assembly page's multi-read
  engine, with every read aligned to the most central read (the one sharing the
  most 15-base words with the others) and insertions merged column by column.

Either way the alignment reads on the strand of its first read, and the
consensus is called as an assembly's: votes weighted by quality, gaps voting
(``abi_sauce.consensus_calling``).

MAFFT has no notion of quality and never rejects a read: an unrelated read is
placed anyway. So every read is checked afterwards against the consensus,
over the columns that other reads cover too, with the overlap and identity
thresholds of the alignment's config. Reads that fail are left out with the
reason, and the consensus is called again without them. An MSA also assumes
the reads cover one region (one amplicon from many samples); reads tiling a
longer region (a primer walk) don't all overlap, and those that land nowhere
fail the check.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Final

from abi_sauce.alignment_policy import identity_percent, oriented_qualities
from abi_sauce.assembly_multi import assemble_trimmed_multi
from abi_sauce.assembly_types import (
    AssemblyConfig,
    AssemblyStrand,
    MultiAssemblyColumn,
    MultiAssemblyMember,
    MultiAssemblyMemberCell,
    MultiAssemblyResult,
)
from abi_sauce.consensus_calling import ConsensusCall, call_consensus
from abi_sauce.models import SequenceRecord
from abi_sauce.orientation import reverse_complement_sequence
from abi_sauce.oriented_reads import PreparedTrimmedRead, prepare_trimmed_reads
from abi_sauce.reference_screen import SCREEN_WORD
from abi_sauce.trace_coordinates import trace_position_for_oriented_query_index
from abi_sauce.trimming import TrimResult

BUILT_IN: Final[str] = "built-in"
NOT_INSTALLED: Final[str] = "MAFFT isn't installed"
# A plate of 96 reads takes MAFFT 5-30 s on two cores.
MAFFT_TIMEOUT_SECONDS: Final[float] = 300.0
# Set to "0" to never look for MAFFT (the built-in aligner is used).
MAFFT_ENV: Final[str] = "ABI_SAUCE_MAFFT"
_REVERSED_PREFIX: Final[str] = "_R_"
_GAP: Final[str] = "-"
_COMPLEMENT: Final[dict[int, int]] = str.maketrans(
    "ACGTRYKMBVDHNacgtrykmbvdhn", "TGCAYRMKVBHDNtgcayrmkvbhdn"
)


class MafftError(RuntimeError):
    """MAFFT could not align the reads; the built-in aligner is used instead."""


@dataclass(frozen=True, slots=True)
class _Row:
    """One read on the alignment's columns."""

    member_index: int
    read: PreparedTrimmedRead
    strand: AssemblyStrand
    # One character per column: "-" where the read has no base.
    gapped: str


@dataclass(frozen=True, slots=True)
class _Left:
    """A read left out, and what is known of it."""

    reason: str
    strand: AssemblyStrand = "forward"
    overlap: int | None = None
    identity: float | None = None


# ---- MAFFT -----------------------------------------------------------------------


def mafft_turned_off() -> bool:
    """Whether ``ABI_SAUCE_MAFFT=0`` asks for the built-in aligner."""
    return os.environ.get(MAFFT_ENV, "").strip() == "0"


def find_mafft() -> str | None:
    """The path of ``mafft`` on the PATH, unless ``ABI_SAUCE_MAFFT=0``."""
    if mafft_turned_off():
        return None
    return shutil.which("mafft")


def no_mafft_reason() -> str:
    """Why MAFFT isn't used when ``find_mafft`` finds none."""
    if mafft_turned_off():
        return f"MAFFT is turned off ({MAFFT_ENV}=0)"
    return NOT_INSTALLED


@lru_cache(maxsize=8)
def mafft_version(path: str) -> str | None:
    """MAFFT's version ("v7.505"), or None if it doesn't run."""
    try:
        completed = subprocess.run(
            [path, "--version"],
            capture_output=True,
            text=True,
            timeout=20,
            check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    text = (completed.stderr or completed.stdout or "").strip()
    first = text.split()[0] if text.split() else ""
    return first if first.startswith("v") else None


def aligner_label(path: str | None) -> str:
    """What will align the reads: "MAFFT v7.505", "MAFFT" or "built-in"."""
    if path is None:
        return BUILT_IN
    version = mafft_version(path)
    return f"MAFFT {version}" if version else "MAFFT"


def _parse_fasta(text: str) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name: str | None = None
    lines: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(lines)))
            name, lines = line[1:].strip(), []
        elif line and name is not None:
            lines.append(line)
    if name is not None:
        records.append((name, "".join(lines)))
    return records


def mafft_align(
    sequences: Sequence[str],
    *,
    path: str,
    timeout: float = MAFFT_TIMEOUT_SECONDS,
) -> list[tuple[AssemblyStrand, str]]:
    """Each sequence's strand and gapped row, in input order.

    MAFFT keeps the first sequence's strand and turns the others to match it.
    """
    with tempfile.TemporaryDirectory(prefix="abi_sauce_msa_") as folder:
        fasta = Path(folder) / "reads.fa"
        fasta.write_text(
            "".join(
                f">s{index}\n{sequence}\n" for index, sequence in enumerate(sequences)
            ),
            encoding="ascii",
            errors="replace",
        )
        try:
            completed = subprocess.run(
                [path, "--auto", "--adjustdirection", "--quiet", str(fasta)],
                capture_output=True,
                text=True,
                timeout=timeout,
                check=False,
            )
        except subprocess.TimeoutExpired as exc:
            raise MafftError(f"MAFFT took longer than {timeout:.0f} s") from exc
        except OSError as exc:
            raise MafftError(f"MAFFT didn't start ({exc})") from exc
    if completed.returncode != 0:
        lines = (completed.stderr or "").strip().splitlines()
        detail = lines[-1] if lines else f"exit code {completed.returncode}"
        raise MafftError(f"MAFFT failed: {detail}")
    rows: dict[int, tuple[AssemblyStrand, str]] = {}
    for name, gapped in _parse_fasta(completed.stdout):
        strand: AssemblyStrand = "forward"
        if name.startswith(_REVERSED_PREFIX):
            strand, name = "reverse_complement", name[len(_REVERSED_PREFIX) :]
        if not name.startswith("s") or not name[1:].isdigit():
            raise MafftError(f"MAFFT returned an unexpected name: {name}")
        rows[int(name[1:])] = (strand, gapped.upper())
    if sorted(rows) != list(range(len(sequences))):
        raise MafftError("MAFFT didn't return every read")
    return [rows[index] for index in range(len(sequences))]


# ---- the built-in route -------------------------------------------------------------


def _canonical_words(sequence: str) -> set[str]:
    sequence = sequence.upper()
    words: set[str] = set()
    for index in range(len(sequence) - SCREEN_WORD + 1):
        word = sequence[index : index + SCREEN_WORD]
        if "N" in word:
            continue
        words.add(min(word, word.translate(_COMPLEMENT)[::-1]))
    return words


def shared_words(sequences: Mapping[str, str]) -> dict[str, dict[str, int]]:
    """For each pair of sequences, how many 15-base words (either strand) they share."""
    words = {name: _canonical_words(sequence) for name, sequence in sequences.items()}
    names = list(sequences)
    shared: dict[str, dict[str, int]] = {name: {} for name in names}
    for position, first in enumerate(names):
        for second in names[position + 1 :]:
            count = len(words[first] & words[second])
            shared[first][second] = shared[second][first] = count
    return shared


def central_read(sequences: Mapping[str, str]) -> str:
    """The sequence that shares the most 15-base words with the others.

    Ties go to the longer one, then to the earlier one.
    """
    if not sequences:
        raise ValueError("no sequences")
    words = {name: _canonical_words(sequence) for name, sequence in sequences.items()}
    counts: Counter[str] = Counter()
    for name_words in words.values():
        counts.update(name_words)
    order = {name: position for position, name in enumerate(sequences)}
    return max(
        sequences,
        key=lambda name: (
            sum(counts[word] - 1 for word in words[name]),
            len(sequences[name]),
            -order[name],
        ),
    )


def _built_in_rows(
    reads: Sequence[tuple[int, PreparedTrimmedRead]],
    *,
    raw_records: Mapping[str, SequenceRecord],
    trim_results: Mapping[str, TrimResult],
    config: AssemblyConfig,
) -> tuple[list[_Row], dict[int, _Left], int]:
    """Every read aligned to the central one: rows, reads left out, the seed."""
    by_name = {read.source_filename: (index, read) for index, read in reads}
    seed = central_read(
        {read.source_filename: read.display_sequence for _, read in reads}
    )
    result = assemble_trimmed_multi(
        source_filenames=[read.source_filename for _, read in reads],
        raw_records_by_source_filename=dict(raw_records),
        trim_results_by_source_filename=dict(trim_results),
        config=config,
        seed_source_filename=seed,
    )
    members = {member.member_index: member for member in result.members}
    rows: list[_Row] = []
    for member_index, gapped in zip(
        result.included_member_indices, result.aligned_member_sequences, strict=True
    ):
        member = members[member_index]
        index, read = by_name[member.source_filename]
        rows.append(_Row(index, read, member.chosen_orientation, gapped))
    left = {
        by_name[member.source_filename][0]: _Left(
            reason=_built_in_reason(member.inclusion_reason, seed=by_name[seed][1]),
            strand=member.chosen_orientation,
            overlap=member.overlap_length,
            identity=member.percent_identity,
        )
        for member in result.members
        if not member.included
    }
    return rows, left, by_name[seed][0]


def _built_in_reason(reason: str | None, *, seed: PreparedTrimmedRead) -> str:
    text = reason or "not placed"
    name = Path(seed.source_filename).stem
    return f"{text}, against {name} (the read the others are aligned to)"


# ---- rows to a result -----------------------------------------------------------------


def _oriented(read: PreparedTrimmedRead, strand: AssemblyStrand) -> str:
    if strand == "forward":
        return read.display_sequence
    return reverse_complement_sequence(read.display_sequence)


def _flipped(row: _Row) -> _Row:
    return _Row(
        row.member_index,
        row.read,
        "forward" if row.strand == "reverse_complement" else "reverse_complement",
        row.gapped.translate(_COMPLEMENT)[::-1],
    )


def _checked_row(row: _Row) -> _Row:
    bases = sum(1 for character in row.gapped if character != _GAP)
    if bases != len(row.read.display_sequence):
        raise MafftError(
            f"the aligner returned {bases} bases for {row.read.display_name}, "
            f"which has {len(row.read.display_sequence)}"
        )
    return row


def _cells(row: _Row, columns: Sequence[int]) -> list[MultiAssemblyMemberCell]:
    """The read's cell in each of ``columns``."""
    sequence = _oriented(row.read, row.strand)
    qualities = oriented_qualities(row.read.display_qualities, strand=row.strand)
    query_of: dict[int, int] = {}
    query = 0
    for column, character in enumerate(row.gapped):
        if character != _GAP:
            query_of[column] = query
            query += 1
    cells: list[MultiAssemblyMemberCell] = []
    for column in columns:
        query_index = query_of.get(column)
        if query_index is None:
            cells.append(
                MultiAssemblyMemberCell(
                    member_index=row.member_index,
                    base=_GAP,
                    query_index=None,
                    query_pos=None,
                    quality=None,
                    trace_x=None,
                    is_gap=True,
                )
            )
            continue
        cells.append(
            MultiAssemblyMemberCell(
                member_index=row.member_index,
                base=sequence[query_index],
                query_index=query_index,
                query_pos=query_index + 1,
                quality=None if qualities is None else int(qualities[query_index]),
                trace_x=trace_position_for_oriented_query_index(
                    raw_record=row.read.raw_record,
                    trim_result=row.read.trim_result,
                    oriented_query_index=query_index,
                    strand=row.strand,
                ),
                is_gap=False,
            )
        )
    return cells


def _call(
    cells: Sequence[Sequence[MultiAssemblyMemberCell]],
    rows: Sequence[_Row],
    config: AssemblyConfig,
) -> list[ConsensusCall]:
    return call_consensus(
        [[(cell.base, cell.quality) for cell in row_cells] for row_cells in cells],
        min_quality=config.min_consensus_quality,
        strands=[row.strand for row in rows],
        mixed=config.mixed_base_rule(),
    )


def _depths(cells: Sequence[Sequence[MultiAssemblyMemberCell]]) -> list[int]:
    """How many reads have a base in each column."""
    width = len(cells[0]) if cells else 0
    return [
        sum(not row_cells[column].is_gap for row_cells in cells)
        for column in range(width)
    ]


def _agreement(
    row_cells: Sequence[MultiAssemblyMemberCell],
    calls: Sequence[ConsensusCall],
    depths: Sequence[int],
) -> tuple[int, float]:
    """A read's overlap with the others and its identity to the consensus there.

    Columns count where the read has a base, the consensus has a base (not N),
    and another read has a base too.
    """
    overlap = matches = 0
    for column, cell in enumerate(row_cells):
        if cell.is_gap or depths[column] < 2:
            continue
        consensus = calls[column].base
        if consensus in (_GAP, "N"):
            continue
        overlap += 1
        matches += cell.base.upper() == consensus
    return overlap, identity_percent(matches, overlap)


def _rejection(overlap: int, identity: float, config: AssemblyConfig) -> str | None:
    if overlap <= 0:
        return "doesn't overlap the other reads"
    if overlap < config.min_overlap_length:
        return (
            f"overlaps the other reads by only {overlap} bases "
            f"(below {config.min_overlap_length})"
        )
    if identity < config.min_percent_identity:
        return (
            f"only {identity:.1f}% identical to the consensus over {overlap} bases "
            f"(below {config.min_percent_identity:.0f}%)"
        )
    return None


def _grid(
    rows: Sequence[_Row],
) -> tuple[list[int], list[list[MultiAssemblyMemberCell]]]:
    """The columns holding a base of some row, and each row's cells in them."""
    width = max((len(row.gapped) for row in rows), default=0)
    columns = [
        column
        for column in range(width)
        if any(column < len(row.gapped) and row.gapped[column] != _GAP for row in rows)
    ]
    return columns, [_cells(row, columns) for row in rows]


def _columns(
    cells: Sequence[Sequence[MultiAssemblyMemberCell]],
    calls: Sequence[ConsensusCall],
) -> list[MultiAssemblyColumn]:
    columns: list[MultiAssemblyColumn] = []
    for column, call in enumerate(calls):
        column_cells = tuple(row_cells[column] for row_cells in cells)
        bases = [cell for cell in column_cells if not cell.is_gap]
        support: Counter[str] = Counter(cell.base for cell in bases)
        quality_sums: dict[str, int] = {}
        for cell in bases:
            quality_sums[cell.base] = quality_sums.get(cell.base, 0) + int(
                cell.quality or 0
            )
        columns.append(
            MultiAssemblyColumn(
                column_index=column + 1,
                consensus_base=call.base,
                resolution=call.resolution,
                member_cells=column_cells,
                support_counts=tuple(
                    sorted(support.items(), key=lambda item: (-item[1], item[0]))
                ),
                quality_sums=tuple(sorted(quality_sums.items())),
                non_gap_member_count=len(bases),
                gap_member_count=len(column_cells) - len(bases),
                ambiguous=call.base == "N",
                consensus_quality=call.quality,
            )
        )
    return columns


def _result(
    *,
    prepared: Sequence[PreparedTrimmedRead],
    rows: Sequence[_Row],
    left: Mapping[int, _Left],
    seed: int,
    config: AssemblyConfig,
    aligner: str,
    aligner_note: str | None,
) -> MultiAssemblyResult:
    rows = list(rows)
    left = dict(left)
    agreement: dict[int, tuple[int, float]] = {}
    if len(rows) >= 2:
        # Check each read against the consensus, then call it again without
        # the reads that fail.
        _columns_at, cells = _grid(rows)
        calls = _call(cells, rows, config)
        depths = _depths(cells)
        kept: list[_Row] = []
        for position, row in enumerate(rows):
            overlap, identity = _agreement(cells[position], calls, depths)
            reason = _rejection(overlap, identity, config)
            if reason is None:
                kept.append(row)
            else:
                left[row.member_index] = _Left(reason, row.strand, overlap, identity)
        if len(kept) != len(rows):
            rows = kept
    _columns_at, cells = _grid(rows)
    calls = _call(cells, rows, config) if rows else []
    depths = _depths(cells)
    for position, row in enumerate(rows):
        agreement[row.member_index] = _agreement(cells[position], calls, depths)
    columns = _columns(cells, calls)

    included = tuple(row.member_index for row in rows)
    rows_by_index = {row.member_index: row for row in rows}
    members: list[MultiAssemblyMember] = []
    for index, read in enumerate(prepared):
        placed = rows_by_index.get(index)
        out = left.get(index, _Left("trimmed read is empty"))
        metrics: tuple[int | None, float | None] = (
            agreement[index] if placed is not None else (out.overlap, out.identity)
        )
        members.append(
            MultiAssemblyMember(
                member_index=index,
                source_filename=read.source_filename,
                display_name=read.display_name,
                chosen_orientation=placed.strand if placed is not None else out.strand,
                included=placed is not None,
                inclusion_reason=None if placed is not None else out.reason,
                trimmed_length=read.trimmed_length,
                has_trace_data=read.has_trace_data,
                has_qualities=read.has_qualities,
                is_seed=index == seed,
                overlap_length=metrics[0],
                percent_identity=metrics[1],
            )
        )

    gapped_consensus = "".join(call.base for call in calls)
    consensus = "".join(base for base in gapped_consensus if base != _GAP)
    accepted, reason = True, None
    if len(rows) < 2:
        accepted = False
        reason = (
            "fewer than 2 reads have bases kept"
            if len([read for read in prepared if read.display_sequence]) < 2
            else "fewer than 2 reads fit the alignment"
        )
    elif not consensus:
        accepted, reason = False, "no consensus columns could be derived"
    return MultiAssemblyResult(
        members=tuple(members),
        seed_member_index=seed,
        accepted=accepted,
        rejection_reason=reason,
        included_member_indices=included,
        aligned_member_sequences=tuple(
            "".join(cell.base for cell in row_cells) for row_cells in cells
        ),
        gapped_consensus=gapped_consensus,
        consensus_sequence=consensus,
        columns=tuple(columns),
        included_member_count=len(included),
        excluded_member_count=len(prepared) - len(included),
        ambiguous_column_count=sum(column.ambiguous for column in columns),
        consensus_qualities=tuple(call.quality for call in calls if call.base != _GAP),
        consensus_depths=tuple(call.depth for call in calls if call.base != _GAP),
        aligner=aligner,
        aligner_note=aligner_note,
    )


def align_reads(
    *,
    source_filenames: Sequence[str],
    raw_records_by_source_filename: Mapping[str, SequenceRecord],
    trim_results_by_source_filename: Mapping[str, TrimResult],
    config: AssemblyConfig | None = None,
    mafft: str | None = None,
    look_for_mafft: bool = True,
) -> MultiAssemblyResult:
    """A multiple alignment of the trimmed reads, on the first read's strand.

    MAFFT at ``mafft``, else the one on the PATH (unless ``look_for_mafft``
    is False); the built-in aligner when there is none or it fails.
    """
    resolved_config = AssemblyConfig() if config is None else config
    prepared = prepare_trimmed_reads(
        source_filenames=source_filenames,
        raw_records_by_source_filename=raw_records_by_source_filename,
        trim_results_by_source_filename=trim_results_by_source_filename,
    )
    reads = [
        (index, read) for index, read in enumerate(prepared) if read.display_sequence
    ]
    seed = reads[0][0] if reads else 0
    path = mafft if mafft is not None else (find_mafft() if look_for_mafft else None)
    note: str | None = None
    if path is None and look_for_mafft:
        note = no_mafft_reason()
    rows: list[_Row] | None = None
    left: dict[int, _Left] = {}
    aligner = BUILT_IN
    if len(reads) >= 2 and path is not None:
        try:
            aligned = mafft_align(
                [read.display_sequence for _, read in reads], path=path
            )
            rows = [
                _checked_row(_Row(index, read, strand, gapped))
                for (index, read), (strand, gapped) in zip(reads, aligned, strict=True)
            ]
            aligner = aligner_label(path)
        except MafftError as exc:
            note, rows = str(exc), None
    if rows is None and len(reads) >= 2:
        rows, left, seed = _built_in_rows(
            reads,
            raw_records=raw_records_by_source_filename,
            trim_results=trim_results_by_source_filename,
            config=resolved_config,
        )
        rows = [_checked_row(row) for row in rows]
    if rows is None:
        # Fewer than two reads: nothing to align them with.
        rows = [
            _Row(index, read, "forward", read.display_sequence) for index, read in reads
        ]
    # Read on the strand of the first read (MAFFT already does).
    if rows and rows[0].strand == "reverse_complement":
        rows = [_flipped(row) for row in rows]
        left = {
            index: _Left(
                out.reason,
                (
                    "forward"
                    if out.strand == "reverse_complement"
                    else "reverse_complement"
                ),
                out.overlap,
                out.identity,
            )
            for index, out in left.items()
        }
    return _result(
        prepared=prepared,
        rows=rows,
        left=left,
        seed=seed,
        config=resolved_config,
        aligner=aligner,
        aligner_note=note,
    )


__all__ = [
    "BUILT_IN",
    "MAFFT_ENV",
    "NOT_INSTALLED",
    "MafftError",
    "align_reads",
    "aligner_label",
    "central_read",
    "find_mafft",
    "mafft_align",
    "mafft_turned_off",
    "mafft_version",
    "no_mafft_reason",
    "shared_words",
]
