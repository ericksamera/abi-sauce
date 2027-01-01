"""The multi-read engine on reads that join through each other."""

from __future__ import annotations

import random

from abi_sauce.assembly_multi import assemble_trimmed_multi
from abi_sauce.assembly_types import AssemblyConfig, MultiAssemblyResult
from abi_sauce.models import SequenceRecord
from abi_sauce.trimming import TrimConfig, trim_sequence_record

_COMPLEMENT = str.maketrans("ACGT", "TGCA")
_random = random.Random(11)
TEMPLATE = "".join(_random.choice("ACGT") for _ in range(2600))
UNRELATED = "".join(_random.choice("ACGT") for _ in range(1200))


def _reverse(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def _assemble(**reads: str) -> MultiAssemblyResult:
    records = {
        name: SequenceRecord(
            record_id=name,
            name=name,
            description="",
            sequence=sequence,
            source_format="abi",
            qualities=[40] * len(sequence),
        )
        for name, sequence in reads.items()
    }
    return assemble_trimmed_multi(
        source_filenames=tuple(records),
        raw_records_by_source_filename=records,
        trim_results_by_source_filename={
            name: trim_sequence_record(record, TrimConfig())
            for name, record in records.items()
        },
        config=AssemblyConfig(min_overlap_length=30, min_percent_identity=80.0),
    )


def _joined(result: MultiAssemblyResult) -> set[str]:
    return {member.source_filename for member in result.members if member.included}


def test_a_walk_joins_through_its_middle_reads() -> None:
    # In no order, two reads reversed, and the longest in the middle of the walk.
    result = _assemble(
        d=_reverse(TEMPLATE[1800:2450]),
        a=TEMPLATE[0:700],
        c=TEMPLATE[1150:1900],
        b=_reverse(TEMPLATE[600:1250]),
    )
    assert result.accepted
    assert _joined(result) == {"a", "b", "c", "d"}
    assert result.consensus_sequence == TEMPLATE[0:2450]
    assert result.other_contigs == ()
    # Rows, columns and the reads' own positions still line up.
    for index, row in zip(
        result.included_member_indices, result.aligned_member_sequences, strict=True
    ):
        assert len(row) == len(result.columns)
        bases = row.replace("-", "")
        positions = [
            cell.query_index
            for column in result.columns
            for cell in column.member_cells
            if cell.member_index == index and not cell.is_gap
        ]
        assert positions == list(range(len(bases)))


def test_a_reads_overlap_is_with_the_others_not_with_itself() -> None:
    result = _assemble(a=TEMPLATE[0:700], b=TEMPLATE[600:1250], c=TEMPLATE[1150:1800])
    overlaps = {item.source_filename: item.overlap_length for item in result.members}
    assert (overlaps["b"], overlaps["c"]) == (100, 100)


def test_the_reads_outvote_a_wrong_base_in_the_backbone() -> None:
    # b reaches furthest past a, so its bases extend the backbone; one is wrong.
    wrong = TEMPLATE[500:900] + "A" + TEMPLATE[900:1400]
    result = _assemble(
        a=TEMPLATE[0:1000],
        b=wrong[:600] + ("C" if wrong[600] != "C" else "G") + wrong[601:],
        c=TEMPLATE[700:1350],
        d=TEMPLATE[1250:1900],
        e=TEMPLATE[800:1380],
    )
    assert _joined(result) == {"a", "b", "c", "d", "e"}
    assert result.consensus_sequence == TEMPLATE[0:1900]


def test_an_unrelated_read_is_left_out_of_a_walk() -> None:
    result = _assemble(
        a=TEMPLATE[0:700],
        b=TEMPLATE[600:1250],
        c=TEMPLATE[1150:1800],
        z=UNRELATED[:650],
    )
    assert _joined(result) == {"a", "b", "c"}
    [left] = [member for member in result.members if not member.included]
    assert left.inclusion_reason


def test_the_largest_contig_wins_and_the_others_are_named() -> None:
    # The longest read of all joins nothing.
    result = _assemble(
        lone=UNRELATED,
        a=TEMPLATE[0:700],
        b=TEMPLATE[600:1250],
        c=TEMPLATE[550:1200],
        x=TEMPLATE[1500:2100],
        y=_reverse(TEMPLATE[2000:2600]),
    )
    assert result.accepted
    assert _joined(result) == {"a", "b", "c"}
    assert result.consensus_sequence == TEMPLATE[0:1250]
    assert result.other_contigs == (("x", "y"),)
