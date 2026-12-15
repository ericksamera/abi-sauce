"""Assemblies: quality-weighted consensus, its qualities, and which strand."""

from __future__ import annotations

import random

from abi_sauce.alignment_viewer import (
    build_alignment_viewer_payload,
    grid_for_computed_assembly,
    reverse_complement_grid,
)
from abi_sauce.assembly_exports import reverse_complement_alignment_fasta
from abi_sauce.assembly_pairwise import assemble_trimmed_pair
from abi_sauce.assembly_state import AssemblyDefinition
from abi_sauce.assembly_types import AssemblyConfig, AssemblyResult
from abi_sauce.export import to_fastq
from abi_sauce.models import SequenceRecord, SequenceUpload
from abi_sauce.services.assembly_compute import compute_saved_assembly
from abi_sauce.services.batch_parse import parse_uploads
from abi_sauce.services.batch_trim import apply_trim_configs
from abi_sauce.trimming import TrimConfig, trim_sequence_record
from tests.test_assembly import make_record

_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _rc(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def test_a_single_reads_extra_base_is_outvoted() -> None:
    template = "ACGTACCGTTAGCATGCAGT" * 3
    left = make_record(name="left", sequence=template, qualities=[40] * 60)
    # The right read has an extra G at Q15 in the middle of a stretch the
    # left read covers at Q40; and a Q8 base on its own at the end.
    extra = template[:30] + "G" + template[30:] + "T"

    def assembled(extra_quality: int) -> AssemblyResult:
        right = make_record(
            name="right",
            sequence=extra,
            qualities=[40] * 30 + [extra_quality] + [40] * 30 + [8],
        )
        return assemble_trimmed_pair(
            left_source_filename="left.ab1",
            left_raw_record=left,
            left_trim_result=trim_sequence_record(left, TrimConfig()),
            right_source_filename="right.ab1",
            right_raw_record=right,
            right_trim_result=trim_sequence_record(right, TrimConfig()),
            config=AssemblyConfig(min_overlap_length=20, min_percent_identity=90.0),
        )

    result = assembled(15)
    assert result.accepted
    # The extra G is gone; the lone Q8 base is N.
    assert result.consensus_sequence == template + "N"
    assert len(result.consensus_qualities) == len(result.consensus_sequence)
    assert result.consensus_qualities[0] == 80
    assert result.consensus_qualities[-1] == 8
    gap_column = next(column for column in result.columns if column.left_base == "-")
    assert (gap_column.consensus_base, gap_column.consensus_quality) == ("-", 25)
    # A good extra base (Q25) that the gap leads by only Q15: the reads can't
    # tell whether a base is there, so it is N rather than dropped.
    unsure = assembled(25)
    assert unsure.consensus_sequence == template[:30] + "N" + template[30:] + "N"
    # And an equal one (Q40 against Q40) is N, not decided by "-" sorting first.
    tie = assembled(40)
    assert tie.consensus_sequence == template[:30] + "N" + template[30:] + "N"


def _batch(records: dict[str, SequenceRecord]):
    parsed = parse_uploads(
        [SequenceUpload(name, b"x") for name in records],
        parse_upload=lambda upload: records[upload.filename],
    )
    return apply_trim_configs(parsed, default_trim_config=TrimConfig())


def _walk_records() -> tuple[str, dict[str, SequenceRecord]]:
    rng = random.Random(4)
    template = "".join(rng.choice("ACGT") for _ in range(120))
    records = {
        # The first read is forward; the longest is a reverse read.
        "a_F.ab1": make_record(name="a_F", sequence=template[:70], qualities=[40] * 70),
        "b_R.ab1": make_record(
            name="b_R", sequence=_rc(template[20:120]), qualities=[35] * 100
        ),
        "c_F.ab1": make_record(
            name="c_F", sequence=template[40:110], qualities=[30] * 70
        ),
    }
    return template, records


def test_an_assembly_reads_on_its_first_reads_strand_and_can_be_flipped() -> None:
    template, records = _walk_records()
    batch = _batch(records)
    definition = AssemblyDefinition(
        assembly_id="assembly-1",
        name="walk",
        source_filenames=("a_F.ab1", "b_R.ab1", "c_F.ab1"),
        engine_kind="multi",
        config=AssemblyConfig(min_overlap_length=20),
    )
    computed = compute_saved_assembly(batch, definition)
    assert computed.status == "ok"
    # The engine built it on the longest read, b_R: it is shown flipped, so it
    # reads like a_F, and exports that way.
    assert computed.flipped
    assert computed.consensus_record is not None
    assert computed.consensus_record.sequence == template
    qualities = computed.consensus_record.qualities
    assert qualities is not None and len(qualities) == len(template)
    assert to_fastq(computed.consensus_record).startswith("@walk")

    grid = grid_for_computed_assembly(computed)
    assert grid is not None
    flipped = reverse_complement_grid(
        grid,
        kept_lengths={
            name: result.trimmed_length for name, result in batch.trim_results.items()
        },
    )
    assert flipped.consensus.strip() == template
    strands = {row.source_filename: row.strand for row in flipped.rows}
    assert strands == {
        "a_F.ab1": "forward",
        "b_R.ab1": "reverse_complement",
        "c_F.ab1": "forward",
    }
    a_row = next(row for row in flipped.rows if row.source_filename == "a_F.ab1")
    assert [index for index in a_row.query_indices if index is not None][:3] == [
        0,
        1,
        2,
    ]
    payload = build_alignment_viewer_payload(
        flipped, alignment_id="assembly-1", title="walk", sample_name="walk"
    )
    assert payload["consensus_quals"]

    # Reverse-complemented on request: the other strand.
    flipped_back = compute_saved_assembly(
        batch,
        AssemblyDefinition(
            assembly_id="assembly-1",
            name="walk",
            source_filenames=("a_F.ab1", "b_R.ab1", "c_F.ab1"),
            engine_kind="multi",
            config=AssemblyConfig(min_overlap_length=20),
            reverse_complement=True,
        ),
    )
    assert not flipped_back.flipped
    assert flipped_back.consensus_record is not None
    assert flipped_back.consensus_record.sequence == _rc(template)


def test_alignment_fasta_flips_every_row_and_keeps_names() -> None:
    text = ">a\nAC-GT\n>consensus\nACNGT\n"
    assert reverse_complement_alignment_fasta(text) == ">a\nAC-GT\n>consensus\nACNGT\n"
    assert reverse_complement_alignment_fasta(">a\nAAC-G\n") == ">a\nC-GTT\n"
