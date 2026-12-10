"""Trimming an assembly's consensus ends, and what decides whether reads join."""

from __future__ import annotations

import random

from abi_sauce.alignment_policy import IDENTITY_MIN_GOOD_COLUMNS, identity_percent
from abi_sauce.alignment_viewer import (
    build_alignment_viewer_payload,
    crop_to_kept,
    grid_for_computed_assembly,
    reverse_complement_grid,
    trimmed_disagreement_count,
    with_kept_consensus,
)
from abi_sauce.assembly_pairwise import assemble_trimmed_pair
from abi_sauce.assembly_state import AssemblyDefinition
from abi_sauce.assembly_types import AssemblyConfig
from abi_sauce.consensus_calling import Vote, call_column, kept_range
from abi_sauce.export import to_fastq
from abi_sauce.services.assembly_compute import compute_saved_assembly
from abi_sauce.trimming import TrimConfig, trim_sequence_record
from tests.test_assembly import make_record
from tests.test_assembly_quality_and_strand import _batch, _rc


def test_the_ends_are_trimmed_up_to_a_run_of_good_bases() -> None:
    weak, good = 8, 40
    qualities = [weak] * 5 + [good] * 3 + [weak] + [good] * 30 + [weak] * 4
    # A short good stretch near the end doesn't stop the trim; a run does.
    assert kept_range(qualities, run=20, min_quality=20) == (9, 39)
    # Inside, a weak base stays.
    inside = [good] * 25 + [weak] + [good] * 25
    assert kept_range(inside, run=20, min_quality=20) == (0, 51)
    # Run 0 keeps everything; no good run anywhere trims nothing.
    assert kept_range(qualities, run=0, min_quality=20) == (0, len(qualities))
    assert kept_range([weak] * 50, run=20, min_quality=20) is None
    # A consensus shorter than the run needs all its bases good.
    assert kept_range([good] * 10, run=20, min_quality=20) == (0, 10)
    # Ends one read covers are trimmed on request.
    depths = [1] * 10 + [2] * 30 + [1] * 10
    assert kept_range([good] * 50, depths, run=20, min_quality=20) == (0, 50)
    assert kept_range([good] * 50, depths, run=20, min_quality=20, min_depth=2) == (
        10,
        40,
    )


def test_mixed_base_calls_dont_vote() -> None:
    # A read's W (A or T) or N says nothing about the column.
    assert call_column([Vote("W", 40), Vote("A", 30)]).base == "A"
    assert call_column([Vote("W", 40), Vote("A", 30)]).quality == 30
    assert call_column([Vote("K", 40), Vote("R", 40)]).base == "N"
    # Each read covering the column counts in its depth, voting or not.
    assert call_column([Vote("W", 40), Vote("A", 30)]).depth == 2


def test_identity_counts_good_columns_when_there_are_enough() -> None:
    enough = IDENTITY_MIN_GOOD_COLUMNS
    # 40 columns, 30 matching; of the 25 good ones, 24 match.
    assert identity_percent(30, 40, good_matches=24, good_length=25) == 96.0
    # Too few good columns: every column counts.
    assert identity_percent(
        30, 40, good_matches=enough - 2, good_length=enough - 1
    ) == (75.0)
    assert identity_percent(0, 0) == 0.0


def test_a_weak_tail_doesnt_stop_two_reads_joining() -> None:
    rng = random.Random(11)
    template = "".join(rng.choice("ACGT") for _ in range(160))
    left = make_record(name="left", sequence=template[:120], qualities=[40] * 120)
    # The right read's first 30 bases are noisy at Q5, every other one
    # miscalled, overlapping the left read's 60-90; its next 30 overlap the
    # left read's last 30 well.
    right_sequence = template[60:160]
    noisy = list(right_sequence)
    for index in range(0, 30, 2):
        noisy[index] = "ACGT"[("ACGT".index(noisy[index]) + 1) % 4]
    right = make_record(
        name="right", sequence="".join(noisy), qualities=[5] * 30 + [40] * 70
    )

    def joined(identity_min_quality: int) -> tuple[bool, float]:
        result = assemble_trimmed_pair(
            left_source_filename="left.ab1",
            left_raw_record=left,
            left_trim_result=trim_sequence_record(left, TrimConfig()),
            right_source_filename="right.ab1",
            right_raw_record=right,
            right_trim_result=trim_sequence_record(right, TrimConfig()),
            config=AssemblyConfig(
                min_overlap_length=30,
                min_percent_identity=80.0,
                identity_min_quality=identity_min_quality,
            ),
        )
        return result.accepted, result.percent_identity

    # Over all 60 overlap columns, 15 mismatches: 75%, so not joined.
    assert joined(0) == (False, 75.0)
    # Over the 30 where both reads are good: 100%.
    assert joined(20) == (True, 100.0)


def _three_reads():
    rng = random.Random(5)
    template = "".join(rng.choice("ACGT") for _ in range(200))
    weak = [8] * 10
    second = list(template[:120])
    second[5] = "ACGT"[("ACGT".index(second[5]) + 1) % 4]
    records = {
        # Each read's outer end is weak; the two forward reads also disagree
        # at template 5, inside the weak start.
        "x_F.ab1": make_record(
            name="x_F", sequence=template[:150], qualities=weak + [40] * 140
        ),
        "x_mid-F.ab1": make_record(
            name="x_mid-F", sequence="".join(second), qualities=weak + [40] * 110
        ),
        "x_R.ab1": make_record(
            name="x_R",
            sequence=_rc(template[60:200]),
            qualities=[8] * 12 + [40] * 128,
        ),
    }
    return template, records


def _definition(**changes: object) -> AssemblyDefinition:
    values: dict[str, object] = {
        "assembly_id": "assembly-1",
        "name": "x",
        "source_filenames": ("x_F.ab1", "x_mid-F.ab1", "x_R.ab1"),
        "engine_kind": "multi",
        "config": AssemblyConfig(min_overlap_length=20),
    }
    values.update(changes)
    return AssemblyDefinition(**values)  # type: ignore[arg-type]


def test_the_consensus_ends_are_trimmed_and_the_whole_one_kept() -> None:
    template, records = _three_reads()
    batch = _batch(records)
    computed = compute_saved_assembly(batch, _definition())
    assert computed.status == "ok"
    assert not computed.flipped
    assert computed.kept == (10, 188)
    assert computed.trimmed_bases == (10, 12)
    assert computed.kept_positions == (11, 188)
    assert computed.consensus_record is not None
    assert computed.consensus_record.sequence == template[10:188]
    assert computed.consensus_record.annotations["assembly_consensus_trimmed"] == [
        10,
        12,
    ]
    qualities = computed.consensus_record.qualities
    assert qualities is not None and len(qualities) == 178
    assert to_fastq(computed.consensus_record).count("\n") == 4
    full = computed.full_consensus_record
    assert full is not None
    assert len(full.sequence) == 200
    assert full.sequence[10:188] == template[10:188]

    # Flipped, the trimmed ends swap sides; the numbers count the whole
    # consensus as shown.
    flipped = compute_saved_assembly(batch, _definition(reverse_complement=True))
    assert flipped.flipped
    assert flipped.trimmed_bases == (12, 10)
    assert flipped.kept_positions == (13, 190)
    assert flipped.consensus_record is not None
    assert flipped.consensus_record.sequence == _rc(template[10:188])
    assert flipped.full_consensus_record is not None
    assert len(flipped.full_consensus_record.sequence) == 200

    # Ends one read covers, trimmed on request: the start has both forward
    # reads; the end only x_R, from where x_F stops.
    both = compute_saved_assembly(
        batch,
        _definition(
            config=AssemblyConfig(
                min_overlap_length=20, consensus_trim_single_read=True
            )
        ),
    )
    assert both.kept == (10, 150)

    # Not trimmed: the record is the whole consensus.
    untrimmed = compute_saved_assembly(
        batch,
        _definition(config=AssemblyConfig(min_overlap_length=20, consensus_trim_run=0)),
    )
    assert untrimmed.kept is None
    assert untrimmed.trimmed_bases == (0, 0)
    assert untrimmed.consensus_record is not None
    assert len(untrimmed.consensus_record.sequence) == 200


def test_the_viewer_greys_the_trimmed_ends_or_leaves_them_out() -> None:
    template, records = _three_reads()
    batch = _batch(records)
    kept_lengths = {
        name: result.trimmed_length for name, result in batch.trim_results.items()
    }
    computed = compute_saved_assembly(batch, _definition())
    grid = grid_for_computed_assembly(computed)
    assert grid is not None
    marked = with_kept_consensus(grid, computed.kept)
    assert marked.kept_columns is not None
    first, last = marked.kept_columns
    assert marked.consensus[first : last + 1].replace("-", "") == template[10:188]

    payload = build_alignment_viewer_payload(
        marked, alignment_id="assembly-1", title="x", sample_name="x"
    )
    assert payload["kept"] == [first, last]
    assert payload["position_offset"] == 0
    # The forward reads' disagreement in the weak start is only counted.
    assert payload["trimmed_disagreements"] >= 1
    assert all(
        item["end"] >= first and item["start"] <= last
        for item in payload["disagreements"]
    )
    everything = build_alignment_viewer_payload(
        grid, alignment_id="assembly-1", title="x", sample_name="x"
    )
    assert everything["kept"] is None
    assert len(everything["disagreements"]) == len(payload["disagreements"]) + (
        payload["trimmed_disagreements"]
    )

    # Flipped with the assembly, the kept columns mirror.
    flipped = reverse_complement_grid(marked, kept_lengths=kept_lengths)
    assert flipped.kept_columns == (
        grid.length - 1 - last,
        grid.length - 1 - first,
    )

    # Left out: positions start after the 10 trimmed bases, and the
    # disagreements left out are still counted.
    hidden = trimmed_disagreement_count(marked)
    assert hidden == payload["trimmed_disagreements"]
    cropped, offset = crop_to_kept(marked)
    assert offset == 10
    assert cropped.consensus.replace("-", "") == template[10:188]
    assert cropped.kept_columns is None
    assert all(len(row.bases) == cropped.length for row in cropped.rows)
    payload = build_alignment_viewer_payload(
        cropped,
        alignment_id="assembly-1",
        title="x",
        sample_name="x",
        position_offset=offset,
        hidden_disagreements=hidden,
    )
    assert payload["position_offset"] == 10
    assert payload["kept"] is None
    assert payload["trimmed_disagreements"] == hidden
    assert payload["length"] == cropped.length
