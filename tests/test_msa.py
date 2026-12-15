"""Reads aligned with each other, with no reference (abi_sauce.msa)."""

from __future__ import annotations

import random
import shutil
import stat
import sys
from pathlib import Path

import pytest

from abi_sauce.alignment_state import AlignmentDefinition
from abi_sauce.alignment_viewer import (
    build_alignment_viewer_payload,
    grid_for_computed_alignment,
)
from abi_sauce.assembly_exports import format_assembly_alignment_fasta
from abi_sauce.assembly_types import AssemblyConfig, MultiAssemblyResult
from abi_sauce.models import SequenceRecord, SequenceUpload
from abi_sauce.msa import (
    BUILT_IN,
    MAFFT_ENV,
    align_reads,
    central_read,
    mafft_align,
)
from abi_sauce.msa_presenters import (
    msa_alignment_fasta,
    msa_problems,
    msa_reads_table,
    msa_summary,
    msa_summary_help,
)
from abi_sauce.services.alignment_compute import compute_saved_alignment
from abi_sauce.services.batch_parse import parse_uploads
from abi_sauce.services.batch_trim import PreparedBatch, apply_trim_configs
from abi_sauce.trimming import TrimConfig
from tests.test_assembly import make_record

_COMPLEMENT = str.maketrans("ACGT", "TGCA")
_MAFFT = shutil.which("mafft")
needs_mafft = pytest.mark.skipif(_MAFFT is None, reason="MAFFT isn't installed")


def _rc(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def _batch(records: dict[str, SequenceRecord]) -> PreparedBatch:
    parsed = parse_uploads(
        [SequenceUpload(name, b"x") for name in records],
        parse_upload=lambda upload: records[upload.filename],
    )
    return apply_trim_configs(parsed, default_trim_config=TrimConfig(min_length=0))


_rng = random.Random(21)
_AMPLICON = "".join(_rng.choice("ACGT") for _ in range(600))


def _clones() -> dict[str, SequenceRecord]:
    """Five samples of one amplicon, ragged ends, F and R reads, plus junk.

    Sample 2 has a substitution at 200, sample 3 a deletion at 300 and
    sample 4 an insertion at 400; samples 1 and 5 are the amplicon.
    """
    samples = {
        "S1_F": _AMPLICON[5:590],
        "S2_R": _rc(_AMPLICON[:200] + "G" + _AMPLICON[201:595]),
        "S3_F": _AMPLICON[15:300] + _AMPLICON[301:600],
        "S4_R": _rc(_AMPLICON[0:400] + "TT" + _AMPLICON[400:580]),
        "S5_F": _AMPLICON[25:600],
    }
    assert _AMPLICON[200] != "G"
    records = {
        f"{name}.ab1": make_record(
            name=name, sequence=sequence, qualities=[40] * len(sequence)
        )
        for name, sequence in samples.items()
    }
    junk = "".join(_rng.choice("ACGT") for _ in range(400))
    records["junk.ab1"] = make_record(name="junk", sequence=junk, qualities=[40] * 400)
    return records


def _align(batch: PreparedBatch, **kwargs: object) -> MultiAssemblyResult:
    return align_reads(
        source_filenames=list(batch.parsed_records),
        raw_records_by_source_filename=batch.parsed_records,
        trim_results_by_source_filename=batch.trim_results,
        **kwargs,  # type: ignore[arg-type]
    )


def _check_clones(result: MultiAssemblyResult) -> None:
    assert result.accepted
    members = {member.display_name: member for member in result.members}
    assert [name for name, member in members.items() if member.included] == [
        "S1_F",
        "S2_R",
        "S3_F",
        "S4_R",
        "S5_F",
    ]
    # The alignment reads on the first read's strand.
    assert {name: members[name].chosen_orientation for name in ("S1_F", "S2_R")} == {
        "S1_F": "forward",
        "S2_R": "reverse_complement",
    }
    junk = members["junk"]
    assert not junk.included and junk.inclusion_reason
    # One sample's change is outvoted by the others; the insertion is one
    # pair of columns holding S4's TT, and the deletion is S3's gap.
    assert result.consensus_sequence == _AMPLICON
    rows = dict(
        zip(
            [members[name].display_name for name in members if members[name].included],
            result.aligned_member_sequences,
            strict=True,
        )
    )
    insertion = [
        column for column, base in enumerate(result.gapped_consensus) if base == "-"
    ]
    assert len(insertion) == 2
    assert "".join(rows["S4_R"][column] for column in insertion) == "TT"
    assert all(rows["S1_F"][column] == "-" for column in insertion)
    assert len(result.consensus_qualities) == len(result.consensus_sequence)
    for member in result.members:
        if member.included:
            assert member.percent_identity is not None
            assert member.percent_identity > 99


def test_the_built_in_aligner_lines_up_samples_of_one_amplicon() -> None:
    result = _align(_batch(_clones()), look_for_mafft=False)
    assert (result.aligner, result.aligner_note) == (BUILT_IN, None)
    _check_clones(result)
    junk = next(member for member in result.members if member.display_name == "junk")
    assert "the read the others are aligned to" in (junk.inclusion_reason or "")


@needs_mafft
def test_mafft_lines_up_the_same_reads_and_its_check_leaves_out_junk() -> None:
    batch = _batch(_clones())
    result = _align(batch, mafft=_MAFFT)
    assert (result.aligner or "").startswith("MAFFT v")
    _check_clones(result)
    junk = next(member for member in result.members if member.display_name == "junk")
    # MAFFT places every read; the check against the consensus leaves it out.
    assert "identical to the consensus" in (junk.inclusion_reason or "")
    built_in = _align(batch, look_for_mafft=False)
    assert result.aligned_member_sequences == built_in.aligned_member_sequences
    assert result.gapped_consensus == built_in.gapped_consensus


@needs_mafft
def test_mafft_rows_come_back_in_order_with_their_strands() -> None:
    assert _MAFFT is not None
    rows = mafft_align(
        [_AMPLICON[:400], _rc(_AMPLICON[100:500]), _AMPLICON[50:450]], path=_MAFFT
    )
    assert [strand for strand, _ in rows] == [
        "forward",
        "reverse_complement",
        "forward",
    ]
    assert rows[1][1].replace("-", "") == _AMPLICON[100:500]


@pytest.mark.skipif(sys.platform == "win32", reason="uses a shell script")
def test_when_mafft_fails_the_built_in_aligner_takes_over(tmp_path: Path) -> None:
    fake = tmp_path / "mafft"
    fake.write_text("#!/bin/sh\necho 'something went wrong' >&2\nexit 1\n")
    fake.chmod(fake.stat().st_mode | stat.S_IEXEC)
    result = _align(_batch(_clones()), mafft=str(fake))
    assert result.aligner == BUILT_IN
    assert result.aligner_note == "MAFFT failed: something went wrong"
    _check_clones(result)


def test_the_built_in_aligner_aligns_to_the_central_read() -> None:
    # A walk: the middle read overlaps both others, which don't overlap.
    walk = {"a": _AMPLICON[:250], "b": _rc(_AMPLICON[150:450]), "c": _AMPLICON[350:]}
    assert central_read(walk) == "b"
    records = {
        f"{name}.ab1": make_record(
            name=name, sequence=sequence, qualities=[40] * len(sequence)
        )
        for name, sequence in walk.items()
    }
    result = _align(_batch(records), look_for_mafft=False)
    assert result.accepted and result.included_member_count == 3
    seed = next(member for member in result.members if member.is_seed)
    assert seed.display_name == "b"
    # Built on b's strand, shown on a's.
    assert result.consensus_sequence == _AMPLICON
    assert [member.chosen_orientation for member in result.members] == [
        "forward",
        "reverse_complement",
        "forward",
    ]


def test_fewer_than_two_reads_with_bases_kept_are_not_aligned() -> None:
    records = {
        "one.ab1": make_record(name="one", sequence=_AMPLICON, qualities=[40] * 600),
        "none.ab1": make_record(name="none", sequence="", qualities=[]),
    }
    result = _align(_batch(records), look_for_mafft=False)
    assert not result.accepted
    assert result.rejection_reason == "fewer than 2 reads have bases kept"


def test_a_saved_msa_is_computed_shown_and_exported() -> None:
    batch = _batch(_clones())
    definition = AlignmentDefinition(
        alignment_id="alignment-msa",
        name="clones",
        source_filenames=tuple(batch.parsed_records),
        engine_kind="msa",
        assembly_config=AssemblyConfig(),
    )
    computed = compute_saved_alignment(batch, definition)
    assert computed.status == "ok" and computed.is_ready
    assembly = computed.assembly
    assert assembly is not None and isinstance(assembly.result, MultiAssemblyResult)
    assert assembly.consensus_record is not None
    assert assembly.consensus_record.sequence == _AMPLICON
    assert assembly.consensus_record.description.startswith(
        "consensus of a multiple alignment of 5 reads"
    )
    fasta = format_assembly_alignment_fasta(assembly.result, consensus_name="clones")
    assert fasta.count(">") == 6 and ">clones__gapped_consensus" in fasta

    grid = grid_for_computed_alignment(computed)
    assert grid is not None and grid.kind == "msa" and grid.reference is None
    assert [row.name for row in grid.rows] == ["S1_F", "S2_R", "S3_F", "S4_R", "S5_F"]
    payload = build_alignment_viewer_payload(
        grid, alignment_id=definition.alignment_id, title=definition.name
    )
    assert payload["kind"] == "msa" and payload["reference"] is None
    # Each sample's change is a disagreement between the reads.
    starts = sorted(item["start"] for item in payload["disagreements"])
    assert len(starts) == 3


def test_the_words_name_reads_by_file_and_say_what_aligned_them(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setenv(MAFFT_ENV, "0")
    result = _align(_batch(_clones()))
    assert result.aligner_note == "MAFFT is turned off (ABI_SAUCE_MAFFT=0)"
    assert msa_summary(result) == (
        "5 of 6 reads aligned with the built-in aligner · consensus 600 bp"
    )
    help_text = msa_summary_help(result)
    # It names the read the others were aligned to by its file name.
    assert "the built-in aligner" in help_text and "others (S1_F)" in help_text
    assert "Install MAFFT" not in help_text
    # Only a failure of MAFFT is a problem; not finding it, or turning it off, isn't.
    (problem,) = msa_problems(result)
    assert problem.startswith("junk was left out: ")
    fasta = msa_alignment_fasta(result, consensus_name="clones")
    assert fasta.splitlines()[0::2] == [
        ">S1_F",
        ">S2_R",
        ">S3_F",
        ">S4_R",
        ">S5_F",
        ">clones__consensus",
    ]
    table = msa_reads_table(result)
    assert [row["muted"] for row in table["rows"]] == [False] * 5 + [True]
    assert table["rows"][1]["cells"][2] == "reverse"


def test_many_reads_left_out_make_one_line() -> None:
    records = _clones()
    for index in range(4):
        junk = "".join(_rng.choice("ACGT") for _ in range(300))
        records[f"junk{index}.ab1"] = make_record(
            name=f"junk{index}", sequence=junk, qualities=[40] * 300
        )
    del records["junk.ab1"]
    (line,) = msa_problems(_align(_batch(records), look_for_mafft=False))
    assert line.startswith("4 reads were left out (junk0, junk1, junk2 and 1 more)")
