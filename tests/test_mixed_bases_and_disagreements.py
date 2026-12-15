"""Assemblies: mixed bases by agreement, and which disagreements are worth a look."""

from __future__ import annotations

import random
from dataclasses import replace

from abi_sauce.alignment_viewer import (
    SKIPPED_DISAGREEMENT_KINDS,
    build_alignment_viewer_payload,
    grid_for_computed_assembly,
)
from abi_sauce.assembly_pairwise import assemble_trimmed_pair
from abi_sauce.assembly_state import AssemblyDefinition
from abi_sauce.assembly_types import AssemblyConfig
from abi_sauce.consensus_calling import MixedBaseRule, Vote, call_column
from abi_sauce.services.assembly_compute import compute_saved_assembly
from abi_sauce.trimming import TrimConfig, trim_sequence_record
from tests.test_assembly import make_record
from tests.test_assembly_quality_and_strand import _batch, _rc

RULE = MixedBaseRule(agreement=80.0, min_reads=2, min_quality=20)


def _vote(base: str, quality: int, read: int, strand: str) -> Vote:
    return Vote(base, quality, read, strand)


def test_two_bases_on_both_strands_make_a_mixed_base() -> None:
    votes = [
        _vote("A", 35, 0, "forward"),
        _vote("A", 31, 1, "reverse_complement"),
        _vote("G", 27, 2, "forward"),
        _vote("G", 24, 3, "reverse_complement"),
    ]
    # A has 66 of 117 (56%): below 80% agreement, and G is on both strands.
    call = call_column(votes, mixed=RULE)
    assert (call.base, call.resolution) == ("R", "mixed")
    assert call.quality == 90
    # Without the rule: A leads by Q15, so N.
    assert call_column(votes).base == "N"
    # G on one strand only, or in one read only: not mixed.
    one_strand = [
        *votes[:2],
        _vote("G", 27, 2, "forward"),
        _vote("G", 24, 3, "forward"),
    ]
    assert call_column(one_strand, mixed=RULE).resolution != "mixed"
    one_read = [*votes[:2], _vote("G", 51, 2, "forward")]
    assert call_column(one_read, mixed=RULE).resolution != "mixed"
    # Too little behind G, or the reads agree enough on A.
    weak = [
        *votes[:2],
        _vote("G", 8, 2, "forward"),
        _vote("G", 9, 3, "reverse_complement"),
    ]
    assert call_column(weak, mixed=RULE).resolution != "mixed"
    strict = MixedBaseRule(agreement=55.0, min_reads=2, min_quality=20)
    assert call_column(votes, mixed=strict).resolution != "mixed"
    # A gap is never half of a mixed base.
    gaps = [
        *votes[:2],
        _vote("-", 27, 2, "forward"),
        _vote("-", 24, 3, "reverse_complement"),
    ]
    assert call_column(gaps, mixed=RULE).resolution != "mixed"


def test_a_reads_own_mixed_call_votes_half_for_each_base() -> None:
    votes = [
        _vote("A", 30, 0, "forward"),
        _vote("R", 30, 1, "forward"),
        _vote("R", 30, 2, "reverse_complement"),
        _vote("R", 30, 3, "reverse_complement"),
    ]
    # A 30 + 45, G 45: A has 62%, and G is in three reads on both strands.
    assert call_column(votes, mixed=RULE).base == "R"
    # Off, mixed-base calls don't vote: one read says A at Q30.
    assert call_column(votes).base == "A"


def test_the_pairwise_engine_calls_a_mixed_base_both_reads_saw() -> None:
    rng = random.Random(3)
    template = "".join(rng.choice("ACGT") for _ in range(80))
    left_sequence = template[:40] + "R" + template[41:]
    right_sequence = _rc(left_sequence.replace("R", "A"))
    right_sequence = right_sequence[:39] + "Y" + right_sequence[40:]  # R reversed
    left = make_record(name="left", sequence=left_sequence, qualities=[40] * 80)
    right = make_record(name="right", sequence=right_sequence, qualities=[40] * 80)

    def consensus(config: AssemblyConfig) -> str:
        result = assemble_trimmed_pair(
            left_source_filename="left.ab1",
            left_raw_record=left,
            left_trim_result=trim_sequence_record(left, TrimConfig()),
            right_source_filename="right.ab1",
            right_raw_record=right,
            right_trim_result=trim_sequence_record(right, TrimConfig()),
            config=config,
        )
        assert result.accepted
        return result.consensus_sequence

    base = AssemblyConfig(min_overlap_length=30, min_percent_identity=90.0)
    assert consensus(replace(base, call_mixed_bases=True))[40] == "R"
    assert consensus(base)[40] == "N"


def _reads(template: str):
    """Five reads of one template, and what each changes (template positions)."""

    def forward(name: str, start: int, end: int, quality: int, changes):
        sequence = list(template[start:end])
        qualities = [quality] * len(sequence)
        for position, (base, q) in changes.items():
            sequence[position - start] = base
            qualities[position - start] = q
        return make_record(name=name, sequence="".join(sequence), qualities=qualities)

    def reverse(name: str, start: int, end: int, quality: int, changes):
        record = forward(name, start, end, quality, changes)
        complement = str.maketrans("ACGTRYKM", "TGCAYRMK")
        return replace(
            record,
            sequence=record.sequence.translate(complement)[::-1],
            qualities=list(reversed(record.qualities or [])),
        )

    other = {
        position: "ACGT"[("ACGT".index(template[position]) + 1) % 4]
        for position in (60, 120, 140)
    }
    return other, {
        "x_F1.ab1": forward("x_F1", 0, 180, 40, {}),
        "x_F2.ab1": forward("x_F2", 5, 185, 40, {60: (other[60], 12), 100: ("K", 1)}),
        "x_R1.ab1": reverse("x_R1", 15, 200, 40, {60: (other[60], 12)}),
        "x_R2.ab1": reverse("x_R2", 10, 195, 38, {140: (other[140], 8)}),
        "x_F3.ab1": forward("x_F3", 20, 190, 36, {120: (other[120], 38)}),
    }


def test_assembly_disagreements_are_judged_by_their_votes() -> None:
    rng = random.Random(9)
    template = "".join(rng.choice("ACGT") for _ in range(200))
    _, records = _reads(template)
    batch = _batch(records)
    computed = compute_saved_assembly(
        batch,
        AssemblyDefinition(
            assembly_id="a",
            name="x",
            source_filenames=tuple(records),
            engine_kind="multi",
            config=AssemblyConfig(min_overlap_length=30),
        ),
    )
    assert computed.status == "ok"
    assert computed.consensus_record is not None
    assert computed.consensus_record.sequence == template
    grid = grid_for_computed_assembly(computed)
    assert grid is not None

    # Without a rule, as on the Alignments page: every column is a conflict.
    plain = build_alignment_viewer_payload(grid, alignment_id="a", title="x")
    assert {item["kind"] for item in plain["disagreements"]} == {"conflict"}
    assert all(item["why"] is None for item in plain["disagreements"])

    judged = replace(grid, disagreement_min_quality=20)
    payload = build_alignment_viewer_payload(judged, alignment_id="a", title="x")
    by_kind = {item["kind"]: item for item in payload["disagreements"]}
    # 60: two Q12 reads on both strands (Q24 against); 120: one Q38 read;
    # 140: one Q8 read, outvoted; 100: a K at Q1, which doesn't vote.
    assert set(by_kind) == {"possible_mixed", "against", "outvoted", "no_vote"}
    assert "Q24" in by_kind["possible_mixed"]["why"]
    assert "on both strands" in by_kind["possible_mixed"]["why"]
    assert "Q38" in by_kind["against"]["why"]
    assert by_kind["outvoted"]["why"].startswith("Outvoted")
    assert "Q8" in by_kind["outvoted"]["why"]
    assert "don't vote" in by_kind["no_vote"]["why"]
    assert SKIPPED_DISAGREEMENT_KINDS == {"outvoted", "no_vote", "weak"}

    # A higher bar: the two Q12 reads are outvoted too.
    stricter = build_alignment_viewer_payload(
        replace(grid, disagreement_min_quality=30), alignment_id="a", title="x"
    )
    assert sorted(item["kind"] for item in stricter["disagreements"]) == [
        "against",
        "no_vote",
        "outvoted",
        "outvoted",
    ]


def test_a_called_mixed_base_is_listed_as_one() -> None:
    rng = random.Random(9)
    template = "".join(rng.choice("ACGT") for _ in range(200))
    other, records = _reads(template)
    # Back the second base at template 60 better: x_F2's call there at Q35.
    records["x_F2.ab1"] = replace(
        records["x_F2.ab1"],
        qualities=[
            q if i != 55 else 35
            for i, q in enumerate(records["x_F2.ab1"].qualities or [])
        ],
    )
    batch = _batch(records)
    config = AssemblyConfig(
        min_overlap_length=30, call_mixed_bases=True, mixed_agreement=95.0
    )
    computed = compute_saved_assembly(
        batch,
        AssemblyDefinition(
            assembly_id="a",
            name="x",
            source_filenames=tuple(records),
            engine_kind="multi",
            config=config,
        ),
    )
    assert computed.consensus_record is not None
    code = computed.consensus_record.sequence[60]
    assert code in "RYSWKM"
    assert set(template[60] + other[60]) == set(
        {"R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC"}[code]
    )
    grid = grid_for_computed_assembly(computed)
    assert grid is not None
    payload = build_alignment_viewer_payload(
        replace(grid, disagreement_min_quality=20), alignment_id="a", title="x"
    )
    [mixed] = [item for item in payload["disagreements"] if item["kind"] == "mixed"]
    assert mixed["why"].endswith(f"the consensus calls {code}")


# ---- reference alignments ----------------------------------------------------------


def _ref_row(name: str, bases: str, qualities, strand: str = "forward"):
    from abi_sauce.alignment_viewer import AlignmentGridRow

    return AlignmentGridRow(
        name=name,
        source_filename=f"{name}.ab1",
        strand=strand,
        bases=bases,
        qualities=tuple(qualities),
        query_indices=tuple(None for _ in bases),
    )


def _ref_grid(kind, consensus: str, *rows, judged: int | None = 20):
    from abi_sauce.alignment_viewer import AlignmentGrid

    return AlignmentGrid(
        kind=kind,
        reference_name="ref",
        reference="ACGTACGTACGTACGTACGT",
        reference_start=1,
        consensus=consensus,
        rows=rows,
        disagreement_min_quality=judged,
    )


def test_differences_from_a_reference_are_judged_by_their_quality() -> None:
    from abi_sauce.alignment_viewer import find_disagreements

    #            01234567890123456789
    reference = "ACGTACGTACGTACGTACGT"
    q = [40] * 20

    def edit(text: str, changes: dict[int, str]) -> str:
        out = list(text)
        for index, base in changes.items():
            out[index] = base
        return "".join(out)

    def quals(changes: dict[int, int]) -> list[int]:
        out = list(q)
        for index, value in changes.items():
            out[index] = value
        return out

    consensus = edit(reference, {2: "T", 8: "N"})
    grid = _ref_grid(
        "reference_multi",
        consensus,
        # 2: a variant in both reads. 5: a Q25 call (read error, listed; Q30
        # against Q40 would be a split).
        # 11: a Q8 call (outvoted). 14: a K at Q1 (no vote). 17: an S at Q30.
        # 8: the reads split, so the consensus is N.
        _ref_row(
            "a",
            edit(reference, {2: "T", 5: "G", 8: "T", 14: "K"}),
            quals({5: 25, 14: 1}),
        ),
        _ref_row(
            "b",
            edit(reference, {2: "T", 8: "G", 11: "A", 17: "S"}),
            quals({11: 8, 17: 30}),
            "reverse_complement",
        ),
    )
    kinds = {item.start: item.kind for item in find_disagreements(grid)}
    assert kinds[2] == "variant"
    assert kinds[5] == "read_error"
    assert kinds[11] == "outvoted"
    assert kinds[14] == "no_vote"
    assert kinds[17] == "possible_mixed"
    assert kinds[8] in ("split", "ambiguous")

    # Not judged: as before.
    plain = {
        item.start: item.kind
        for item in find_disagreements(replace(grid, disagreement_min_quality=None))
    }
    assert plain[11] == plain[14] == "read_error"
    assert plain[17] == "split"  # a Q30 mixed call counted as an allele

    # One read against a reference: good calls are listed, weak ones counted.
    single = _ref_grid(
        "reference_single",
        edit(reference, {3: "A", 9: "G", 15: "N"}),
        _ref_row(
            "a",
            edit(reference, {3: "A", 9: "G", 15: "N"}),
            quals({3: 35, 9: 6, 15: 2}),
        ),
    )
    single_kinds = {item.start: item.kind for item in find_disagreements(single)}
    assert single_kinds == {3: "difference", 9: "weak", 15: "no_vote"}

    payload = build_alignment_viewer_payload(single, alignment_id="s", title="s")
    assert payload["judged"] == 20
    why = {item["start"]: item["why"] for item in payload["disagreements"]}
    assert why[3] == "The read differs from the reference at Q35"
    assert why[9] == "Only weak calls differ from the reference: Q6, below Q20"

    multi = build_alignment_viewer_payload(grid, alignment_id="m", title="m")
    why = {item["start"]: item["why"] for item in multi["disagreements"]}
    assert "Q25" in why[5] and "worth a look" in why[5]
    assert why[11].startswith("Outvoted") and "Q8" in why[11]
    assert why[17].startswith("A mixed-base call, S (C or G), at Q30")
    assert why[2] is None


def test_judged_alignments_compare_samples_only_where_worth_a_look() -> None:
    reference = "ACGTACGTACGTACGTACGT"

    def row(name: str, changes: dict[int, tuple[str, int]], strand="forward"):
        bases = list(reference)
        quals = [40] * 20
        for index, (base, quality) in changes.items():
            bases[index] = base
            quals[index] = quality
        return _ref_row(name, "".join(bases), quals, strand)

    # Two samples; S2's read has a Q8 call at 11 (outvoted) and a Q25 one at 5.
    grid = _ref_grid(
        "reference_multi",
        reference,
        row("S1_F", {}),
        row("S2_F", {5: ("G", 25), 11: ("A", 8)}),
    )
    judged = build_alignment_viewer_payload(grid, alignment_id="g", title="g")
    starts = {site["start"] for site in judged["sites"]}
    assert 5 in starts and 11 not in starts
    plain = build_alignment_viewer_payload(
        replace(grid, disagreement_min_quality=None), alignment_id="g", title="g"
    )
    assert {5, 11} <= {site["start"] for site in plain["sites"]}
