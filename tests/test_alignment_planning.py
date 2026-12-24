"""The New alignment dialog's plan: which reads go on which reference."""

from __future__ import annotations

import random

from abi_sauce.alignment_planning import (
    PlanReference,
    engine_for,
    plan_with_references,
    plan_without_reference,
    suggest_base_name,
)
from abi_sauce.reference_screen import (
    close_fits,
    fitting,
    reference_words,
    screen_reads,
    shared_word_percent,
)

_rng = random.Random(11)


def _random(length: int) -> str:
    return "".join(_rng.choice("ACGT") for _ in range(length))


def _reverse(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


# Two references that overlap like gene files cut from one operon: the last 200
# bases of A are the first 200 of B.
_OPERON = _random(1400)
_A = _OPERON[:800]
_B = _OPERON[600:]
_C = _random(700)


def _ref(key: str, sequence: str) -> PlanReference:
    return PlanReference(
        key=key,
        name=f"gene {key}",
        reference_text=f">{key}\n{sequence}",
        sequence=sequence,
    )


A, B, C = _ref("A", _A), _ref("B", _B), _ref("C", _C)

_KEPT = {
    "a_only.ab1": _A[50:450],
    "shared.ab1": _reverse(_OPERON[610:790]),  # inside the shared stretch
    "junction.ab1": _OPERON[400:750],  # mostly A, its end in the shared stretch
    "c_only.ab1": _C[100:500],
    "unrelated.ab1": _random(400),
    "empty.ab1": "",
}


def test_reads_share_most_words_with_their_own_reference_only() -> None:
    percents = screen_reads(_KEPT, {"A": _A, "B": _B, "C": _C})
    assert percents["a_only.ab1"]["A"] == 100.0
    assert percents["a_only.ab1"]["B"] == percents["a_only.ab1"]["C"] == 0.0
    # Either strand: the shared read is reverse-complemented.
    assert fitting(percents["shared.ab1"]) == ["A", "B"] or fitting(
        percents["shared.ab1"]
    ) == ["B", "A"]
    assert fitting(percents["junction.ab1"]) == ["A", "B"]
    assert fitting(percents["unrelated.ab1"]) == []
    assert "empty.ab1" in percents and percents["empty.ab1"] == {
        "A": 0.0,
        "B": 0.0,
        "C": 0.0,
    }


def test_a_reference_is_ticked_only_where_a_read_fits_about_as_well_as_its_best() -> (
    None
):
    # All of the read's words in its gene, 44% in a plasmid with part of it.
    assert fitting({"gene": 100.0, "plasmid": 44.0}) == ["gene", "plasmid"]
    assert close_fits({"gene": 100.0, "plasmid": 44.0}) == ["gene"]
    # A noisy read shares fewer words with both: still half as well.
    assert close_fits({"gene": 40.0, "copy": 25.0, "other": 4.0}) == ["gene", "copy"]
    assert close_fits({"gene": 5.0}) == []


def test_errors_lower_the_share_but_n_and_short_reads_are_safe() -> None:
    noisy = list(_A[100:500])
    for index in range(0, len(noisy), 20):  # 5% errors
        noisy[index] = "A" if noisy[index] != "A" else "C"
    assert 20.0 < shared_word_percent("".join(noisy), reference_words(_A)) < 60.0
    assert shared_word_percent("ACGTN" * 3, reference_words(_A)) == 0.0
    assert shared_word_percent("ACGT", reference_words(_A)) == 0.0


def test_each_read_goes_on_every_picked_reference_it_fits() -> None:
    plan = plan_with_references(
        reads=list(_KEPT),
        kept=_KEPT,
        picked=[A, B],
        available=[A, B, C],
        base_name="Run 2021-10-13",
    )
    assert plan.problem is None
    by_reference = {
        planned.reference.key: planned
        for planned in plan.alignments
        if planned.reference is not None
    }
    assert set(by_reference) == {"A", "B"}
    assert by_reference["A"].source_filenames == (
        "a_only.ab1",
        "shared.ab1",
        "junction.ab1",
    )
    assert by_reference["B"].source_filenames == ("shared.ab1", "junction.ab1")
    assert by_reference["A"].engine_kind == "reference_multi"
    assert by_reference["A"].name == "Run 2021-10-13 · gene A"
    reasons = {item.source_filename: item.reason for item in plan.unplaced}
    assert reasons["c_only.ab1"] == "fits gene C (100%), which isn't picked"
    assert reasons["unrelated.ab1"].startswith("fits none of the picked references")
    assert reasons["empty.ab1"] == "nothing kept after trimming"


def test_one_reference_and_one_read_and_the_problems() -> None:
    plan = plan_with_references(
        reads=["a_only.ab1"], kept=_KEPT, picked=[A], base_name="CL8"
    )
    (planned,) = plan.alignments
    assert (planned.engine_kind, planned.name) == ("reference_single", "CL8")

    assert (
        plan_with_references(
            reads=list(_KEPT), kept=_KEPT, picked=[], base_name="x"
        ).problem
        == "Pick at least one reference."
    )
    nothing = plan_with_references(
        reads=["unrelated.ab1"], kept=_KEPT, picked=[A, B], base_name="x"
    )
    assert nothing.alignments == ()
    assert nothing.problem == "No ticked read fits the picked references."


def test_without_a_reference_two_reads_are_joined() -> None:
    plan = plan_without_reference(
        reads=["a_only.ab1", "junction.ab1", "empty.ab1"], kept=_KEPT, base_name="pair"
    )
    (planned,) = plan.alignments
    assert planned.engine_kind == "pairwise" and planned.reference is None
    assert [item.source_filename for item in plan.unplaced] == ["empty.ab1"]
    assert plan.notes == ()
    one = plan_without_reference(
        reads=["a_only.ab1", "empty.ab1"], kept=_KEPT, base_name="x"
    )
    assert one.alignments == () and "two reads or more" in (one.problem or "")


def test_without_a_reference_three_reads_or_more_are_aligned_with_each_other() -> None:
    region = _OPERON[200:900]
    kept = {
        "s1.ab1": region[10:680],
        "s2.ab1": _reverse(region[0:650]),
        "s3.ab1": region[40:700],
        "c_only.ab1": _KEPT["c_only.ab1"],
    }
    plan = plan_without_reference(
        reads=["s1.ab1", "s2.ab1", "s3.ab1"], kept=kept, base_name="clones"
    )
    (planned,) = plan.alignments
    assert planned.engine_kind == "msa" and planned.reference is None
    assert planned.source_filenames == ("s1.ab1", "s2.ab1", "s3.ab1")
    assert plan.problem is None and plan.notes == ()

    # A read that shares nothing with the others is named; so are reads that
    # don't all overlap (a walk).
    walk = {
        "w1.ab1": _OPERON[0:500],
        "w2.ab1": _reverse(_OPERON[400:900]),
        "w3.ab1": _OPERON[800:1300],
        "c_only.ab1": _KEPT["c_only.ab1"],
    }
    plan = plan_without_reference(reads=list(walk), kept=walk, base_name="walk")
    assert plan.alignments[0].engine_kind == "msa"
    alone, apart = plan.notes
    assert alone.startswith("c_only shares too little sequence")
    assert "w1 and w3 don't" in apart and "Assembly page" in apart


def test_engines_and_names() -> None:
    assert engine_for(1, with_reference=True) == "reference_single"
    assert engine_for(5, with_reference=True) == "reference_multi"
    assert engine_for(0, with_reference=True) is None
    assert engine_for(2, with_reference=False) == "pairwise"
    assert engine_for(3, with_reference=False) == "msa"
    assert engine_for(1, with_reference=False) is None
    assert (
        suggest_base_name(["F4_CL8_20211013_192006.ab1", "H4_CL10_20211013_192008.ab1"])
        == "Run 2021-10-13"
    )
    assert (
        suggest_base_name(["F4_CL8_20211013_192006.ab1", "X_20211014_1.ab1"])
        == "F4_CL8_20211013_192006 + X_20211014_1"
    )
    assert suggest_base_name(["a.ab1", "b.ab1", "c.ab1"]) == "a + 2 more"
    assert suggest_base_name([]) == "Alignment"
