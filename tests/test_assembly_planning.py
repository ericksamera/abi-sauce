"""Planning the New assembly dialog's assemblies: samples, engines, warnings."""

from __future__ import annotations

import random

from abi_sauce.assembly_planning import (
    guess_samples,
    plan_assemblies,
    primer_stem,
)

_RNG = random.Random(11)
_TEMPLATE = "".join(_RNG.choice("ACGT") for _ in range(1500))
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _reverse(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def test_a_primer_label_is_taken_off_only_when_it_pairs_reads() -> None:
    assert primer_stem("EM3_F") == "EM3"
    assert primer_stem("EM3-M13R") == "EM3"
    assert primer_stem("iso5_1492R") == "iso5"
    assert primer_stem("EM3_hisD-F") == "EM3"
    assert primer_stem("EM_1F") is None  # a sample number, not a primer
    assert primer_stem("TA1538") is None
    guessed = guess_samples(
        {
            "a.ab1": "EM3_F",
            "b.ab1": "EM3_R",
            "c.ab1": "EM4_F",  # alone: keeps its name
            "d.ab1": "TA1538",  # same ABI sample name: already one sample
            "e.ab1": "TA1538",
            "f.ab1": "iso5_27F",
            "g.ab1": "iso5_1492R",
        }
    )
    assert guessed == {
        "a.ab1": "EM3",
        "b.ab1": "EM3",
        "c.ab1": "EM4_F",
        "d.ab1": "TA1538",
        "e.ab1": "TA1538",
        "f.ab1": "iso5",
        "g.ab1": "iso5",
    }


def test_sample_underscore_primer_names_group_by_what_comes_before() -> None:
    # {sample}[-{extra}]_{primer}[-{F/R}]: eight 16S primers per isolate.
    primers = ("27-F", "341-F", "515-F", "530-F", "685-R", "806-R", "1100-R")
    names = {
        f"{isolate}_{primer}_{well}.ab1": f"{isolate}_{primer}"
        for isolate, well in (("TBG-56", "A1"), ("TBG-59", "A3"))
        for primer in (*primers, "1492-R")
    }
    guessed = guess_samples(names)
    assert {guessed[filename] for filename in names} == {"TBG-56", "TBG-59"}
    assert guessed["TBG-56_685-R_A1.ab1"] == "TBG-56"
    assert guessed["TBG-59_1492-R_A3.ab1"] == "TBG-59"
    # The direction is optional, and may follow the number directly.
    assert primer_stem("TBG-56_1100") == "TBG-56"
    assert primer_stem("TBG-56_685R") == "TBG-56"
    assert primer_stem("TBG-56-2_27-F") == "TBG-56-2"
    assert primer_stem("EM3_M13-F") == "EM3"
    # Not primers: a well, a replicate, a number after a hyphen.
    assert primer_stem("plate1_A1") is None
    assert primer_stem("sample_R1") is None
    assert primer_stem("TBG-27") is None


def test_one_assembly_per_sample_with_the_engine_following_the_reads() -> None:
    kept = {
        # EM3: forward and reverse reads of one amplicon, overlapping by 400.
        "EM3_F.ab1": _TEMPLATE[0:700],
        "EM3_R.ab1": _reverse(_TEMPLATE[300:1000]),
        # EM6: a walk A-B-C; C overlaps B but not A, the longest read.
        "EM6_A.ab1": _TEMPLATE[0:750],
        "EM6_B.ab1": _TEMPLATE[600:1250],
        "EM6_C.ab1": _reverse(_TEMPLATE[1100:1500]),
        # EM5: one read only. EM7: nothing kept.
        "EM5_F.ab1": _TEMPLATE[0:700],
        "EM7_F.ab1": "",
        "EM7_R.ab1": _TEMPLATE[200:600],
    }
    sample_of = {name: name.split("_")[0] for name in kept}
    plan = plan_assemblies(
        reads=list(kept),
        kept=kept,
        sample_of=sample_of,
        per_sample=True,
        base_name="unused",
    )
    assert plan.problem is None
    em3, em6 = plan.assemblies
    assert (em3.name, em3.engine_kind, em3.apart) == ("EM3", "pairwise", ())
    assert em3.source_filenames == ("EM3_F.ab1", "EM3_R.ab1")
    assert (em6.name, em6.engine_kind, em6.anchor) == ("EM6", "multi", "EM6_A.ab1")
    # The multi-read engine aligns every read to the longest: C will be left out.
    assert em6.apart == ("EM6_C.ab1",)
    assert [(item.source_filename, item.reason) for item in plan.left_out] == [
        ("EM7_F.ab1", "nothing kept after trimming"),
        ("EM5_F.ab1", "the only read of sample EM5: nothing to join it to"),
        ("EM7_R.ab1", "the only read of sample EM7: nothing to join it to"),
    ]


def test_one_assembly_of_every_ticked_read() -> None:
    kept = {"a.ab1": _TEMPLATE[0:700], "b.ab1": _TEMPLATE[500:1200]}
    plan = plan_assemblies(
        reads=["a.ab1", "b.ab1"],
        kept=kept,
        sample_of={"a.ab1": "x", "b.ab1": "y"},
        per_sample=False,
        base_name="Run 2021-10-13",
    )
    ((planned,),) = (plan.assemblies,)
    assert (planned.name, planned.sample, planned.engine_kind) == (
        "Run 2021-10-13",
        None,
        "pairwise",
    )
    lone = plan_assemblies(
        reads=["a.ab1"],
        kept=kept,
        sample_of={},
        per_sample=False,
        base_name="x",
    )
    assert lone.problem == "Tick at least two reads with bases kept."


def test_nothing_to_join_says_how_to_group_reads() -> None:
    kept = {"a.ab1": _TEMPLATE[0:700], "b.ab1": _TEMPLATE[500:1200]}
    plan = plan_assemblies(
        reads=list(kept),
        kept=kept,
        sample_of={"a.ab1": "EM3 forward", "b.ab1": "EM3 reverse"},
        per_sample=True,
        base_name="x",
    )
    assert not plan.assemblies
    assert plan.problem is not None and "same sample name" in plan.problem
    assert plan_assemblies(
        reads=[], kept=kept, sample_of={}, per_sample=True, base_name="x"
    ).problem == ("Tick the reads to assemble.")
