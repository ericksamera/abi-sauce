"""Planning the New assembly dialog's assemblies: samples, engines, warnings."""

from __future__ import annotations

import random

from abi_sauce.assembly_planning import (
    file_read_label,
    guess_samples,
    guess_samples_from_files,
    plan_assemblies,
    primer_stem,
    sample_from_filename,
    split_filename,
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


def test_samples_from_file_names_are_what_comes_before_the_primer() -> None:
    files = [
        "TBG-MG3_27-F_Zymo_G2_20220712.ab1",
        "TBG-MG3_1492-R_Zymo_G3_20220712.ab1",
        "TBG-MG3_27-F_with-Betaine_A1_20220714.ab1",
        "TBG-MG3_1492-R_with-Betaine_A2_20220714.ab1",
        "TBG-MG4_27-F_Norgen_B1_20220712.ab1",
        "TBG-56_1100-R_G1_20221221_203917.ab1",
        "A1_EM3_F_20211013_183743.ab1",
        "F4_EM8_20211013_192006.ab1",
        "EM3-F_A1_20211013.ab1",
        "B12_F_A3_20211013.ab1",
        "x_Water_A2_20220712.ab1",
    ]
    assert guess_samples_from_files(files) == {
        # One biological sample, whatever the DNA prep or additive after the
        # primer.
        "TBG-MG3_27-F_Zymo_G2_20220712.ab1": "TBG-MG3",
        "TBG-MG3_1492-R_Zymo_G3_20220712.ab1": "TBG-MG3",
        "TBG-MG3_27-F_with-Betaine_A1_20220714.ab1": "TBG-MG3",
        "TBG-MG3_1492-R_with-Betaine_A2_20220714.ab1": "TBG-MG3",
        "TBG-MG4_27-F_Norgen_B1_20220712.ab1": "TBG-MG4",
        "TBG-56_1100-R_G1_20221221_203917.ab1": "TBG-56",
        "A1_EM3_F_20211013_183743.ab1": "EM3",  # a well first
        "F4_EM8_20211013_192006.ab1": "EM8",
        "EM3-F_A1_20211013.ab1": "EM3",  # the direction joined to the name
        "B12_F_A3_20211013.ab1": "B12",  # a sample that looks like a well
        "x_Water_A2_20220712.ab1": "x_Water",  # not a primer: ends in r
    }
    assert file_read_label("TBG-MG3_27-F_Zymo_G2_20220712.ab1") == "TBG-MG3_27-F_Zymo"
    assert file_read_label("A1_EM3_F_20211013_183743.ab1") == "EM3_F"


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


def test_coi_barcoding_primers_are_primer_labels() -> None:
    # Folmer's primers carry no F or R; the specimen is what comes before.
    assert guess_samples(
        {
            "a.ab1": "HyB-48-A-SK_LCO1490",
            "b.ab1": "HyB-48-A-SK_HCO2198",
            "c.ab1": "X1_jgLCO1490",
            "d.ab1": "X1_jgHCO2198",
            "e.ab1": "Fish7_FishF1",
            "f.ab1": "Fish7_FishR1",
            "g.ab1": "Ath-02-A-BC_LCO1490",  # forward only: keeps its name
        }
    ) == {
        "a.ab1": "HyB-48-A-SK",
        "b.ab1": "HyB-48-A-SK",
        "c.ab1": "X1",
        "d.ab1": "X1",
        "e.ab1": "Fish7",
        "f.ab1": "Fish7",
        "g.ab1": "Ath-02-A-BC_LCO1490",
    }
    assert guess_samples_from_files(
        [
            "HyB-48-A-SK_LCO1490_B5_20261214.ab1",
            "HyB-48-A-SK_HCO2198_C5_20261214.ab1",
            "S3_mlCOIintF_A1.ab1",
            "S3_jgHCO2198_A2.ab1",
        ]
    ) == {
        "HyB-48-A-SK_LCO1490_B5_20261214.ab1": "HyB-48-A-SK",
        "HyB-48-A-SK_HCO2198_C5_20261214.ab1": "HyB-48-A-SK",
        "S3_mlCOIintF_A1.ab1": "S3",
        "S3_jgHCO2198_A2.ab1": "S3",
    }


def test_a_file_name_gives_the_sample_and_the_primer() -> None:
    cases = {
        "TBG-MG3_27-F_Zymo_G2_20220712.ab1": ("TBG-MG3", "27-F"),
        "TBG-MG3_1492-R_with-Betaine_A2_20220714.ab1": ("TBG-MG3", "1492-R"),
        "A1_EM3_F_20211013_183743.ab1": ("EM3", "F"),
        "GFP-01_T7term_B3.ab1": ("GFP-01", "T7term"),
        "HyB-48-A-SK_LCO1490.ab1": ("HyB-48-A-SK", "LCO1490"),
        # A direction joined to the name, with no primer token of its own.
        "EM3-F_A1.ab1": ("EM3", "F"),
        "EM3 rev.ab1": ("EM3", "rev"),
        # No primer at all: the name is the sample.
        "EM3.ab1": ("EM3", None),
        "x_y_z.ab1": ("x_y_z", None),
    }
    for filename, (sample, primer) in cases.items():
        parts = split_filename(filename)
        assert (parts.sample, parts.primer) == (sample, primer), filename
        assert sample_from_filename(filename) == sample, filename
