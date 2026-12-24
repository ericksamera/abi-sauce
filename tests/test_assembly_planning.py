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
    assert primer_stem("CL3_F") == "CL3"
    assert primer_stem("CL3-M13R") == "CL3"
    assert primer_stem("iso5_1492R") == "iso5"
    assert primer_stem("CL3_lacZ-F") == "CL3"
    assert primer_stem("EM_1F") is None  # a sample number, not a primer
    assert primer_stem("PA1538") is None
    guessed = guess_samples(
        {
            "a.ab1": "CL3_F",
            "b.ab1": "CL3_R",
            "c.ab1": "CL4_F",  # alone: keeps its name
            "d.ab1": "PA1538",  # same ABI sample name: already one sample
            "e.ab1": "PA1538",
            "f.ab1": "iso5_27F",
            "g.ab1": "iso5_1492R",
        }
    )
    assert guessed == {
        "a.ab1": "CL3",
        "b.ab1": "CL3",
        "c.ab1": "CL4_F",
        "d.ab1": "PA1538",
        "e.ab1": "PA1538",
        "f.ab1": "iso5",
        "g.ab1": "iso5",
    }


def test_sample_underscore_primer_names_group_by_what_comes_before() -> None:
    # {sample}[-{extra}]_{primer}[-{F/R}]: eight 16S primers per isolate.
    primers = ("27-F", "341-F", "515-F", "530-F", "685-R", "806-R", "1100-R")
    names = {
        f"{isolate}_{primer}_{well}.ab1": f"{isolate}_{primer}"
        for isolate, well in (("SMP-56", "A1"), ("SMP-59", "A3"))
        for primer in (*primers, "1492-R")
    }
    guessed = guess_samples(names)
    assert {guessed[filename] for filename in names} == {"SMP-56", "SMP-59"}
    assert guessed["SMP-56_685-R_A1.ab1"] == "SMP-56"
    assert guessed["SMP-59_1492-R_A3.ab1"] == "SMP-59"
    # The direction is optional, and may follow the number directly.
    assert primer_stem("SMP-56_1100") == "SMP-56"
    assert primer_stem("SMP-56_685R") == "SMP-56"
    assert primer_stem("SMP-56-2_27-F") == "SMP-56-2"
    assert primer_stem("CL3_M13-F") == "CL3"
    # Not primers: a well, a replicate, a number after a hyphen.
    assert primer_stem("plate1_A1") is None
    assert primer_stem("sample_R1") is None
    assert primer_stem("SMP-27") is None


def test_samples_from_file_names_are_what_comes_before_the_primer() -> None:
    files = [
        "SMP-AB3_27-F_KitA_G2_20220712.ab1",
        "SMP-AB3_1492-R_KitA_G3_20220712.ab1",
        "SMP-AB3_27-F_with-DMSO_A1_20220714.ab1",
        "SMP-AB3_1492-R_with-DMSO_A2_20220714.ab1",
        "SMP-AB4_27-F_KitB_B1_20220712.ab1",
        "SMP-56_1100-R_G1_20221221_203917.ab1",
        "A1_CL3_F_20211013_183743.ab1",
        "F4_CL8_20211013_192006.ab1",
        "CL3-F_A1_20211013.ab1",
        "B12_F_A3_20211013.ab1",
        "x_Water_A2_20220712.ab1",
    ]
    assert guess_samples_from_files(files) == {
        # One biological sample, whatever the DNA prep or additive after the
        # primer.
        "SMP-AB3_27-F_KitA_G2_20220712.ab1": "SMP-AB3",
        "SMP-AB3_1492-R_KitA_G3_20220712.ab1": "SMP-AB3",
        "SMP-AB3_27-F_with-DMSO_A1_20220714.ab1": "SMP-AB3",
        "SMP-AB3_1492-R_with-DMSO_A2_20220714.ab1": "SMP-AB3",
        "SMP-AB4_27-F_KitB_B1_20220712.ab1": "SMP-AB4",
        "SMP-56_1100-R_G1_20221221_203917.ab1": "SMP-56",
        "A1_CL3_F_20211013_183743.ab1": "CL3",  # a well first
        "F4_CL8_20211013_192006.ab1": "CL8",
        "CL3-F_A1_20211013.ab1": "CL3",  # the direction joined to the name
        "B12_F_A3_20211013.ab1": "B12",  # a sample that looks like a well
        "x_Water_A2_20220712.ab1": "x_Water",  # not a primer: ends in r
    }
    assert file_read_label("SMP-AB3_27-F_KitA_G2_20220712.ab1") == "SMP-AB3_27-F_KitA"
    assert file_read_label("A1_CL3_F_20211013_183743.ab1") == "CL3_F"


def test_one_assembly_per_sample_with_the_engine_following_the_reads() -> None:
    kept = {
        # CL3: forward and reverse reads of one amplicon, overlapping by 400.
        "CL3_F.ab1": _TEMPLATE[0:700],
        "CL3_R.ab1": _reverse(_TEMPLATE[300:1000]),
        # CL6: a walk A-B-C; C overlaps B but not A, the longest read.
        "CL6_A.ab1": _TEMPLATE[0:750],
        "CL6_B.ab1": _TEMPLATE[600:1250],
        "CL6_C.ab1": _reverse(_TEMPLATE[1100:1500]),
        # CL5: one read only. CL7: nothing kept.
        "CL5_F.ab1": _TEMPLATE[0:700],
        "CL7_F.ab1": "",
        "CL7_R.ab1": _TEMPLATE[200:600],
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
    assert (em3.name, em3.engine_kind, em3.apart) == ("CL3", "pairwise", ())
    assert em3.source_filenames == ("CL3_F.ab1", "CL3_R.ab1")
    assert (em6.name, em6.engine_kind, em6.anchor) == ("CL6", "multi", "CL6_A.ab1")
    # The multi-read engine aligns every read to the longest: C will be left out.
    assert em6.apart == ("CL6_C.ab1",)
    assert [(item.source_filename, item.reason) for item in plan.left_out] == [
        ("CL7_F.ab1", "nothing kept after trimming"),
        ("CL5_F.ab1", "the only read of sample CL5: nothing to join it to"),
        ("CL7_R.ab1", "the only read of sample CL7: nothing to join it to"),
    ]


def test_a_samples_reads_go_in_number_order_so_27_f_comes_first() -> None:
    # As text, 1492-R sorts before 27-F; the assembly would read on 1492-R's strand.
    kept = {
        "S-10_1492-R_B1.ab1": _reverse(_TEMPLATE[300:1000]),
        "S-10_27-F_A1.ab1": _TEMPLATE[0:700],
        "S-9_27-F_C1.ab1": _TEMPLATE[0:700],
        "S-9_1492-R_D1.ab1": _reverse(_TEMPLATE[300:1000]),
    }
    plan = plan_assemblies(
        reads=sorted(kept),
        kept=kept,
        sample_of={name: name.split("_")[0] for name in kept},
        per_sample=True,
        base_name="unused",
    )
    assert [(item.name, item.source_filenames) for item in plan.assemblies] == [
        ("S-9", ("S-9_27-F_C1.ab1", "S-9_1492-R_D1.ab1")),
        ("S-10", ("S-10_27-F_A1.ab1", "S-10_1492-R_B1.ab1")),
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
        sample_of={"a.ab1": "CL3 forward", "b.ab1": "CL3 reverse"},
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
            "a.ab1": "SMP-48-A-XY_LCO1490",
            "b.ab1": "SMP-48-A-XY_HCO2198",
            "c.ab1": "X1_jgLCO1490",
            "d.ab1": "X1_jgHCO2198",
            "e.ab1": "Fish7_FishF1",
            "f.ab1": "Fish7_FishR1",
            "g.ab1": "Ath-02-A-BC_LCO1490",  # forward only: keeps its name
        }
    ) == {
        "a.ab1": "SMP-48-A-XY",
        "b.ab1": "SMP-48-A-XY",
        "c.ab1": "X1",
        "d.ab1": "X1",
        "e.ab1": "Fish7",
        "f.ab1": "Fish7",
        "g.ab1": "Ath-02-A-BC_LCO1490",
    }
    assert guess_samples_from_files(
        [
            "SMP-48-A-XY_LCO1490_B5_20261214.ab1",
            "SMP-48-A-XY_HCO2198_C5_20261214.ab1",
            "S3_mlCOIintF_A1.ab1",
            "S3_jgHCO2198_A2.ab1",
        ]
    ) == {
        "SMP-48-A-XY_LCO1490_B5_20261214.ab1": "SMP-48-A-XY",
        "SMP-48-A-XY_HCO2198_C5_20261214.ab1": "SMP-48-A-XY",
        "S3_mlCOIintF_A1.ab1": "S3",
        "S3_jgHCO2198_A2.ab1": "S3",
    }


def test_a_file_name_gives_the_sample_and_the_primer() -> None:
    cases = {
        "SMP-AB3_27-F_KitA_G2_20220712.ab1": ("SMP-AB3", "27-F"),
        "SMP-AB3_1492-R_with-DMSO_A2_20220714.ab1": ("SMP-AB3", "1492-R"),
        "A1_CL3_F_20211013_183743.ab1": ("CL3", "F"),
        "GFP-01_T7term_B3.ab1": ("GFP-01", "T7term"),
        "SMP-48-A-XY_LCO1490.ab1": ("SMP-48-A-XY", "LCO1490"),
        # A direction joined to the name, with no primer token of its own.
        "CL3-F_A1.ab1": ("CL3", "F"),
        "CL3 rev.ab1": ("CL3", "rev"),
        # No primer at all: the name is the sample.
        "CL3.ab1": ("CL3", None),
        "x_y_z.ab1": ("x_y_z", None),
    }
    for filename, (sample, primer) in cases.items():
        parts = split_filename(filename)
        assert (parts.sample, parts.primer) == (sample, primer), filename
        assert sample_from_filename(filename) == sample, filename
