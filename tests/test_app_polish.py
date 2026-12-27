"""Number order, short names, and what jobs found on Home."""

from __future__ import annotations

import pytest

from abi_sauce.assembly_planning import short_read_names
from abi_sauce.home_samples import (
    SampleRow,
    found_texts,
    job_problems,
    next_step,
    sample_statuses,
    with_job_findings,
)
from abi_sauce.natural_order import natural_key, natural_name_key
from abi_sauce.read_list_text import left_out_text, reads_summary
from abi_sauce.trim_choice_ui import error_rate_text


def _row(sample: str) -> SampleRow:
    return SampleRow(sample=sample, reads=(), problems=())


def test_names_sort_in_number_order() -> None:
    names = ["S-10_27-F.ab1", "S-2_1492-R.ab1", "S-2_27-F.ab1", "S-1_27-F.ab1"]
    assert sorted(names, key=natural_name_key) == [
        "S-1_27-F.ab1",
        "S-2_27-F.ab1",
        "S-2_1492-R.ab1",
        "S-10_27-F.ab1",
    ]
    # A digit like ² isn't a number int() reads.
    assert natural_key("S²")


def test_short_read_names_are_the_sample_and_primer() -> None:
    assert short_read_names(
        ["Sample-1_27-F_20261220.ab1", "Sample-1_1492-R_20261220.ab1"]
    ) == {
        "Sample-1_27-F_20261220.ab1": "Sample-1 · 27-F",
        "Sample-1_1492-R_20261220.ab1": "Sample-1 · 1492-R",
    }
    assert short_read_names(["a.ab1", "b.ab1"]) == {"a.ab1": "a.ab1", "b.ab1": "b.ab1"}


def test_short_read_names_stay_apart() -> None:
    names = ["Sample-1_27-F_20261220.ab1", "Sample-1_27-F_20261221.ab1"]
    assert len(set(short_read_names(names).values())) == 2


def test_found_texts_are_short_and_warn() -> None:
    assert found_texts(
        [
            "Assembled: 1,438 bp, no disagreements",
            "Assembled: 1,440 bp, 2 disagreements",
            "Not assembled: the reads share only 12 bases",
            "ref_demo: no disagreements",
            "ref_demo: 1 disagreement",
            "Not placed on ref_demo",
        ]
    ) == [
        "Assembled: 1,438 bp",
        "⚠ Assembled: 1,440 bp · 2 disagreements",
        "⚠ Not assembled",
        "ref_demo: matches",
        "⚠ ref_demo: 1 disagreement",
        "Not on ref_demo",
    ]
    assert found_texts(["Not placed on ref_demo"]) == ["⚠ Not on ref_demo"]


def test_a_disagreement_makes_a_sample_to_check_until_marked() -> None:
    findings = {"S-1": ("ref: no disagreements",), "S-2": ("ref: 1 disagreement",)}
    rows = with_job_findings([_row("S-1"), _row("S-2")], findings)
    statuses = sample_statuses(rows, {})
    assert statuses == {"S-1": "ok", "S-2": "to_check"}
    step = next_step(rows, statuses)
    assert step is not None
    assert (step.sample, step.action) == ("S-2", "alignments")
    assert "S-2: 1 disagreement with ref" in step.text
    assert sample_statuses(rows, {"S-2": "ok"})["S-2"] == "ok"


def test_placed_on_one_reference_is_enough() -> None:
    assert job_problems(["Not placed on a", "b: no disagreements"]) == ()
    assert [problem.text for problem in job_problems(["Not placed on a"])] == [
        "not placed on a"
    ]


def test_reads_summary_names_what_is_left_out() -> None:
    names = ["S-1_27-F.ab1", "S-1_1492-R.ab1"]
    kept = {"S-1_27-F.ab1": "ACGT", "S-1_1492-R.ab1": ""}
    assert reads_summary(names, names[:1], kept=kept) == (
        "1 of 2 reads · left out: S-1 · 1492-R (nothing kept)"
    )
    assert reads_summary(names, names, kept=kept) == "All 2 reads"
    assert left_out_text({f"{i}.ab1": "" for i in range(9)}) == "9 left out"


@pytest.mark.parametrize(
    ("rate", "text"),
    [
        (0.01, "1 error in 100 bases, about Q20"),
        (0.001, "1 error in 1,000 bases, about Q30"),
        (0.0, ""),
        (1.0, ""),
    ],
)
def test_error_rate_text(rate: float, text: str) -> None:
    assert error_rate_text(rate) == text
