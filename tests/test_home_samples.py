"""The Home page's samples: rows, read labels, problems, statuses and Next."""

from __future__ import annotations

import random

from abi_sauce.home_samples import (
    build_sample_rows,
    clear_status_marks,
    filter_rows,
    mark_samples,
    natural_key,
    next_step,
    read_status_marks,
    sample_statuses,
    status_counts,
)
from abi_sauce.read_qc import ReadFlag, ReadQc

_RNG = random.Random(5)
_TEMPLATE = "".join(_RNG.choice("ACGT") for _ in range(1600))
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _reverse(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def _qc(
    kept: int,
    *,
    quality: float | None = 38.0,
    mixed: int = 0,
    short: bool = False,
    no_quality: bool = False,
) -> ReadQc:
    flags: list[ReadFlag] = []
    if no_quality:
        flags.append(ReadFlag("no_quality", "No quality scores", "error"))
    if kept <= 0:
        flags.append(ReadFlag("nothing_kept", "Nothing kept", "error"))
    elif short:
        flags.append(ReadFlag("short", f"Only {kept} bp kept", "error"))
    if mixed:
        flags.append(ReadFlag("mixed_peaks", f"{mixed} mixed peaks", "warning"))
    return ReadQc(
        kept_length=kept,
        mean_quality=None if kept <= 0 or no_quality else quality,
        mixed_count=mixed,
        flags=tuple(flags),
    )


# A forward read of the template's start, and a reverse read of its end that
# overlaps the forward read by 300 bases.
_FORWARD = _TEMPLATE[:900]
_REVERSE = _reverse(_TEMPLATE[600:1500])
_ELSEWHERE = "".join(_RNG.choice("ACGT") for _ in range(900))


def _rows(reads: dict[str, tuple[ReadQc, str]]):
    return build_sample_rows(
        list(reads),
        qc_by_read={name: qc for name, (qc, _) in reads.items()},
        kept={name: sequence for name, (_, sequence) in reads.items()},
    )


def test_reads_group_into_samples_by_file_name_in_order() -> None:
    rows = _rows(
        {
            "SMP-50_27-F_A1_20221104.ab1": (_qc(900), _FORWARD),
            "SMP-50_1492-R_A2_20221104.ab1": (_qc(900), _REVERSE),
            "SMP-51_27-F_B1_20221104.ab1": (_qc(900), _FORWARD),
            "SMP-51_1492-R_B2_20221104.ab1": (_qc(900), _REVERSE),
        }
    )
    assert [row.sample for row in rows] == ["SMP-50", "SMP-51"]
    assert [read.label for read in rows[0].reads] == ["27-F", "1492-R"]
    assert rows[0].problems == ()
    assert rows[0].result == "2 reads: 27-F, 1492-R"
    assert rows[0].problems_text == ""
    assert rows[0].default_status == "ok"


def test_samples_and_reads_sort_with_numbers_in_number_order() -> None:
    # Uploads come sorted by file name: SMP-10 before SMP-9, 1492-R before 27-F.
    rows = _rows(
        {
            "SMP-10_1492-R.ab1": (_qc(900), _REVERSE),
            "SMP-10_27-F.ab1": (_qc(900), _FORWARD),
            "SMP-9_1492-R.ab1": (_qc(900), _REVERSE),
            "SMP-9_27-F.ab1": (_qc(900), _FORWARD),
        }
    )
    assert [row.sample for row in rows] == ["SMP-9", "SMP-10"]
    assert [read.label for read in rows[0].reads] == ["27-F", "1492-R"]
    assert sorted(["T7term", "T7", "M13R", "M13F"], key=natural_key) == [
        "M13F",
        "M13R",
        "T7",
        "T7term",
    ]


def test_two_reads_with_one_primer_are_told_apart_by_more_of_the_name() -> None:
    rows = _rows(
        {
            "SMP-AB3_27-F_KitA_G2_20220712.ab1": (_qc(900), _FORWARD),
            "SMP-AB3_27-F_with-DMSO_A1_20220714.ab1": (_qc(900), _FORWARD),
            "SMP-AB3_1492-R_KitA_G3_20220712.ab1": (_qc(900), _REVERSE),
        }
    )
    labels = [read.label for read in rows[0].reads]
    assert labels == ["27-F_KitA", "27-F_with-DMSO", "1492-R"]

    # The same read run twice: only the file names differ.
    rows = _rows(
        {
            "CL3_F_20211013.ab1": (_qc(900), _FORWARD),
            "CL3_F_20211020.ab1": (_qc(900), _FORWARD),
        }
    )
    assert [read.label for read in rows[0].reads] == [
        "CL3_F_20211013",
        "CL3_F_20211020",
    ]


def test_one_read_only_counts_only_when_other_samples_have_more() -> None:
    mixed_batch = _rows(
        {
            "GFP-01_T7.ab1": (_qc(900), _FORWARD),
            "GFP-01_T7term.ab1": (_qc(900), _REVERSE),
            "GFP-02_T7.ab1": (_qc(900), _FORWARD),
        }
    )
    assert mixed_batch[1].problems == ("One read only",)
    assert mixed_batch[1].default_status == "to_check"

    single_reads = _rows(
        {
            "ISO-1_ITS4.ab1": (_qc(600), _FORWARD),
            "ISO-2_ITS4.ab1": (_qc(600), _FORWARD),
        }
    )
    assert all(row.problems == () for row in single_reads)
    assert single_reads[0].result == "1 read: ITS4"


def test_read_problems_are_named_by_primer() -> None:
    rows = _rows(
        {
            "S1_F.ab1": (_qc(900), _FORWARD),
            "S1_R.ab1": (_qc(0), ""),
            "S2_F.ab1": (_qc(900, mixed=30), _FORWARD),
            "S2_R.ab1": (_qc(900, mixed=25), _REVERSE),
            "S3_F.ab1": (_qc(900, mixed=30), _FORWARD),
            "S3_R.ab1": (_qc(900), _REVERSE),
            "S4_F.ab1": (_qc(900), _FORWARD),
            "S4_R.ab1": (_qc(900), _reverse(_ELSEWHERE)),
            "S5_F.ab1": (_qc(140, short=True), _FORWARD[:140]),
            "S5_R.ab1": (_qc(900, no_quality=True), _REVERSE),
            "S6_F.ab1": (_qc(0), ""),
            "S6_R.ab1": (_qc(0), ""),
        }
    )
    problems = {row.sample: row.problems for row in rows}
    assert problems["S1"] == ("R kept nothing",)
    assert problems["S2"] == ("Mixed peaks in both reads: two templates?",)
    assert problems["S3"] == ("Mixed peaks in F",)
    assert problems["S4"] == ("The reads likely won't join",)
    assert problems["S5"] == (
        "F is short (140 bp kept)",
        "R has no quality scores",
        "The reads likely won't join",
    )
    assert problems["S6"] == ("No read kept anything",)
    assert all(row.default_status == "to_check" for row in rows)


def test_a_read_that_meets_no_other_is_named_among_three() -> None:
    rows = _rows(
        {
            "W1_M13F.ab1": (_qc(900), _FORWARD),
            "W1_M13R.ab1": (_qc(900), _REVERSE),
            "W1_lacZ-F.ab1": (_qc(900), _ELSEWHERE),
        }
    )
    assert rows[0].problems == ("lacZ-F likely won't join the others",)


def test_a_read_summary_gives_primer_kept_quality_and_flags() -> None:
    rows = _rows(
        {
            "S1_27-F.ab1": (_qc(812, quality=37.6), _FORWARD[:812]),
            "S1_1492-R.ab1": (_qc(640, quality=31.2, mixed=14), _REVERSE[:640]),
            "S2_27-F.ab1": (_qc(0), ""),
            "S2_1492-R.ab1": (_qc(120, short=True, quality=22.0), _REVERSE[:120]),
        }
    )
    assert [read.summary for read in rows[0].reads] == [
        "27-F · 812 bp · Q38",
        "1492-R · 640 bp · Q31 · 14 mixed peaks",
    ]
    assert [read.summary for read in rows[1].reads] == [
        "27-F · nothing kept",
        "1492-R · 120 bp · Q22 · short",
    ]
    # The read to open first is the first one with a flag.
    assert rows[0].read_to_open == "S1_1492-R.ab1"
    assert rows[1].read_to_open == "S2_27-F.ab1"


def test_a_read_summary_counts_its_edited_calls() -> None:
    reads = {
        "S1_27-F.ab1": (_qc(812, quality=37.6), _FORWARD[:812]),
        "S1_1492-R.ab1": (_qc(640, quality=31.2), _REVERSE[:640]),
    }
    rows = build_sample_rows(
        list(reads),
        qc_by_read={name: qc for name, (qc, _) in reads.items()},
        kept={name: sequence for name, (_, sequence) in reads.items()},
        edits={"S1_27-F.ab1": 3, "S1_1492-R.ab1": 1},
    )
    assert [read.summary for read in rows[0].reads] == [
        "27-F · 812 bp · Q38 · 3 edits",
        "1492-R · 640 bp · Q31 · 1 edit",
    ]


def test_marks_win_over_the_starting_status() -> None:
    rows = _rows(
        {
            "S1_F.ab1": (_qc(900), _FORWARD),
            "S1_R.ab1": (_qc(0), ""),
            "S2_F.ab1": (_qc(900), _FORWARD),
            "S2_R.ab1": (_qc(900), _REVERSE),
            "S3_F.ab1": (_qc(900), _FORWARD),
            "S3_R.ab1": (_qc(900), _REVERSE),
        }
    )
    session: dict[str, object] = {}
    assert sample_statuses(rows, read_status_marks(session)) == {
        "S1": "to_check",
        "S2": "ok",
        "S3": "ok",
    }

    mark_samples(session, ["S1"], "excluded")
    mark_samples(session, ["S2", "S3"], "to_check")
    statuses = sample_statuses(rows, read_status_marks(session))
    assert statuses == {"S1": "excluded", "S2": "to_check", "S3": "to_check"}
    assert status_counts(statuses) == {
        "all": 3,
        "to_check": 2,
        "ok": 0,
        "excluded": 1,
    }
    assert [row.sample for row in filter_rows(rows, statuses, "to_check")] == [
        "S2",
        "S3",
    ]
    assert [row.sample for row in filter_rows(rows, statuses, "all")] == [
        "S1",
        "S2",
        "S3",
    ]

    session["abi_sauce.home.sample_status"] = {"S1": "lost", "S2": "ok"}
    assert read_status_marks(session) == {"S2": "ok"}
    clear_status_marks(session)
    assert read_status_marks(session) == {}


def test_next_starts_with_the_first_sample_to_check() -> None:
    rows = _rows(
        {
            "S1_F.ab1": (_qc(900), _FORWARD),
            "S1_R.ab1": (_qc(900), _REVERSE),
            "S2_F.ab1": (_qc(900), _FORWARD),
            "S2_R.ab1": (_qc(0), ""),
            "S3_F.ab1": (_qc(900), _FORWARD),
        }
    )
    statuses = sample_statuses(rows, {})
    step = next_step(rows, statuses)
    assert step is not None
    assert step.action == "open_read"
    assert step.text == "2 samples to check. Start with S2: R kept nothing."
    assert (step.sample, step.read) == ("S2", "S2_R.ab1")

    # A problem that ends in a question mark gets no full stop after it.
    mixed = _rows(
        {
            "S1_F.ab1": (_qc(900, mixed=30), _FORWARD),
            "S1_R.ab1": (_qc(900, mixed=30), _REVERSE),
        }
    )
    mixed_step = next_step(mixed, sample_statuses(mixed, {}))
    assert mixed_step is not None
    assert mixed_step.text == (
        "1 sample to check. Start with S1: Mixed peaks in both reads: two templates?"
    )

    statuses = sample_statuses(rows, {"S2": "excluded", "S3": "ok"})
    step = next_step(rows, statuses)
    assert step is not None and step.action == "assembly"
    assert step.text == "Every sample is checked. 1 sample has reads to join."


def test_next_without_reads_to_join_or_with_every_sample_excluded() -> None:
    rows = _rows(
        {
            "ISO-1_ITS4.ab1": (_qc(600), _FORWARD),
            "ISO-2_ITS4.ab1": (_qc(600), _FORWARD),
        }
    )
    step = next_step(rows, sample_statuses(rows, {}))
    assert step is not None and step.action == "alignments"

    excluded = sample_statuses(rows, {"ISO-1": "excluded", "ISO-2": "excluded"})
    step = next_step(rows, excluded)
    assert step is not None and step.action is None
    assert next_step((), {}) is None
