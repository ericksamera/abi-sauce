"""Re-trimming the reads, or taking their trims off, from the New dialogs."""

from __future__ import annotations

from dataclasses import replace

from abi_sauce.batch_retrim import (
    NO_TRIM_CONFIG,
    TrimChoice,
    choice_notice,
    custom_trims,
    retrimmed_state,
    trial_trim_results,
)
from abi_sauce.trim_state import (
    DEFAULT_BATCH_TRIM_CONFIG,
    BatchTrimState,
    resolve_active_trim_config,
    resolve_batch_trim_inputs,
)
from abi_sauce.trimming import TrimConfig, trim_sequence_record
from tests.test_alignment_viewer import _read


def _graded_read(name: str):
    # Q10 ends, then Q25 shoulders, then a Q40 middle: Mott at 0.01 (Q20)
    # keeps the shoulders, 0.001 (Q30) trims them too.
    qualities = [10] * 20 + [25] * 30 + [40] * 100 + [25] * 30 + [10] * 20
    return replace(_read(name, "ACGT" * 50), qualities=qualities)


def test_each_choice_trims_the_reads_its_own_way() -> None:
    records = {"a.ab1": _graded_read("a"), "b.ab1": _graded_read("b")}
    current = {
        name: trim_sequence_record(record, DEFAULT_BATCH_TRIM_CONFIG)
        for name, record in records.items()
    }
    names = ["a.ab1", "b.ab1"]

    def kept(choice: TrimChoice) -> int:
        return trial_trim_results(records, current, names, choice)[
            "a.ab1"
        ].trimmed_length

    as_they_are = kept(TrimChoice("current"))
    strict = kept(TrimChoice("retrim", 0.001))
    whole = kept(TrimChoice("none"))
    assert whole == 200
    assert strict < as_they_are < whole
    assert TrimChoice("current").config() is None
    assert TrimChoice("retrim", 0.001).config() == TrimConfig(
        quality_trim_enabled=True, error_probability_cutoff=0.001, min_length=25
    )


def test_retrimming_replaces_custom_trims_and_whole_reads_stay_whole() -> None:
    custom = TrimConfig(left_trim=30, quality_trim_enabled=True)
    state = BatchTrimState(
        trim_scope="selected",
        global_trim_config=DEFAULT_BATCH_TRIM_CONFIG,
        trim_configs_by_record={"a.ab1": custom, "c.ab1": custom},
    )
    strict = TrimChoice("retrim", 0.001).config()
    assert strict is not None
    assert custom_trims(state, ["a.ab1", "b.ab1"], strict) == ["a.ab1"]
    after = retrimmed_state(state, ["a.ab1", "b.ab1"], strict)
    assert after.trim_configs_by_record == {
        "a.ab1": strict,
        "b.ab1": strict,
        "c.ab1": custom,  # not ticked: kept
    }
    # "No trimming" is each read's own config, not the batch default (0.01).
    untrimmed = retrimmed_state(state, ["a.ab1"], NO_TRIM_CONFIG)
    assert resolve_active_trim_config(untrimmed, selected_record_name="a.ab1") == (
        NO_TRIM_CONFIG
    )
    inputs = resolve_batch_trim_inputs(untrimmed)
    assert inputs.trim_configs_by_name["a.ab1"] == NO_TRIM_CONFIG


def test_the_notice_says_what_changed() -> None:
    assert choice_notice(TrimChoice("retrim", 0.001), count=8, replaced=2) == (
        "Re-trimmed 8 reads with Mott at error ≤ 0.001; 2 custom trims replaced. "
        "Undo it in the Sequence Viewer."
    )
    assert choice_notice(TrimChoice("none"), count=1, replaced=0) == (
        "Trims taken off 1 read (whole reads). Undo it in the Sequence Viewer."
    )
