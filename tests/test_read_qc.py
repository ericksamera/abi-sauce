from __future__ import annotations

from abi_sauce.models import SequenceRecord, TraceData
from abi_sauce.read_qc import (
    format_sample_label,
    is_mixed_flagged,
    measure_secondary_peaks,
    summarize_read_qc,
)
from abi_sauce.trimming import TrimConfig, trim_sequence_record


def _record(
    sequence: str,
    *,
    second_peak: dict[int, tuple[str, float]] | None = None,
    qualities: list[int] | None = None,
) -> SequenceRecord:
    """Build a read with one clean 1000-high peak per base, 10 samples apart.

    ``second_peak`` maps a base index to ``(base, height fraction)`` of an extra
    peak under that call.
    """
    spacing = 10
    positions = [5 + spacing * index for index in range(len(sequence))]
    trace_length = positions[-1] + 6
    data_key_by_base = dict(zip("GATC", ("DATA9", "DATA10", "DATA11", "DATA12")))
    channels = {key: [0] * trace_length for key in data_key_by_base.values()}
    for index, base in enumerate(sequence):
        if base in data_key_by_base:
            channels[data_key_by_base[base]][positions[index]] = 1000
    for index, (base, fraction) in (second_peak or {}).items():
        # One sample off the called peak: still inside the +/-2 sample window.
        channels[data_key_by_base[base]][positions[index] + 1] = int(1000 * fraction)
    return SequenceRecord(
        record_id="r",
        name="r",
        description="",
        sequence=sequence,
        source_format="abi",
        qualities=[40] * len(sequence) if qualities is None else qualities,
        trace_data=TraceData(
            channels=channels,
            base_positions=positions,
            channel_order="GATC",
        ),
    )


def test_measure_secondary_peaks_reports_ratio_base_and_threshold() -> None:
    record = _record("ACGTACGT", second_peak={2: ("A", 0.5), 5: ("T", 0.2)})

    peaks = measure_secondary_peaks(record)

    assert peaks.ratio_percent.tolist() == [0, 0, 50, 0, 0, 20, 0, 0]
    assert peaks.second_base[2] == "A"
    assert peaks.second_base[5] == "T"
    # 50% passes the 35% threshold; 20% does not.
    assert peaks.is_mixed.tolist() == [
        False,
        False,
        True,
        False,
        False,
        False,
        False,
        False,
    ]


def test_measure_secondary_peaks_counts_ambiguity_calls_but_not_n() -> None:
    peaks = measure_secondary_peaks(_record("ACRTNCGT"))

    assert peaks.is_mixed.tolist() == [
        False,
        False,
        True,
        False,
        False,
        False,
        False,
        False,
    ]


def test_measure_secondary_peaks_without_trace() -> None:
    record = _record("ACGT")
    record.trace_data = None

    peaks = measure_secondary_peaks(record)

    assert peaks.ratio_percent.tolist() == [0, 0, 0, 0]
    assert not peaks.is_mixed.any()


def test_is_mixed_flagged_uses_count_or_fraction() -> None:
    assert not is_mixed_flagged(0, 500)
    assert not is_mixed_flagged(9, 1000)
    assert is_mixed_flagged(10, 1000)
    assert is_mixed_flagged(8, 400)  # 2%
    assert not is_mixed_flagged(1, 0)


def test_summarize_read_qc_counts_mixed_peaks_in_the_kept_region_only() -> None:
    sequence = "ACGT" * 25
    record = _record(
        sequence,
        second_peak={
            index: ("A" if sequence[index] != "A" else "C", 0.6)
            for index in (2, 50, 51, 97)
        },
    )

    whole = summarize_read_qc(record, trim_sequence_record(record, TrimConfig()))
    trimmed = summarize_read_qc(
        record,
        trim_sequence_record(record, TrimConfig(left_trim=10, right_trim=10)),
    )

    assert whole.mixed_count == 4
    assert [flag.kind for flag in whole.flags] == ["mixed_peaks"]  # 4 of 100 >= 2%
    assert trimmed.mixed_count == 2
    assert trimmed.kept_length == 80
    assert [flag.label for flag in trimmed.flags] == ["2 mixed peaks"]


def test_summarize_read_qc_flags_missing_quality_and_short_reads() -> None:
    record = _record("ACGT" * 5, qualities=[0] * 20)
    no_quality = summarize_read_qc(
        record,
        trim_sequence_record(
            record, TrimConfig(quality_trim_enabled=True, min_length=25)
        ),
    )
    assert [flag.kind for flag in no_quality.flags] == ["no_quality", "nothing_kept"]
    assert no_quality.mean_quality is None

    record = _record("ACGT" * 5)
    short = summarize_read_qc(
        record, trim_sequence_record(record, TrimConfig(min_length=25))
    )
    assert [flag.label for flag in short.flags] == ["Only 20 bp kept"]
    assert short.mean_quality == 40.0


def test_format_sample_label() -> None:
    record = _record("ACGT" * 25)
    clean = summarize_read_qc(record, trim_sequence_record(record, TrimConfig()))
    assert format_sample_label("a.ab1", clean) == "a.ab1  ·  100 bp kept, mean Q40"

    record = _record("ACGT" * 5, qualities=[0] * 20)
    flagged = summarize_read_qc(
        record,
        trim_sequence_record(record, TrimConfig(quality_trim_enabled=True)),
    )
    assert format_sample_label("b.ab1 *", flagged) == (
        "b.ab1 *  ·  ⚠ No quality scores, Nothing kept"
    )
