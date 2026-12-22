"""Per-read quality-control summary: mixed peaks, kept length and read flags.

A *mixed peak* is a base call whose second-tallest trace channel reaches at least
``MIXED_PEAK_RATIO`` of the called base's own channel (both measured as the
maximum within ``MIXED_PEAK_WINDOW`` samples of the called peak), or a call the
base caller itself reported as an IUPAC ambiguity code other than N. Mixed peaks
are counted inside the kept (trimmed) region only: the trimmed ends are mostly
noise and would flag every read.

Everything here is in raw (file) orientation; ``trace_viewer`` maps it to the
display orientation.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Final, Literal

import numpy as np

from abi_sauce.call_editing import checked_indexes
from abi_sauce.chromatogram import trace_channel_bases
from abi_sauce.models import SequenceRecord
from abi_sauce.trimming import TrimResult

MIXED_PEAK_RATIO: Final[float] = 0.35
MIXED_PEAK_WINDOW: Final[int] = 2
MIXED_FLAG_MIN_COUNT: Final[int] = 10
MIXED_FLAG_MIN_FRACTION: Final[float] = 0.02

_AMBIGUITY_CODES: Final[frozenset[str]] = frozenset("RYKMSWBDHV")
_NO_SECOND_BASE: Final[str] = " "

FlagSeverity = Literal["warning", "error"]


@dataclass(frozen=True, slots=True)
class ReadFlag:
    """One reason a read deserves a look before it is used."""

    kind: str
    label: str
    severity: FlagSeverity


@dataclass(frozen=True, slots=True)
class SecondaryPeaks:
    """Second-tallest channel at each base call, in raw orientation.

    ``ratio_percent[i]`` is the second channel's height as a percentage of the
    called base's channel (capped at 255; 0 where it cannot be measured),
    ``second_base[i]`` is that channel's base (a space where unknown), and
    ``is_mixed[i]`` says whether base ``i`` counts as a mixed peak.
    """

    ratio_percent: np.ndarray
    second_base: str
    is_mixed: np.ndarray


@dataclass(frozen=True, slots=True)
class ReadQc:
    """Quality-control summary of one read under its current trim."""

    kept_length: int
    mean_quality: float | None
    mixed_count: int
    flags: tuple[ReadFlag, ...] = ()

    @property
    def is_flagged(self) -> bool:
        return bool(self.flags)


def measure_secondary_peaks(record: SequenceRecord) -> SecondaryPeaks:
    """Measure the second-tallest channel at every base call of ``record``.

    A call you changed or added was checked by eye, so it is never counted as
    a mixed peak, even when it is an IUPAC code; its second peak is still
    measured.
    """
    peaks = _measure_secondary_peaks(record)
    checked = checked_indexes(record)
    if checked:
        is_mixed = peaks.is_mixed.copy()
        is_mixed[[i for i in checked if i < len(is_mixed)]] = False
        return SecondaryPeaks(peaks.ratio_percent, peaks.second_base, is_mixed)
    return peaks


def _measure_secondary_peaks(record: SequenceRecord) -> SecondaryPeaks:
    length = len(record.sequence)
    ratio_percent = np.zeros(length, dtype=np.uint8)
    second_base = [_NO_SECOND_BASE] * length
    is_mixed = np.zeros(length, dtype=bool)
    for index, base in enumerate(record.sequence.upper()):
        if base in _AMBIGUITY_CODES:
            is_mixed[index] = True

    trace_data = record.trace_data
    channel_bases = None if trace_data is None else trace_channel_bases(trace_data)
    if trace_data is None or not channel_bases:
        return SecondaryPeaks(ratio_percent, "".join(second_base), is_mixed)

    bases = tuple(channel_bases.values())
    trace_length = min(len(trace_data.channels[key]) for key in channel_bases)
    usable = min(length, len(trace_data.base_positions))
    if trace_length <= 0 or usable <= 0:
        return SecondaryPeaks(ratio_percent, "".join(second_base), is_mixed)

    signals = np.stack(
        [
            np.asarray(trace_data.channels[key][:trace_length], dtype=np.float64)
            for key in channel_bases
        ]
    )
    positions = np.asarray(trace_data.base_positions[:usable], dtype=np.int64)
    valid = (positions >= 0) & (positions < trace_length)
    offsets = np.arange(-MIXED_PEAK_WINDOW, MIXED_PEAK_WINDOW + 1)
    windows = np.clip(positions[:, None] + offsets[None, :], 0, trace_length - 1)
    # heights[channel, base call]: tallest sample of that channel near the call.
    heights = signals[:, windows].max(axis=2)

    channel_of_base = {base: channel for channel, base in enumerate(bases)}
    called_channel = np.array(
        [channel_of_base.get(base, -1) for base in record.sequence[:usable].upper()],
        dtype=np.int64,
    )
    measurable = valid & (called_channel >= 0)
    columns = np.nonzero(measurable)[0]
    if columns.size == 0:
        return SecondaryPeaks(ratio_percent, "".join(second_base), is_mixed)

    own = heights[called_channel[columns], columns]
    others = heights[:, columns].copy()
    others[called_channel[columns], np.arange(columns.size)] = -np.inf
    second_channel = others.argmax(axis=0)
    second = others[second_channel, np.arange(columns.size)]
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(own > 0, second / own, np.where(second > 0, np.inf, 0.0))
    ratio = np.maximum(ratio, 0.0)

    ratio_percent[columns] = np.minimum(np.round(ratio * 100.0), 255).astype(np.uint8)
    is_mixed[columns] |= ratio >= MIXED_PEAK_RATIO
    for column, channel in zip(columns.tolist(), second_channel.tolist()):
        second_base[column] = bases[channel]
    return SecondaryPeaks(ratio_percent, "".join(second_base), is_mixed)


def is_mixed_flagged(mixed_count: int, kept_length: int) -> bool:
    """Return whether a mixed-peak count is enough to flag the read."""
    if mixed_count <= 0 or kept_length <= 0:
        return False
    return (
        mixed_count >= MIXED_FLAG_MIN_COUNT
        or mixed_count >= MIXED_FLAG_MIN_FRACTION * kept_length
    )


def summarize_read_qc(
    record: SequenceRecord,
    trim_result: TrimResult,
    *,
    secondary_peaks: SecondaryPeaks | None = None,
) -> ReadQc:
    """Summarize one read's quality under its current trim."""
    start = trim_result.bases_removed_left
    end = trim_result.original_length - trim_result.bases_removed_right
    kept_length = max(end - start, 0)

    qualities = record.qualities
    has_quality_scores = qualities is not None and any(q > 0 for q in qualities)
    mean_quality = (
        float(np.mean(qualities[start:end]))
        if qualities is not None and has_quality_scores and kept_length > 0
        else None
    )

    peaks = (
        measure_secondary_peaks(record) if secondary_peaks is None else secondary_peaks
    )
    mixed_count = int(np.count_nonzero(peaks.is_mixed[start:end])) if kept_length else 0

    flags: list[ReadFlag] = []
    if record.trace_data is not None and not has_quality_scores:
        flags.append(ReadFlag("no_quality", "No quality scores", "error"))
    if kept_length <= 0:
        flags.append(ReadFlag("nothing_kept", "Nothing kept", "error"))
    elif not trim_result.passed_min_length:
        flags.append(ReadFlag("short", f"Only {kept_length} bp kept", "error"))
    if is_mixed_flagged(mixed_count, kept_length):
        flags.append(
            ReadFlag(
                "mixed_peaks",
                f"{mixed_count} mixed peak{'' if mixed_count == 1 else 's'}",
                "warning",
            )
        )
    return ReadQc(
        kept_length=kept_length,
        mean_quality=mean_quality,
        mixed_count=mixed_count,
        flags=tuple(flags),
    )


def format_sample_label(display_label: str, qc: ReadQc) -> str:
    """Return a one-line sample label with the read's flags and kept length."""
    parts = [display_label]
    if qc.flags:
        parts.append("⚠ " + ", ".join(flag.label for flag in qc.flags))
    if qc.kept_length > 0:
        kept = f"{qc.kept_length} bp kept"
        if qc.mean_quality is not None:
            kept += f", mean Q{round(qc.mean_quality)}"
        parts.append(kept)
    return "  ·  ".join(parts)


__all__ = [
    "MIXED_FLAG_MIN_COUNT",
    "MIXED_FLAG_MIN_FRACTION",
    "MIXED_PEAK_RATIO",
    "MIXED_PEAK_WINDOW",
    "ReadFlag",
    "ReadQc",
    "SecondaryPeaks",
    "format_sample_label",
    "is_mixed_flagged",
    "measure_secondary_peaks",
    "summarize_read_qc",
]
