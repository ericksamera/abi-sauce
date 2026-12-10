"""Re-trim reads, or take their trims off, from the New alignment/assembly dialogs.

A read's trim belongs to the read: every page uses it, and a trim set in the
Sequence Viewer is that read's own ("custom"). The dialogs offer three ways to
treat the ticked reads before they are aligned:

- keep each read's trim as it is;
- re-trim them all with Mott quality trimming at one error limit (0.001 is
  Q30), replacing custom trims, fixed left/right trims included;
- take the trims off: whole reads.

The choice is shown before anything is created (the dialog's kept lengths and
plan follow it), and applied to the ticked reads when the alignments or
assemblies are created, as one change the Sequence Viewer can undo.

"No trimming" is stored as each read's own config. It is not the batch
default, which is Mott at 0.01; storing it any other way would fall back to
that default.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Final, Literal

from abi_sauce.models import SequenceRecord
from abi_sauce.trim_state import DEFAULT_BATCH_TRIM_CONFIG, BatchTrimState
from abi_sauce.trimming import TrimConfig, TrimResult, trim_sequence_record

TrimMode = Literal["current", "retrim", "none"]

RETRIM_ERROR_CUTOFF: Final[float] = 0.001
NO_TRIM_CONFIG: Final[TrimConfig] = TrimConfig(min_length=0)


@dataclass(frozen=True, slots=True)
class TrimChoice:
    mode: TrimMode = "current"
    error_probability_cutoff: float = RETRIM_ERROR_CUTOFF

    def config(
        self, *, min_length: int = DEFAULT_BATCH_TRIM_CONFIG.min_length
    ) -> TrimConfig | None:
        """The config every ticked read gets, or None to keep their own."""
        if self.mode == "retrim":
            return TrimConfig(
                quality_trim_enabled=True,
                error_probability_cutoff=self.error_probability_cutoff,
                min_length=min_length,
            )
        if self.mode == "none":
            return NO_TRIM_CONFIG
        return None


def trial_trim_results(
    records: Mapping[str, SequenceRecord],
    current: Mapping[str, TrimResult],
    names: Sequence[str],
    choice: TrimChoice,
) -> dict[str, TrimResult]:
    """Each read's trim result as it would be under ``choice``."""
    config = choice.config()
    if config is None:
        return {name: current[name] for name in names if name in current}
    return {
        name: trim_sequence_record(records[name], config)
        for name in names
        if name in records
    }


def retrimmed_state(
    trim_state: BatchTrimState,
    names: Sequence[str],
    config: TrimConfig,
) -> BatchTrimState:
    """``trim_state`` with each of ``names`` trimmed by ``config`` as its own."""
    return BatchTrimState(
        trim_scope="selected",
        global_trim_config=trim_state.global_trim_config,
        trim_configs_by_record={
            **dict(trim_state.trim_configs_by_record),
            **{name: config for name in names},
        },
    )


def custom_trims(
    trim_state: BatchTrimState, names: Sequence[str], config: TrimConfig
) -> list[str]:
    """Reads among ``names`` with a trim of their own that ``config`` replaces."""
    if trim_state.trim_scope != "selected":
        return []
    return [
        name
        for name in names
        if name in trim_state.trim_configs_by_record
        and trim_state.trim_configs_by_record[name] != config
    ]


def choice_notice(choice: TrimChoice, *, count: int, replaced: int) -> str:
    """What applying ``choice`` to ``count`` reads did, for a toast."""
    reads = f"{count} read{'' if count == 1 else 's'}"
    replaced_text = (
        f"; {replaced} custom trim{'' if replaced == 1 else 's'} replaced"
        if replaced
        else ""
    )
    if choice.mode == "none":
        what = f"Trims taken off {reads} (whole reads{replaced_text})."
    else:
        what = (
            f"Re-trimmed {reads} with Mott at error ≤ "
            f"{choice.error_probability_cutoff:g}{replaced_text}."
        )
    return f"{what} Undo it in the Sequence Viewer."


__all__ = [
    "NO_TRIM_CONFIG",
    "RETRIM_ERROR_CUTOFF",
    "TrimChoice",
    "TrimMode",
    "choice_notice",
    "custom_trims",
    "retrimmed_state",
    "trial_trim_results",
]
