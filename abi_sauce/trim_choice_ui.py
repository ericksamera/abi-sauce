"""The trimming choice in the New alignment and New assembly dialogs."""

from __future__ import annotations

from collections.abc import Sequence
from math import log10
from typing import cast

import streamlit as st

from abi_sauce.batch_retrim import (
    RETRIM_ERROR_CUTOFF,
    TrimChoice,
    TrimMode,
    choice_notice,
    custom_trims,
    retrimmed_state,
)
from abi_sauce.trim_history import record_trim_change
from abi_sauce.viewer_state import get_batch_trim_state, set_batch_trim_state

_MODES: dict[str, str] = {
    "current": "Keep each read's trim",
    "retrim": "Re-trim them all",
    "none": "No trimming",
}


def error_rate_text(rate: float) -> str:
    """``0.01`` in words: ``1 error in 100 bases, about Q20``."""
    if not 0 < rate < 1:
        return ""
    return f"1 error in {round(1 / rate):,} bases, about Q{round(-10 * log10(rate))}"


def current_trim_choice(prefix: str) -> TrimChoice:
    """The choice made so far, read before the controls are drawn.

    The dialog's reads table comes first and shows kept lengths under this
    choice, so it is read from the session before ``render_trim_choice``.
    """
    mode = st.session_state.get(f"{prefix}trim_mode", "current")
    cutoff = st.session_state.get(f"{prefix}trim_cutoff", RETRIM_ERROR_CUTOFF)
    return TrimChoice(
        mode=cast(TrimMode, mode if mode in _MODES else "current"),
        error_probability_cutoff=float(cutoff),
    )


def render_trim_choice(prefix: str, *, ticked: Sequence[str]) -> TrimChoice:
    """Draw the choice for the ticked reads; return it."""
    mode_col, cutoff_col = st.columns([3, 1], vertical_alignment="bottom")
    with mode_col:
        mode = cast(
            TrimMode,
            st.radio(
                "Trimming of the ticked reads",
                options=list(_MODES),
                format_func=_MODES.__getitem__,
                horizontal=True,
                key=f"{prefix}trim_mode",
            ),
        )
    cutoff = RETRIM_ERROR_CUTOFF
    with cutoff_col:
        if mode == "retrim":
            cutoff = float(
                st.number_input(
                    "Allowed error rate",
                    min_value=0.0001,
                    max_value=0.5,
                    value=RETRIM_ERROR_CUTOFF,
                    step=0.0005,
                    format="%.4f",
                    key=f"{prefix}trim_cutoff",
                    help=(
                        "Lower trims more: 0.01 is Q20, 0.001 is Q30, 0.0001 "
                        "is Q40. The batch default is 0.01."
                    ),
                )
            )
    choice = TrimChoice(mode=mode, error_probability_cutoff=cutoff)
    config = choice.config()
    if config is not None:
        replaced = custom_trims(
            get_batch_trim_state(st.session_state), list(ticked), config
        )
        st.caption(
            f"Applied to the {len(ticked)} ticked read"
            f"{'' if len(ticked) == 1 else 's'} when you create: their trim "
            "changes everywhere (Sequence Viewer, other alignments and "
            "assemblies)"
            + (
                f", replacing {len(replaced)} custom trim"
                f"{'' if len(replaced) == 1 else 's'}"
                if replaced
                else ""
            )
            + ". Kept lengths above already show it. Undo in the Sequence Viewer."
        )
    return choice


def apply_trim_choice(choice: TrimChoice, names: Sequence[str]) -> str | None:
    """Give ``names`` the chosen trim, as one undoable change; say what changed."""
    config = choice.config()
    if config is None or not names:
        return None
    before = get_batch_trim_state(st.session_state)
    replaced = custom_trims(before, names, config)
    after = retrimmed_state(before, names, config)
    if after == before:
        return None
    record_trim_change(st.session_state, before=before, after=after)
    set_batch_trim_state(st.session_state, after)
    return choice_notice(choice, count=len(names), replaced=len(replaced))


__all__ = [
    "apply_trim_choice",
    "current_trim_choice",
    "error_rate_text",
    "render_trim_choice",
]
