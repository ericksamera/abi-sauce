"""Lines that say which reads are in, and which are left out and why."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from typing import Final

import streamlit as st

from abi_sauce.assembly_planning import short_read_names

# More left out than this and the line only counts them.
_NAMED: Final[int] = 3

# Keeps the New dialogs' Create and Cancel in view, however long the dialog.
NEW_DIALOG_FOOTER_KEY: Final[str] = "new_dialog_footer"


def left_out_text(reasons: Mapping[str, str]) -> str:
    """``left out: Sample-3 · 1492-R (nothing kept)``, or how many if many."""
    if not reasons:
        return ""
    if len(reasons) > _NAMED:
        return f"{len(reasons):,} left out"
    names = short_read_names(reasons)
    return "left out: " + ", ".join(
        f"{names[name]} ({reason})" if reason else names[name]
        for name, reason in reasons.items()
    )


def reads_summary(
    record_names: Sequence[str],
    selected: Sequence[str],
    *,
    kept: Mapping[str, str],
) -> str:
    """``18 of 19 reads · left out: Sample-3 · 1492-R (nothing kept)``."""
    chosen = set(selected)
    left_out = left_out_text(
        {
            name: "" if kept.get(name) else "nothing kept"
            for name in record_names
            if name not in chosen
        }
    )
    total = len(record_names)
    count = (
        f"All {total:,} reads"
        if len(chosen) == total
        else f"{len(chosen):,} of {total:,} reads"
    )
    return f"{count} · {left_out}" if left_out else count


def new_dialog_footer() -> st.delta_generator.DeltaGenerator:
    """The strip at the foot of a New dialog that stays in view."""
    st.html(f"""
<style>
/* A dialog hides what overflows it, which would stop the strip from sticking. */
[data-testid="stDialog"] > div:has(.st-key-{NEW_DIALOG_FOOTER_KEY}) {{
  overflow: clip;
}}
/* Its colour, which has no variable here, comes down to the strip. */
[data-testid="stDialog"] > div :has(.st-key-{NEW_DIALOG_FOOTER_KEY}) {{
  background-color: inherit;
}}
/* The wrapper is what sits among the dialog's rows, so it is what sticks:
   past the page's 32px padding, to the bottom of the window. */
[data-testid="stLayoutWrapper"]:has(> .st-key-{NEW_DIALOG_FOOTER_KEY}) {{
  position: sticky; bottom: -32px; z-index: 5; padding: 12px 0;
}}
</style>
""")
    return st.container(key=NEW_DIALOG_FOOTER_KEY)


__all__ = [
    "NEW_DIALOG_FOOTER_KEY",
    "left_out_text",
    "new_dialog_footer",
    "reads_summary",
]
