"""The browser tab's title: what is open, then the page.

"SMP-50_27-F · Sequence Viewer" tells several open tabs apart, and puts what
differs first, since a narrow tab cuts its title off at the end.
"""

from __future__ import annotations

from typing import Final

import streamlit as st

from abi_sauce.assembly_planning import file_read_label

APP_NAME: Final[str] = "ABI Sauce"
_SEPARATOR: Final[str] = " · "
# Longer than this, what is open is cut short, so the page's name still shows.
_MAX_SUBJECT: Final[int] = 48


def tab_title(page: str | None, subject: str | None = None) -> str:
    """``subject · page``; the page alone; or the app's name for neither."""
    parts = []
    subject = (subject or "").strip()
    if subject:
        if len(subject) > _MAX_SUBJECT:
            subject = f"{subject[: _MAX_SUBJECT - 1].rstrip()}…"
        parts.append(subject)
    if page:
        parts.append(page)
    return _SEPARATOR.join(parts) or APP_NAME


def read_subject(filename: str | None) -> str | None:
    """A file's short name for the tab: ``SMP-50_27-F_A1_20221104.ab1`` is
    ``SMP-50_27-F`` (no extension, run date, time or plate well)."""
    return file_read_label(filename) if filename else None


def set_tab_title(page: str | None, subject: str | None = None) -> None:
    """Name this browser tab (later calls in a run win)."""
    st.set_page_config(page_title=tab_title(page, subject))


__all__ = ["APP_NAME", "read_subject", "set_tab_title", "tab_title"]
