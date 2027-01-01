"""The viewers' JavaScript and CSS, read from ``trace_viewer_frontend/``.

Each viewer is passed to Streamlit as inline CSS/JS, so no build step or package
manifest is needed. Files given together are joined in order into one script (or
stylesheet), so the names of an earlier one are top-level in the later ones.
"""

from __future__ import annotations

from pathlib import Path
from typing import Final

_FRONTEND_DIR: Final[Path] = Path(__file__).with_name("trace_viewer_frontend")
_COMMON_SCRIPT: Final[str] = "viewer_common.js"


def _joined(names: tuple[str, ...]) -> str:
    return "\n".join(
        (_FRONTEND_DIR / name).read_text(encoding="utf-8") for name in names
    )


def viewer_script(*names: str) -> str:
    """The shared helpers, then the named scripts."""
    return _joined((_COMMON_SCRIPT, *names))


def viewer_styles(*names: str) -> str:
    """The named stylesheets."""
    return _joined(names)


__all__ = ["viewer_script", "viewer_styles"]
