"""Home's Kept column: how much of each read is left, as thin bars.

Streamlit's own bar chart column fills the cell, so every good read shouted.
This draws one thin grey bar per read on a faint full-length track, amber for a
read that is short or empty, as an SVG for an image column.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Final
from urllib.parse import quote

# A cell scales the picture to its height and crops what is wider than the
# column, so it is narrow enough for a small one.
_WIDTH: Final[int] = 72
_HEIGHT: Final[int] = 36
_MAX_BAR: Final[int] = 5
_MAX_GAP: Final[int] = 4
# Mid greys and an amber that read on a light and a dark background alike.
_TRACK: Final[str] = "#808080"
_KEPT: Final[str] = "#8b9099"
_SHORT: Final[str] = "#d97706"
# An empty read still gets a mark to see.
_MIN_LENGTH: Final[float] = 5.0


def kept_bars(reads: Sequence[tuple[int, bool]], *, longest: int) -> str:
    """An SVG data URL: a bar per (bases kept, is short), against ``longest``."""
    count = max(1, len(reads))
    # Many reads share the height; few don't grow thick to fill it.
    pitch = min(_MAX_BAR + _MAX_GAP, _HEIGHT / count)
    bar = min(_MAX_BAR, pitch * 0.6)
    top = (_HEIGHT - (pitch * count - (pitch - bar))) / 2
    shapes: list[str] = []
    for index, (kept, is_short) in enumerate(reads):
        y = top + index * pitch
        length = min(1.0, max(0, kept) / max(1, longest)) * _WIDTH
        colour = _KEPT
        if is_short:
            colour, length = _SHORT, max(length, _MIN_LENGTH)
        for fill, width, opacity in ((_TRACK, _WIDTH, 0.18), (colour, length, 1)):
            shapes.append(
                f'<rect y="{y:.1f}" width="{width:.1f}" height="{bar:.1f}" '
                f'rx="{bar / 2:.1f}" fill="{fill}" fill-opacity="{opacity}"/>'
            )
    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{_WIDTH}" '
        f'height="{_HEIGHT}" viewBox="0 0 {_WIDTH} {_HEIGHT}">{"".join(shapes)}</svg>'
    )
    return "data:image/svg+xml," + quote(svg)


__all__ = ["kept_bars"]
