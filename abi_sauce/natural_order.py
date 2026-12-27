"""Names in number order: SMP-9 before SMP-10, and 27-F before 1492-R."""

from __future__ import annotations

import re
from typing import Final

_DIGITS: Final[re.Pattern[str]] = re.compile(r"(\d+)")


def natural_key(text: str) -> tuple[tuple[int, int | str], ...]:
    """Sort key with numbers in number order: SMP-9 before SMP-10, 27-F before
    1492-R, T7 before T7term."""
    return tuple(
        (0, int(part)) if part.isdecimal() else (1, part)
        for part in _DIGITS.split(text.casefold())
        if part
    )


def natural_name_key(text: str) -> tuple[tuple[tuple[int, int | str], ...], str]:
    """``natural_key``, with the name itself to settle a tie (07 and 7)."""
    return natural_key(text), text


__all__ = ["natural_key", "natural_name_key"]
