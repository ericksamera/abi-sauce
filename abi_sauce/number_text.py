"""Numbers as the app writes them for people."""

from __future__ import annotations

import math


def percent_text(value: float) -> str:
    """A percentage to one decimal, rounded down: ``99.9%``, never ``100.0%``.

    100% only when it is: 99.96% stays 99.9%, so a single mismatch never reads
    as a perfect match, and 100.0% is written 100%.
    """
    if value >= 100:
        return "100%"
    # The small nudge keeps 97.3 from flooring to 97.2 (97.3 * 10 is 972.999…).
    return f"{math.floor(value * 10 + 1e-9) / 10:.1f}%"


__all__ = ["percent_text"]
