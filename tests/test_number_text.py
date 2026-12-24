from __future__ import annotations

from abi_sauce.number_text import percent_text


def test_a_percentage_is_100_only_when_it_is() -> None:
    assert percent_text(100.0) == "100%"
    # One mismatch in 2,000 bases is not a perfect match.
    assert percent_text(100 * 1999 / 2000) == "99.9%"
    assert percent_text(97.3) == "97.3%"
    assert percent_text(6 / 7 * 100) == "85.7%"
    assert percent_text(70.0) == "70.0%"
