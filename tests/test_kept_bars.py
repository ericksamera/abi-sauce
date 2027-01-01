from __future__ import annotations

from urllib.parse import unquote
import xml.etree.ElementTree as ElementTree

from abi_sauce.kept_bars import kept_bars


def _bars(url: str) -> list[dict[str, str]]:
    """The bars (each read's second rectangle; the first is its track)."""
    prefix = "data:image/svg+xml,"
    assert url.startswith(prefix)
    return [
        rect.attrib for rect in ElementTree.fromstring(unquote(url[len(prefix) :]))
    ][1::2]


def test_a_bar_per_read_against_the_longest_read() -> None:
    full, half = _bars(kept_bars([(800, False), (400, False)], longest=800))
    assert float(full["width"]) == 2 * float(half["width"])
    assert full["fill"] == half["fill"]


def test_a_short_or_empty_read_stands_out() -> None:
    good, empty = _bars(kept_bars([(800, False), (0, True)], longest=800))
    assert empty["fill"] != good["fill"]
    assert 0 < float(empty["width"]) < float(good["width"])


def test_many_reads_stay_inside_the_cell() -> None:
    bars = _bars(kept_bars([(700, False)] * 12, longest=700))
    assert len(bars) == 12
    assert min(float(bar["y"]) for bar in bars) >= 0
    assert max(float(bar["y"]) + float(bar["height"]) for bar in bars) <= 36


def test_nothing_kept_anywhere_is_still_drawn() -> None:
    assert len(_bars(kept_bars([(0, True)], longest=0))) == 1
