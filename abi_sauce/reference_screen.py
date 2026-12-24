"""Which references could a read belong to? A quick screen, before aligning.

A read "fits" a reference when enough of its 15-base words (on either strand)
also occur in the reference. This is only a filter that decides which
references to align a read to; the alignment, with its own identity and
overlap thresholds, still decides whether the read is placed.

Reads of the right gene share most of their words with it (80-90% for a clean
Sanger read, about 40% for a read with 5% errors). A gene 82% identical shares
about 3%, and an unrelated read none. A read in a stretch two references share
fits both, and a read across the end of one reference fits it in part: a read
can fit more than one reference, and is placed on each it fits.
"""

from __future__ import annotations

from collections.abc import Mapping
from functools import lru_cache
from typing import Final

SCREEN_WORD: Final[int] = 15
# Percent of a read's words that must occur in a reference for it to "fit".
FIT_PERCENT: Final[float] = 10.0

_COMPLEMENT: Final[dict[int, int]] = str.maketrans("ACGTacgt", "TGCAtgca")


def _reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def _words(sequence: str) -> set[str]:
    sequence = sequence.upper()
    return {
        sequence[index : index + SCREEN_WORD]
        for index in range(len(sequence) - SCREEN_WORD + 1)
        if "N" not in sequence[index : index + SCREEN_WORD]
    }


@lru_cache(maxsize=64)
def reference_words(sequence: str) -> frozenset[str]:
    """Every word of a reference, on both strands (cached per sequence)."""
    sequence = sequence.upper()
    return frozenset(_words(sequence) | _words(_reverse_complement(sequence)))


def shared_word_percent(read: str, words: frozenset[str]) -> float:
    """Percent of a read's words found in a reference's words; 0 for short reads."""
    read_words = _words(read)
    if not read_words:
        return 0.0
    return 100.0 * len(read_words & words) / len(read_words)


def shared_word_count(read: str, words: frozenset[str]) -> int:
    """How many of a read's distinct words are in ``words``.

    Two reads of one template that overlap by 25 clean bases share about ten
    words; reads that don't overlap share none.
    """
    return len(_words(read) & words)


def screen_reads(
    reads: Mapping[str, str],
    references: Mapping[str, str],
) -> dict[str, dict[str, float]]:
    """Per read, the percent of its words in each reference."""
    indexed = {key: reference_words(sequence) for key, sequence in references.items()}
    return {
        name: {
            key: shared_word_percent(sequence, words) for key, words in indexed.items()
        }
        for name, sequence in reads.items()
    }


def fitting(
    percents: Mapping[str, float], *, threshold: float = FIT_PERCENT
) -> list[str]:
    """The references a read fits, best first."""
    return [
        key
        for key, percent in sorted(percents.items(), key=lambda item: -item[1])
        if percent >= threshold
    ]


def close_fits(
    percents: Mapping[str, float], *, threshold: float = FIT_PERCENT
) -> list[str]:
    """The references a read fits about as well as its best: at least half as well.

    These are the ones worth placing it on. A read that shares all its words
    with one reference and 40% with another (a plasmid holding part of the
    gene) is only half on the second, and the alignment won't place it there.
    """
    fits = fitting(percents, threshold=threshold)
    if not fits:
        return []
    best = percents[fits[0]]
    return [key for key in fits if percents[key] >= best / 2]


__all__ = [
    "FIT_PERCENT",
    "SCREEN_WORD",
    "close_fits",
    "fitting",
    "reference_words",
    "screen_reads",
    "shared_word_count",
    "shared_word_percent",
]
