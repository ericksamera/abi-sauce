"""Turn the New assembly dialog's choices into the assemblies to create.

An assembly joins the reads of one template: a clone's forward and reverse
reads, or the reads of a primer walk. Reads of different samples are never
joined, so the dialog groups ticked reads by sample and makes one assembly per
sample (or, if asked, one assembly of every ticked read).

A read's sample starts as its ABI sample name. When names differ only by a
trailing primer label (``EM3_F`` / ``EM3_R``, ``iso5-27F`` / ``iso5-1492R``),
the label is taken off so that those reads land in one sample; the user can
edit any sample name in the dialog.

The engine follows the number of reads: two are joined pairwise, three or more
are each aligned to the longest read (the multi-read engine). That engine
leaves out a read that doesn't overlap the longest one, so each plan screens
its reads against that read with shared 15-base words and names the reads that
will likely be left out. The screen only warns; the engine decides.
"""

from __future__ import annotations

import re
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Final

from abi_sauce.assembly_state import AssemblyEngineKind
from abi_sauce.reference_screen import SCREEN_WORD, reference_words, shared_word_count

# Two reads "overlap" when they share as many 15-base words (either strand) as a
# clean overlap of the minimum length would: L - 14 for L bases, and never
# fewer than this. A short repeat inside a template shares a few words too.
OVERLAP_WORDS: Final[int] = 3

_DIRECTION = r"(?:f|r|fw|fwd|for|forward|rv|rev|reverse)"
_SEPARATOR = r"[\s_.\-]+"
# A trailing primer label: a direction alone (_F, -rev), a vector primer (M13F,
# M13-21, T7term, SP6, BGH-R), a 16S or ITS primer (27F, 1492R, ITS4), or a
# gene primer ending in a direction (hisD-F, hisDR2).
_PRIMER_LABEL: Final[re.Pattern[str]] = re.compile(
    _SEPARATOR
    + r"(?:"
    + _DIRECTION
    + r"|m13[\s_\-]?(?:"
    + _DIRECTION
    + r"|uni|rp)?[\s_\-]?\(?-?\d{0,3}\)?"
    + r"|t7(?:[\s_\-]?(?:term|terminator|prom|promoter))?|t3|sp6"
    + r"|(?:bgh|cmv|egfp|pgex|puc|pcr)[\s_\-]?\w{0,3}"
    + r"|(?:8|27|63|338|341|357|515|518|519|530|533|785|799|806|907|926|1100"
    + r"|1114|1369|1389|1391|1392|1406|1492|1525)[fr]"
    + r"|its[1-5]f?"
    + r"|[a-z][a-z0-9]{0,9}[\s_\-]?"
    + _DIRECTION
    + r"\d?"
    + r")$",
    re.IGNORECASE,
)


@dataclass(frozen=True, slots=True)
class PlannedAssembly:
    name: str
    sample: str | None  # None for one assembly of every ticked read
    source_filenames: tuple[str, ...]
    engine_kind: AssemblyEngineKind
    # The read the others are aligned to: the longest (multi-read engine).
    anchor: str
    # Reads that share no words with the anchor: likely left out.
    apart: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class LeftOutRead:
    source_filename: str
    reason: str


@dataclass(frozen=True, slots=True)
class AssemblyPlan:
    assemblies: tuple[PlannedAssembly, ...]
    left_out: tuple[LeftOutRead, ...]
    # Why nothing can be created yet, if so.
    problem: str | None = None


def primer_stem(name: str) -> str | None:
    """``name`` without a trailing primer label, or None when it has none."""
    match = _PRIMER_LABEL.search(name.strip())
    if match is None or match.start() == 0:
        return None
    return name.strip()[: match.start()]


def guess_samples(names: Mapping[str, str]) -> dict[str, str]:
    """Each read's sample, by file name, from its ABI sample name.

    A trailing primer label is taken off only when that puts the read together
    with another read, so a lone ``EM3_F`` keeps its name.
    """
    keys = {
        filename: primer_stem(name) or name.strip() or filename
        for filename, name in names.items()
    }
    counts = Counter(keys.values())
    return {
        filename: (
            keys[filename]
            if counts[keys[filename]] >= 2
            else names[filename].strip() or filename
        )
        for filename in names
    }


def engine_for_reads(read_count: int) -> AssemblyEngineKind | None:
    """Two reads are joined pairwise; three or more by the multi-read engine."""
    if read_count == 2:
        return "pairwise"
    return "multi" if read_count >= 3 else None


def anchor_read(
    reads: Sequence[str],
    *,
    kept: Mapping[str, str],
    mean_quality: Mapping[str, float] | None = None,
) -> str:
    """The read the multi-read engine aligns the others to: the longest kept."""
    mean_quality = mean_quality or {}
    return min(
        reads,
        key=lambda name: (-len(kept[name]), -mean_quality.get(name, 0.0), name),
    )


def overlap_words(min_overlap: int) -> int:
    """Words a clean overlap of ``min_overlap`` bases shares."""
    return max(OVERLAP_WORDS, min_overlap - SCREEN_WORD + 1)


def reads_apart(
    reads: Sequence[str],
    *,
    anchor: str,
    kept: Mapping[str, str],
    min_overlap: int = 25,
) -> tuple[str, ...]:
    """Reads that share too few words with the anchor to overlap it."""
    words = reference_words(kept[anchor])
    needed = overlap_words(min_overlap)
    return tuple(
        name
        for name in reads
        if name != anchor and shared_word_count(kept[name], words) < needed
    )


def _planned(
    *,
    name: str,
    sample: str | None,
    reads: Sequence[str],
    kept: Mapping[str, str],
    mean_quality: Mapping[str, float] | None,
    min_overlap: int,
) -> PlannedAssembly:
    engine_kind = engine_for_reads(len(reads))
    assert engine_kind is not None
    anchor = anchor_read(reads, kept=kept, mean_quality=mean_quality)
    return PlannedAssembly(
        name=name,
        sample=sample,
        source_filenames=tuple(reads),
        engine_kind=engine_kind,
        anchor=anchor,
        apart=reads_apart(reads, anchor=anchor, kept=kept, min_overlap=min_overlap),
    )


def plan_assemblies(
    *,
    reads: Sequence[str],
    kept: Mapping[str, str],
    sample_of: Mapping[str, str],
    per_sample: bool,
    base_name: str,
    mean_quality: Mapping[str, float] | None = None,
    min_overlap: int = 25,
) -> AssemblyPlan:
    """The assemblies the dialog would create from the ticked ``reads``."""
    if not reads:
        return AssemblyPlan((), (), "Tick the reads to assemble.")
    left_out = [
        LeftOutRead(name, "nothing kept after trimming")
        for name in reads
        if not kept.get(name)
    ]
    usable = [name for name in reads if kept.get(name)]

    if not per_sample:
        if len(usable) < 2:
            return AssemblyPlan(
                (), tuple(left_out), "Tick at least two reads with bases kept."
            )
        planned = _planned(
            name=base_name,
            sample=None,
            reads=usable,
            kept=kept,
            mean_quality=mean_quality,
            min_overlap=min_overlap,
        )
        return AssemblyPlan((planned,), tuple(left_out))

    by_sample: dict[str, list[str]] = {}
    for name in usable:
        by_sample.setdefault(sample_of.get(name, name), []).append(name)
    assemblies: list[PlannedAssembly] = []
    for sample, members in by_sample.items():
        if len(members) < 2:
            left_out.append(
                LeftOutRead(
                    members[0],
                    f"the only read of sample {sample}: nothing to join it to",
                )
            )
            continue
        assemblies.append(
            _planned(
                name=sample,
                sample=sample,
                reads=members,
                kept=kept,
                mean_quality=mean_quality,
                min_overlap=min_overlap,
            )
        )
    if not assemblies:
        return AssemblyPlan(
            (),
            tuple(left_out),
            "No sample has two reads to join. Give the reads of one template the "
            "same sample name in the table.",
        )
    return AssemblyPlan(tuple(assemblies), tuple(left_out))


__all__ = [
    "OVERLAP_WORDS",
    "AssemblyPlan",
    "LeftOutRead",
    "PlannedAssembly",
    "anchor_read",
    "engine_for_reads",
    "guess_samples",
    "overlap_words",
    "plan_assemblies",
    "primer_stem",
    "reads_apart",
]
