"""Turn the New assembly dialog's choices into the assemblies to create.

An assembly joins the reads of one template: a clone's forward and reverse
reads, or the reads of a primer walk. Reads of different samples are never
joined, so the dialog groups ticked reads by sample and makes one assembly per
sample (or, if asked, one assembly of every ticked read).

A read's sample starts as its ABI sample name. When names differ only by a
trailing primer label, the label is taken off so that those reads land in one
sample: ``{sample}_{primer}[-{F/R}]`` (``SMP-56_27-F`` ... ``SMP-56_1492-R``
are sample ``SMP-56``), or a primer label after another separator
(``CL3-fwd`` / ``CL3-rev``). The user can edit any sample name in the dialog.

Samples can come from file names instead, which are easier to rename than an
ABI file's sample name: the sample is what comes before the primer, and what
follows it (DNA prep, additive, well, run date) only describes the read, so
``SMP-AB3_27-F_KitA_G2_20220712.ab1`` and ``SMP-AB3_27-F_with-DMSO_A1``
are both sample ``SMP-AB3``.

The engine follows the number of reads: two are joined pairwise, three or more
are joined wherever they overlap, as a primer walk's are (the multi-read engine).
That engine leaves out a read that overlaps none of the others, so each plan
links its reads by shared 15-base words and names the ones that will likely be
left out. The screen only warns; the engine decides.
"""

from __future__ import annotations

import re
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import PurePath
from typing import Final

from abi_sauce.assembly_state import AssemblyEngineKind
from abi_sauce.natural_order import natural_key
from abi_sauce.reference_screen import SCREEN_WORD, reference_words, shared_word_count

# Two reads "overlap" when they share as many 15-base words (either strand) as a
# clean overlap of the minimum length would: L - 14 for L bases, and never
# fewer than this. A short repeat inside a template shares a few words too.
OVERLAP_WORDS: Final[int] = 3

_DIRECTION = r"(?:f|r|fw|fwd|for|forward|rv|rev|reverse)"
_SEPARATOR = r"[\s_.\-]+"
# 16S rRNA primers, by the E. coli position they start at.
_16S = (
    r"(?:8|27|63|104|338|341|357|515|518|519|530|533|685|704|785|799|805|806"
    r"|907|926|1046|1100|1114|1369|1385|1389|1391|1392|1406|1492|1525)"
)
# COI barcoding primers: Folmer's LCO1490 and HCO2198 (and the jg and dg
# versions), LepF1/LepR1, mlCOIintF, FishF1/FishR2, BirdF1/BirdR1. They carry
# no F or R, so they are named one by one.
_BARCODE = (
    r"(?:jg|dg)?(?:lco|hco)[\s\-]?(?:1490|2198)"
    r"|m?lep[\s\-]?[fr]1"
    r"|(?:ml)?coi[\s\-]?int[\s\-]?[fr]?"
    r"|(?:fish|bird)[\s\-]?[fr][12]"
)
# A primer label: a direction alone (F, rev), a vector primer (M13F, M13-21,
# T7term, SP6, BGH-R), a 16S, ITS or COI primer (27F, 1492R, ITS4, LCO1490),
# or a gene primer ending in a direction (lacZ-F, lacZR2).
_LABEL = (
    _DIRECTION
    + r"|m13[\s_\-]?(?:"
    + _DIRECTION
    + r"|uni|rp)?[\s_\-]?\(?-?\d{0,3}\)?"
    + r"|t7(?:[\s_\-]?(?:term|terminator|prom|promoter))?|t3|sp6"
    + r"|(?:bgh|cmv|egfp|pgex|puc|pcr)[\s_\-]?\w{0,3}"
    + r"|"
    + _16S
    + r"[fr]"
    + r"|its[1-5]f?"
    + r"|"
    + _BARCODE
    + r"|[a-z][a-z0-9]{0,9}[\s_\-]?"
    + _DIRECTION
    + r"\d?"
)
_PRIMER_LABEL: Final[re.Pattern[str]] = re.compile(
    _SEPARATOR + r"(?:" + _LABEL + r")$", re.IGNORECASE
)
# Names written {sample}_{primer}[-{F/R}] (SMP-56_1100-R, SMP-56_27-F,
# CL3_M13-F): after the last underscore, a primer label, a 16S primer number
# with or without its direction (1100, 1100R, 1100-R), or any primer name
# whose direction follows a hyphen (685-R, lacZ-F). The sample, hyphens and
# all, is everything before that underscore.
_UNDERSCORE_PRIMER: Final[re.Pattern[str]] = re.compile(
    r"(?:"
    + _LABEL
    + r"|"
    + _16S
    + r"(?:[\s\-]?[fr])?"
    + r"|[a-z0-9]{1,12}[\s\-]"
    + _DIRECTION
    + r"\d?"
    + r")",
    re.IGNORECASE,
)


# File names, split on underscores (SMP-AB3_27-F_KitA_G2_20220712.ab1):
# run dates and times the sequencer adds, a plate well (A1-P24), and a primer
# token. In a file name every token is judged on its own, so only clear primer
# tokens count: a direction alone, a vector, 16S or ITS primer, or a name with
# a hyphenated direction (27-F, 1100-R, lacZ-F). Words like KitA or Water are
# never taken for a primer.
_DATE_TIME: Final[re.Pattern[str]] = re.compile(r"\d{6}|\d{8}|\d{12}|\d{14}")
_WELL: Final[re.Pattern[str]] = re.compile(
    r"[a-p](?:0?[1-9]|1\d|2[0-4])", re.IGNORECASE
)
_NAMED_PRIMER = (
    _DIRECTION
    + r"|m13[\s\-]?(?:"
    + _DIRECTION
    + r"|uni|rp)?[\s\-]?\(?-?\d{0,3}\)?"
    + r"|t7(?:[\s\-]?(?:term|terminator|prom|promoter))?|t3|sp6"
    + r"|(?:bgh|cmv|egfp|pgex|puc)(?:[\s\-]?"
    + _DIRECTION
    + r")?"
    + r"|"
    + _16S
    + r"(?:[\s\-]?[fr])?"
    + r"|its[1-5]f?"
    + r"|"
    + _BARCODE
)
_FILE_NAMED_PRIMER: Final[re.Pattern[str]] = re.compile(
    r"(?:" + _NAMED_PRIMER + r")", re.IGNORECASE
)
_FILE_PRIMER: Final[re.Pattern[str]] = re.compile(
    r"(?:" + _NAMED_PRIMER + r"|[a-z0-9]{1,12}[\s\-]" + _DIRECTION + r"\d?)",
    re.IGNORECASE,
)
# A direction joined to a name with a hyphen or space (CL3-F, CL3 rev).
_JOINED_DIRECTION: Final[re.Pattern[str]] = re.compile(
    r"[\s\-]" + _DIRECTION + r"$", re.IGNORECASE
)


@dataclass(frozen=True, slots=True)
class PlannedAssembly:
    name: str
    sample: str | None  # None for one assembly of every ticked read
    source_filenames: tuple[str, ...]
    engine_kind: AssemblyEngineKind
    # Reads that share too few words with the others: likely left out.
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
    """``name`` without a trailing primer label, or None when it has none.

    ``{sample}_{primer}[-{F/R}]`` comes first: the sample is everything before
    the last underscore, so ``SMP-56_1100-R`` is sample ``SMP-56``. Otherwise
    a primer label after any separator is taken off (``CL3-fwd``).
    """
    name = name.strip()
    head, underscore, tail = name.rpartition("_")
    if underscore and head.strip(" _.-") and _UNDERSCORE_PRIMER.fullmatch(tail):
        return head.rstrip(" _.-")
    match = _PRIMER_LABEL.search(name)
    if match is None or match.start() == 0:
        return None
    return name[: match.start()]


def guess_samples(names: Mapping[str, str]) -> dict[str, str]:
    """Each read's sample, by file name, from its ABI sample name.

    A trailing primer label is taken off only when that puts the read together
    with another read, so a lone ``CL3_F`` keeps its name.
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


def _without_well(tokens: list[str]) -> list[str]:
    """Drop one plate well: the last token if it is one, else the first."""
    if len(tokens) > 1 and _WELL.fullmatch(tokens[-1]):
        return tokens[:-1]
    if len(tokens) > 1 and _WELL.fullmatch(tokens[0]):
        return tokens[1:]
    return tokens


def _file_tokens(filename: str) -> list[str]:
    stem = PurePath(filename).stem
    return [
        token for token in stem.split("_") if token and not _DATE_TIME.fullmatch(token)
    ]


def file_read_label(filename: str) -> str:
    """A file's name without its extension, run date and time, and plate well.

    ``SMP-AB3_27-F_KitA_G2_20220712.ab1`` is ``SMP-AB3_27-F_KitA``.
    """
    tokens = _without_well(_file_tokens(filename))
    return "_".join(tokens) or PurePath(filename).stem


def short_read_names(filenames: Iterable[str]) -> dict[str, str]:
    """A short name for each read, by file name: ``Sample-12 · 27-F``.

    The sample and the primer, where the file name has both. Without a primer,
    or where two reads would share a name, the file's name without its run
    date and plate well; the whole file name if that says nothing less or is
    shared too.
    """
    names = list(dict.fromkeys(filenames))

    def trimmed(name: str) -> str:
        label = file_read_label(name)
        return label if label != PurePath(name).stem else name

    short: dict[str, str] = {}
    for name in names:
        parts = split_filename(name)
        short[name] = (
            f"{parts.sample} · {parts.primer}"
            if parts.primer is not None
            else trimmed(name)
        )
    for longer in (trimmed, str):
        counts = Counter(short.values())
        short = {
            name: longer(name) if counts[text] > 1 else text
            for name, text in short.items()
        }
    return short


@dataclass(frozen=True, slots=True)
class FileNameParts:
    """A read's sample and primer, as its file name gives them."""

    sample: str
    # The primer token (``27-F``, ``T7term``, ``F``), or None when the name
    # has none.
    primer: str | None


def split_filename(filename: str) -> FileNameParts:
    """A read's sample and primer from its file name.

    The sample is the biological sample; what follows the primer describes
    the read (the DNA prep or PCR additive, the plate well, the run date), so
    ``SMP-AB3_27-F_KitA_G2_20220712.ab1`` and
    ``SMP-AB3_1492-R_with-DMSO_A2_20220714.ab1`` are both ``SMP-AB3``, read
    with primers ``27-F`` and ``1492-R``. A plate well before the sample is
    dropped (``A1_CL3_F_20211013_183743.ab1`` is ``CL3``, primer ``F``). With
    no primer token, the name without its well and run date is the sample,
    less a direction joined to it (``CL3-F_A1`` is ``CL3``, primer ``F``).
    """
    tokens = _file_tokens(filename)
    first = next(
        (index for index, token in enumerate(tokens) if _FILE_PRIMER.fullmatch(token)),
        None,
    )
    if first is not None:
        head = _without_well(tokens[:first])
        if head and not all(_WELL.fullmatch(token) for token in head):
            return FileNameParts("_".join(head), tokens[first])
    # No primer token, or only a well before it (CL3-F_A1: the hyphenated
    # "primer" was the name): drop named primers alone.
    named = [token for token in tokens if _FILE_NAMED_PRIMER.fullmatch(token)]
    rest = [token for token in tokens if not _FILE_NAMED_PRIMER.fullmatch(token)]
    rest = _without_well(rest)
    if not rest:
        return FileNameParts(file_read_label(filename), named[0] if named else None)
    if named:
        return FileNameParts("_".join(rest), named[0])
    joined = _JOINED_DIRECTION.search(rest[-1])
    if joined is not None and joined.start() > 0:
        primer = rest[-1][joined.start() + 1 :]
        rest[-1] = rest[-1][: joined.start()]
        return FileNameParts("_".join(rest), primer)
    return FileNameParts("_".join(rest), None)


def sample_from_filename(filename: str) -> str:
    """A read's sample from its file name: what comes before the primer.

    See ``split_filename``: ``SMP-AB3_27-F_KitA_G2_20220712.ab1`` is
    ``SMP-AB3``, and ``CL3-F_A1`` is ``CL3``.
    """
    return split_filename(filename).sample


def guess_samples_from_files(filenames: Sequence[str]) -> dict[str, str]:
    """Each read's sample from its file name (see ``sample_from_filename``)."""
    return {filename: sample_from_filename(filename) for filename in filenames}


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
    """The read the multi-read engine starts from: the longest kept."""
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
    """Reads that likely won't join the rest.

    Reads join through each other, as a primer walk's do: what counts is the
    largest group linked by shared words, and with a tie the ``anchor``'s.
    """
    needed = overlap_words(min_overlap)
    words = {name: reference_words(kept[name]) for name in reads}
    groups: list[set[str]] = []
    left = [anchor, *(name for name in reads if name != anchor)]
    while left:
        group = {left.pop(0)}
        frontier = list(group)
        while frontier:
            name = frontier.pop()
            met = [
                other
                for other in left
                if shared_word_count(kept[other], words[name]) >= needed
            ]
            group.update(met)
            frontier += met
            left = [other for other in left if other not in group]
        groups.append(group)
    joined = max(groups, key=len)
    return tuple(name for name in reads if name not in joined)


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
    # Natural order (27-F before 1492-R, as Home lists them): an assembly
    # reads on its first read's strand, which is then usually the forward one.
    usable = sorted(
        (name for name in reads if kept.get(name)),
        key=lambda name: (natural_key(name), name),
    )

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
    "FileNameParts",
    "LeftOutRead",
    "PlannedAssembly",
    "anchor_read",
    "engine_for_reads",
    "file_read_label",
    "guess_samples",
    "guess_samples_from_files",
    "natural_key",
    "short_read_names",
    "overlap_words",
    "plan_assemblies",
    "primer_stem",
    "reads_apart",
    "sample_from_filename",
    "split_filename",
]
