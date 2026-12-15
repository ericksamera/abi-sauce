"""How alike samples are, and a tree of them.

Sanger reads have weak ends, and a clone usually has a forward and a reverse
read: a tree with one tip per read shows those things more than the samples.
So each sample (the reads that share a name, or one assembly's consensus) is
first made into one sequence on the alignment's columns:

- where its reads disagree, the better-quality call wins, and a tie between
  different calls is N;
- a call below ``min_quality`` (Q20) is N, as is a mixed-base (IUPAC) call;
- a gap inside a read counts, at the lower quality of the bases either side;
- columns no read of the sample covers are not read.

Each pair of samples is then compared only where both are read: a base
against another base is a difference, and a run of gaps against bases (an
indel) is one difference however long. ``compared`` counts those columns, so
two samples that overlap a little are compared on that little; pairs that
share fewer than ``MIN_SHARED_COLUMNS`` can't be compared, and a sample that
can't be compared with the rest is left out of the tree.

The tree is neighbour-joining on p-distances (differences / compared), as
an unrooted list of edges; the viewer roots it. Bootstrap support is the
share of trees, built from columns drawn with replacement, that have the same
split. Samples identical over the bases they share make groups, which the
viewer can show as one tip.

This is a picture of who groups with whom, not a publication phylogeny: one
locus, no substitution model.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from typing import Any, Final, Literal

import numpy as np

TREE_MIN_QUALITY: Final[int] = 20
MIN_SHARED_COLUMNS: Final[int] = 50
BOOTSTRAP_REPLICATES: Final[int] = 100
# Above this many (columns × pairs), bootstrap is skipped: it would be slow.
BOOTSTRAP_MAX_WORK: Final[int] = 20_000_000
# A call with no quality (a plain sequence, a reference) counts as this good.
TRUSTED_QUALITY: Final[int] = 60
# Changes from the reference listed per sample, at most.
MAX_CHANGES: Final[int] = 8

_GAP = ord("-")
_NONE = ord(" ")
_N = ord("N")
_CALLS = np.frombuffer(b"ACGT-", dtype=np.uint8)

TipKind = Literal["sample", "reference"]


@dataclass(frozen=True, slots=True)
class TreeRow:
    """One read (or sequence) on the alignment's columns.

    ``bases`` has a base, "-" for a gap inside it, or " " outside it, per
    column; ``qualities`` has a quality per base (None: none known).
    """

    bases: str
    qualities: Sequence[int | None]


@dataclass(frozen=True, slots=True)
class TreeInput:
    """One tip to be: a sample's reads, or the reference."""

    name: str
    kind: TipKind
    rows: tuple[TreeRow, ...]
    # The sample's index in the viewer's samples (None for the reference).
    sample: int | None = None
    # What it is, in a few words ("2 reads", "an assembly of 8 reads").
    about: str = ""


@dataclass(frozen=True, slots=True)
class TreeTip:
    name: str
    kind: TipKind
    sample: int | None
    # Per column: A, C, G, T, "-", N (not trusted) or " " (not read).
    calls: str
    about: str = ""

    @property
    def called(self) -> int:
        """Columns with a trusted call."""
        return sum(call not in " N" for call in self.calls)

    @property
    def span(self) -> tuple[int, int] | None:
        read = [index for index, call in enumerate(self.calls) if call != " "]
        return (read[0], read[-1]) if read else None


@dataclass(frozen=True, slots=True)
class PairTable:
    """Per pair of tips: differences, columns compared, first difference."""

    events: np.ndarray  # int, n × n
    compared: np.ndarray  # int, n × n
    first: np.ndarray  # int column, -1 when none, n × n


@dataclass(frozen=True, slots=True)
class TreeVariant:
    """One tree: its tips (indices into the tips), and its edges, where
    nodes 0..len(tips)-1 are those tips in order and higher ones are inner
    nodes. An edge is (node, node, length, support or None)."""

    tips: tuple[int, ...]
    edges: tuple[tuple[int, int, float, float | None], ...]
    replicates: int


@dataclass(frozen=True, slots=True)
class SampleTree:
    tips: tuple[TreeTip, ...]
    pairs: PairTable
    # Tips in the tree; the rest are left out, each with why.
    members: tuple[int, ...]
    left_out: tuple[tuple[int, str], ...]
    # Identical tips (members only), largest coverage first in each.
    groups: tuple[tuple[int, ...], ...]
    each: TreeVariant
    merged: TreeVariant
    min_quality: int
    min_shared: int


# ---- one sequence per sample ------------------------------------------------------


def _row_arrays(row: TreeRow) -> tuple[np.ndarray, np.ndarray]:
    """A row's calls (uint8) and qualities (int; -1 where it has no base)."""
    bases = np.frombuffer(row.bases.upper().encode("ascii", "replace"), np.uint8)
    length = bases.size
    given = np.array(
        [-1 if value is None else int(value) for value in row.qualities[:length]]
        + [-1] * max(0, length - len(row.qualities)),
        dtype=np.int64,
    )
    has_base = (bases != _GAP) & (bases != _NONE)
    # A row with no qualities at all (a plain sequence) is trusted throughout;
    # otherwise a base whose quality isn't known is.
    trusted = not bool((given >= 0).any())
    quality = np.where(
        has_base, np.where(trusted | (given < 0), TRUSTED_QUALITY, given), -1
    )
    # A gap inside the row: the lower quality of the bases either side.
    gaps = np.flatnonzero(bases == _GAP)
    if gaps.size:
        positions = np.arange(length)
        left = np.maximum.accumulate(np.where(has_base, positions, -1))
        right = np.minimum.accumulate(np.where(has_base, positions, length)[::-1])[::-1]
        inside = (left[gaps] >= 0) & (right[gaps] < length)
        lower = np.minimum(
            quality[np.clip(left[gaps], 0, length - 1)],
            quality[np.clip(right[gaps], 0, length - 1)],
        )
        quality[gaps] = np.where(inside, lower, -1)
        if not inside.all():
            bases = bases.copy()
            bases[gaps[~inside]] = _NONE
    # Mixed-base and other codes don't count.
    called = np.isin(bases, _CALLS)
    bases = np.where(called | (bases == _NONE), bases, _N).astype(np.uint8)
    return bases, quality


def tip_calls(
    rows: Sequence[TreeRow], length: int, *, min_quality: int = TREE_MIN_QUALITY
) -> str:
    """One sequence from a sample's rows (see the module's notes)."""
    best = np.full(length, -1, dtype=np.int64)
    call = np.full(length, _NONE, dtype=np.uint8)
    tied = np.zeros(length, dtype=bool)
    covered = np.zeros(length, dtype=bool)
    for row in rows:
        bases, quality = _row_arrays(row)
        bases, quality = bases[:length], quality[:length]
        size = bases.size
        inside = bases[:size] != _NONE
        covered[:size] |= inside
        counted = inside & (bases != _N)
        better = counted & (quality > best[:size])
        same = counted & (quality == best[:size]) & (bases != call[:size])
        tied[:size] = np.where(better, False, tied[:size] | same)
        best[:size] = np.where(better, quality, best[:size])
        call[:size] = np.where(better, bases, call[:size])
    out = np.where(covered, _N, _NONE).astype(np.uint8)
    trusted = (best >= min_quality) & ~tied & covered
    out[trusted] = call[trusted]
    return out.tobytes().decode("ascii")


def build_tips(
    inputs: Sequence[TreeInput],
    length: int,
    *,
    min_quality: int = TREE_MIN_QUALITY,
) -> tuple[TreeTip, ...]:
    return tuple(
        TreeTip(
            name=item.name,
            kind=item.kind,
            sample=item.sample,
            calls=tip_calls(item.rows, length, min_quality=min_quality),
            about=item.about,
        )
        for item in inputs
    )


# ---- pairs ------------------------------------------------------------------------


def _tip_arrays(tip: TreeTip) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    calls = np.frombuffer(tip.calls.encode("ascii"), np.uint8)
    return calls, np.isin(calls, _CALLS), calls == _GAP


def _pair_masks(
    a: tuple[np.ndarray, np.ndarray, np.ndarray],
    b: tuple[np.ndarray, np.ndarray, np.ndarray],
) -> tuple[np.ndarray, np.ndarray]:
    """Per column: compared, and a difference that counts (a substitution, or
    the first column of an indel run in the columns compared)."""
    calls_a, valid_a, gap_a = a
    calls_b, valid_b, gap_b = b
    both = valid_a & valid_b & ~(gap_a & gap_b)
    columns = np.flatnonzero(both)
    gi, gj = gap_a[columns], gap_b[columns]
    substitution = (calls_a[columns] != calls_b[columns]) & ~gi & ~gj
    indel = gi ^ gj
    starts = indel & ~np.concatenate(([False], indel[:-1]))
    event = np.zeros(both.size, dtype=bool)
    event[columns[substitution | starts]] = True
    return both, event


def compare_tips(tips: Sequence[TreeTip]) -> PairTable:
    """Differences between every pair of tips, over the columns both read."""
    count = len(tips)
    arrays = [_tip_arrays(tip) for tip in tips]
    events = np.zeros((count, count), dtype=np.int64)
    compared = np.zeros((count, count), dtype=np.int64)
    first = np.full((count, count), -1, dtype=np.int64)
    for i in range(count):
        for j in range(i + 1, count):
            both, event = _pair_masks(arrays[i], arrays[j])
            total = int(event.sum())
            events[i, j] = events[j, i] = total
            compared[i, j] = compared[j, i] = int(both.sum())
            if total:
                first[i, j] = first[j, i] = int(np.argmax(event))
    return PairTable(events, compared, first)


def _distance(pairs: PairTable, i: int, j: int) -> float:
    compared = pairs.compared[i, j]
    return float(pairs.events[i, j] / compared) if compared else 0.0


def choose_members(
    tips: Sequence[TreeTip], pairs: PairTable, *, min_shared: int = MIN_SHARED_COLUMNS
) -> tuple[tuple[int, ...], tuple[tuple[int, str], ...]]:
    """Tips that can all be compared with each other; the rest, with why."""
    members = [index for index, tip in enumerate(tips) if tip.called]
    left: list[tuple[int, str]] = [
        (index, "nothing read at the quality compared")
        for index, tip in enumerate(tips)
        if not tip.called
    ]
    while True:
        short = {
            index: [
                other
                for other in members
                if other != index and pairs.compared[index, other] < min_shared
            ]
            for index in members
        }
        worst = max(
            members,
            key=lambda index: (len(short[index]), -tips[index].called),
            default=None,
        )
        if worst is None or not short[worst]:
            break
        names = ", ".join(tips[other].name for other in short[worst][:3])
        more = len(short[worst]) - 3
        left.append(
            (
                worst,
                f"shares fewer than {min_shared} bases with {names}"
                + (f" and {more} more" if more > 0 else ""),
            )
        )
        members.remove(worst)
    return tuple(members), tuple(sorted(left))


def identical_groups(
    tips: Sequence[TreeTip], pairs: PairTable, members: Sequence[int]
) -> tuple[tuple[int, ...], ...]:
    """Members that don't differ over the bases they share, in groups where
    every pair is identical; each group's best-covered tip first."""
    order = sorted(members, key=lambda index: (-tips[index].called, index))
    groups: list[list[int]] = []
    for index in order:
        for group in groups:
            if all(pairs.events[index, other] == 0 for other in group):
                group.append(index)
                break
        else:
            groups.append([index])
    # In the members' order, by each group's first appearance.
    position = {index: at for at, index in enumerate(members)}
    groups.sort(key=lambda group: min(position[index] for index in group))
    return tuple(tuple(group) for group in groups)


# ---- neighbour-joining ------------------------------------------------------------


def neighbour_joining(distances: np.ndarray) -> list[tuple[int, int, float]]:
    """An unrooted tree as edges; nodes below ``len(distances)`` are the tips.

    Negative branch lengths are set to 0.
    """
    count = distances.shape[0]
    if count < 2:
        return []
    if count == 2:
        return [(0, 1, max(float(distances[0, 1]), 0.0))]
    matrix = np.array(distances, dtype=np.float64)
    ids = list(range(count))
    next_id = count
    edges: list[tuple[int, int, float]] = []
    while len(ids) > 3:
        size = len(ids)
        totals = matrix.sum(axis=1)
        q = (size - 2) * matrix - totals[:, None] - totals[None, :]
        np.fill_diagonal(q, np.inf)
        i, j = (int(value) for value in np.unravel_index(np.argmin(q), q.shape))
        if i > j:
            i, j = j, i
        length_i = 0.5 * matrix[i, j] + (totals[i] - totals[j]) / (2 * (size - 2))
        length_j = matrix[i, j] - length_i
        node = next_id
        next_id += 1
        edges.append((node, ids[i], max(float(length_i), 0.0)))
        edges.append((node, ids[j], max(float(length_j), 0.0)))
        to_node = 0.5 * (matrix[i] + matrix[j] - matrix[i, j])
        keep = [k for k in range(size) if k not in (i, j)]
        joined = np.empty((size - 1, size - 1))
        joined[:-1, :-1] = matrix[np.ix_(keep, keep)]
        joined[-1, :-1] = to_node[keep]
        joined[:-1, -1] = to_node[keep]
        joined[-1, -1] = 0.0
        matrix = joined
        ids = [ids[k] for k in keep] + [node]
    a, b, c = 0, 1, 2
    length_a = 0.5 * (matrix[a, b] + matrix[a, c] - matrix[b, c])
    length_b = matrix[a, b] - length_a
    length_c = matrix[a, c] - length_a
    node = next_id
    edges.extend(
        (node, ids[k], max(float(length), 0.0))
        for k, length in ((a, length_a), (b, length_b), (c, length_c))
    )
    return edges


def splits(
    edges: Sequence[tuple[int, int, float]], tip_count: int
) -> dict[tuple[int, int], int]:
    """Per inner edge (as given), the tips on the side without tip 0, as a
    bit mask."""
    neighbours: dict[int, list[int]] = {}
    for a, b, _length in edges:
        neighbours.setdefault(a, []).append(b)
        neighbours.setdefault(b, []).append(a)
    if 0 not in neighbours:
        return {}
    # Hang the tree from tip 0; a node's mask is the tips below it.
    parent = {0: -1}
    order = [0]
    for node in order:
        for other in neighbours[node]:
            if other not in parent:
                parent[other] = node
                order.append(other)
    mask = {node: (1 << node if node < tip_count else 0) for node in order}
    for node in reversed(order[1:]):
        mask[parent[node]] |= mask[node]
    out: dict[tuple[int, int], int] = {}
    for a, b, _length in edges:
        if a < tip_count or b < tip_count:
            continue
        child = b if parent.get(b) == a else a
        out[(a, b)] = mask[child]
    return out


def _variant(
    tips: Sequence[int],
    all_tips: Sequence[TreeTip],
    pairs: PairTable,
    *,
    length: int,
    replicates: int,
    seed: int = 0,
) -> TreeVariant:
    count = len(tips)
    distances = np.zeros((count, count))
    for a in range(count):
        for b in range(a + 1, count):
            distances[a, b] = distances[b, a] = _distance(pairs, tips[a], tips[b])
    edges = neighbour_joining(distances)
    supports: dict[tuple[int, int], float] = {}
    pair_list = [(a, b) for a in range(count) for b in range(a + 1, count)]
    if (
        count >= 4
        and replicates
        and length
        and len(pair_list) * length <= BOOTSTRAP_MAX_WORK
    ):
        target = splits(edges, count)
        found = dict.fromkeys(target.values(), 0)
        rng = np.random.default_rng(seed)
        weights = rng.multinomial(
            length, np.full(length, 1.0 / length), size=replicates
        ).astype(np.float32)
        arrays = {index: _tip_arrays(all_tips[index]) for index in tips}
        replicate_distances = np.zeros((replicates, count, count))
        chunk = max(1, 2_000_000 // length)
        for start in range(0, len(pair_list), chunk):
            block = pair_list[start : start + chunk]
            compared = np.zeros((len(block), length), dtype=np.float32)
            events = np.zeros((len(block), length), dtype=np.float32)
            for row, (a, b) in enumerate(block):
                both, event = _pair_masks(arrays[tips[a]], arrays[tips[b]])
                compared[row] = both
                events[row] = event
            seen = weights @ compared.T
            differ = weights @ events.T
            with np.errstate(divide="ignore", invalid="ignore"):
                value = differ / seen
            for row, (a, b) in enumerate(block):
                column = np.where(seen[:, row] > 0, value[:, row], distances[a, b])
                replicate_distances[:, a, b] = column
                replicate_distances[:, b, a] = column
        for replicate in range(replicates):
            seen_splits = set(
                splits(
                    neighbour_joining(replicate_distances[replicate]), count
                ).values()
            )
            for split in found:
                if split in seen_splits:
                    found[split] += 1
        supports = {
            edge: 100.0 * found[split] / replicates for edge, split in target.items()
        }
    else:
        replicates = 0
    return TreeVariant(
        tips=tuple(tips),
        edges=tuple((a, b, length_, supports.get((a, b))) for a, b, length_ in edges),
        replicates=replicates,
    )


def fan_out(merged: TreeVariant, groups: Sequence[Sequence[int]]) -> TreeVariant:
    """The merged tree with every sample: each group of identical samples (led
    by the tip that stands for it) becomes an inner node with its members on
    zero-length branches, with no support inside it."""
    group_of = {group[0]: tuple(group) for group in groups}
    tips: list[int] = []
    for lead in merged.tips:
        tips.extend(group_of.get(lead, (lead,)))
    old_count = len(merged.tips)
    new_count = len(tips)
    inner = max(
        (node for edge in merged.edges for node in edge[:2] if node >= old_count),
        default=old_count - 1,
    )
    next_node = new_count + (inner - old_count + 1)
    node_of: dict[int, int] = {}
    edges: list[tuple[int, int, float, float | None]] = []
    position = {sample: index for index, sample in enumerate(tips)}
    for old, lead in enumerate(merged.tips):
        members = group_of.get(lead, (lead,))
        if len(members) == 1:
            node_of[old] = position[lead]
            continue
        node_of[old] = next_node
        edges.extend((next_node, position[member], 0.0, None) for member in members)
        next_node += 1

    def renumber(node: int) -> int:
        return node_of[node] if node < old_count else new_count + (node - old_count)

    edges[:0] = [
        (renumber(a), renumber(b), length, support)
        for a, b, length, support in merged.edges
    ]
    return TreeVariant(
        tips=tuple(tips), edges=tuple(edges), replicates=merged.replicates
    )


def build_sample_tree(
    inputs: Sequence[TreeInput],
    length: int,
    *,
    min_quality: int = TREE_MIN_QUALITY,
    min_shared: int = MIN_SHARED_COLUMNS,
    replicates: int = BOOTSTRAP_REPLICATES,
) -> SampleTree:
    """Tips, their pairwise differences and the two trees (each tip, and one
    tip per group of identical ones)."""
    tips = build_tips(inputs, length, min_quality=min_quality)
    pairs = compare_tips(tips)
    members, left_out = choose_members(tips, pairs, min_shared=min_shared)
    groups = identical_groups(tips, pairs, members)
    # One tree: identical samples are one tip in it, and shown each on its own
    # they fan out from that tip's place on zero-length branches. Joining them
    # one by one would order them by chance and give the order bootstrap
    # values that mean nothing.
    merged = _variant(
        [group[0] for group in groups],
        tips,
        pairs,
        length=length,
        replicates=replicates,
    )
    each = fan_out(merged, groups)
    return SampleTree(
        tips=tips,
        pairs=pairs,
        members=members,
        left_out=left_out,
        groups=groups,
        each=each,
        merged=merged,
        min_quality=min_quality,
        min_shared=min_shared,
    )


# ---- changes from the reference ---------------------------------------------------


def changes_from(
    tip: TreeTip,
    reference: TreeTip,
    positions: Sequence[int | None],
    *,
    limit: int = MAX_CHANGES,
) -> tuple[list[str], int]:
    """A tip's changes from the reference where both are read, named by
    reference position ("C→T at 1,107", "−CG at 1,092–1,093", "+G after
    1,109"), and how many there are in all."""
    labels: list[str] = []
    total = 0
    run: list[int] = []
    run_kind: str | None = None

    def flush() -> None:
        nonlocal run, run_kind, total
        if not run:
            return
        total += 1
        if len(labels) < limit:
            if run_kind == "del":
                bases = "".join(reference.calls[column] for column in run)
                first, last = positions[run[0]], positions[run[-1]]
                where = f"{first:,}" if first == last else f"{first:,}–{last:,}"
                labels.append(f"−{bases} at {where}")
            else:
                bases = "".join(tip.calls[column] for column in run)
                before = next(
                    (
                        positions[column]
                        for column in range(run[0] - 1, -1, -1)
                        if positions[column] is not None
                    ),
                    None,
                )
                labels.append(
                    f"+{bases} after {before:,}" if before is not None else f"+{bases}"
                )
        run, run_kind = [], None

    for column, (mine, theirs) in enumerate(zip(tip.calls, reference.calls)):
        if mine in " N" or theirs in " N" or (mine == "-" and theirs == "-"):
            continue
        kind: str | None = None
        if mine == "-" and theirs != "-":
            kind = "del"
        elif theirs == "-" and mine != "-":
            kind = "ins"
        if kind is not None:
            if run_kind not in (None, kind):
                flush()
            run.append(column)
            run_kind = kind
            continue
        flush()
        if mine != theirs:
            total += 1
            if len(labels) < limit:
                position = positions[column]
                where = f" at {position:,}" if position is not None else ""
                labels.append(f"{theirs}→{mine}{where}")
    flush()
    return labels, total


# ---- payload ----------------------------------------------------------------------


def tree_payload(
    tree: SampleTree,
    *,
    positions: Sequence[int | None] | None = None,
) -> dict[str, Any]:
    """JSON for the viewer's Samples tab.

    ``positions`` (a reference's position per column) names each tip's
    changes from the reference tip, when there is one.
    """
    reference = next(
        (index for index, tip in enumerate(tree.tips) if tip.kind == "reference"),
        None,
    )
    changes: list[dict[str, Any] | None] | None = None
    if reference is not None and positions is not None:
        changes = []
        for index, tip in enumerate(tree.tips):
            if index == reference:
                changes.append(None)
                continue
            labels, total = changes_from(tip, tree.tips[reference], positions)
            changes.append({"labels": labels, "total": total})

    def variant(item: TreeVariant) -> dict[str, Any]:
        return {
            "tips": list(item.tips),
            "edges": [
                [a, b, round(length, 6), None if support is None else round(support)]
                for a, b, length, support in item.edges
            ],
            "replicates": item.replicates,
        }

    compared = [
        int(tree.pairs.compared[a, b])
        for a in tree.members
        for b in tree.members
        if a < b
    ]
    return {
        "tips": [
            {
                "name": tip.name,
                "kind": tip.kind,
                "sample": tip.sample,
                "about": tip.about,
                "span": None if tip.span is None else list(tip.span),
                "called": tip.called,
            }
            for tip in tree.tips
        ],
        "events": tree.pairs.events.tolist(),
        "compared": tree.pairs.compared.tolist(),
        "first": tree.pairs.first.tolist(),
        "members": list(tree.members),
        "left_out": [{"tip": tip, "why": why} for tip, why in tree.left_out],
        "groups": [list(group) for group in tree.groups],
        "each": variant(tree.each),
        "merged": variant(tree.merged),
        "reference": reference,
        "changes": changes,
        "min_quality": tree.min_quality,
        "min_shared": tree.min_shared,
        "compared_range": [min(compared), max(compared)] if compared else None,
    }


__all__ = [
    "BOOTSTRAP_REPLICATES",
    "MIN_SHARED_COLUMNS",
    "TREE_MIN_QUALITY",
    "PairTable",
    "SampleTree",
    "TreeInput",
    "TreeRow",
    "TreeTip",
    "TreeVariant",
    "build_sample_tree",
    "build_tips",
    "changes_from",
    "choose_members",
    "compare_tips",
    "fan_out",
    "identical_groups",
    "neighbour_joining",
    "splits",
    "tip_calls",
    "tree_payload",
]
