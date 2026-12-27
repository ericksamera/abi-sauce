"""Samples compared: one sequence per sample, pairs, groups and the tree."""

from __future__ import annotations

import random
from dataclasses import replace

import numpy as np

from abi_sauce.alignment_viewer import (
    AlignmentGrid,
    SampleGroup,
    build_alignment_viewer_payload,
    sample_tree_for,
)
from abi_sauce.sample_tree import (
    TreeInput,
    TreeRow,
    TreeTip,
    build_sample_tree,
    changes_from,
    choose_members,
    compare_tips,
    identical_groups,
    neighbour_joining,
    splits,
    tip_calls,
    tree_payload,
)
from tests.test_alignment_viewer import _row


def _tip(name: str, calls: str, kind: str = "sample") -> TreeTip:
    return TreeTip(name=name, kind=kind, sample=None, calls=calls)  # type: ignore[arg-type]


# ---- one sequence per sample --------------------------------------------------------


def test_weak_bases_ties_and_mixed_calls_are_n() -> None:
    row = TreeRow("ACGTRA", [40, 12, 40, 40, 40, 40])
    assert tip_calls([row], 6) == "ANGTNA"
    # The better read wins; an even tie between two calls is N.
    good = TreeRow("ACGT", [40, 40, 40, 30])
    other = TreeRow("ACCA", [20, 20, 45, 30])
    assert tip_calls([good, other], 4) == "ACCN"


def test_a_gap_counts_at_the_lower_quality_beside_it() -> None:
    assert tip_calls([TreeRow("AC-GT", [40, 40, None, 40, 40])], 5) == "AC-GT"
    assert tip_calls([TreeRow("AC-GT", [40, 10, None, 40, 40])], 5) == "ANNGT"


def test_outside_a_read_is_not_read_and_plain_sequences_are_trusted() -> None:
    assert tip_calls([TreeRow("  ACG ", [None, None, 40, 40, 40, None])], 6) == (
        "  ACG "
    )
    assert tip_calls([TreeRow("ACGT", [None] * 4)], 4) == "ACGT"


# ---- pairs ---------------------------------------------------------------------------


def test_an_indel_counts_once_and_only_shared_columns_count() -> None:
    a = _tip("a", "ACGTACGTAC  ")
    b = _tip("b", "ACG---GTTCGG")
    c = _tip("c", "ACG---GTTC  ")
    pairs = compare_tips([a, b, c])
    # a vs b: one indel run (3 columns) and one substitution (A/T at 8).
    assert pairs.events[0, 1] == 2
    assert pairs.compared[0, 1] == 10
    assert pairs.first[0, 1] == 3
    # b vs c: the gaps both have don't count; the end only b reads doesn't.
    assert pairs.events[1, 2] == 0
    assert pairs.compared[1, 2] == 7


def test_samples_that_hardly_overlap_are_left_out() -> None:
    long = "ACGT" * 30
    tips = [
        _tip("a", long),
        _tip("b", long[:100] + " " * 20),
        _tip("c", " " * 100 + long[100:]),
    ]
    pairs = compare_tips(tips)
    members, left = choose_members(tips, pairs, min_shared=50)
    assert members == (0, 1)
    [(tip, why)] = left
    assert tip == 2
    assert why.startswith("shares fewer than 50 bases with")


def test_identical_samples_make_groups() -> None:
    tips = [
        _tip("a", "ACGTACGT"),
        _tip("b", "ACGTACGT"),
        _tip("c", "ACGAACGT"),
        _tip("d", "  GTACGT"),
    ]
    pairs = compare_tips(tips)
    # d is identical to a and b where it is read; the best covered come first.
    assert identical_groups(tips, pairs, (0, 1, 2, 3)) == ((0, 1, 3), (2,))


# ---- the tree --------------------------------------------------------------------------


def test_neighbour_joining_finds_an_additive_tree() -> None:
    # ((a:1, b:2):3, (c:1, d:1)) as distances.
    d = np.array(
        [
            [0, 3, 5, 5],
            [3, 0, 6, 6],
            [5, 6, 0, 2],
            [5, 6, 2, 0],
        ],
        dtype=float,
    )
    edges = neighbour_joining(d)
    lengths = {tuple(sorted((a, b))): length for a, b, length in edges if min(a, b) < 4}
    by_tip = {min(pair): length for pair, length in lengths.items()}
    assert np.allclose([by_tip[0], by_tip[1], by_tip[2], by_tip[3]], [1, 2, 1, 1])
    assert set(splits([(a, b, x) for a, b, x in edges], 4).values()) == {0b1100}


def _clades(seed: int = 4) -> list[TreeInput]:
    rng = random.Random(seed)
    length = 1200
    root = [rng.choice("ACGT") for _ in range(length)]

    def mutate(sequence: list[str], count: int) -> list[str]:
        out = list(sequence)
        for _ in range(count):
            index = rng.randrange(length)
            out[index] = rng.choice([b for b in "ACGT" if b != out[index]])
        return out

    a, b = mutate(root, 40), mutate(root, 40)
    inputs = []
    for index, parent in enumerate((a, a, a, b, b, b)):
        sequence = "".join(mutate(parent, 3))
        inputs.append(
            TreeInput(
                name=f"{'ab'[index // 3]}{index}",
                kind="sample",
                sample=index,
                rows=(TreeRow(sequence, [40] * length),),
            )
        )
    return inputs


def test_two_clades_are_split_with_full_support() -> None:
    inputs = _clades()
    tree = build_sample_tree(inputs, 1200)
    assert tree.members == (0, 1, 2, 3, 4, 5)
    assert tree.each.replicates == 100
    found = splits([(a, b, x) for a, b, x, _s in tree.each.edges], 6)
    clade = next(split for split in found.values() if split in (0b000111, 0b111000))
    edge = next(edge for edge, split in found.items() if split == clade)
    support = next(s for a, b, _x, s in tree.each.edges if (a, b) == edge)
    assert support == 100
    # Distances are differences over bases compared.
    assert 0 < tree.pairs.events[0, 3] < tree.pairs.compared[0, 3]


def test_the_payload_has_both_trees_and_the_changes_from_the_reference() -> None:
    reference = "ACGTACGTACGTACGT" * 8
    one = reference[:20] + "T" + reference[21:]
    two = reference[:40] + reference[42:]
    positions = list(range(1, len(reference) + 1))
    inputs = [
        TreeInput("one", "sample", (TreeRow(one, [40] * len(one)),), 0),
        TreeInput("same", "sample", (TreeRow(one, [40] * len(one)),), 1),
        TreeInput(
            "two",
            "sample",
            (TreeRow(two[:40] + "--" + two[40:], [40] * 40 + [None] * 2 + [40] * 86),),
            2,
        ),
        TreeInput("ref", "reference", (TreeRow(reference, [None] * 128),)),
    ]
    tree = build_sample_tree(inputs, 128, min_shared=50)
    payload = tree_payload(tree, positions=positions)
    assert payload["reference"] == 3
    assert payload["groups"] == [[0, 1], [2], [3]]
    assert len(payload["merged"]["tips"]) == 3
    assert len(payload["each"]["tips"]) == 4
    assert payload["changes"][0] == {"labels": ["A→T at 21"], "total": 1}
    assert payload["changes"][2] == {"labels": ["−AC at 41–42"], "total": 1}
    labels, total = changes_from(
        _tip("x", "AC" + "G" + "T"), _tip("r", "AC-T", "reference"), [1, 2, None, 3]
    )
    assert (labels, total) == (["+G after 2"], 1)


# ---- in the viewer ------------------------------------------------------------------


def test_reads_of_a_sample_are_one_tip_and_the_reference_is_another() -> None:
    reference = "ACGTTGCAAC" * 12
    variant = reference[:30] + "G" + reference[31:]
    rows = (
        _row("EM2", reference[:100] + " " * 20),
        _row("EM2", " " * 10 + reference[10:]),
        _row("EM3", variant),
        _row("EM4", variant),
    )
    grid = AlignmentGrid(
        kind="reference_multi",
        reference_name="hisD",
        reference=reference,
        reference_start=1,
        consensus=reference,
        rows=rows,
    )
    samples = [
        SampleGroup("EM2", (0, 1)),
        SampleGroup("EM3", (2,)),
        SampleGroup("EM4", (3,)),
    ]
    tree = sample_tree_for(grid, samples)
    assert tree is not None
    assert [tip["name"] for tip in tree["tips"]] == ["EM2", "EM3", "EM4", "hisD"]
    assert tree["tips"][0]["about"] == "2 reads"
    # EM2 (its two reads together) reads all 120 bases, as the reference does.
    assert tree["groups"] == [[0, 3], [1, 2]]
    assert tree["changes"][1]["labels"] == ["A→G at 31"]
    payload = build_alignment_viewer_payload(grid, alignment_id="a", title="t")
    assert payload["tree"]["tips"][3]["kind"] == "reference"


def test_one_sample_or_a_pair_gets_no_tree() -> None:
    reference = "ACGTTGCAAC" * 12
    grid = AlignmentGrid(
        kind="reference_multi",
        reference_name="ref",
        reference=reference,
        reference_start=1,
        consensus=reference,
        rows=(_row("a", reference), _row("b", reference)),
    )
    assert sample_tree_for(grid, [SampleGroup("a", (0, 1))]) is None
    payload = build_alignment_viewer_payload(
        grid, alignment_id="a", title="t", sample_name="one"
    )
    assert payload["tree"] is None


# ---- reads into samples: by name, or each on its own ------------------------------


def test_each_read_can_be_its_own_sample() -> None:
    from abi_sauce.alignment_viewer import rows_as_samples, shared_name_count

    reference = "ACGTTGCAAC" * 12
    variant = reference[:30] + "G" + reference[31:]
    rows = (
        _row("EM2", reference[:100] + " " * 20),
        _row("EM2", " " * 10 + variant[10:]),
        _row("EM3", variant),
    )
    rows = (
        rows[0],
        type(rows[1])(
            name="EM2",
            source_filename="B1_EM2_R.ab1",
            strand="forward",
            bases=rows[1].bases,
            qualities=rows[1].qualities,
            query_indices=rows[1].query_indices,
        ),
        rows[2],
    )
    assert shared_name_count(rows) == 1
    assert [sample.name for sample in rows_as_samples(rows)] == [
        "EM2",
        "B1_EM2_R",
        "EM3",
    ]
    grid = AlignmentGrid(
        kind="reference_multi",
        reference_name="hisD",
        reference=reference,
        reference_start=1,
        consensus=reference,
        rows=rows,
    )
    by_name = build_alignment_viewer_payload(grid, alignment_id="a", title="t")
    each = build_alignment_viewer_payload(
        grid, alignment_id="a", title="t", group_by_name=False
    )
    assert by_name["grouping"] == {"by": "name", "shared_names": 1, "read_tips": 4}
    assert each["grouping"] == {"by": "read", "shared_names": 1, "read_tips": 4}
    assert [sample["name"] for sample in by_name["samples"]] == ["EM2", "EM3"]
    assert [sample["name"] for sample in each["samples"]] == ["EM2", "B1_EM2_R", "EM3"]
    # Merged, EM2's two reads disagree at 31 at the same quality: N there.
    # Apart, the R read carries the variant, as EM3 does.
    assert [tip["name"] for tip in each["tree"]["tips"]] == [
        "EM2",
        "B1_EM2_R",
        "EM3",
        "hisD",
    ]
    assert each["tree"]["events"][1][2] == 0


def test_the_grouping_is_kept_with_the_alignment() -> None:
    from abi_sauce.alignment_state import (
        create_alignment_definition,
        read_alignment_session_state,
        set_alignment_grouping,
        update_alignment_definition,
    )

    state: dict[str, object] = {}
    definition = create_alignment_definition(
        state,
        name="a",
        source_filenames=("a.ab1", "b.ab1"),
        engine_kind="reference_multi",
        reference_name="ref",
        reference_text=">ref\nACGT",
    )
    assert definition.group_by_name
    set_alignment_grouping(
        state, alignment_id=definition.alignment_id, group_by_name=False
    )
    edited = update_alignment_definition(
        state,
        alignment_id=definition.alignment_id,
        name="b",
        source_filenames=("a.ab1", "b.ab1"),
        engine_kind="reference_multi",
        reference_name="ref",
        reference_text=">ref\nACGT",
    )
    assert not edited.group_by_name
    stored = read_alignment_session_state(state).alignments_by_id
    assert not stored[definition.alignment_id].group_by_name


def test_the_alignments_page_offers_the_switch() -> None:
    from streamlit.testing.v1 import AppTest

    from abi_sauce.alignment_state import create_alignment_definition
    from abi_sauce.upload_state import set_active_parsed_batch
    from tests.test_alignment_viewer import _ALIGNMENTS_PAGE, _alignment_batch
    from tests.test_read_navigation import _component_payload

    batch, reference = _alignment_batch()
    state: dict[str, object] = {}
    set_active_parsed_batch(state, batch)
    app = AppTest.from_file(_ALIGNMENTS_PAGE, default_timeout=30)
    for key, value in state.items():
        app.session_state[key] = value
    app.run()
    create_alignment_definition(
        app.session_state,
        name="both",
        source_filenames=("a.ab1", "b.ab1"),
        engine_kind="reference_multi",
        reference_name="ref",
        reference_text=f">ref\n{reference}",
    )
    app.run()
    assert not app.exception
    payload = _component_payload(app, "abi_sauce_alignment_viewer")
    assert payload["grouping_switch"] is True
    assert payload["grouping"] == {"by": "name", "shared_names": 0, "read_tips": 3}


# ---- every sample, identical ones on one node ------------------------------------


def test_identical_samples_fan_out_from_one_node_without_support() -> None:
    from abi_sauce.sample_tree import fan_out

    rng = random.Random(8)
    length = 900
    root = [rng.choice("ACGT") for _ in range(length)]

    def mutate(sequence: list[str], count: int) -> str:
        out = list(sequence)
        for _ in range(count):
            index = rng.randrange(length)
            out[index] = rng.choice([b for b in "ACGT" if b != out[index]])
        return "".join(out)

    a, b, c = mutate(root, 30), mutate(root, 30), mutate(root, 30)
    sequences = {
        "a1": a,
        "a2": a,
        "a3": a,
        "b1": b,
        "b2": b,
        "c1": c,
        "x": mutate(root, 5),
    }
    inputs = [
        TreeInput(name, "sample", (TreeRow(sequence, [40] * length),), index)
        for index, (name, sequence) in enumerate(sequences.items())
    ]
    tree = build_sample_tree(inputs, length)
    assert tree.groups == ((0, 1, 2), (3, 4), (5,), (6,))
    assert tree.merged.tips == (0, 3, 5, 6)
    each = tree.each
    # Every sample, each identical set together, led by the merged tree's tip.
    assert each.tips == (0, 1, 2, 3, 4, 5, 6)
    fans: dict[int, set[int]] = {}
    for a_node, b_node, length_, support in each.edges:
        if b_node < len(each.tips) and length_ == 0 and support is None:
            fans.setdefault(a_node, set()).add(each.tips[b_node])
    assert {0, 1, 2} in fans.values() and {3, 4} in fans.values()

    # The same splits, with the same support, as the merged tree (where a
    # group is its leading tip).
    def named(variant, groups):
        found = {}
        for (a_node, b_node), mask in splits(
            [(x, y, z) for x, y, z, _s in variant.edges], len(variant.tips)
        ).items():
            side = {variant.tips[i] for i in range(len(variant.tips)) if mask >> i & 1}
            leads = frozenset(g[0] for g in groups if set(g) <= side)
            if len(leads) and all(set(g) <= side or not set(g) & side for g in groups):
                support = next(
                    s for x, y, _z, s in variant.edges if (x, y) == (a_node, b_node)
                )
                found[leads] = support
        return found

    merged_splits = named(tree.merged, tree.groups)
    each_splits = {
        leads: support
        for leads, support in named(each, tree.groups).items()
        if support is not None
    }
    assert each_splits == {k: v for k, v in merged_splits.items() if v is not None}
    # Nothing new: fanning out a tree with no identical samples changes nothing.
    single = fan_out(tree.merged, [(lead,) for lead in tree.merged.tips])
    assert single == tree.merged


def test_reads_of_one_specimen_with_different_primers_are_one_sample() -> None:
    from abi_sauce.alignment_viewer import (
        group_rows_by_sample,
        row_sample_names,
        rows_as_samples,
        shared_name_count,
    )

    reference = "ACGTTGCAAC" * 12
    rows = (
        replace(_row("HyB-48-A-SK_LCO1490", reference), source_filename="a.ab1"),
        replace(_row("HyB-48-A-SK_HCO2198", reference), source_filename="b.ab1"),
        replace(_row("Ath-02-A-BC_LCO1490", reference), source_filename="c.ab1"),
    )
    # As the New assembly dialog guesses them: the primer label comes off when
    # it pairs reads.
    assert row_sample_names(rows) == [
        "HyB-48-A-SK",
        "HyB-48-A-SK",
        "Ath-02-A-BC_LCO1490",
    ]
    assert [(s.name, s.rows) for s in group_rows_by_sample(rows)] == [
        ("HyB-48-A-SK", (0, 1)),
        ("Ath-02-A-BC_LCO1490", (2,)),
    ]
    assert shared_name_count(rows) == 1
    # Each read on its own keeps each read's name.
    assert [s.name for s in rows_as_samples(rows)] == [
        "HyB-48-A-SK_LCO1490",
        "HyB-48-A-SK_HCO2198",
        "Ath-02-A-BC_LCO1490",
    ]


def test_too_few_samples_for_a_tree_still_offer_each_read() -> None:
    reference = "ACGTTGCAAC" * 12
    variant = reference[:30] + "G" + reference[31:]
    # Four reads of one sample, no reference: no tree by sample, but each read
    # on its own would make one.
    grid = AlignmentGrid(
        kind="msa",
        reference_name=None,
        reference=None,
        reference_start=1,
        consensus=reference,
        rows=tuple(
            replace(_row("EM2", bases), source_filename=f"EM2_{index}.ab1")
            for index, bases in enumerate((reference, reference, variant, variant))
        ),
    )
    payload = build_alignment_viewer_payload(grid, alignment_id="a", title="t")
    assert payload["tree"] is None
    assert payload["grouping"] == {"by": "name", "shared_names": 1, "read_tips": 4}
    each = build_alignment_viewer_payload(
        grid, alignment_id="a", title="t", group_by_name=False
    )
    assert each["tree"] is not None
    # An assembly's reads are one template: no offer.
    assembly = build_alignment_viewer_payload(
        grid, alignment_id="a", title="t", sample_name="EM2"
    )
    assert assembly["grouping"]["read_tips"] == 0
