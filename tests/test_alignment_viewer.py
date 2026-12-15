from __future__ import annotations

import base64
import json
import random
import re
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from streamlit.testing.v1 import AppTest

from abi_sauce.alignment_state import create_alignment_definition
from abi_sauce.alignment_viewer import (
    TRACE_SAMPLES_PER_COLUMN,
    AlignmentGrid,
    AlignmentGridRow,
    AlignmentKind,
    Disagreement,
    build_alignment_viewer_payload,
    find_disagreements,
    grid_from_reference_multi,
    indel_run,
    reference_record_for,
)
from abi_sauce.alignment_viewer_component import parse_open_read_request
from abi_sauce.assembly_trace import build_assembly_trace_row_source
from abi_sauce.models import (
    SequenceFeature,
    SequenceRecord,
    SequenceUpload,
    TraceData,
)
from abi_sauce.services.batch_parse import parse_uploads
from abi_sauce.services.batch_trim import apply_trim_configs
from abi_sauce.services.reference_alignment import compute_reference_multi_alignment
from abi_sauce.trimming import TrimConfig
from abi_sauce.upload_state import set_active_parsed_batch
from tests.test_alignment_frames import _CDS as GENE_CDS
from tests.test_alignment_frames import GENE

_ALIGNMENTS_PAGE = str(
    Path(__file__).resolve().parents[1] / "pages" / "04_alignments.py"
)


def _row(
    name: str, bases: str, qualities: Sequence[int | None] | None = None
) -> AlignmentGridRow:
    if qualities is None:
        qualities = [None if base in " -" else 40 for base in bases]
    return AlignmentGridRow(
        name=name,
        source_filename=f"{name}.ab1",
        strand="forward",
        bases=bases,
        qualities=tuple(qualities),
        query_indices=tuple(None for _ in bases),
    )


def _grid(
    reference: str | None, consensus: str, *rows: AlignmentGridRow
) -> AlignmentGrid:
    kind: AlignmentKind = "reference_multi" if reference is not None else "pairwise"
    return AlignmentGrid(
        kind=kind,
        reference_name="ref" if reference is not None else None,
        reference=reference,
        reference_start=1,
        consensus=consensus,
        rows=rows,
    )


# ---- disagreements ---------------------------------------------------------------


def test_variants_read_errors_and_single_read_differences_are_told_apart() -> None:
    #              0123456789
    reference = "ACGTACGTAC"
    grid = _grid(
        reference,
        "ACTTACGTAC",
        _row("a", "ACTTACGAAC", [40, 40, 40, 40, 40, 40, 40, 12, 40, 40]),
        _row("b", "ACTTACGT  ", [40] * 8 + [None, None]),
    )
    # Column 2: both reads read T over G -> variant. Column 7: only "a", at Q12,
    # disagrees and the consensus keeps T -> read error.
    assert find_disagreements(grid) == [
        Disagreement(2, 2, "variant", (0, 1)),
        Disagreement(7, 7, "read_error", (0,)),
    ]

    lone = _grid(reference, "ACGTACGTAG", _row("a", "ACGTACGTAG"))
    assert find_disagreements(lone) == [Disagreement(9, 9, "unconfirmed", (0,))]


def test_runs_merge_and_read_ends_past_the_reference_are_ignored() -> None:
    # Two reads hang past the reference's start (columns 0-1) and share a
    # two-base deletion (columns 5-6).
    reference = "--ACGTACGT"
    grid = _grid(
        reference,
        "GGACG--CGT",
        _row("a", "GGACG--CGT"),
        _row("b", "TTACG--CGT"),
    )
    assert find_disagreements(grid) == [Disagreement(5, 6, "variant", (0, 1))]


def test_ambiguous_and_rejected_insertions() -> None:
    reference = "ACG-TA"
    grid = _grid(
        reference,
        "ACN-TA",
        _row("a", "ACGCTA", [40, 40, 15, 12, 40, 40]),
        _row("b", "ACT-TA", [40, 40, 15, None, 40, 40]),
    )
    assert find_disagreements(grid) == [
        Disagreement(2, 2, "ambiguous", (1,)),
        Disagreement(3, 3, "read_error", (0,)),
    ]


def test_clean_reads_that_disagree_are_split() -> None:
    reference = "ACG-TA"
    grid = _grid(reference, "ACN-TA", _row("a", "ACGCTA"), _row("b", "ACT-TA"))
    assert find_disagreements(grid) == [
        Disagreement(2, 2, "split", (1,)),
        Disagreement(3, 3, "split", (0,)),
    ]


def test_pairwise_conflicts_compare_the_reads() -> None:
    grid = _grid(
        None,
        "ACGTAC",
        _row("left", "ACGTAC"),
        _row("right", "  GAAC"),
    )
    assert find_disagreements(grid) == [Disagreement(3, 3, "conflict", (1,))]


# ---- features and effects ----------------------------------------------------------

# A CDS at 4..15 (1-based): ATG GCC AAA TAA -> M A K *
_REFERENCE = "GGGATGGCCAAATAAGGGTTT"


def _reference_record(*features: SequenceFeature) -> SequenceRecord:
    return SequenceRecord(
        record_id="ref",
        name="ref",
        description="",
        sequence=_REFERENCE,
        source_format="genbank",
        qualities=None,
        trace_data=None,
        features=features,
    )


_CDS = SequenceFeature(name="demo", kind="CDS", strand=1, parts=((3, 15),))


def _payload_for(consensus: str, *rows: AlignmentGridRow) -> dict[str, Any]:
    grid = _grid(_REFERENCE, consensus, *rows)
    return build_alignment_viewer_payload(
        grid,
        alignment_id="a1",
        title="test",
        reference_record=_reference_record(_CDS),
    )


def test_missense_and_synonymous_effects_on_a_coding_feature() -> None:
    missense = _REFERENCE[:7] + "T" + _REFERENCE[8:]  # GCC -> GTC: Ala -> Val
    payload = _payload_for(missense, _row("a", missense), _row("b", missense))
    (variant,) = payload["disagreements"]  # type: ignore[misc]
    assert variant["kind"] == "variant"
    assert (variant["feature"], variant["effect"]) == ("demo", "Ala2Val")
    (feature,) = payload["features"]  # type: ignore[misc]
    assert feature["parts"] == [[3, 14]]
    assert feature["aa"] == 3
    codons = {codon[5]: codon for codon in feature["codons"]}
    assert codons[2][:5] == [6, 8, 7, "A", "V"]
    assert codons[1][4] == ""

    synonymous = _REFERENCE[:8] + "T" + _REFERENCE[9:]  # GCC -> GCT
    payload = _payload_for(synonymous, _row("a", synonymous), _row("b", synonymous))
    (variant,) = payload["disagreements"]  # type: ignore[misc]
    assert variant["effect"] == "Ala2= (synonymous)"


def test_indels_in_a_coding_feature_shift_the_frame_or_not() -> None:
    one = _REFERENCE[:7] + "-" + _REFERENCE[8:]
    payload = _payload_for(one, _row("a", one), _row("b", one))
    # GCC AAA TAA -> GCA AAT AAG GG...: no stop before the feature ends.
    assert payload["disagreements"][0]["effect"] == "Lys3Asnfs*?"  # type: ignore[index]

    three = _REFERENCE[:6] + "---" + _REFERENCE[9:]
    payload = _payload_for(three, _row("a", three), _row("b", three))
    assert payload["disagreements"][0]["effect"] == "Ala2del"  # type: ignore[index]

    # A read error is placed in the feature but has no effect.
    error = _REFERENCE[:7] + "T" + _REFERENCE[8:]
    payload = _payload_for(
        _REFERENCE, _row("a", error, [40] * 7 + [10] + [40] * 13), _row("b", _REFERENCE)
    )
    (item,) = payload["disagreements"]  # type: ignore[misc]
    assert (item["kind"], item["feature"], item["effect"]) == (
        "read_error",
        "demo",
        None,
    )


def test_reverse_strand_codons_use_the_complement() -> None:
    # TTT GGG at 16..21 read backwards: AAA CCC -> K P on the reverse strand.
    reverse = SequenceFeature(name="rev", kind="CDS", strand=-1, parts=((15, 21),))
    changed = _REFERENCE[:19] + "A" + _REFERENCE[20:]
    grid = _grid(_REFERENCE, changed, _row("a", changed), _row("b", changed))
    payload = build_alignment_viewer_payload(
        grid,
        alignment_id="a1",
        title="test",
        reference_record=_reference_record(reverse),
    )
    (variant,) = payload["disagreements"]  # type: ignore[misc]
    # Reading backwards, codon 1 is AAA (Lys); T->A at position 20 makes it ATA (Ile).
    assert variant["effect"] == "Lys1Ile"


def test_reference_record_is_found_by_its_sequence() -> None:
    record = _reference_record(_CDS)
    records = {"ref.gb": record}
    assert reference_record_for(_REFERENCE.lower(), records) is record
    assert reference_record_for("ACGT", records) is None


# ---- a real alignment, with traces -------------------------------------------------


def _read(
    name: str, sequence: str, *, low: frozenset[int] = frozenset()
) -> SequenceRecord:
    spacing = 12
    positions = [8 + spacing * index for index in range(len(sequence))]
    length = positions[-1] + 12
    channel_of = {"G": "DATA9", "A": "DATA10", "T": "DATA11", "C": "DATA12"}
    channels = {key: [20] * length for key in channel_of.values()}
    for base, position in zip(sequence, positions, strict=True):
        for offset, height in ((-2, 300), (-1, 700), (0, 1000), (1, 700), (2, 300)):
            channels[channel_of[base]][position + offset] = height
    return SequenceRecord(
        record_id=name,
        name=name,
        description="synthetic",
        sequence=sequence,
        source_format="abi",
        qualities=[12 if index in low else 40 for index in range(len(sequence))],
        trace_data=TraceData(
            channels=channels,
            base_positions=positions,
            channel_order="GATC",
        ),
    )


def _alignment_batch():
    rng = random.Random(3)
    reference = "".join(rng.choice("ACGT") for _ in range(120))
    read_a = list(reference[10:90])
    read_b = list(reference[20:110])
    swap = {"A": "C", "C": "A", "G": "T", "T": "G"}
    read_a[40 - 10] = swap[read_a[40 - 10]]  # shared: a variant at 41
    read_b[40 - 20] = swap[read_b[40 - 20]]
    read_b[70 - 20] = swap[read_b[70 - 20]]  # only b, at Q12: a read error at 71
    records = {
        "a.ab1": _read("a", "".join(read_a)),
        "b.ab1": _read("b", "".join(read_b), low={50}),
        "ref.fasta": SequenceRecord(
            record_id="ref",
            name="ref",
            description="",
            sequence=reference,
            source_format="fasta",
            qualities=None,
            trace_data=None,
        ),
    }
    batch = parse_uploads(
        [SequenceUpload(name, b"x") for name in records],
        parse_upload=lambda upload: records[upload.filename],
    )
    return batch, reference


def test_payload_from_a_multi_read_alignment_has_traces_and_calls() -> None:
    batch, reference = _alignment_batch()
    prepared = apply_trim_configs(
        batch, default_trim_config=TrimConfig(quality_trim_enabled=False)
    )
    computed = compute_reference_multi_alignment(
        prepared,
        source_filenames=("a.ab1", "b.ab1"),
        reference_text=f">ref\n{reference}",
        reference_name="ref",
    )
    grid = grid_from_reference_multi(computed.result)
    row_sources = {
        name: build_assembly_trace_row_source(
            raw_record=prepared.parsed_records[name],
            trim_result=prepared.trim_results[name],
            strand="forward",
        )
        for name in ("a.ab1", "b.ab1")
    }
    payload = build_alignment_viewer_payload(
        grid, alignment_id="x", title="t", row_sources=row_sources
    )
    json.dumps(payload)  # JSON-ready

    assert payload["kind"] == "reference_multi"
    assert payload["reference"]["length"] == 120  # type: ignore[index]
    rows = payload["rows"]
    assert [row["span"] for row in rows] == [[10, 89], [20, 109]]  # type: ignore[index]
    trace = rows[0]["trace"]  # type: ignore[index]
    assert trace["first"] == 10 and trace["count"] == 80
    samples = base64.b64decode(trace["b64"])
    assert len(samples) == 80 * TRACE_SAMPLES_PER_COLUMN * 4
    # The called channel peaks in the middle of each column.
    middle = TRACE_SAMPLES_PER_COLUMN // 2
    channel = "ACGT".index(rows[0]["bases"][10])  # type: ignore[index]
    assert samples[(middle * 4) + channel] > 150
    assert [
        (item["start"], item["kind"], item["rows"])
        for item in payload["disagreements"]  # type: ignore[union-attr]
    ] == [(40, "variant", [0, 1]), (70, "read_error", [1])]
    assert payload["covered"] == [10, 109]


def test_open_read_requests_need_a_source() -> None:
    request = parse_open_read_request({"source": "a.ab1"})
    assert request is not None
    assert (request.source, request.index, request.strand) == ("a.ab1", None, "forward")
    for value in (None, "a.ab1", {"source": ""}, {"source": 3}):
        assert parse_open_read_request(value) is None


def test_alignments_page_shows_the_viewer_and_keeps_the_classic_chart() -> None:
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
    viewers = [
        element
        for element in app.main
        if element.type == "bidi_component"
        and element.proto.component_name == "abi_sauce_alignment_viewer"  # type: ignore[attr-defined]
    ]
    assert len(viewers) == 1
    payload = json.loads(viewers[0].proto.json)  # type: ignore[attr-defined]
    assert payload["title"] == "both"
    assert len(payload["rows"]) == 2
    assert not [element for element in app.main if element.type == "plotly_chart"]
    # The viewer fills the window as panes, so nothing may follow it.
    assert payload["panes"] is True
    assert list(app.main)[-1] is viewers[0]

    app.toggle(key="alignments.classic_chart").set_value(True).run()
    assert not app.exception
    assert [element for element in app.main if element.type == "plotly_chart"]


def test_alignments_header_is_one_row_with_a_summary_and_a_menu() -> None:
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
    # No page title, metrics, "Aligned reads" heading or success banner.
    assert not app.title
    assert not app.metric
    assert not app.subheader
    assert not app.success
    summaries = [
        caption.value for caption in app.caption if " · reference " in caption.value
    ]
    assert len(summaries) == 1
    assert re.fullmatch(
        rf"2 reads · reference {len(reference):,} bp · consensus [\d,]+ bp · 0 ambiguous",
        summaries[0],
    ), summaries
    downloads = [element.proto.label for element in app.get("download_button")]  # type: ignore[attr-defined]
    assert downloads == ["Consensus FASTA", "Alignment FASTA"]
    # The tables that sat under the viewer are tabs of a dialog now.
    assert not app.dataframe
    [details] = [button for button in app.button if button.label == "Details…"]
    details.click().run()
    assert not app.exception
    assert [tab.label for tab in app.tabs] == [
        "Read placement",
        "Support and variants",
        "Consensus",
    ]
    assert app.dataframe


# ---- frames, runs and proteins ----------------------------------------------------


def test_indel_runs_name_the_stretch_an_indel_could_sit_in() -> None:
    assert indel_run(GENE, kind="deletion", position=28, bases="C") == (28, 30, "CCC")
    assert indel_run(GENE, kind="deletion", position=13, bases="CG") == (
        13,
        20,
        "(CG)₄",
    )
    # The same −CG placed at the far end of the run gives the same stretch.
    assert indel_run(GENE, kind="deletion", position=19, bases="CG") == (
        13,
        20,
        "(CG)₄",
    )
    assert indel_run(GENE, kind="insertion", position=30, bases="C") == (
        28,
        30,
        "CCC",
    )
    assert indel_run(GENE, kind="deletion", position=7, bases="A") == (7, 8, "AA")
    # The T of ATG, between an A and a G, has nowhere else to go.
    assert indel_run(GENE, kind="deletion", position=4, bases="T") is None


def _gene_record() -> SequenceRecord:
    return SequenceRecord(
        record_id="gene",
        name="gene",
        description="",
        sequence=GENE,
        source_format="genbank",
        qualities=None,
        trace_data=None,
        features=(
            SequenceFeature(name="demo", kind="CDS", strand=1, parts=(GENE_CDS,)),
        ),
    )


def _with(deleted: set[int]) -> str:
    return "".join(
        "-" if p in deleted else GENE[p - 1] for p in range(1, len(GENE) + 1)
    )


def _gene_payload(consensus: str, *rows: AlignmentGridRow) -> dict[str, Any]:
    grid = _grid(GENE, consensus, *rows)
    return build_alignment_viewer_payload(
        grid, alignment_id="g", title="gene", reference_record=_gene_record()
    )


def test_one_read_with_a_frameshift_gets_a_read_frame_lane() -> None:
    read = _with({28})
    grid = AlignmentGrid(
        kind="reference_single",
        reference_name="gene",
        reference=GENE,
        reference_start=1,
        consensus=read,
        rows=(_row("TA1538", read),),
    )
    payload = build_alignment_viewer_payload(
        grid, alignment_id="g", title="gene", reference_record=_gene_record()
    )
    frames = payload["frames"]
    assert frames["mode"] == "consensus"
    (feature,) = frames["features"]
    assert (feature["label"], feature["rows"]) == ("Read frame", None)
    codons = feature["consensus"]["codons"]
    assert codons[0] == [2, 25, "i", ""]  # in-frame codons are merged
    assert [codon[2:] for codon in codons[1:]] == [
        ["s", "A"],
        ["c", "G"],
        ["c", "R"],
        ["c", "P"],
        ["x", "*"],
    ]
    assert feature["consensus"]["after"] == [42, 103]
    (item,) = payload["disagreements"]
    assert (item["kind"], item["effect"], item["with"]) == (
        "difference",
        "Arg10Glyfs*4",
        [],
    )
    assert item["run"] == {"first": 28, "last": 30, "text": "CCC", "columns": [27, 29]}
    (protein,) = payload["proteins"]
    (group,) = protein["groups"]
    assert (group["name"], group["length"], group["indels"]) == (
        "Arg10Glyfs*4",
        12,
        ["28"],
    )


def test_reads_making_different_proteins_get_a_frame_each() -> None:
    ta1538, revertant, true_revertant = _with({28}), _with({13, 14, 28}), GENE
    consensus = _with({28})  # the −C wins 2 to 1; the −CG loses 1 to 2
    payload = _gene_payload(
        consensus,
        _row("TA1538", ta1538),
        _row("Revertant 1", revertant),
        _row("Revertant 2", true_revertant),
    )
    frames = payload["frames"]
    assert frames["mode"] == "reads"
    (feature,) = frames["features"]
    assert feature["consensus"] is None and feature["groups"] == 3
    assert [row["codons"][-1][2:] for row in feature["rows"]] == [
        ["x", "*"],
        ["i", ""],
        ["i", ""],
    ]

    cg, c = payload["disagreements"]
    assert (cg["kind"], cg["rows"], cg["effect"], cg["with"]) == (
        "split",
        [1],
        "Ala6_Ala9delinsGlyHisArg",
        ["28"],
    )
    assert cg["run"]["text"] == "(CG)₄"
    assert (c["kind"], c["effect"]) == ("split", "Differs by read")
    assert c["effects"] == [
        {"rows": [0], "name": "Arg10Glyfs*4", "with": []},
        {"rows": [1], "name": "Ala6_Ala9delinsGlyHisArg", "with": ["13–14"]},
    ]

    (protein,) = payload["proteins"]
    assert [
        (g["rows"], g["name"], g["status"], g["length"]) for g in protein["groups"]
    ] == [
        ([0], "Arg10Glyfs*4", "frameshift", 12),
        ([1], "Ala6_Ala9delinsGlyHisArg", "in_frame", 32),
        ([2], "No change", "same", 33),
    ]


def test_reads_that_agree_share_the_consensus_frame() -> None:
    read = _with({28})
    payload = _gene_payload(read, _row("F", read), _row("R", read))
    assert payload["frames"]["mode"] == "consensus"
    assert payload["frames"]["features"][0]["label"] == "Consensus frame"
    assert payload["disagreements"][0]["kind"] == "variant"


def test_a_low_quality_deletion_is_put_right_before_translating() -> None:
    sloppy = _with({28})
    qualities = [
        None if base == "-" else (8 if 25 <= p <= 31 else 40)
        for p, base in enumerate(sloppy, 1)
    ]
    payload = _gene_payload(
        GENE,
        _row("clean 1", GENE),
        _row("clean 2", GENE),
        _row("sloppy", sloppy, qualities),
    )
    assert payload["disagreements"][0]["kind"] == "read_error"
    assert payload["frames"] == {"mode": "none", "features": []}
    assert payload["proteins"] == []


def test_substitutions_alone_draw_no_frame_lane() -> None:
    read = GENE[:30] + "A" + GENE[31:]  # Arg10Gln
    payload = _gene_payload(read, _row("a", read), _row("b", read))
    assert payload["frames"]["mode"] == "none"
    assert payload["disagreements"][0]["effect"] == "Arg10Gln"
    (protein,) = payload["proteins"]
    assert protein["groups"][0]["name"] == "Arg10Gln"


def test_hisd3052_and_a_revertant_through_the_aligner() -> None:
    reference = "GATTACAGGCTTACGT" * 2 + GENE + "CTTAGGACCATTGACG" * 2
    offset = 32

    def read(name: str, deleted: set[int]) -> SequenceRecord:
        sequence = "".join(
            base
            for p, base in enumerate(reference, 1)
            if 5 <= p <= len(reference) - 4 and p - offset not in deleted
        )
        return _read(name, sequence)

    records = {
        "ta1538.ab1": read("TA1538", {28}),
        "rev1.ab1": read("Rev1", {13, 14, 28}),
        "rev2.ab1": read("Rev2", set()),
        "gene.gb": SequenceRecord(
            record_id="gene",
            name="gene",
            description="",
            sequence=reference,
            source_format="genbank",
            qualities=None,
            trace_data=None,
            features=(
                SequenceFeature(
                    name="demo",
                    kind="CDS",
                    strand=1,
                    parts=((GENE_CDS[0] + offset, GENE_CDS[1] + offset),),
                ),
            ),
        ),
    }
    batch = parse_uploads(
        [SequenceUpload(name, b"x") for name in records],
        parse_upload=lambda upload: records[upload.filename],
    )
    prepared = apply_trim_configs(
        batch, default_trim_config=TrimConfig(quality_trim_enabled=False)
    )
    computed = compute_reference_multi_alignment(
        prepared,
        source_filenames=("ta1538.ab1", "rev1.ab1", "rev2.ab1"),
        reference_text=f">gene\n{reference}",
        reference_name="gene",
    )
    payload = build_alignment_viewer_payload(
        grid_from_reference_multi(computed.result),
        alignment_id="x",
        title="t",
        reference_record=records["gene.gb"],
    )
    assert [(d["kind"], d["run"]["text"]) for d in payload["disagreements"]] == [
        ("split", "(CG)₄"),
        ("split", "CCC"),
    ]
    assert payload["frames"]["mode"] == "reads"
    assert [g["name"] for g in payload["proteins"][0]["groups"]] == [
        "Arg10Glyfs*4",
        "Ala6_Ala9delinsGlyHisArg",
        "No change",
    ]
