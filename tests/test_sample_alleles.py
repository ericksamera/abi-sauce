"""Alleles by sample: reads that share a sample name, read together per site."""

from __future__ import annotations

import random
from collections.abc import Sequence
from typing import Any

from abi_sauce.alignment_viewer import (
    AlignmentGridRow,
    build_alignment_viewer_payload,
    grid_from_reference_multi,
    group_rows_by_sample,
)
from abi_sauce.models import SequenceFeature, SequenceRecord, SequenceUpload
from abi_sauce.services.batch_parse import parse_uploads
from abi_sauce.services.batch_trim import apply_trim_configs
from abi_sauce.services.reference_alignment import compute_reference_multi_alignment
from abi_sauce.trimming import TrimConfig
from tests.test_alignment_viewer import (
    _CDS,
    _REFERENCE,
    _grid,
    _read,
    _reference_record,
)

# _REFERENCE is GGG ATG GCC AAA TAA GGG TTT; _CDS covers ATG GCC AAA TAA
# (columns 3..14), so codon 2 (GCC, Ala) sits on columns 6..8.


def _row(
    name: str,
    bases: str,
    *,
    source: str | None = None,
    strand: str = "forward",
    qualities: Sequence[int | None] | None = None,
) -> AlignmentGridRow:
    if qualities is None:
        qualities = [None if base in " -" else 40 for base in bases]
    return AlignmentGridRow(
        name=name,
        source_filename=source or f"{name}.ab1",
        strand=strand,
        bases=bases,
        qualities=tuple(qualities),
        query_indices=tuple(None for _ in bases),
    )


def _with(changes: dict[int, str]) -> str:
    bases = list(_REFERENCE)
    for column, base in changes.items():
        bases[column] = base
    return "".join(bases)


def _payload(
    *rows: AlignmentGridRow,
    consensus: str = _REFERENCE,
    reference: str | None = _REFERENCE,
    features: tuple[SequenceFeature, ...] = (_CDS,),
) -> dict[str, Any]:
    grid = _grid(reference, consensus, *rows)
    return build_alignment_viewer_payload(
        grid,
        alignment_id="a1",
        title="test",
        reference_record=(
            _reference_record(*features) if reference is not None else None
        ),
    )


def _site_at(payload: dict[str, Any], column: int) -> dict[str, Any]:
    (site,) = [
        site for site in payload["sites"] if site["start"] <= column <= site["end"]
    ]
    return site


def _by_sample(payload: dict[str, Any], site: dict[str, Any]) -> dict[str, Any]:
    return {
        sample["name"]: allele
        for sample, allele in zip(payload["samples"], site["alleles"], strict=True)
    }


def test_reads_that_share_a_sample_name_are_one_sample() -> None:
    rows = [
        _row("CL3", _REFERENCE, source="A4_CL3_F.ab1"),
        _row("CL4", _REFERENCE),
        _row("CL3", _REFERENCE, source="A5_CL3_R.ab1", strand="reverse_complement"),
        _row(" ", _REFERENCE, source="unnamed.ab1"),
    ]
    groups = group_rows_by_sample(rows)
    assert [(group.name, group.rows) for group in groups] == [
        ("CL3", (0, 2)),
        ("CL4", (1,)),
        ("unnamed.ab1", (3,)),
    ]


def test_changes_in_one_codon_read_as_one_allele_per_sample() -> None:
    # Like lacY46 revertants: neighbouring changes in one codon, one sample each.
    ser = _with({6: "T"})  # GCC -> TCC
    val = _with({7: "T"})  # GCC -> GTC
    phe = _with({6: "T", 7: "T"})  # GCC -> TTC
    payload = _payload(
        _row("S1", ser),
        _row("S2", val),
        _row("S3", phe),
        _row("WT", _REFERENCE),
        consensus=_with({6: "N", 7: "N"}),
    )
    assert len(payload["disagreements"]) == 2
    site = _site_at(payload, 6)
    assert (site["start"], site["end"]) == (6, 8)
    assert site["disagreements"] == [0, 1]
    assert (site["feature"], site["codons"]) == ("demo", [2])
    assert site["reference"] == {
        "bases": "GCC",
        "codon": "GCC",
        "aa": "Ala",
        "change": None,
    }
    assert site["varies"] is True
    alleles = _by_sample(payload, site)
    assert {
        name: (allele["state"], allele["codon"], allele["aa"], allele["change"])
        for name, allele in alleles.items()
    } == {
        "S1": ("differs", "TCC", "Ser", "Ala2Ser"),
        "S2": ("differs", "GTC", "Val", "Ala2Val"),
        "S3": ("differs", "TTC", "Phe", "Ala2Phe"),
        "WT": ("same", "GCC", "Ala", None),
    }


def test_both_strands_conflicts_partial_reads_and_missing_reads() -> None:
    ser = _with({6: "T"})
    low = [None if base in " -" else 40 for base in ser]
    low[6] = 12
    payload = _payload(
        _row("both", ser, source="both_F.ab1"),
        _row("both", ser, source="both_R.ab1", strand="reverse_complement"),
        _row("mixed", ser, source="mixed_F.ab1", qualities=[40] * len(ser)),
        _row("mixed", _REFERENCE, source="mixed_R.ab1", qualities=[30] * len(ser)),
        _row("weak", ser, qualities=low),
        _row("short", "GGGATGGC" + " " * 13),  # stops inside codon 2
        _row("away", " " * 15 + _REFERENCE[15:]),  # starts after the CDS
        consensus=_with({6: "T"}),
    )
    alleles = _by_sample(payload, _site_at(payload, 6))
    assert alleles["both"]["state"] == "differs"
    assert alleles["both"]["strands"] == ["forward", "reverse_complement"]
    assert alleles["both"]["q"] == 40

    mixed = alleles["mixed"]
    assert mixed["state"] == "conflict"
    assert mixed["bases"] == "TCC"  # the better-quality read first
    assert [read[1:] for read in mixed["reads"]] == [["TCC", 40], ["GCC", 30]]

    assert (alleles["weak"]["state"], alleles["weak"]["q"]) == ("differs", 12)
    assert (alleles["short"]["state"], alleles["short"]["bases"]) == (
        "partial",
        "GC?",
    )
    assert alleles["short"]["codon"] is None
    assert (alleles["away"]["state"], alleles["away"]["reads"]) == ("none", [])


def test_a_reverse_strand_feature_shows_codons_on_its_own_strand() -> None:
    # TTT GGG at 16..21 read backwards is AAA CCC (Lys Pro).
    reverse = SequenceFeature(name="rev", kind="CDS", strand=-1, parts=((15, 21),))
    changed = _with({19: "A"})  # codon 1: AAA -> ATA (Ile)
    payload = _payload(
        _row("a", changed),
        _row("b", _REFERENCE),
        consensus=_with({19: "N"}),
        features=(reverse,),
    )
    site = _site_at(payload, 19)
    assert (site["start"], site["end"], site["codons"]) == (18, 20, [1])
    assert site["reference"]["codon"] == "AAA"
    alleles = _by_sample(payload, site)
    assert (alleles["a"]["codon"], alleles["a"]["aa"], alleles["a"]["change"]) == (
        "ATA",
        "Ile",
        "Lys1Ile",
    )


def test_an_indel_in_a_codon_keeps_its_gap_and_names_the_protein() -> None:
    deleted = _with({7: "-"})  # GCC -> G-C
    payload = _payload(
        _row("del", deleted),
        _row("del", deleted, source="del_R.ab1", strand="reverse_complement"),
        _row("wt", _REFERENCE),
        _row("wt", _REFERENCE, source="wt_R.ab1", strand="reverse_complement"),
        consensus=_with({7: "N"}),
    )
    site = _site_at(payload, 7)
    alleles = _by_sample(payload, site)
    assert alleles["del"]["codon"] == "G-C"
    assert alleles["del"]["aa"] is None
    assert alleles["del"]["change"] == "frameshift (−1)"
    # The whole protein, from the viewer's own effect for these reads.
    assert alleles["del"]["outcome"] == payload["disagreements"][0]["effect"]
    assert alleles["wt"]["state"] == "same"
    assert "outcome" not in alleles["wt"]


def test_without_a_reference_alleles_are_calls_and_sites_follow_conflicts() -> None:
    a = "ACGTACGTAC"
    b = "ACGTTCGTAC"
    payload = _payload(
        _row("a", a), _row("b", b), consensus="ACGTNCGTAC", reference=None
    )
    site = _site_at(payload, 4)
    assert site["reference"] is None and site["codons"] == []
    alleles = _by_sample(payload, site)
    assert (alleles["a"]["state"], alleles["a"]["bases"]) == ("call", "A")
    assert (alleles["b"]["state"], alleles["b"]["bases"]) == ("call", "T")
    assert site["varies"] is True


def test_a_site_where_every_sample_differs_alike_does_not_vary() -> None:
    shared = _with({1: "T"})  # outside the CDS, in every sample
    payload = _payload(
        _row("a", shared), _row("b", shared), _row("c", shared), consensus=shared
    )
    site = _site_at(payload, 1)
    assert site["feature"] is None
    assert {allele["state"] for allele in site["alleles"]} == {"differs"}
    assert site["varies"] is False


def test_samples_from_a_real_alignment_read_forward_and_reverse_together() -> None:
    rng = random.Random(7)
    reference = "".join(rng.choice("ACGT") for _ in range(160))
    swap = {"A": "C", "C": "A", "G": "T", "T": "G"}
    variant = list(reference)
    variant[80] = swap[variant[80]]
    variant_text = "".join(variant)
    complement = {"A": "T", "C": "G", "G": "C", "T": "A"}

    def reverse(text: str) -> str:
        return "".join(complement[base] for base in reversed(text))

    records: dict[str, SequenceRecord] = {
        "A1_CL2_F.ab1": _read("CL2", variant_text[20:140]),
        "A2_CL2_R.ab1": _read("CL2", reverse(variant_text[30:150])),
        "A3_CL3_F.ab1": _read("CL3", reference[10:130]),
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
    prepared = apply_trim_configs(
        batch, default_trim_config=TrimConfig(quality_trim_enabled=False)
    )
    computed = compute_reference_multi_alignment(
        prepared,
        source_filenames=["A1_CL2_F.ab1", "A2_CL2_R.ab1", "A3_CL3_F.ab1"],
        reference_text=f">ref\n{reference}",
    )
    grid = grid_from_reference_multi(computed.result)
    payload = build_alignment_viewer_payload(grid, alignment_id="a", title="t")
    assert [(sample["name"], len(sample["rows"])) for sample in payload["samples"]] == [
        ("CL2", 2),
        ("CL3", 1),
    ]
    column = grid.reference_positions().index(81)
    alleles = _by_sample(payload, _site_at(payload, column))
    assert alleles["CL2"]["state"] == "differs"
    assert alleles["CL2"]["bases"] == variant_text[80]
    assert alleles["CL2"]["strands"] == ["forward", "reverse_complement"]
    assert (alleles["CL3"]["state"], alleles["CL3"]["bases"]) == (
        "same",
        reference[80],
    )


# ---- protein by sample --------------------------------------------------------------


def _gene_samples_payload(*rows: AlignmentGridRow) -> dict[str, Any]:
    from tests.test_alignment_viewer import GENE, _gene_record, _grid

    consensus = rows[0].bases  # the pooled consensus doesn't matter here
    return build_alignment_viewer_payload(
        _grid(GENE, consensus, *rows),
        alignment_id="g",
        title="gene",
        reference_record=_gene_record(),
    )


def test_samples_are_grouped_by_the_protein_each_makes() -> None:
    from tests.test_alignment_viewer import GENE, _with

    # The frameshift allele (−C at 28), its revertants (−CG at 13–14 as well: in frame),
    # and the wild type. PA1538 has a forward and a reverse read.
    parent, revertant = _with({28}), _with({13, 14, 28})
    payload = _gene_samples_payload(
        _row("PA1538", parent, source="PA1538_F.ab1"),
        _row("PA1538", parent, source="PA1538_R.ab1", strand="reverse_complement"),
        _row("CL8", revertant),
        _row("CL10", revertant),
        _row("WT", GENE),
    )
    assert [sample["name"] for sample in payload["samples"]] == [
        "PA1538",
        "CL8",
        "CL10",
        "WT",
    ]
    (protein,) = payload["sample_proteins"]
    assert protein["changed"] is True and protein["name"] == "demo"
    assert [
        (group["samples"], group["name"], group["status"], group["length"])
        for group in protein["groups"]
    ] == [
        ([0], "Arg10Glyfs*4", "frameshift", 12),
        ([1, 2], "Ala6_Ala9delinsGlyHisArg", "in_frame", 32),
        ([3], "No change", "same", 33),
    ]
    assert "rows" not in protein["groups"][0]

    # Each indel is named with the other one that keeps the frame.
    cg_site = _site_at(payload, 12)
    c_site = _site_at(payload, 27)
    cg = _by_sample(payload, cg_site)
    c = _by_sample(payload, c_site)
    assert cg["CL8"]["change"] == "−2 · in frame with 28"
    assert c["CL8"]["change"] == "−1 · in frame with 13–14"
    assert c["PA1538"]["change"] == "frameshift (−1)"
    assert cg["PA1538"]["state"] == "same"
    # A differing sample's outcome is the protein that sample makes.
    assert c["CL8"]["outcome"] == "Ala6_Ala9delinsGlyHisArg"
    assert c["PA1538"]["outcome"] == "Arg10Glyfs*4"
    assert "outcome" not in c["WT"]

    # Every codon of every sample, in-frame ones too, for the protein rows.
    (frames,) = payload["sample_frames"]
    em8 = frames["samples"][1]["codons"]
    assert [codon[3] for codon in em8[:10]] == list("MELPRGHRRQ")
    assert [codon[2] for codon in em8[3:9]] == ["s", "s", "c", "c", "c", "i"]
    assert frames["samples"][0]["after"] is not None  # after PA1538's stop
    assert frames["samples"][3]["codons"][0] == [2, 4, "i", "M"]


def test_a_samples_reads_are_read_together_the_better_call_winning() -> None:
    from tests.test_alignment_viewer import GENE

    # Forward read: a Q12 miscall in codon 2 (GAA -> GTA, Glu -> Val); the
    # reverse read has the reference base at Q40.
    miscalled = GENE[:6] + "T" + GENE[7:]
    low = [None if base in " -" else 40 for base in miscalled]
    low[6] = 12
    payload = _gene_samples_payload(
        _row("S1", miscalled, source="S1_F.ab1", qualities=low),
        _row("S1", GENE, source="S1_R.ab1", strand="reverse_complement"),
        _row("S2", GENE),
    )
    (protein,) = payload["sample_proteins"]
    assert protein["changed"] is False
    assert [(group["samples"], group["status"]) for group in protein["groups"]] == [
        ([0, 1], "same")
    ]
    # The allele table still shows that S1's reads disagree there.
    alleles = _by_sample(payload, _site_at(payload, 6))
    assert alleles["S1"]["state"] == "conflict"


def test_a_protein_change_names_what_caused_it() -> None:
    from tests.test_alignment_viewer import GENE, _with

    # S1: A→T at 7 in codon 2 (GAA → GTA, Glu → Val) in both reads; FS: −C at
    # 28; WT: the reference.
    missense = GENE[:6] + "T" + GENE[7:]
    silent = GENE[:7] + "G" + GENE[8:]  # GAA → GAG: still Glu
    payload = _gene_samples_payload(
        _row("S1", missense, source="S1_F.ab1"),
        _row("S1", missense, source="S1_R.ab1", strand="reverse_complement"),
        _row("FS", _with({28})),
        _row("WT", GENE),
        _row("SYN", silent),
    )
    (protein,) = payload["sample_proteins"]
    causes = {group["name"]: group["causes"] for group in protein["groups"]}
    assert causes["Glu2Val"] == ["A→T at 7"]
    assert causes["Arg10Glyfs*4"] == ["deletion at 28"]
    assert causes["No change"] == []
    assert causes["Synonymous"] == ["A→G at 8"]
