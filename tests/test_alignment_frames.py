from __future__ import annotations

from abi_sauce.alignment_frames import (
    CodingFeature,
    coding_features,
    translate_in_frame,
)
from abi_sauce.models import SequenceFeature, SequenceRecord

# A short gene built around the hisD3052 site of S. Typhimurium hisD:
# ATG + hisD 1,085-1,180 + TAA. Position p of hisD is position p - 1,079 here,
# so the CCC run (hisD 1,107-1,109) is 28-30 and (CG)4 (1,092-1,099) is 13-20.
_BODY = (
    "GAACTGCCGCGCGCGGACACCGCCCGGCAGGCCCTGAGCGCCAGTCGTCTGATTGTGACCAAAG"
    "ATTTAGCGCAGTGCGTCGCCATCTCTAATCAG"
)
GENE = "GG" + "ATG" + _BODY + "TAA" + "GGTT"
_CDS = (2, 2 + 3 + len(_BODY) + 3)


def _gene(strand: int = 1, sequence: str = GENE, parts=(_CDS,)) -> CodingFeature:
    record = SequenceRecord(
        record_id="gene",
        name="gene",
        description="",
        sequence=sequence,
        source_format="genbank",
        qualities=None,
        trace_data=None,
        features=(
            SequenceFeature(name="demo", kind="CDS", strand=strand, parts=parts),
        ),
    )
    (item,) = coding_features(record)
    return item


def _sequence(*, deleted=(), substituted=None, first=1, last=None) -> str:
    last = len(GENE) if last is None else last
    substituted = substituted or {}
    return "".join(
        (
            " "
            if not first <= p <= last
            else "-" if p in deleted else substituted.get(p, GENE[p - 1])
        )
        for p in range(1, len(GENE) + 1)
    )


_COLUMNS = {p: p - 1 for p in range(1, len(GENE) + 1)}


def _frame(sequence: str, item: CodingFeature | None = None):
    frame = translate_in_frame(
        sequence, item or _gene(), reference=GENE, column_of=_COLUMNS
    )
    assert frame is not None
    return frame


def test_the_gene_translates() -> None:
    item = _gene()
    assert item.protein == "MELPRADTARQALSASRLIVTKDLAQCVAISNQ*"
    assert item.reference_length == 33


def test_hisd3052_reads_out_of_frame_to_a_new_stop() -> None:
    frame = _frame(_sequence(deleted={28}))
    outcome = frame.outcome
    assert outcome.name == "Arg10Glyfs*4"
    assert outcome.status == "frameshift"
    assert (outcome.length, outcome.reference_length) == (12, 33)
    assert outcome.detail == "out of frame after Ala9, stop at codon 13"
    assert outcome.indels == ((27, 27),)
    assert frame.changed
    shifted = [
        (c.first, c.last, c.aa, c.state) for c in frame.codons if c.state != "in"
    ]
    # Ala9 keeps its amino acid but spans the gap; then G R P and the stop.
    assert shifted == [
        (26, 29, "A", "shift"),
        (30, 32, "G", "changed"),
        (33, 35, "R", "changed"),
        (36, 38, "P", "changed"),
        (39, 41, "*", "stop"),
    ]
    assert frame.after == (42, 103)


def test_a_miscall_away_from_the_indels_is_named_on_its_own() -> None:
    # Glu2Lys (GAA -> AAA) and Ala25Thr (GCG -> ACG) on either side of the
    # revertant's indels, and Glu2Lys before hisD3052's frameshift.
    revertant = _frame(
        _sequence(deleted={13, 14, 28}, substituted={6: "A", 75: "A"})
    ).outcome
    assert revertant.name == "Glu2Lys, Ala6_Ala9delinsGlyHisArg, Ala25Thr"
    assert revertant.detail == "the indels cancel out: back in frame from Arg10"
    shifted = _frame(_sequence(deleted={28}, substituted={6: "A"})).outcome
    assert shifted.name == "Glu2Lys, Arg10Glyfs*4"
    assert shifted.detail == "out of frame after Ala9, stop at codon 13"


def test_a_cg_deletion_upstream_puts_the_frame_back() -> None:
    frame = _frame(_sequence(deleted={13, 14, 28}))
    outcome = frame.outcome
    assert outcome.name == "Ala6_Ala9delinsGlyHisArg"
    assert outcome.status == "in_frame"
    assert outcome.length == 32
    assert outcome.detail == "the indels cancel out: back in frame from Arg10"
    assert outcome.indels == ((12, 13), (27, 27))
    # One codon short, but it still reaches the end of the gene.
    assert outcome.complete
    assert frame.changed and frame.after is None


def test_substitutions_and_in_frame_deletions() -> None:
    nonsense = _frame(_sequence(substituted={33: "T"}))
    assert (nonsense.outcome.name, nonsense.outcome.length) == ("Gln11*", 10)
    assert nonsense.changed and nonsense.after == (35, 103)

    missense = _frame(_sequence(substituted={31: "A"}))
    assert (missense.outcome.name, missense.outcome.status) == ("Arg10Gln", "missense")
    assert not missense.changed

    synonymous = _frame(_sequence(substituted={29: "A"}))
    assert synonymous.outcome.status == "synonymous"

    deletion = _frame(_sequence(deleted={21, 22, 23}))
    assert (deletion.outcome.name, deletion.outcome.detail) == ("Asp7del", "in frame")
    assert not deletion.changed

    same = _frame(_sequence())
    assert (same.outcome.name, same.outcome.complete) == ("No change", True)


def test_an_insertion_column_inside_the_feature() -> None:
    # Three extra bases after position 20 (between codons Ala6 and Asp7).
    reference = GENE[:20] + "---" + GENE[20:]
    columns = {p: p - 1 if p <= 20 else p + 2 for p in range(1, len(GENE) + 1)}
    sequence = GENE[:20] + "GGC" + GENE[20:]
    frame = translate_in_frame(
        sequence, _gene(), reference=reference, column_of=columns
    )
    assert frame is not None
    assert frame.outcome.name == "Ala6_Asp7insGly"
    assert frame.outcome.length == 34


def test_a_read_covering_part_of_the_gene() -> None:
    frame = _frame(_sequence(deleted={28}, first=17, last=60))
    outcome = frame.outcome
    # Translation starts at the first whole codon it covers: codon 6 (17-19).
    assert outcome.first_codon == 6
    assert outcome.name == "Arg10Glyfs*4"
    assert not outcome.complete


def test_a_reverse_strand_gene_reads_the_complement() -> None:
    complement = {"A": "T", "C": "G", "G": "C", "T": "A"}
    reverse = "".join(complement[base] for base in reversed(GENE))
    length = len(GENE)
    item = _gene(
        strand=-1, sequence=reverse, parts=((length - _CDS[1], length - _CDS[0]),)
    )
    assert item.protein == "MELPRADTARQALSASRLIVTKDLAQCVAISNQ*"
    # hisD3052's C at 28 is position length - 27 on the reverse sequence.
    deleted = length - 27
    sequence = "".join(
        "-" if p == deleted else reverse[p - 1] for p in range(1, length + 1)
    )
    frame = translate_in_frame(
        sequence,
        item,
        reference=reverse,
        column_of={p: p - 1 for p in range(1, length + 1)},
    )
    assert frame is not None
    assert frame.outcome.name == "Arg10Glyfs*4"
