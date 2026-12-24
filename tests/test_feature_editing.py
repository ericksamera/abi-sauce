"""Adding and editing features: locations, ORFs, CDS checks, undo, GenBank."""

from __future__ import annotations

from dataclasses import replace
from datetime import date
from typing import Any

import pytest

from abi_sauce.export import genbank_file_name, to_genbank
from abi_sauce.feature_editing import (
    DIRECTIONS,
    LocationError,
    check_coding_sequence,
    default_direction,
    edited_feature,
    find_orfs,
    format_location,
    has_feature_changes,
    insert_feature,
    last_feature_change,
    matching_feature,
    parse_location,
    pop_feature_change,
    record_feature_change,
    record_translation_table,
    remove_feature,
    replace_feature,
    shown_geometry,
    stored_dna,
    stored_geometry,
)
from abi_sauce.models import SequenceFeature, SequenceRecord, SequenceUpload
from abi_sauce.orientation import (
    materialize_oriented_record,
    reverse_complement_sequence,
)
from abi_sauce.parsers.sequence_files import parse_sequence_upload
from abi_sauce.sequence_viewer import build_sequence_viewer_payload, feature_dna
from abi_sauce.sequence_viewer_component import parse_edit_request

# ATG + 120 sense codons + TAA: 121 codons before the stop.
_ORF = "ATG" + "GCTGAAAAACTG" * 30 + "TAA"
_FLANK_LEFT = "CCCCCTTTTTCCCCC" * 4  # no ATG, no stop in frame worth finding
_FLANK_RIGHT = "GGGGGCCCCCGGGGG" * 4


def _record(
    sequence: str, *features: SequenceFeature, **changes: Any
) -> SequenceRecord:
    record = SequenceRecord(
        record_id="insert",
        name="insert",
        description="test insert",
        sequence=sequence,
        source_format="fasta",
        features=features,
    )
    return replace(record, **changes) if changes else record


def _read_back(text: str, filename: str = "back.gb") -> SequenceRecord:
    (record,) = parse_sequence_upload(SequenceUpload(filename, text.encode()))
    return record


# ---- locations ----------------------------------------------------------------


def test_locations_are_read_as_typed_with_parts_and_wrappers() -> None:
    assert parse_location("215..1519", length=1520, circular=False) == ((215, 1519),)
    assert parse_location(" 215 - 600 , 701..1519 ", length=1520, circular=False) == (
        (215, 600),
        (701, 1519),
    )
    assert parse_location("1103", length=1520, circular=False) == ((1103, 1103),)
    assert parse_location("complement(join(1..5,7..9))", length=20, circular=False) == (
        (1, 5),
        (7, 9),
    )
    # On a circular sequence a part may run on past the end.
    assert parse_location("1400..100", length=1520, circular=True) == (
        (1400, 1520),
        (1, 100),
    )


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("", "Type a location"),
        ("abc", "is not a location"),
        ("0..5", "outside the sequence"),
        ("1..2000", "outside the sequence"),
        ("1400..100", "give the lower position first"),
    ],
)
def test_unusable_locations_say_why(text: str, message: str) -> None:
    with pytest.raises(LocationError, match=message):
        parse_location(text, length=1520, circular=False)


def test_format_location_round_trips() -> None:
    parts = ((215, 600), (701, 1519), (1600, 1600))
    assert format_location(parts) == "215..600, 701..1519, 1600"
    assert parse_location(format_location(parts), length=2000, circular=False) == parts


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("direction", DIRECTIONS)
@pytest.mark.parametrize(
    "parts", [((10, 20),), ((10, 20), (30, 40)), ((95, 100), (1, 5))]
)
def test_shown_and_stored_geometry_are_inverses(
    reverse: bool, direction: str, parts: tuple[tuple[int, int], ...]
) -> None:
    strand, stored = stored_geometry(
        parts, direction, length=100, reverse=reverse  # type: ignore[arg-type]
    )
    feature = SequenceFeature("x", "misc_feature", strand, stored)
    assert shown_geometry(feature, length=100, reverse=reverse) == (direction, parts)


def test_a_forward_feature_typed_on_the_reverse_complement_is_stored_reverse() -> None:
    # Shown 11..30 on a 2,159 bp sequence shown reverse-complemented.
    strand, parts = stored_geometry(((11, 30),), "forward", length=2159, reverse=True)
    assert (strand, parts) == (-1, ((2129, 2149),))
    sequence = "ACGT" * 539 + "ACG"
    shown = reverse_complement_sequence(sequence)
    assert stored_dna(sequence, strand, parts) == shown[10:30]


def test_reverse_parts_are_stored_in_biological_order() -> None:
    strand, parts = stored_geometry(
        ((10, 20), (30, 40)), "reverse", length=100, reverse=False
    )
    assert (strand, parts) == (-1, ((29, 40), (9, 20)))


def test_default_direction_follows_the_type() -> None:
    assert default_direction("CDS") == "forward"
    assert default_direction("primer_bind") == "forward"
    assert default_direction("variation") == "none"
    assert default_direction("misc_feature") == "none"


# ---- the feature list -------------------------------------------------------------


def test_features_are_inserted_in_position_order_and_edited_in_place() -> None:
    first = SequenceFeature("a", "gene", 1, ((0, 10),))
    third = SequenceFeature("c", "gene", 1, ((50, 60),))
    features, index = insert_feature(
        (first, third), SequenceFeature("b", "gene", 1, ((20, 30),))
    )
    assert index == 1
    assert [feature.name for feature in features] == ["a", "b", "c"]
    features = replace_feature(features, 2, replace(third, name="C"))
    assert [feature.name for feature in features] == ["a", "b", "C"]
    assert [feature.name for feature in remove_feature(features, 0)] == ["b", "C"]
    with pytest.raises(IndexError):
        remove_feature(features, 3)


def test_an_edited_feature_keeps_its_qualifiers_and_drops_a_stale_translation() -> None:
    original = SequenceFeature(
        "lacZ",
        "CDS",
        1,
        ((0, 12),),
        file_translation="MAK",
        qualifiers=(("product", "histidinol dehydrogenase"),),
    )
    renamed = edited_feature(
        original,
        name="  lacZ  gene ",
        kind="CDS",
        strand=1,
        parts=((0, 12),),
        colour=None,
        note=" ",
        translation_table=11,
        codon_start=1,
    )
    assert renamed.name == "lacZ gene"
    assert renamed.note is None
    assert renamed.file_translation == "MAK"
    assert renamed.qualifiers == original.qualifiers
    moved = edited_feature(
        original,
        name="lacZ",
        kind="CDS",
        strand=1,
        parts=((3, 15),),
        colour="#123456",
        note="moved",
        translation_table=11,
        codon_start=1,
    )
    assert moved.file_translation is None
    assert (moved.colour, moved.note) == ("#123456", "moved")
    # A blank name falls back to the type.
    new = edited_feature(
        None,
        name="",
        kind="primer_bind",
        strand=-1,
        parts=((0, 20),),
        colour=None,
        note=None,
        translation_table=1,
        codon_start=1,
    )
    assert new.name == "primer bind"


# ---- coding sequence checks -------------------------------------------------------


def test_a_good_cds_passes_every_check() -> None:
    checks = check_coding_sequence(_ORF, table=11)
    assert [check.ok for check in checks] == [True, True, True]
    assert [check.text for check in checks] == [
        "Starts with ATG",
        "Ends with a stop, TAA",
        "121 codons, no stop inside",
    ]


def test_cds_checks_name_what_is_wrong() -> None:
    texts = [
        check.text
        for check in check_coding_sequence("CTT" + _ORF[3:-3] + "GC", table=11)
        if not check.ok
    ]
    assert texts == [
        "Starts with CTT, not a start codon",
        "365 bp is not a whole number of codons (2 bases over)",
        "No stop at the end: the last codon is CTG",
    ]
    inner_stop = "ATG" + "TGA" + _ORF[6:]
    (stop,) = [
        check for check in check_coding_sequence(inner_stop, table=11) if not check.ok
    ]
    assert (
        stop.text
        == f"Stop codon TGA at codon 2, {len(inner_stop) - 6:,} bp before the end"
    )
    # GTG starts a CDS in the bacterial table; TGA is not a stop in table 4.
    assert check_coding_sequence("GTG" + _ORF[3:], table=11)[0].text == (
        "Starts with GTG, a start codon in table 11"
    )
    assert all(check.ok for check in check_coding_sequence(inner_stop, table=4))


# ---- open reading frames ------------------------------------------------------------


def test_orfs_are_found_on_both_strands_longest_first() -> None:
    sequence = _FLANK_LEFT + _ORF + _FLANK_RIGHT
    (forward,) = find_orfs(sequence, min_codons=100)
    assert (forward.strand, forward.parts, forward.codons) == (
        1,
        ((60, 60 + len(_ORF)),),
        121,
    )
    assert stored_dna(sequence, forward.strand, forward.parts) == _ORF

    flipped = reverse_complement_sequence(sequence)
    (reverse,) = find_orfs(flipped, min_codons=100)
    assert reverse.strand == -1
    assert stored_dna(flipped, reverse.strand, reverse.parts) == _ORF

    short_and_long = (
        _FLANK_LEFT + _ORF + "C" + "ATG" + "GCT" * 110 + "TAG" + _FLANK_RIGHT
    )
    assert [orf.codons for orf in find_orfs(short_and_long, min_codons=100)] == [
        121,
        111,
    ]
    assert find_orfs(sequence, min_codons=122) == ()


def test_alternative_starts_extend_an_orf_upstream() -> None:
    sequence = _FLANK_LEFT + "GTG" + "GCT" * 5 + _ORF + _FLANK_RIGHT
    assert find_orfs(sequence, min_codons=100)[0].codons == 121
    (longer,) = find_orfs(sequence, min_codons=100, starts=("ATG", "GTG", "TTG"))
    assert (longer.codons, longer.start_codon) == (127, "GTG")


def test_an_orf_across_the_origin_of_a_circular_sequence() -> None:
    sequence = _FLANK_LEFT + _ORF + _FLANK_RIGHT
    turned = sequence[200:] + sequence[:200]  # the ORF now runs across the origin
    assert find_orfs(turned, min_codons=100) == ()
    (orf,) = find_orfs(turned, min_codons=100, circular=True)
    assert len(orf.parts) == 2
    assert stored_dna(turned, 1, orf.parts) == _ORF

    flipped = reverse_complement_sequence(turned)
    (orf,) = find_orfs(flipped, min_codons=100, circular=True)
    assert orf.strand == -1 and len(orf.parts) == 2
    assert stored_dna(flipped, -1, orf.parts) == _ORF


def test_an_orf_already_annotated_is_recognised() -> None:
    sequence = _FLANK_LEFT + _ORF + _FLANK_RIGHT
    (orf,) = find_orfs(sequence, min_codons=100)
    cds = SequenceFeature("lacZ", "CDS", 1, orf.parts, translation_table=4)
    assert matching_feature((cds,), orf) is cds
    assert matching_feature((replace(cds, strand=-1),), orf) is None
    assert record_translation_table(_record(sequence, cds)) == 4
    assert record_translation_table(_record(sequence)) == 11


# ---- undo -----------------------------------------------------------------------------


def test_undo_history_is_per_record_and_tied_to_its_bases() -> None:
    state: dict[str, object] = {}
    before = _record("ACGT" * 10)
    after = replace(before, features=(SequenceFeature("a", "gene", 1, ((0, 4),)),))
    assert not has_feature_changes(state, before, "insert.fasta")

    record_feature_change(
        state, record_name="insert.fasta", label="Added a", before=before
    )
    change = last_feature_change(state, after, "insert.fasta")
    assert change is not None and change.label == "Added a" and change.features == ()
    assert last_feature_change(state, after, "other.fasta") is None
    # Different bases under the same name (a file loaded again): nothing to undo.
    assert (
        last_feature_change(state, replace(after, sequence="TTTT"), "insert.fasta")
        is None
    )

    popped = pop_feature_change(state, after, "insert.fasta")
    assert popped == change
    assert not has_feature_changes(state, before, "insert.fasta")


# ---- GenBank --------------------------------------------------------------------------


def _annotated_record(**changes: Any) -> SequenceRecord:
    sequence = _FLANK_LEFT + _ORF + _FLANK_RIGHT
    return _record(
        sequence,
        SequenceFeature("lacZ-F", "primer_bind", 1, ((10, 30),), colour="#f59e0b"),
        SequenceFeature(
            "lacZ", "CDS", 1, ((60, 60 + len(_ORF)),), translation_table=11
        ),
        SequenceFeature(
            "site", "variation", 0, ((100, 108),), note="frameshift: -1 in CGCGCGCG"
        ),
        SequenceFeature(
            "split",
            "misc_feature",
            -1,
            ((450, 470), (420, 440)),
            qualifiers=(("gene", "abc"), ("pseudo", "")),
        ),
        **changes,
    )


def test_genbank_writes_directions_colours_notes_and_qualifiers() -> None:
    text = to_genbank(_annotated_record(), today=date(2026, 12, 10))

    assert text.startswith("LOCUS       insert")
    assert "10-DEC-2026" in text
    assert "     primer_bind     11..30\n" in text
    assert '/ApEinfo_fwdcolor="#f59e0b"' in text
    assert "/transl_table=11" in text
    assert '/note="frameshift: -1 in CGCGCGCG"' in text
    assert '/note="no direction"' in text
    assert "complement(join(421..440,451..470))" in text
    assert "/pseudo\n" in text
    assert '/gene="abc"' in text


def test_genbank_reads_back_as_written() -> None:
    record = _annotated_record(topology="circular")
    back = _read_back(to_genbank(record))

    assert back.sequence == record.sequence
    assert back.topology == "circular"
    # Colours are written out, so they come back as the feature's own.
    from abi_sauce.sequence_viewer import feature_colour

    assert back.features == tuple(
        replace(feature, colour=feature_colour(feature)) for feature in record.features
    )
    assert back.features[2].strand == 0


def test_genbank_of_a_record_shown_reversed_is_written_as_shown() -> None:
    record = _annotated_record(orientation="reverse_complement")
    back = _read_back(to_genbank(record))
    length = len(record.sequence)

    assert back.sequence == reverse_complement_sequence(record.sequence)
    primer = back.features[0]
    assert (primer.strand, primer.parts) == (-1, ((length - 30, length - 10),))
    assert feature_dna(back, primer) == feature_dna(record, record.features[0])
    assert back.features[2].strand == 0


def test_a_renamed_feature_keeps_its_file_qualifiers_and_ape_label() -> None:
    feature = SequenceFeature(
        "new name",
        "gene",
        1,
        ((0, 10),),
        qualifiers=(("gene", "old"), ("ApEinfo_label", "old")),
    )
    text = to_genbank(_record("ACGT" * 10, feature))
    assert '/label="new name"' in text and '/gene="old"' in text
    assert '/ApEinfo_label="new name"' in text
    # A name the file's own qualifiers give needs no /label.
    plain = SequenceFeature("old", "gene", 1, ((0, 10),), qualifiers=(("gene", "old"),))
    assert "/label" not in to_genbank(_record("ACGT" * 10, plain))


def test_genbank_file_names() -> None:
    assert genbank_file_name("lacZ_region.fasta") == "lacZ_region.gb"
    assert genbank_file_name("plasmids.gb › pUC19") == "plasmids_pUC19.gb"
    assert genbank_file_name("odd name") == "odd_name.gb"


def test_parser_reads_no_direction_and_notes() -> None:
    text = """LOCUS       x                         30 bp    DNA     linear   UNK 01-JAN-1980
FEATURES             Location/Qualifiers
     variation       5..12
                     /label="site"
                     /note="No Direction"
                     /note="the allele"
                     /note="second note"
     misc_feature    complement(13..20)
                     /note="no direction"
ORIGIN
        1 atgaaacccg ggttttaaat gaaacccggg
//
"""
    site, reverse = _read_back(text).features
    assert (site.strand, site.note) == (0, "the allele")
    assert site.qualifiers == (("note", "second note"),)
    # complement() wins: a reverse feature stays reverse.
    assert (reverse.strand, reverse.note) == (-1, None)


# ---- viewer payload and orientation -----------------------------------------------------


def test_undirected_features_read_forward_and_mirror_with_the_record() -> None:
    record = _record("AACCGGTTAC", SequenceFeature("box", "region", 0, ((2, 6),)))
    assert feature_dna(record, record.features[0]) == "CCGG"
    flipped = materialize_oriented_record(
        replace(record, orientation="reverse_complement")
    )
    assert flipped.features[0].strand == 0
    assert flipped.features[0].parts == ((4, 8),)
    assert flipped.sequence[4:8] == "CCGG"


def test_payload_carries_notes_and_changes_its_features_key_on_edit() -> None:
    record = _record(
        "ACGT" * 10, SequenceFeature("a", "variation", 0, ((0, 4),), note="allele")
    )
    payload = build_sequence_viewer_payload(record, record_name="insert.fasta")
    (feature,) = payload["features"]
    assert (feature["strand"], feature["note"]) == (0, "allele")
    renamed = replace(record, features=(replace(record.features[0], name="b"),))
    assert (
        build_sequence_viewer_payload(renamed, record_name="insert.fasta")[
            "features_key"
        ]
        != payload["features_key"]
    )


@pytest.mark.parametrize(
    ("value", "expected"),
    [
        (
            {"action": "add", "start": 5, "end": 9, "nonce": 1},
            {"action": "add", "start": 5, "end": 9},
        ),
        ({"action": "edit", "id": 2}, {"action": "edit", "id": 2}),
        (
            {"action": "add", "start": 5, "end": 9, "direction": "reverse"},
            {"action": "add", "start": 5, "end": 9, "direction": "reverse"},
        ),
        ({"action": "add", "start": 5, "end": 9, "direction": "up"}, None),
        (
            {"action": "add", "matches": [[5, 9, "forward"], [20, 24, "none"]]},
            {"action": "add", "matches": [(5, 9, "forward"), (20, 24, "none")]},
        ),
        ({"action": "add", "matches": []}, None),
        ({"action": "add", "matches": [[5, 9]]}, None),
        ({"action": "add", "matches": [[9, 5, "forward"]]}, None),
        ({"action": "add", "matches": [[5, 9, "sideways"]]}, None),
        ({"action": "add", "matches": [[5, 9, "forward"]] * 201}, None),
        ({"action": "delete", "id": 0}, {"action": "delete", "ids": [0]}),
        ({"action": "delete", "ids": [3, 1, 3]}, {"action": "delete", "ids": [1, 3]}),
        ({"action": "delete", "ids": []}, None),
        ({"action": "delete", "ids": [1, True]}, None),
        ({"action": "delete", "ids": 2}, None),
        ({"action": "add", "start": 9, "end": 5}, None),
        ({"action": "add", "start": True, "end": 5}, None),
        ({"action": "edit", "id": -1}, None),
        ({"action": "rename", "id": 1}, None),
        ("add", None),
        (None, None),
    ],
)
def test_edit_requests_from_the_viewer_are_checked(
    value: object, expected: dict[str, object] | None
) -> None:
    assert parse_edit_request(value) == expected
