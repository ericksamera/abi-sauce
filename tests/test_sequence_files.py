from __future__ import annotations

from dataclasses import replace

import pytest

from abi_sauce.exceptions import SequenceFileParseError
from abi_sauce.models import SequenceRecord, SequenceUpload, TraceData, is_sequence_only
from abi_sauce.parsers.sequence_files import parse_sequence_upload
from abi_sauce.sequence_viewer import (
    build_sequence_viewer_payload,
    feature_dna,
    feature_selection_for,
    features_button_label,
    features_dialog_title,
    format_sequence_label,
    parse_feature_request,
    request_feature_selection,
    translate_feature,
)
from abi_sauce.services.batch_parse import parse_uploads
from abi_sauce.services.batch_trim import apply_trim_config
from abi_sauce.trimming import TrimConfig

# ATG GCC AAA TAA on the forward strand at 11..22, and the reverse complement of
# ATG AAA CCC GGG TAG at 31..45 split in two parts (41..45 then 31..40).
_GENBANK = """LOCUS       TESTPLASMID               60 bp    DNA     circular SYN 01-JAN-2026
DEFINITION  synthetic test plasmid.
FEATURES             Location/Qualifiers
     source          1..60
     promoter        1..8
                     /label="P test"
                     /ApEinfo_fwdcolor="#31849b"
     CDS             11..22
                     /gene="fwd"
                     /translation="MAK"
     CDS             complement(join(31..40,41..45))
                     /label="rev\\gene"
                     /codon_start=1
     misc_feature    50..55
                     /note="unnamed"
                     /color="url(javascript:1)"
ORIGIN
        1 cccccccccc atggccaaat aacccccccc ctacccgggt ttcatccccc cccccccccc
//
"""


def _genbank_record() -> SequenceRecord:
    (record,) = parse_sequence_upload(SequenceUpload("test.gb", _GENBANK.encode()))
    return record


def test_parse_genbank_reads_sequence_topology_and_features() -> None:
    record = _genbank_record()

    assert record.name == "TESTPLASMID"
    assert record.source_format == "genbank"
    assert record.topology == "circular"
    assert len(record.sequence) == 60
    assert record.trace_data is None and record.qualities is None
    assert is_sequence_only(record)
    assert [(f.name, f.kind, f.strand, f.parts) for f in record.features] == [
        ("P test", "promoter", 1, ((0, 8),)),
        ("fwd CDS", "CDS", 1, ((10, 22),)),
        ("rev gene", "CDS", -1, ((40, 45), (30, 40))),
        ("misc feature", "misc_feature", 1, ((49, 55),)),
    ]
    assert record.features[0].colour == "#31849b"
    # A colour qualifier that is not a plain colour is dropped.
    assert record.features[3].colour is None
    assert record.features[1].file_translation == "MAK"


def test_feature_dna_and_translation_follow_strand_and_parts() -> None:
    record = _genbank_record()
    forward, reverse = record.features[1], record.features[2]

    assert feature_dna(record, forward) == "ATGGCCAAATAA"
    assert feature_dna(record, reverse) == "ATGAAACCCGGGTAG"
    assert translate_feature(record, forward) == {
        "protein": "MAK*",
        "codon_start": 1,
        "amino_acids": 3,
        "note": "Matches the translation in the file",
        "tone": "ok",
    }
    translated = translate_feature(record, reverse)
    assert translated is not None
    assert translated["protein"] == "MKPG*"
    assert translated["note"] is None
    assert translate_feature(record, record.features[0]) is None


def test_translation_notes_flag_early_and_missing_stops() -> None:
    record = _genbank_record()
    forward = record.features[1]

    longer = replace(forward, parts=((10, 25),), file_translation=None)
    early = translate_feature(record, longer)
    assert early is not None
    assert early["note"] == "Stop codon 3 bp before the annotated end"
    assert early["tone"] == "warning"
    assert early["amino_acids"] == 3

    shorter = replace(forward, parts=((10, 19),), file_translation=None)
    missing = translate_feature(record, shorter)
    assert missing is not None
    assert (missing["note"], missing["tone"]) == (
        "No stop codon at the annotated end",
        "info",
    )

    wrong = translate_feature(record, replace(forward, file_translation="MAR"))
    assert wrong is not None
    assert wrong["tone"] == "warning"


def test_sequence_viewer_payload_forward_and_reverse_complement() -> None:
    record = _genbank_record()

    payload = build_sequence_viewer_payload(record, record_name="test.gb")
    assert payload["topology"] == "circular"
    assert payload["format"] == "GenBank"
    assert payload["sequence"] == record.sequence
    reverse_feature = payload["features"][2]
    assert reverse_feature["parts"] == [[41, 45], [31, 40]]
    assert (reverse_feature["start"], reverse_feature["end"]) == (31, 45)
    assert reverse_feature["strand"] == -1
    assert reverse_feature["length"] == 15

    flipped = build_sequence_viewer_payload(
        replace(record, orientation="reverse_complement"),
        record_name="test.gb",
    )
    assert flipped["sequence"][15:30] == "ATGAAACCCGGGTAG"
    flipped_feature = flipped["features"][2]
    # Mirrored onto the shown strand, where it now reads left to right.
    assert flipped_feature["parts"] == [[16, 20], [21, 30]]
    assert flipped_feature["strand"] == 1
    assert flipped_feature["translation"]["protein"] == "MKPG*"
    assert flipped["features"][1]["strand"] == -1
    assert flipped["features"][1]["parts"] == [[39, 50]]


def test_parse_fasta_with_several_records_and_rna() -> None:
    upload = SequenceUpload(
        "refs.fasta",
        b">first some description\nACGT\nacgu\n>second\nGGNNCC\n",
    )
    first, second = parse_sequence_upload(upload)

    assert (first.name, first.sequence, first.source_format) == (
        "first",
        "ACGTACGT",
        "fasta",
    )
    assert (second.name, second.sequence) == ("second", "GGNNCC")
    assert first.topology is None and first.features == ()
    assert format_sequence_label("refs.fasta › first", first) == (
        "refs.fasta › first  ·  FASTA  ·  8 bp"
    )
    assert format_sequence_label("test.gb", _genbank_record()) == (
        "test.gb  ·  GenBank  ·  60 bp  ·  circular  ·  4 features"
    )


@pytest.mark.parametrize(
    ("filename", "content"),
    [
        ("protein.fasta", b">p\nMKVLQQWE\n"),
        ("empty.fasta", b""),
        ("notgenbank.gb", b"this is not a genbank file\n"),
        ("blank.fa", b">only_a_header\n"),
    ],
)
def test_parse_sequence_upload_rejects_unusable_files(
    filename: str,
    content: bytes,
) -> None:
    with pytest.raises(SequenceFileParseError):
        parse_sequence_upload(SequenceUpload(filename, content))


def _trace_read(upload: SequenceUpload) -> SequenceRecord:
    return SequenceRecord(
        record_id="read",
        name="read",
        description="",
        sequence="ACGT" * 10,
        source_format="abi",
        qualities=[40] * 40,
        trace_data=TraceData(channels={}, base_positions=[]),
    )


def test_parse_uploads_keys_multi_record_files_and_collects_errors() -> None:
    def parse(upload: SequenceUpload) -> SequenceRecord | tuple[SequenceRecord, ...]:
        if upload.suffix == "ab1":
            return _trace_read(upload)
        return parse_sequence_upload(upload)

    batch = parse_uploads(
        [
            SequenceUpload("read.ab1", b"x"),
            SequenceUpload("test.gb", _GENBANK.encode()),
            SequenceUpload("refs.fasta", b">a\nACGT\n>a\nGGCC\n>b\nTTAA\n"),
            SequenceUpload("protein.fa", b">p\nMKVLQQWE\n"),
        ],
        parse_upload=parse,
    )

    assert list(batch.parsed_records) == [
        "read.ab1",
        "test.gb",
        "refs.fasta › a",
        "refs.fasta › a (2)",
        "refs.fasta › b",
    ]
    assert batch.parse_errors == {
        "protein.fa": "protein.fa does not look like a DNA or RNA sequence."
    }


def test_plain_sequences_are_never_trimmed() -> None:
    batch = parse_uploads(
        [
            SequenceUpload("read.ab1", b"x"),
            SequenceUpload("test.gb", _GENBANK.encode()),
        ],
        parse_upload=lambda upload: (
            _trace_read(upload)
            if upload.suffix == "ab1"
            else parse_sequence_upload(upload)
        ),
    )

    prepared = apply_trim_config(
        batch,
        TrimConfig(left_trim=5, right_trim=5, min_length=100),
    )

    assert prepared.trim_results["read.ab1"].trimmed_length == 30
    assert not prepared.trim_results["read.ab1"].passed_min_length
    sequence_result = prepared.trim_results["test.gb"]
    assert sequence_result.trimmed_length == 60
    assert sequence_result.passed_min_length


# An ApE file as ApE 2/3 writes it: a LOCUS line that is not in GenBank's fixed
# columns (Biopython refuses it), a name cut to 16 characters, blank header
# fields, CR LF line endings and a gene marked as a misc_feature.
# ATG GCC AAA TAA at 5..16.
_APE = (
    "LOCUS       S_Typhimurium_hi          40 bp    DNA        {topology}"
    "       09-OCT-2021\n"
    "DEFINITION  .\n"
    "ACCESSION   \n"
    "VERSION     \n"
    "SOURCE      .\n"
    "  ORGANISM  .\n"
    "COMMENT     \n"
    "COMMENT     ApEinfo:methylated:1\n"
    "FEATURES             Location/Qualifiers\n"
    "     misc_feature    5..16\n"
    '                     /locus_tag="hisD ORF"\n'
    '                     /label="hisD ORF"\n'
    '                     /ApEinfo_label="hisD ORF"\n'
    '                     /ApEinfo_fwdcolor="cyan"\n'
    '                     /ApEinfo_revcolor="cyan"\n'
    '                     /ApEinfo_graphicformat="arrow_data {{0 0.5 0 1 2 0 0 -1 0\n'
    '                     -0.5} {} 0} width 5 offset 0"\n'
    "     misc_feature    20..31\n"
    '                     /label="not coding"\n'
    "ORIGIN\n"
    "        1 GGCGATGGCC AAATAAGCAC ATGGTCAGCA GCGAAACGTT \n"
    "//\n"
)


def _ape_upload(
    filename: str = "S Typhimurium hisD gene.ape",
    *,
    topology: str = "linear  ",
    newline: str = "\r\n",
) -> SequenceUpload:
    text = _APE.replace("{topology}", topology).replace("\n", newline)
    return SequenceUpload(filename, text.encode())


@pytest.mark.parametrize("newline", ["\r\n", "\n", "\r"])
def test_ape_file_with_loose_locus_line_is_read(newline: str) -> None:
    (record,) = parse_sequence_upload(_ape_upload(newline=newline))

    assert record.source_format == "genbank"
    assert record.sequence == "GGCGATGGCCAAATAAGCACATGGTCAGCAGCGAAACGTT"
    assert record.topology == "linear"
    assert record.description in ("", ".")
    assert [
        (feature.name, feature.kind, feature.strand, feature.parts, feature.colour)
        for feature in record.features
    ] == [
        ("hisD ORF", "misc_feature", 1, ((4, 16),), "cyan"),
        ("not coding", "misc_feature", 1, ((19, 31),), None),
    ]


def test_ape_circular_topology_is_read_from_the_locus_line() -> None:
    (record,) = parse_sequence_upload(_ape_upload(topology="circular"))
    assert record.topology == "circular"

    # The spacing some ApE versions use, which Biopython reads as a division.
    text = _APE.replace("40 bp    DNA        {topology}", "40 bp ds-DNA   circular")
    (record,) = parse_sequence_upload(SequenceUpload("p.ape", text.encode()))
    assert record.topology == "circular"
    assert len(record.sequence) == 40


def test_cut_off_locus_name_gives_way_to_the_file_name() -> None:
    (his_d,) = parse_sequence_upload(_ape_upload("S Typhimurium hisD gene.ape"))
    (his_g,) = parse_sequence_upload(_ape_upload("S Typhimurium hisG gene.ape"))
    # Both files say "S_Typhimurium_hi"; the file names tell them apart.
    assert (his_d.name, his_g.name) == (
        "S Typhimurium hisD gene",
        "S Typhimurium hisG gene",
    )
    assert his_d.record_id == "S Typhimurium hisD gene"

    # A LOCUS name that is not just the start of the file name is kept.
    (other,) = parse_sequence_upload(_ape_upload("reference 3.ape"))
    assert other.name == "S_Typhimurium_hi"


def test_open_reading_frame_features_are_translated_without_cds_type() -> None:
    (record,) = parse_sequence_upload(_ape_upload())
    orf, not_coding = record.features

    assert translate_feature(record, orf) == {
        "protein": "MAK*",
        "codon_start": 1,
        "amino_acids": 3,
        "note": "Reads as an open reading frame",
        "tone": "info",
    }
    assert translate_feature(record, not_coding) is None
    # An ATG feature without a stop at its end is not treated as coding.
    assert translate_feature(record, replace(orf, parts=((4, 13),))) is None


def test_sequence_content_decides_the_format_not_the_extension() -> None:
    (fasta_in_ape,) = parse_sequence_upload(
        SequenceUpload("insert.ape", b">insert\r\nACGTACGT\r\nACGT\r\n")
    )
    assert (fasta_in_ape.source_format, fasta_in_ape.sequence) == (
        "fasta",
        "ACGTACGTACGT",
    )

    (genbank_in_fasta,) = parse_sequence_upload(
        SequenceUpload("test.fasta", _GENBANK.encode())
    )
    assert genbank_in_fasta.source_format == "genbank"
    assert len(genbank_in_fasta.features) == 4

    # Bare bases, as pasted from a sequence listing with position numbers.
    (bare,) = parse_sequence_upload(
        SequenceUpload("primer site.gb", b"   1 acgtacgtac gtacgt\n  17 ttga\n")
    )
    assert (bare.name, bare.sequence) == ("primer site", "ACGTACGTACGTACGTTTGA")

    with pytest.raises(SequenceFileParseError, match="is empty"):
        parse_sequence_upload(SequenceUpload("empty.gb", b" \r\n"))


def test_features_button_and_dialog_follow_topology_and_features() -> None:
    circular = _genbank_record()
    linear = replace(circular, topology="linear")
    plain = replace(circular, topology=None, features=())

    assert (features_dialog_title(circular), features_button_label(circular)) == (
        "Map and features",
        "Map and features (4)",
    )
    assert features_button_label(linear) == "Features (4)"
    assert features_button_label(replace(circular, features=())) == "Map and features"
    assert features_dialog_title(plain) is None
    assert features_button_label(plain) is None


def test_feature_selection_requests_carry_a_new_nonce_each_time() -> None:
    first = request_feature_selection(None, record_name="p.gb", feature_id=2)
    assert first == {"record": "p.gb", "feature": 2, "nonce": 1, "close": True}
    again = request_feature_selection(first, record_name="p.gb", feature_id=2)
    assert again["nonce"] == 2

    assert feature_selection_for(again, "p.gb") == {"id": 2, "nonce": 2}
    assert feature_selection_for(again, "other.gb") is None
    assert feature_selection_for({"record": "p.gb", "feature": "2"}, "p.gb") is None
    assert feature_selection_for(None, "p.gb") is None

    assert parse_feature_request(3) == 3
    for value in (True, -1, "3", 2.0, None):
        assert parse_feature_request(value) is None
