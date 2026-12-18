"""A GenBank download keeps what the file said about the whole record."""

from __future__ import annotations

from dataclasses import replace
from datetime import date
from io import StringIO
from typing import Any

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord as BioSeqRecord

from abi_sauce.export import to_genbank
from abi_sauce.models import SequenceRecord, SequenceUpload
from abi_sauce.parsers.sequence_files import parse_sequence_upload

# A made-up record with every record-level section NCBI and SnapGene write.
_FULL = """\
LOCUS       pDEMO-GFP                120 bp    DNA     circular SYN 03-MAR-2021
DEFINITION  pDEMO-GFP, a made-up expression plasmid.
ACCESSION   XX000001
VERSION     XX000001.2
DBLINK      BioProject: PRJNA000000
KEYWORDS    expression vector; GFP.
SOURCE      synthetic DNA construct
  ORGANISM  synthetic DNA construct
            other sequences; artificial sequences; vectors.
REFERENCE   1  (bases 1 to 120)
  AUTHORS   Lab,A. and Bench,B.
  TITLE     Direct Submission
  JOURNAL   Submitted (01-MAR-2021) Department of Examples, Example
            University, Vancouver, BC, Canada
REFERENCE   2  (bases 11 to 40)
  AUTHORS   Bench,B.
  TITLE     A made-up promoter study
  JOURNAL   J. Example 1 (1), 1-2 (2020)
   PUBMED   00000000
COMMENT     Made for testing the round trip.
            A second comment line.
            ##Assembly-Data-START##
            Assembly Method       :: by hand
            Sequencing Technology :: Sanger dideoxy sequencing
            ##Assembly-Data-END##
FEATURES             Location/Qualifiers
     source          1..120
                     /organism="synthetic DNA construct"
                     /mol_type="other DNA"
                     /strain="none"
                     /db_xref="taxon:32630"
     promoter        11..40
                     /label="demo promoter"
     CDS             41..100
                     /gene="gfpX"
                     /product="made-up protein"
                     /codon_start=1
                     /transl_table=11
ORIGIN
        1 acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt atggctagca agggcgagga
       61 gctgttcacc ggggtggtgc ccatcctggt cgagctggac ggcgacgtaa acggctaatt
//
"""

# ApE writes its own LOCUS layout, ds-DNA, dots or nothing (padded with
# spaces, written as {pad} here) for empty fields, and its settings as a
# COMMENT.
_APE = """\
LOCUS       hisD gene                 60 bp ds-DNA     linear       07-DEC-2021
DEFINITION  .
ACCESSION{pad}
VERSION{pad}
SOURCE      .
  ORGANISM  .
COMMENT{pad}
COMMENT     ApEinfo:methylated:1
FEATURES             Location/Qualifiers
     misc_feature    1..10
                     /label=start region
                     /ApEinfo_fwdcolor=#ff0000
                     /ApEinfo_revcolor=#ff0000
ORIGIN
        1 atgagcttta acacaatcat tgattggaat agctgtactg cggagcaaca acgccagttg
//
""".replace("{pad}", "   ")

_TODAY = date(2026, 12, 18)


def _load(text: str, filename: str) -> SequenceRecord:
    (record,) = parse_sequence_upload(
        SequenceUpload(filename=filename, content=text.encode())
    )
    return record


def _biopython(text: str) -> BioSeqRecord:
    return SeqIO.read(StringIO(text), "genbank")


def _references(record: BioSeqRecord) -> list[Any]:
    references: Any = record.annotations["references"]
    return list(references)


def test_the_source_feature_is_kept_but_not_listed() -> None:
    record = _load(_FULL, "pDEMO-GFP.gb")
    assert [feature.kind for feature in record.features] == ["promoter", "CDS"]
    assert record.genbank is not None
    assert record.genbank.source_qualifiers == (
        ("organism", ("synthetic DNA construct",)),
        ("mol_type", ("other DNA",)),
        ("strain", ("none",)),
        ("db_xref", ("taxon:32630",)),
    )


def test_a_download_writes_the_whole_record_back() -> None:
    original = _biopython(_FULL)
    back = _biopython(to_genbank(_load(_FULL, "pDEMO-GFP.gb"), today=_TODAY))

    assert back.id == "XX000001.2"
    assert back.description == original.description
    assert back.dbxrefs == original.dbxrefs == ["BioProject:PRJNA000000"]
    for key in (
        "molecule_type",
        "topology",
        "data_file_division",
        "accessions",
        "sequence_version",
        "keywords",
        "source",
        "organism",
        "taxonomy",
        "comment",
        "structured_comment",
    ):
        assert back.annotations[key] == original.annotations[key], key
    assert back.annotations["date"] == "18-DEC-2026"
    assert [
        (str(r.location), r.authors, r.title, r.journal, r.pubmed_id)
        for r in _references(back)
    ] == [
        (str(r.location), r.authors, r.title, r.journal, r.pubmed_id)
        for r in _references(original)
    ]
    source = back.features[0]
    assert source.type == "source"
    assert (int(source.location.start), int(source.location.end)) == (0, 120)
    assert source.qualifiers == original.features[0].qualifiers
    cds = next(feature for feature in back.features if feature.type == "CDS")
    assert cds.qualifiers["gene"] == ["gfpX"]
    assert cds.qualifiers["product"] == ["made-up protein"]


def test_a_reverse_complemented_download_moves_the_reference_ranges() -> None:
    record = replace(_load(_FULL, "pDEMO-GFP.gb"), orientation="reverse_complement")
    back = _biopython(to_genbank(record, today=_TODAY))
    ranges = [
        [(int(part.start), int(part.end)) for part in reference.location]
        for reference in _references(back)
    ]
    # Bases 11 to 40 of 120, read from the other end, are bases 81 to 110.
    assert ranges == [[(0, 120)], [(80, 110)]]
    source = back.features[0]
    assert (int(source.location.start), int(source.location.end)) == (0, 120)


def test_edited_features_keep_the_record_details() -> None:
    record = _load(_FULL, "pDEMO-GFP.gb")
    edited = replace(record, features=record.features[:1])
    back = _biopython(to_genbank(edited, today=_TODAY))
    assert [feature.type for feature in back.features] == ["source", "promoter"]
    assert back.annotations["organism"] == "synthetic DNA construct"
    assert len(_references(back)) == 2


def test_an_ape_file_keeps_its_molecule_type_and_settings() -> None:
    record = _load(_APE, "hisD gene.ape")
    text = to_genbank(record, today=_TODAY)
    back = _biopython(text)
    assert back.annotations["molecule_type"] == "ds-DNA"
    assert "ApEinfo:methylated:1" in str(back.annotations["comment"])
    reloaded = _load(text, "hisD_gene.gb")
    assert reloaded.sequence == record.sequence
    assert [feature.name for feature in reloaded.features] == ["start region"]


def test_a_fasta_record_downloads_as_before() -> None:
    record = _load(">plain made-up sequence\nACGTACGTAC\n", "plain.fasta")
    assert record.genbank is None
    back = _biopython(to_genbank(record, today=_TODAY))
    assert back.annotations["molecule_type"] == "DNA"
    assert back.features == []
    assert "organism" not in back.annotations or back.annotations["organism"] in (
        ".",
        "",
    )
