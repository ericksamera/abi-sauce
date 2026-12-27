"""Names and qualifiers over GenBank's old column widths are kept whole."""

from __future__ import annotations

from abi_sauce.export import to_genbank
from abi_sauce.models import SequenceFeature, SequenceRecord, SequenceUpload
from abi_sauce.parsers.sequence_files import parse_sequence_upload


def test_long_names_and_ape_qualifiers_come_back_whole() -> None:
    name = "pET28a_GFP_S65T_with_a_long_name_edited"
    qualifier = ("ApEinfo_graphicformat", "arrow_data {{0 1 2 0 0 -1} {} 0} width 5")
    record = SequenceRecord(
        record_id=name,
        name=name,
        description="",
        sequence="ACGT" * 50,
        source_format="genbank",
        topology="circular",
        features=(
            SequenceFeature("gfp", "CDS", 1, ((3, 30),), qualifiers=(qualifier,)),
        ),
    )
    upload = SequenceUpload(filename="a.gb", content=to_genbank(record).encode())
    parsed = parse_sequence_upload(upload)
    [again] = [parsed] if isinstance(parsed, SequenceRecord) else list(parsed)
    assert (again.name, again.sequence) == (record.name, record.sequence)
    assert again.topology == "circular"
    assert again.features[0].parts == ((3, 30),)
    assert qualifier in again.features[0].qualifiers
