"""A pasted sequence: cleaned, checked, and added as a small GenBank file."""

from __future__ import annotations

import random
from datetime import date

from abi_sauce.file_drop import add_dropped_files
from abi_sauce.models import SequenceUpload
from abi_sauce.parsers.sequence_files import parse_sequence_upload
from abi_sauce.paste_sequence import file_stem, genbank_file, read_pasted
from abi_sauce.upload_state import get_active_parsed_batch


def test_spaces_numbers_and_line_breaks_are_taken_out() -> None:
    # NCBI's numbered layout, and a GenBank ORIGIN block, paste as they are.
    pasted = read_pasted(
        "ORIGIN\n        1 acgtacgtac gtacgtNNac\n       21 uuug\n//\n"
    )
    assert pasted.sequence == "ACGTACGTACGTACGTNNACTTTG"
    assert pasted.problem is None
    assert pasted.header_name is None


def test_a_fasta_header_names_the_sequence() -> None:
    pasted = read_pasted(">pET-GFP-S65T made-up plasmid\nACGT ACGT\nACGT\n")
    assert pasted.sequence == "ACGTACGTACGT"
    assert pasted.header_name == "pET-GFP-S65T"
    assert pasted.records == 1


def test_letters_that_are_not_bases_are_named() -> None:
    assert read_pasted("ACGT-ACGT*XX").problem == (
        "Not DNA letters: - * X. Take them out, or paste the sequence alone."
    )
    assert read_pasted("ACRYKMSWBDHVN").problem is None


def test_one_sequence_at_a_time() -> None:
    assert read_pasted(">a\nACGT\n>b\nACGT").problem == (
        "This has 2 FASTA headers. Paste one sequence at a time."
    )


def test_file_stems_are_safe_and_not_taken() -> None:
    assert file_stem("my plasmid (v2)") == "my_plasmid_v2"
    assert file_stem("my plasmid (v2)", taken=["my_plasmid_v2.gb"]) == (
        "my_plasmid_v2_2"
    )
    assert file_stem("  ", taken=["pasted_sequence.gb", "pasted_sequence_2.gb"]) == (
        "pasted_sequence_3"
    )


def test_the_genbank_file_reads_back_with_its_topology() -> None:
    sequence = "".join(random.Random(2).choice("ACGT") for _ in range(5401))
    for stem, circular in (
        ("pET-GFP-S65T", True),
        ("a_name_longer_than_sixteen", False),
    ):
        file = genbank_file(stem, sequence, circular=circular, today=date(2026, 12, 17))
        assert file.name == f"{stem}.gb"
        (record,) = parse_sequence_upload(
            SequenceUpload(filename=file.name, content=file.content)
        )
        assert record.name == stem
        assert record.record_id == stem
        assert record.topology == ("circular" if circular else "linear")
        assert record.sequence == sequence


def test_a_pasted_sequence_joins_the_session() -> None:
    session: dict[str, object] = {}
    add_dropped_files(session, [genbank_file("ref", "ACGT" * 20, circular=True)])
    batch = get_active_parsed_batch(session)
    assert batch is not None
    (record,) = batch.parsed_records.values()
    assert record.topology == "circular" and len(record.sequence) == 80
