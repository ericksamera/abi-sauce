"""Dropped files: folders and .zip files opened, what the app doesn't read listed."""

from __future__ import annotations

import io
import zipfile

import pytest

from abi_sauce import file_drop
from abi_sauce.file_drop import (
    DroppedFile,
    add_dropped_files,
    describe_duplicates,
    describe_skipped,
    drop_notices,
    unpack_dropped,
)
from abi_sauce.upload_state import get_active_parsed_batch

_FASTA = b">ref\nACGTACGTACGTACGTACGT\n"


def _zip(entries: dict[str, bytes]) -> bytes:
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        for name, content in entries.items():
            archive.writestr(name, content)
    return buffer.getvalue()


def test_loose_files_are_kept_or_skipped_by_suffix() -> None:
    result = unpack_dropped(
        [
            DroppedFile("TBG-50_27-F_A1.ab1", b"abif"),
            DroppedFile("ref.FASTA", _FASTA),
            DroppedFile("TBG-50_27-F_A1.seq", b"ACGT"),
            DroppedFile("run report.pdf", b"%PDF"),
            DroppedFile(".DS_Store", b""),
        ]
    )
    assert [file.name for file in result.files] == ["TBG-50_27-F_A1.ab1", "ref.FASTA"]
    assert result.skipped == ("TBG-50_27-F_A1.seq", "run report.pdf")
    assert result.duplicates == () and result.problems == ()


def test_a_folder_is_added_by_file_name_without_its_folders() -> None:
    result = unpack_dropped(
        [
            DroppedFile("run_2022-11-04/TBG-50_27-F_A1.ab1", b"one"),
            DroppedFile("run_2022-11-04/plate2/TBG-51_27-F_A1.ab1", b"two"),
            DroppedFile("run_2022-11-04/plate2/TBG-50_27-F_A1.ab1", b"three"),
            DroppedFile("run_2022-11-04/__MACOSX/._TBG-50_27-F_A1.ab1", b""),
            DroppedFile("run_2022-11-04\\notes.txt", b"hi"),
        ]
    )
    assert [(file.name, file.content) for file in result.files] == [
        ("TBG-50_27-F_A1.ab1", b"one"),
        ("TBG-51_27-F_A1.ab1", b"two"),
    ]
    assert result.duplicates == ("run_2022-11-04/plate2/TBG-50_27-F_A1.ab1",)
    assert result.skipped == ("run_2022-11-04/notes.txt",)


def test_a_zip_is_opened_and_what_it_holds_is_sorted_out() -> None:
    archive = _zip(
        {
            "run/TBG-50_27-F_A1.ab1": b"abif",
            "run/ref.gb": b"LOCUS",
            "run/TBG-50_27-F_A1.seq": b"ACGT",
            "run/TBG-50_27-F_A1.phd.1": b"x",
            "run/inner.zip": _zip({"a.ab1": b"x"}),
            "__MACOSX/run/._TBG-50_27-F_A1.ab1": b"",
            "run/": b"",
        }
    )
    result = unpack_dropped([DroppedFile("run.zip", archive)])
    assert [file.name for file in result.files] == ["TBG-50_27-F_A1.ab1", "ref.gb"]
    assert result.skipped == (
        "run.zip/run/TBG-50_27-F_A1.seq",
        "run.zip/run/TBG-50_27-F_A1.phd.1",
        "run.zip/run/inner.zip",
    )
    assert result.problems == ()


def test_a_broken_zip_says_so() -> None:
    result = unpack_dropped([DroppedFile("run.zip", b"not a zip at all")])
    assert result.files == ()
    assert len(result.problems) == 1
    assert result.problems[0].startswith("run.zip could not be opened as a .zip")


def test_a_zip_stops_at_the_unpacking_limit(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(file_drop, "MAX_ZIP_FILES", 2)
    archive = _zip({f"r{index}.ab1": b"x" * 10 for index in range(3)})
    result = unpack_dropped([DroppedFile("big.zip", archive)])
    assert [file.name for file in result.files] == ["r0.ab1", "r1.ab1"]
    assert result.problems == (
        "big.zip holds 3 files: only the first 2 were looked at.",
    )


def test_a_zip_stops_at_the_size_limit() -> None:
    collector = file_drop._Collector(budget=25)
    archive = _zip({f"r{index}.ab1": b"x" * 10 for index in range(4)})
    file_drop._unpack_zip("big.zip", archive, collector)
    assert [file.name for file in collector.files] == ["r0.ab1", "r1.ab1"]
    assert len(collector.problems) == 1
    assert "2 of its files were left out" in collector.problems[0]


def test_skipped_files_are_counted_by_kind() -> None:
    skipped = ["a.seq"] * 21 + ["b.pdf", "README"]
    assert describe_skipped(skipped) == (
        "Skipped 23 files the app doesn't read: 21 .seq, 1 .pdf and 1 with no "
        "extension."
    )
    assert describe_skipped(["a.seq"]) == (
        "Skipped 1 file the app doesn't read: 1 .seq."
    )
    many = [f"x.k{index}" for index in range(7)]
    message = describe_skipped(many)
    assert message is not None and message.endswith("and 2 other.")
    assert describe_skipped([]) is None
    assert describe_duplicates(["run.zip/run/plate2/A.ab1"]) == (
        "Left out 1 file named like one already added: plate2/A.ab1."
    )


def test_nothing_to_add_is_an_error_notice() -> None:
    result = unpack_dropped([DroppedFile("a.seq", b"A"), DroppedFile("b.seq", b"C")])
    assert drop_notices(result) == [
        ("error", "No traces or sequences were found to add."),
        ("info", "Skipped 2 files the app doesn't read: 2 .seq."),
    ]


def test_dropped_files_join_the_session_with_their_notices() -> None:
    session: dict[str, object] = {}
    archive = _zip({"refs/ref.fasta": _FASTA, "refs/notes.txt": b"x"})
    add_dropped_files(session, [DroppedFile("refs.zip", archive)])
    batch = get_active_parsed_batch(session)
    assert batch is not None
    assert [upload.filename for upload in batch.uploads] == ["ref.fasta"]
    notices = session["abi_sauce.upload_notices"]
    assert isinstance(notices, list)
    assert ("info", "Skipped 1 file the app doesn't read: 1 .txt.") in notices
    assert any(kind == "success" for kind, _ in notices)
