"""Files as they are dropped: loose files, a folder, or a .zip.

The app reads ABI traces (.ab1, .abi) and sequences (FASTA, GenBank, ApE). A
folder or .zip of a sequencing run holds more than that: .seq text, .phd
files, PDFs, spreadsheets. Those are skipped and listed by kind, rather than
the whole drop being refused or each one failing to parse.

- A file from a folder or a .zip is added under its own name, without the
  folders it sat in, so its sample still comes from its file name. When two
  files share a name, the first is kept and the others are listed.
- System files (.DS_Store, Thumbs.db, names starting with a dot, macOS's
  __MACOSX folder) are dropped without a word.
- A .zip inside a .zip is skipped. One drop unpacks at most ``MAX_ZIP_FILES``
  entries per .zip and ``MAX_UNPACKED_BYTES`` of kept files in all; past that
  the rest is left out and the notice says so, so a huge or malformed archive
  can't fill the server's memory.
"""

from __future__ import annotations

import io
import zipfile
import zlib
from collections import Counter
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import PurePosixPath
from typing import Any, Final

from abi_sauce.parsers.sequence_files import SEQUENCE_FILE_SUFFIXES
from abi_sauce.services.batch_parse import TRACE_FILE_SUFFIXES, UploadedFileLike
from abi_sauce.upload_notices import queue_notices, queue_upload_notices
from abi_sauce.upload_state import add_uploaded_files_to_active_batch

KEPT_SUFFIXES: Final[tuple[str, ...]] = (*TRACE_FILE_SUFFIXES, *SEQUENCE_FILE_SUFFIXES)
# What the file pickers offer: the kept files, and .zip files of them.
UPLOADER_SUFFIXES: Final[tuple[str, ...]] = (*KEPT_SUFFIXES, "zip")
MAX_ZIP_FILES: Final[int] = 10_000
MAX_UNPACKED_BYTES: Final[int] = 512 * 1024 * 1024

_SYSTEM_FILES: Final[frozenset[str]] = frozenset(
    {".ds_store", "thumbs.db", "desktop.ini"}
)
_MAX_KINDS: Final[int] = 5
_MAX_NAMED: Final[int] = 3


@dataclass(slots=True)
class DroppedFile:
    """A file to add to the session: a name and its bytes.

    Not frozen: the upload protocol (``UploadedFileLike``) has a settable name.
    """

    name: str
    content: bytes

    def getvalue(self) -> bytes:
        return self.content


@dataclass(frozen=True, slots=True)
class DropResult:
    """What a drop holds once folders and .zip files are opened."""

    files: tuple[DroppedFile, ...] = ()
    # Paths of files the app doesn't read (inside a .zip: "run.zip/x.seq").
    skipped: tuple[str, ...] = ()
    # Paths of files left out because an earlier file had the same name.
    duplicates: tuple[str, ...] = ()
    # Archives that could not be read, or only in part.
    problems: tuple[str, ...] = ()


@dataclass(slots=True)
class _Collector:
    files: list[DroppedFile] = field(default_factory=list)
    skipped: list[str] = field(default_factory=list)
    duplicates: list[str] = field(default_factory=list)
    problems: list[str] = field(default_factory=list)
    names: set[str] = field(default_factory=set)
    budget: int = MAX_UNPACKED_BYTES

    def keep(self, path: str, content: bytes) -> None:
        name = PurePosixPath(path).name
        if name in self.names:
            self.duplicates.append(path)
            return
        self.names.add(name)
        self.files.append(DroppedFile(name, content))


def _is_system_file(path: str) -> bool:
    parts = PurePosixPath(path).parts
    name = parts[-1] if parts else path
    return (
        not name
        or name.startswith(".")
        or name.lower() in _SYSTEM_FILES
        or "__MACOSX" in parts
    )


def _suffix(path: str) -> str:
    return PurePosixPath(path).suffix.lower().lstrip(".")


def _unpack_zip(name: str, content: bytes, into: _Collector) -> None:
    try:
        archive = zipfile.ZipFile(io.BytesIO(content))
    except (zipfile.BadZipFile, OSError, EOFError) as error:
        into.problems.append(f"{name} could not be opened as a .zip ({error}).")
        return
    with archive:
        entries = [entry for entry in archive.infolist() if not entry.is_dir()]
        if len(entries) > MAX_ZIP_FILES:
            into.problems.append(
                f"{name} holds {len(entries)} files: only the first "
                f"{MAX_ZIP_FILES} were looked at."
            )
            entries = entries[:MAX_ZIP_FILES]
        for index, entry in enumerate(entries):
            inner = entry.filename.replace("\\", "/")
            path = f"{name}/{inner}"
            if _is_system_file(inner):
                continue
            if _suffix(inner) not in KEPT_SUFFIXES:
                into.skipped.append(path)
                continue
            if entry.file_size > into.budget:
                left = len(entries) - index
                into.problems.append(
                    f"{name} unpacks to more than "
                    f"{MAX_UNPACKED_BYTES // (1024 * 1024)} MB: {left} of its "
                    "files were left out."
                )
                return
            try:
                with archive.open(entry) as handle:
                    # The size in the header can be wrong: never read past the
                    # budget whatever it says.
                    data = handle.read(into.budget + 1)
            except (
                RuntimeError,
                NotImplementedError,
                zipfile.BadZipFile,
                OSError,
                EOFError,
                zlib.error,
            ) as error:
                into.problems.append(f"Could not unpack {path} ({error}).")
                continue
            if len(data) > into.budget:
                into.problems.append(
                    f"{name} unpacks to more than "
                    f"{MAX_UNPACKED_BYTES // (1024 * 1024)} MB: the rest was "
                    "left out."
                )
                return
            into.budget -= len(data)
            into.keep(path, data)


def unpack_dropped(files: Iterable[UploadedFileLike]) -> DropResult:
    """Open folders and .zip files, keeping the traces and sequences."""
    into = _Collector()
    for file in files:
        # A file from a folder can carry its path within the folder.
        path = file.name.replace("\\", "/")
        if _is_system_file(path):
            continue
        suffix = _suffix(path)
        if suffix == "zip":
            _unpack_zip(PurePosixPath(path).name, file.getvalue(), into)
        elif suffix in KEPT_SUFFIXES:
            into.keep(path, file.getvalue())
        else:
            into.skipped.append(path)
    return DropResult(
        files=tuple(into.files),
        skipped=tuple(into.skipped),
        duplicates=tuple(into.duplicates),
        problems=tuple(into.problems),
    )


def _count(count: int, noun: str) -> str:
    return f"{count} {noun}{'' if count == 1 else 's'}"


def _join(parts: Sequence[str]) -> str:
    return parts[0] if len(parts) == 1 else ", ".join(parts[:-1]) + " and " + parts[-1]


def describe_skipped(skipped: Sequence[str]) -> str | None:
    """``Skipped 23 files the app doesn't read: 21 .seq, 1 .pdf and 1 .txt.``"""
    if not skipped:
        return None
    kinds = Counter(
        f".{suffix}" if (suffix := _suffix(path)) else "with no extension"
        for path in skipped
    )
    ranked = kinds.most_common()
    parts = [f"{count} {kind}" for kind, count in ranked[:_MAX_KINDS]]
    rest = sum(count for _, count in ranked[_MAX_KINDS:])
    if rest:
        parts.append(f"{rest} other")
    return (
        f"Skipped {_count(len(skipped), 'file')} the app doesn't read: {_join(parts)}."
    )


def describe_duplicates(duplicates: Sequence[str]) -> str | None:
    """Say which files were left out for having a name already taken."""
    if not duplicates:
        return None
    # The file's own folder and name are enough to find it; a toast is short.
    named = ", ".join(
        "/".join(PurePosixPath(path).parts[-2:]) for path in duplicates[:_MAX_NAMED]
    )
    more = len(duplicates) - _MAX_NAMED
    tail = f" and {more} more" if more > 0 else ""
    return (
        f"Left out {_count(len(duplicates), 'file')} named like one already "
        f"added: {named}{tail}."
    )


def drop_notices(result: DropResult) -> list[tuple[str, str]]:
    """The notices a drop gives beyond what the batch itself reports."""
    notices: list[tuple[str, str]] = [("error", problem) for problem in result.problems]
    if not result.files and (result.skipped or result.duplicates):
        notices.append(("error", "No traces or sequences were found to add."))
    for message in (
        describe_skipped(result.skipped),
        describe_duplicates(result.duplicates),
    ):
        if message is not None:
            notices.append(("info", message))
    return notices


def add_dropped_files(
    session_state: Any, files: Iterable[UploadedFileLike]
) -> DropResult:
    """Unpack ``files``, add what the app reads to the session, queue notices."""
    result = unpack_dropped(files)
    if result.files:
        outcome = add_uploaded_files_to_active_batch(session_state, result.files)
        queue_upload_notices(session_state, outcome)
    queue_notices(session_state, drop_notices(result))
    return result


__all__ = [
    "KEPT_SUFFIXES",
    "MAX_UNPACKED_BYTES",
    "MAX_ZIP_FILES",
    "UPLOADER_SUFFIXES",
    "DropResult",
    "DroppedFile",
    "add_dropped_files",
    "describe_duplicates",
    "describe_skipped",
    "drop_notices",
    "unpack_dropped",
]
