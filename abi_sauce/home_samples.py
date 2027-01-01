"""The Home page's samples: one row per sample, its reads, and a status.

A sample is what comes before the primer in a read's file name
(``assembly_planning.split_filename``), so ``SMP-50_27-F_A1.ab1`` and
``SMP-50_1492-R_A2.ab1`` are two reads of sample ``SMP-50``. Nothing here
assumes what was sequenced: plasmid clones, 16S isolates and primer walks are
all just samples with reads.

Before any job, a sample's problems are said in read terms:

- one read only, when other samples have more than one (in a batch of single
  reads, one read is the norm and says nothing);
- a read that kept nothing after trimming, is short, or has no quality scores;
- mixed peaks in one read, or in every read (two templates?);
- reads that likely won't join: they share too few 15-base words with the
  longest read, the screen the New assembly dialog runs
  (``assembly_planning.reads_apart``).

Once there are jobs, what they found counts too: a sample whose assembly or
alignment has disagreements, that didn't assemble, or that was placed on no
reference (``with_job_findings``).

A sample with a problem starts as To check, any other as OK. The person can
mark any sample To check, OK or Excluded; those marks are kept in the session
by sample name and win over the starting status.
"""

from __future__ import annotations

import re
from collections import Counter
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, replace
from pathlib import PurePath
from typing import Any, Final, Literal, TypeAlias, cast

from abi_sauce.assembly_planning import (
    anchor_read,
    file_read_label,
    natural_key,
    reads_apart,
    split_filename,
)
from abi_sauce.read_qc import ReadQc

SampleStatus = Literal["to_check", "ok", "excluded"]
StatusFilter = Literal["all", "to_check", "ok", "excluded"]

STATUSES: Final[tuple[SampleStatus, ...]] = ("to_check", "ok", "excluded")
STATUS_LABELS: Final[dict[SampleStatus, str]] = {
    "to_check": "To check",
    "ok": "OK",
    "excluded": "Excluded",
}
FILTER_LABELS: Final[dict[StatusFilter, str]] = {
    "all": "All",
    "to_check": "To check",
    "ok": "OK",
    "excluded": "Excluded",
}

# The New assembly dialog's minimum overlap, so "likely won't join" here
# means what it means there.
JOIN_MIN_OVERLAP: Final[int] = 30

_STATUS_SESSION_KEY: Final[str] = "abi_sauce.home.sample_status"

# Streamlit's session state, or a plain dict in tests (as in viewer_state).
SessionStateReader: TypeAlias = Any
SessionStateWriter: TypeAlias = Any


@dataclass(frozen=True, slots=True)
class SampleRead:
    """One read of a sample, as the Home table shows it."""

    filename: str
    # The primer, or more of the file name where two reads of the sample
    # share a primer (``27-F_KitA`` and ``27-F_with-DMSO``).
    label: str
    kept_length: int
    mean_quality: float | None
    qc: ReadQc
    # How many of the read's calls were edited in the Sequence Viewer.
    edits: int = 0

    @property
    def is_cut_short(self) -> bool:
        """Nothing kept of it, or too little to be useful."""
        return any(flag.kind in ("nothing_kept", "short") for flag in self.qc.flags)

    @property
    def summary(self) -> str:
        """``27-F · 812 bp · Q38``, with the read's flags and edits after it."""
        if self.kept_length <= 0:
            parts = [self.label, "nothing kept"]
        else:
            parts = [self.label, f"{self.kept_length} bp"]
            if self.mean_quality is not None:
                parts.append(f"Q{round(self.mean_quality)}")
        parts.extend(
            flag.label.lower() if flag.kind == "mixed_peaks" else flag.label
            for flag in self.qc.flags
            if flag.kind not in ("nothing_kept", "short")
        )
        if any(flag.kind == "short" for flag in self.qc.flags):
            parts.append("short")
        if self.edits:
            parts.append(f"{self.edits} edit{'s' if self.edits != 1 else ''}")
        return " · ".join(parts)


@dataclass(frozen=True, slots=True)
class JobProblem:
    """Something an assembly or alignment found that is worth a look."""

    text: str
    page: Literal["assembly", "alignments"]
    # The finding it was read from (``home_results``), which names the job.
    finding: str


@dataclass(frozen=True, slots=True)
class SampleRow:
    """One sample: its reads, what is wrong with them, its starting status."""

    sample: str
    reads: tuple[SampleRead, ...]
    problems: tuple[str, ...]
    # What its assemblies and alignments found that is worth a look.
    job_problems: tuple[JobProblem, ...] = ()

    @property
    def default_status(self) -> SampleStatus:
        return "to_check" if self.problems or self.job_problems else "ok"

    @property
    def result(self) -> str:
        """The problems, or ``2 reads: T7, T7term`` when there are none."""
        if self.problems:
            return "; ".join(self.problems)
        count = len(self.reads)
        names = ", ".join(read.label for read in self.reads)
        return f"{count} read{'' if count == 1 else 's'}: {names}"

    @property
    def problems_text(self) -> str:
        """Home's Problems column: why the sample is To check, or nothing."""
        texts = [*self.problems, *(problem.text for problem in self.job_problems)]
        return "; ".join(text[:1].upper() + text[1:] for text in texts)

    @property
    def joinable_reads(self) -> int:
        """Reads with bases kept: what an assembly of this sample would use."""
        return sum(1 for read in self.reads if read.kept_length > 0)

    @property
    def read_to_open(self) -> str:
        """The read to look at first: the first one with a flag, else the first."""
        flagged = next((read for read in self.reads if read.qc.flags), None)
        return (flagged or self.reads[0]).filename


def _read_labels(filenames: Sequence[str], sample: str) -> dict[str, str]:
    """Each read's label within its sample: the primer, or more of the name."""
    primers = {name: split_filename(name).primer for name in filenames}

    def rest(name: str) -> str:
        label = file_read_label(name)
        if label.startswith(sample + "_"):
            label = label[len(sample) + 1 :]
        return label or PurePath(name).stem

    labels = {name: primers[name] or rest(name) for name in filenames}
    counts = Counter(labels.values())
    labels = {
        name: rest(name) if counts[label] > 1 else label
        for name, label in labels.items()
    }
    counts = Counter(labels.values())
    return {
        name: PurePath(name).stem if counts[label] > 1 else label
        for name, label in labels.items()
    }


def result_text(row: SampleRow, findings: Sequence[str] = ()) -> str:
    """A selected sample, in words: its problems, then what the sample's jobs found.

    With no jobs yet, ``row.result``: the problems, or the reads. ``findings``
    come from ``home_results`` ("Assembled: 1,440 bp, no disagreements").
    """
    if not findings:
        return row.result
    found = " · ".join(findings)
    return f"{'; '.join(row.problems)} · {found}" if row.problems else found


_ASSEMBLED: Final[re.Pattern[str]] = re.compile(
    r"^(?:(?P<job>.+): )?Assembled(?P<reads>[^:]*): (?P<length>[\d,]+ bp), "
    r"(?P<rest>.+)$"
)
_ON_REFERENCE: Final[re.Pattern[str]] = re.compile(
    r"^(?P<reference>.+): (?P<rest>no disagreements|\d+ disagreements?)$"
)
_NONE: Final[str] = "no disagreements"


def found_texts(findings: Sequence[str]) -> list[str]:
    """Home's Found column: each finding of ``home_results``, kept short.

    "Assembled: 1,440 bp", "ref_16S: matches", or, with a warning sign,
    "⚠ ref_16S: 2 disagreements" and "⚠ Not assembled".
    """
    texts: list[str] = []
    unplaced = {problem.finding for problem in job_problems(findings)}
    for finding in findings:
        if match := _ASSEMBLED.match(finding):
            job = f"{match['job']}: " if match["job"] else ""
            text = f"{job}Assembled{match['reads']}: {match['length']}"
            if match["rest"] != _NONE:
                text = f"⚠ {text} · {match['rest']}"
            texts.append(text)
        elif match := _ON_REFERENCE.match(finding):
            texts.append(
                f"{match['reference']}: matches"
                if match["rest"] == _NONE
                else f"⚠ {finding}"
            )
        elif "Not assembled" in finding:
            # The reason is under the table, once the sample is selected.
            job = finding[: finding.index("Not assembled")]
            texts.append(f"⚠ {job}Not assembled")
        elif finding.startswith("Not placed on "):
            text = f"Not on {finding.removeprefix('Not placed on ')}"
            texts.append(f"⚠ {text}" if finding in unplaced else text)
        else:
            texts.append(finding)
    return texts


def job_problems(findings: Sequence[str]) -> tuple[JobProblem, ...]:
    """What in a sample's findings makes it To check."""
    problems: list[JobProblem] = []
    unplaced: list[str] = []
    placed = False
    for finding in findings:
        if match := _ASSEMBLED.match(finding):
            if match["rest"] != _NONE:
                problems.append(
                    JobProblem(f"{match['rest']} in its assembly", "assembly", finding)
                )
        elif match := _ON_REFERENCE.match(finding):
            placed = True
            if match["rest"] != _NONE:
                problems.append(
                    JobProblem(
                        f"{match['rest']} with {match['reference']}",
                        "alignments",
                        finding,
                    )
                )
        elif "Not assembled" in finding:
            problems.append(JobProblem("not assembled", "assembly", finding))
        elif finding.startswith("Not placed on "):
            unplaced.append(finding)
    if unplaced and not placed:
        # Placed on one reference is enough: the others were for other samples.
        problems.append(
            JobProblem(
                unplaced[0][0].lower() + unplaced[0][1:], "alignments", unplaced[0]
            )
        )
    return tuple(problems)


def with_job_findings(
    rows: Iterable[SampleRow], findings: Mapping[str, Sequence[str]]
) -> tuple[SampleRow, ...]:
    """The rows, with what their jobs found that is worth a look."""
    return tuple(
        replace(row, job_problems=job_problems(findings.get(row.sample, ())))
        for row in rows
    )


def _join_words(labels: Sequence[str]) -> str:
    if len(labels) <= 1:
        return "".join(labels)
    return ", ".join(labels[:-1]) + " and " + labels[-1]


def _problems(
    reads: Sequence[SampleRead],
    *,
    kept: Mapping[str, str],
    single_reads_are_usual: bool,
) -> tuple[str, ...]:
    problems: list[str] = []
    if len(reads) == 1 and not single_reads_are_usual:
        problems.append("One read only")

    nothing = [read.label for read in reads if read.kept_length <= 0]
    if nothing and len(nothing) == len(reads) and len(reads) > 1:
        problems.append("No read kept anything")
    elif nothing:
        problems.append(f"{_join_words(nothing)} kept nothing")

    for read in reads:
        kinds = {flag.kind for flag in read.qc.flags}
        if "no_quality" in kinds:
            problems.append(f"{read.label} has no quality scores")
        if "short" in kinds:
            problems.append(f"{read.label} is short ({read.kept_length} bp kept)")

    with_bases = [read for read in reads if read.kept_length > 0]
    mixed = [
        read.label
        for read in with_bases
        if any(flag.kind == "mixed_peaks" for flag in read.qc.flags)
    ]
    if mixed and len(with_bases) > 1 and len(mixed) == len(with_bases):
        every = "both reads" if len(with_bases) == 2 else "every read"
        problems.append(f"Mixed peaks in {every}: two templates?")
    elif mixed:
        problems.append(f"Mixed peaks in {_join_words(mixed)}")

    if len(with_bases) >= 2:
        names = [read.filename for read in with_bases]
        mean_quality = {
            read.filename: read.mean_quality
            for read in with_bases
            if read.mean_quality is not None
        }
        anchor = anchor_read(names, kept=kept, mean_quality=mean_quality)
        apart = set(
            reads_apart(names, anchor=anchor, kept=kept, min_overlap=JOIN_MIN_OVERLAP)
        )
        if apart and len(with_bases) == 2:
            problems.append("The reads likely won't join")
        elif apart:
            labels = [read.label for read in with_bases if read.filename in apart]
            problems.append(f"{_join_words(labels)} likely won't join the others")
    return tuple(problems)


def build_sample_rows(
    read_names: Iterable[str],
    *,
    qc_by_read: Mapping[str, ReadQc],
    kept: Mapping[str, str],
    edits: Mapping[str, int] | None = None,
) -> tuple[SampleRow, ...]:
    """One row per sample, samples and their reads in natural order.

    Samples sort by name and reads by label, numbers in number order
    (``natural_key``), so SMP-9 comes before SMP-10 and 27-F before 1492-R.

    ``read_names`` are the reads' file names; ``kept`` is each read's kept
    (trimmed) sequence, and ``qc_by_read`` its QC under the current trim.
    ``edits`` counts each read's edited calls (none if left out).
    """
    by_sample: dict[str, list[str]] = {}
    for name in read_names:
        by_sample.setdefault(split_filename(name).sample, []).append(name)
    single_reads_are_usual = all(len(names) == 1 for names in by_sample.values())

    rows: list[SampleRow] = []
    for sample in sorted(by_sample, key=lambda name: (natural_key(name), name)):
        names = by_sample[sample]
        labels = _read_labels(names, sample)
        ordered = sorted(names, key=lambda name: (natural_key(labels[name]), name))
        reads = tuple(
            SampleRead(
                filename=name,
                label=labels[name],
                kept_length=qc_by_read[name].kept_length,
                mean_quality=qc_by_read[name].mean_quality,
                qc=qc_by_read[name],
                edits=(edits or {}).get(name, 0),
            )
            for name in ordered
        )
        rows.append(
            SampleRow(
                sample=sample,
                reads=reads,
                problems=_problems(
                    reads, kept=kept, single_reads_are_usual=single_reads_are_usual
                ),
            )
        )
    return tuple(rows)


def read_status_marks(
    session_state: SessionStateReader,
) -> dict[str, SampleStatus]:
    """The statuses the person set, by sample name."""
    value = session_state.get(_STATUS_SESSION_KEY)
    if not isinstance(value, Mapping):
        return {}
    return {
        str(sample): cast(SampleStatus, status)
        for sample, status in value.items()
        if status in STATUSES
    }


def mark_samples(
    session_state: SessionStateWriter,
    samples: Iterable[str],
    status: SampleStatus,
) -> None:
    """Set the status of each of ``samples``."""
    marks = read_status_marks(session_state)
    marks.update({sample: status for sample in samples})
    session_state[_STATUS_SESSION_KEY] = marks


def clear_status_marks(session_state: SessionStateWriter) -> None:
    """Forget every status the person set (a new session)."""
    session_state.pop(_STATUS_SESSION_KEY, None)


def sample_statuses(
    rows: Iterable[SampleRow],
    marks: Mapping[str, SampleStatus],
) -> dict[str, SampleStatus]:
    """Each sample's status: the person's mark, else its starting status."""
    return {row.sample: marks.get(row.sample, row.default_status) for row in rows}


def status_counts(statuses: Mapping[str, SampleStatus]) -> dict[StatusFilter, int]:
    """How many samples each filter shows."""
    counts = Counter(statuses.values())
    return {
        "all": len(statuses),
        **{status: counts.get(status, 0) for status in STATUSES},
    }


def filter_rows(
    rows: Iterable[SampleRow],
    statuses: Mapping[str, SampleStatus],
    status_filter: StatusFilter,
) -> list[SampleRow]:
    """The rows a filter shows, in table order."""
    return [
        row
        for row in rows
        if status_filter == "all" or statuses[row.sample] == status_filter
    ]


NextAction = Literal["open_read", "assembly", "alignments"]


@dataclass(frozen=True, slots=True)
class NextStep:
    """The Home page's Next line: what to do now, and the button for it."""

    text: str
    # None when there is nothing to press (every sample excluded).
    action: NextAction | None
    button_label: str = ""
    # The sample to check and the read to open, for "open_read".
    sample: str | None = None
    read: str | None = None
    # The finding to look at, for a sample its jobs made To check.
    finding: str | None = None


def next_step(
    rows: Sequence[SampleRow],
    statuses: Mapping[str, SampleStatus],
) -> NextStep | None:
    """What to do next with the samples, or None when there are none."""
    if not rows:
        return None
    to_check = [row for row in rows if statuses[row.sample] == "to_check"]
    if to_check:
        first = to_check[0]
        count = len(to_check)
        lead = f"{count} sample{'' if count == 1 else 's'} to check."
        if not first.problems and first.job_problems:
            problem = first.job_problems[0]
            page = "assembly" if problem.page == "assembly" else "alignment"
            return NextStep(
                text=f"{lead} Start with {first.sample}: {problem.text}.",
                action=problem.page,
                button_label=f"Open its {page}",
                sample=first.sample,
                finding=problem.finding,
            )
        # A problem can start with a primer (R kept nothing): keep its case.
        why = f": {first.problems[0]}" if first.problems else ""
        end = "" if why.endswith(("?", ".")) else "."
        return NextStep(
            text=f"{lead} Start with {first.sample}{why}{end}",
            action="open_read",
            button_label=f"Open {first.sample}",
            sample=first.sample,
            read=first.read_to_open,
        )
    kept = [row for row in rows if statuses[row.sample] == "ok"]
    joinable = [row for row in kept if row.joinable_reads >= 2]
    if joinable:
        count = len(joinable)
        return NextStep(
            text=(
                f"Every sample is checked. {count} sample"
                f"{' has' if count == 1 else 's have'} reads to join."
            ),
            action="assembly",
            button_label="Go to Assembly",
        )
    if kept:
        return NextStep(
            text=(
                "Every sample is checked. Line the reads up against a reference, "
                "or with each other."
            ),
            action="alignments",
            button_label="Go to Alignments",
        )
    return NextStep(
        text="Every sample is excluded. Mark a sample OK to use its reads.",
        action=None,
    )


__all__ = [
    "FILTER_LABELS",
    "JOIN_MIN_OVERLAP",
    "STATUSES",
    "STATUS_LABELS",
    "JobProblem",
    "NextAction",
    "NextStep",
    "SampleRead",
    "SampleRow",
    "SampleStatus",
    "StatusFilter",
    "build_sample_rows",
    "clear_status_marks",
    "filter_rows",
    "found_texts",
    "job_problems",
    "mark_samples",
    "natural_key",
    "next_step",
    "read_status_marks",
    "result_text",
    "sample_statuses",
    "status_counts",
    "with_job_findings",
]
