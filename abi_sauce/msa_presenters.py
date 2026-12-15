"""Words and tables for a multiple alignment of reads (abi_sauce.msa)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from abi_sauce.assembly_types import MultiAssemblyMember, MultiAssemblyResult
from abi_sauce.msa import BUILT_IN, NOT_INSTALLED

MAFFT_INSTALL_HINT = (
    "Install MAFFT for a true multiple alignment: `conda install -c conda-forge "
    "mafft`, or `sudo apt install mafft` on Ubuntu or WSL; then restart the app."
)


def _label(member: MultiAssemblyMember) -> str:
    """A read by its file name, without the extension: F and R reads of one
    sample share an ABI sample name, but not a file name."""
    return Path(member.source_filename).stem or member.display_name


def msa_alignment_fasta(result: MultiAssemblyResult, *, consensus_name: str) -> str:
    """The aligned reads, then the gapped consensus, as FASTA.

    Reads are named by file name (without the extension), so the F and R
    reads of one sample stay apart in other tools; "-" fills each read's
    ends.
    """
    members = {member.member_index: member for member in result.members}
    lines: list[str] = []
    for member_index, row in zip(
        result.included_member_indices, result.aligned_member_sequences, strict=True
    ):
        lines += [f">{_label(members[member_index])}", row]
    lines += [f">{consensus_name}__consensus", result.gapped_consensus]
    return "\n".join(lines) + "\n"


def uses_mafft(aligner: str | None) -> bool:
    return bool(aligner) and aligner != BUILT_IN


def _status(member: MultiAssemblyMember, *, built_in: bool) -> str:
    if not member.included:
        return f"left out: {member.inclusion_reason or 'not aligned'}"
    if built_in and member.is_seed:
        return "aligned (the others are aligned to it)"
    return "aligned"


def aligner_text(aligner: str | None) -> str:
    """How the reads were aligned, for a sentence: "with MAFFT v7.505"."""
    if not aligner or aligner == BUILT_IN:
        return "with the built-in aligner"
    return f"with {aligner}"


def msa_summary(result: MultiAssemblyResult) -> str:
    """One line: what was aligned, by what, and the consensus.

    "5 of 6 reads aligned with MAFFT v7.505 · consensus 900 bp · 2 N".
    """
    total = len(result.members)
    included = result.included_member_count
    reads = (
        f"{included} reads"
        if included == total
        else f"{included} of {total} read{'' if total == 1 else 's'}"
    )
    parts = [f"{reads} aligned {aligner_text(result.aligner)}"]
    consensus = result.consensus_sequence
    if consensus:
        parts.append(f"consensus {len(consensus):,} bp")
        ambiguous = consensus.count("N")
        if ambiguous:
            parts.append(f"{ambiguous:,} N")
    return " · ".join(parts)


def msa_summary_help(result: MultiAssemblyResult) -> str:
    """What the summary leaves out: how the aligner was chosen, what N means."""
    lines: list[str] = []
    if uses_mafft(result.aligner):
        lines.append(
            f"Aligned {aligner_text(result.aligner)}, all reads at once "
            "(`mafft --auto --adjustdirection`)."
        )
    else:
        seed = next((member for member in result.members if member.is_seed), None)
        against = f" ({_label(seed)})" if seed is not None else ""
        lines.append(
            "Aligned with the built-in aligner: every read against the read that "
            f"shares the most sequence with the others{against}, with insertions "
            "merged column by column."
        )
        if result.aligner_note == NOT_INSTALLED:
            lines.append(f"{result.aligner_note}. {MAFFT_INSTALL_HINT}")
        elif result.aligner_note:
            lines.append(f"{result.aligner_note}.")
    lines.append(
        "The alignment reads on the strand of its first read. The consensus "
        "weighs each read's bases by quality; N means no base leads by enough."
    )
    lines.append(
        "Each read is checked against the consensus where other reads cover it "
        "too; a read that overlaps too little, or is too different, is left out."
    )
    return "\n\n".join(lines)


def msa_problems(result: MultiAssemblyResult) -> list[str]:
    """Reads left out, with why; and why MAFFT wasn't used, if it failed.

    More than three reads left out make one line naming them; the Reads tab
    gives each one's reason.
    """
    left = [
        member
        for member in result.members
        if not member.included and member.inclusion_reason
    ]
    problems: list[str]
    if len(left) <= 3:
        problems = [
            f"{_label(member)} was left out: {member.inclusion_reason}."
            for member in left
        ]
    else:
        names = ", ".join(_label(member) for member in left[:3])
        problems = [
            (
                f"{len(left)} reads were left out ({names} and {len(left) - 3} "
                "more): the Reads tab under the alignment says why."
            )
        ]
    if result.aligner_note and not result.aligner_note.startswith(
        (NOT_INSTALLED, "MAFFT is turned off")
    ):
        problems.append(
            f"{result.aligner_note}; the built-in aligner was used instead."
        )
    return problems


def msa_reads_table(result: MultiAssemblyResult) -> dict[str, Any]:
    """The reads, as a tab of the viewer's bottom pane (``render_alignment_viewer``
    ``tables``): strand, kept length, overlap with the other reads, identity to
    the consensus, and whether each was aligned or left out (dimmed)."""
    columns = (
        ("Read", False),
        ("File", False),
        ("Strand", False),
        ("Kept (bp)", True),
        ("Overlap (bp)", True),
        ("Identity to consensus (%)", True),
        ("Status", False),
    )
    rows: list[dict[str, Any]] = []
    for member in result.members:
        rows.append(
            {
                "source": member.source_filename,
                "cells": [
                    member.display_name,
                    member.source_filename,
                    (
                        "reverse"
                        if member.chosen_orientation == "reverse_complement"
                        else "forward"
                    ),
                    f"{member.trimmed_length:,}",
                    (
                        ""
                        if member.overlap_length is None
                        else f"{member.overlap_length:,}"
                    ),
                    (
                        ""
                        if member.percent_identity is None
                        else f"{member.percent_identity:.1f}"
                    ),
                    _status(member, built_in=not uses_mafft(result.aligner)),
                ],
                "muted": not member.included,
            }
        )
    return {
        "id": "reads",
        "label": "Reads",
        "columns": [{"label": label, "numeric": numeric} for label, numeric in columns],
        "rows": rows,
    }


__all__ = [
    "MAFFT_INSTALL_HINT",
    "aligner_text",
    "msa_alignment_fasta",
    "msa_problems",
    "msa_reads_table",
    "msa_summary",
    "msa_summary_help",
    "uses_mafft",
]
