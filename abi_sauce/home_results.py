"""What the assemblies and alignments found, for each sample on Home.

Home's Found column is made from these once there are jobs: "Assembled: 1,440 bp,
no disagreements" for a sample's assembly, and "ref_16S: 2 disagreements" (or
"Not placed on ref_16S") for each alignment on a reference that holds its
reads. A sample is what Home calls one: what comes before the primer in the
file name (``assembly_planning.split_filename``).

Disagreements are counted as the viewers step through them: inside the kept
consensus, and, once judged, not the weak, outvoted or non-voting ones.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from dataclasses import replace

from abi_sauce.alignment_viewer import (
    SKIPPED_DISAGREEMENT_KINDS,
    AlignmentGrid,
    Disagreement,
    find_disagreements,
    grid_for_computed_alignment,
    grid_for_computed_assembly,
    with_kept_consensus,
)
from abi_sauce.assembly_planning import split_filename
from abi_sauce.assembly_types import AssemblyResult, MultiAssemblyResult
from abi_sauce.services.alignment_compute import ComputedAlignment
from abi_sauce.services.assembly_compute import ComputedAssembly

# A reason longer than this is left to the Assembly page.
_SHORT_REASON = 60


def home_sample(filename: str) -> str:
    """The sample Home puts a read under."""
    return split_filename(filename).sample


def stepped_disagreements(grid: AlignmentGrid) -> list[Disagreement]:
    """The disagreements a viewer steps through, as Home counts them."""
    found = find_disagreements(grid)
    if grid.kept_columns is not None:
        keep_from, keep_to = grid.kept_columns
        found = [
            item for item in found if item.end >= keep_from and item.start <= keep_to
        ]
    if grid.disagreement_min_quality is not None:
        found = [item for item in found if item.kind not in SKIPPED_DISAGREEMENT_KINDS]
    return found


def _disagreements_text(count: int) -> str:
    if not count:
        return "no disagreements"
    return f"{count} disagreement{'' if count == 1 else 's'}"


def assembly_findings(computed: ComputedAssembly) -> dict[str, str]:
    """Each sample of the assembly's reads, and what the assembly found."""
    definition = computed.definition
    samples = list(
        dict.fromkeys(home_sample(name) for name in definition.source_filenames)
    )
    text: str | None = None
    if computed.status == "ok" and computed.consensus_record is not None:
        result = computed.result
        joined = ""
        if isinstance(
            result, MultiAssemblyResult
        ) and result.included_member_count < len(result.members):
            joined = f" {result.included_member_count} of {len(result.members)} reads"
        grid = grid_for_computed_assembly(computed)
        count = 0
        if grid is not None:
            grid = replace(
                with_kept_consensus(grid, computed.kept),
                disagreement_min_quality=definition.config.disagreement_min_quality,
                mixed_min_reads=definition.config.mixed_min_reads,
            )
            count = len(stepped_disagreements(grid))
        length = len(computed.consensus_record.sequence)
        text = f"Assembled{joined}: {length:,} bp, {_disagreements_text(count)}"
    elif computed.status == "rejected" and isinstance(
        computed.result, (AssemblyResult, MultiAssemblyResult)
    ):
        reason = (computed.status_reason or "").strip().rstrip(".")
        text = (
            f"Not assembled: {reason}"
            if reason and len(reason) <= _SHORT_REASON
            else "Not assembled"
        )
    if text is None:
        return {}
    return {
        sample: text if definition.name == sample else f"{definition.name}: {text}"
        for sample in samples
    }


def alignment_findings(computed: ComputedAlignment) -> dict[str, str]:
    """For an alignment on a reference: each sample of its reads, and what it found.

    Alignments without a reference say nothing here; they join reads rather
    than check them.
    """
    definition = computed.definition
    if not definition.reference_text or not computed.is_ready:
        return {}
    grid = grid_for_computed_alignment(computed)
    if grid is None:
        return {}
    grid = replace(
        grid,
        disagreement_min_quality=definition.assembly_config.disagreement_min_quality,
        mixed_min_reads=definition.assembly_config.mixed_min_reads,
    )
    reference = definition.reference_name or definition.name
    rows_of: dict[str, set[int]] = {}
    for index, row in enumerate(grid.rows):
        rows_of.setdefault(home_sample(row.source_filename), set()).add(index)
    found = stepped_disagreements(grid)
    findings: dict[str, str] = {}
    for sample in dict.fromkeys(
        home_sample(name) for name in definition.source_filenames
    ):
        rows = rows_of.get(sample)
        if not rows:
            findings[sample] = f"Not placed on {reference}"
            continue
        count = sum(1 for item in found if rows.intersection(item.rows))
        findings[sample] = f"{reference}: {_disagreements_text(count)}"
    return findings


def merge_findings(
    found: Iterable[Mapping[str, str]],
) -> dict[str, tuple[str, ...]]:
    """Each sample's findings, in the order the jobs were made, each once.

    Two alignments on one reference that agree say so once.
    """
    merged: dict[str, list[str]] = {}
    for findings in found:
        for sample, text in findings.items():
            texts = merged.setdefault(sample, [])
            if text not in texts:
                texts.append(text)
    return {sample: tuple(texts) for sample, texts in merged.items()}


__all__ = [
    "alignment_findings",
    "assembly_findings",
    "home_sample",
    "merge_findings",
    "stepped_disagreements",
]
