"""Compare assemblies: each assembly's consensus, and any loaded sequence,
aligned with the others.

Each assembly is one sample, so one row and one tip: its kept consensus (ends
trimmed where they stay weak, on the strand it is shown on) with its
consensus qualities, so that weak bases count as N in the Samples tab as a
read's would. Loaded FASTA, GenBank or ApE sequences (type strains, a parent
strain, a reference) come in as they are, every base trusted.

They are aligned with each other as reads are with no reference
(``abi_sauce.msa``: MAFFT when installed, otherwise the built-in aligner),
on the first one's strand. The placement rule is loose: these are different
samples, which may differ a good deal, and they only need to overlap.
"""

from __future__ import annotations

import hashlib
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from typing import Final

from abi_sauce.assembly_types import AssemblyConfig, MultiAssemblyResult
from abi_sauce.models import SequenceRecord
from abi_sauce.msa import align_reads
from abi_sauce.services.assembly_compute import ComputedAssembly
from abi_sauce.trimming import TrimConfig, trim_sequence_record

ASSEMBLY_KEY_PREFIX: Final[str] = "assembly:"
# Different samples: they need to overlap, not to be near-identical.
COMPARE_CONFIG: Final[AssemblyConfig] = AssemblyConfig(
    min_overlap_length=50,
    min_percent_identity=50.0,
)


@dataclass(frozen=True, slots=True)
class ComparedMember:
    """One row of the comparison: an assembly's consensus or a sequence."""

    key: str  # "assembly:<id>", or the loaded sequence's file key
    name: str
    record: SequenceRecord
    about: str


@dataclass(frozen=True, slots=True)
class Unusable:
    name: str
    reason: str


def assembly_key(assembly_id: str) -> str:
    return f"{ASSEMBLY_KEY_PREFIX}{assembly_id}"


def assembly_id_of(key: str) -> str | None:
    """The assembly a row's key names, or None for a loaded sequence."""
    return (
        key[len(ASSEMBLY_KEY_PREFIX) :] if key.startswith(ASSEMBLY_KEY_PREFIX) else None
    )


def comparable(computed: ComputedAssembly) -> bool:
    """Whether an assembly has a consensus to compare."""
    record = computed.consensus_record
    return record is not None and bool(record.sequence)


def compared_members(
    computed_assemblies: Mapping[str, ComputedAssembly],
    assembly_ids: Sequence[str],
    sequences: Mapping[str, SequenceRecord],
    sequence_keys: Sequence[str],
) -> tuple[list[ComparedMember], list[Unusable]]:
    """The rows to align, in the order picked, with unique names; and the
    picks that can't be used, with why."""
    members: list[ComparedMember] = []
    unusable: list[Unusable] = []
    taken: set[str] = set()

    def unique(name: str) -> str:
        base = name.strip() or "sequence"
        candidate, suffix = base, 2
        while candidate in taken:
            candidate = f"{base} ({suffix})"
            suffix += 1
        taken.add(candidate)
        return candidate

    for assembly_id in assembly_ids:
        computed = computed_assemblies.get(assembly_id)
        if computed is None:
            continue
        name = computed.definition.name
        if not comparable(computed):
            unusable.append(
                Unusable(name, computed.status_reason or "it has no consensus")
            )
            continue
        record = computed.consensus_record
        assert record is not None
        result = computed.result
        reads = (
            result.included_member_count
            if isinstance(result, MultiAssemblyResult)
            else len(computed.definition.source_filenames)
        )
        shown = unique(name)
        members.append(
            ComparedMember(
                key=assembly_key(assembly_id),
                name=shown,
                record=replace(record, name=shown, record_id=shown),
                about=f"an assembly of {reads} read{'' if reads == 1 else 's'}",
            )
        )
    for key in sequence_keys:
        record = sequences.get(key)
        if record is None or not record.sequence:
            continue
        shown = unique(record.name or key)
        members.append(
            ComparedMember(
                key=key,
                name=shown,
                record=replace(record, name=shown, qualities=None),
                about="a loaded sequence",
            )
        )
    return members, unusable


def members_digest(members: Sequence[ComparedMember]) -> str:
    """A key for caching the comparison: names, sequences and qualities."""
    digest = hashlib.sha256()
    for member in members:
        digest.update(member.key.encode())
        digest.update(b"\0")
        digest.update(member.name.encode())
        digest.update(b"\0")
        digest.update(member.record.sequence.encode())
        digest.update(b"\0")
        digest.update(bytes(min(max(q, 0), 255) for q in member.record.qualities or ()))
        digest.update(b"\1")
    return digest.hexdigest()


def compare_members(
    members: Sequence[ComparedMember],
    *,
    mafft: str | None = None,
    look_for_mafft: bool = True,
) -> MultiAssemblyResult:
    """Align the members with each other (see the module's notes)."""
    records = {member.key: member.record for member in members}
    trims = {
        key: trim_sequence_record(record, TrimConfig())
        for key, record in records.items()
    }
    return align_reads(
        source_filenames=[member.key for member in members],
        raw_records_by_source_filename=records,
        trim_results_by_source_filename=trims,
        config=COMPARE_CONFIG,
        mafft=mafft,
        look_for_mafft=look_for_mafft,
    )


def format_compared_fasta(result: MultiAssemblyResult) -> str:
    """The aligned rows as gapped FASTA, one per included member."""
    members = {member.member_index: member for member in result.members}
    lines: list[str] = []
    for member_index, row in zip(
        result.included_member_indices, result.aligned_member_sequences, strict=True
    ):
        member = members[member_index]
        lines.append(f">{member.display_name}")
        lines.append(row)
    return "\n".join(lines) + "\n"


__all__ = [
    "ASSEMBLY_KEY_PREFIX",
    "COMPARE_CONFIG",
    "ComparedMember",
    "Unusable",
    "assembly_id_of",
    "assembly_key",
    "comparable",
    "compare_members",
    "compared_members",
    "format_compared_fasta",
    "members_digest",
]
