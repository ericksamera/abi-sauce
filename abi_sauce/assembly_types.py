from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Literal, TypeAlias

from abi_sauce.alignment_policy import AlignmentStrand

if TYPE_CHECKING:
    from abi_sauce.consensus_calling import MixedBaseRule

AssemblyStrand: TypeAlias = AlignmentStrand
ConflictResolution: TypeAlias = Literal[
    "concordant",
    "single_read",
    "quality_resolved",
    "majority_resolved",
    "ambiguous",
    "mixed",
]


@dataclass(frozen=True, slots=True)
class AssemblyConfig:
    """Scoring and acceptance thresholds for pairwise read assembly."""

    match_score: float = 1.0
    mismatch_score: float = -1.0
    open_internal_gap_score: float = -3.0
    extend_internal_gap_score: float = -1.0
    min_overlap_length: int = 25
    min_percent_identity: float = 70.0
    # Reference alignments: a base wins a tie in the pooled consensus when its
    # summed quality leads by this much.
    quality_margin: int = 3
    # Assemblies: the consensus says N where its quality (the winning base's
    # summed read qualities less the runner-up's) is below this; 0 never.
    min_consensus_quality: int = 20
    # Assemblies: identity of an overlap counts only columns where both reads'
    # bases are at least this good (0: every column), so low-quality tails don't
    # count against a join. With fewer than IDENTITY_MIN_GOOD_COLUMNS such
    # columns, every column counts.
    identity_min_quality: int = 0
    # Assemblies: trim the consensus ends until this many bases in a row reach
    # consensus_trim_quality (0: no trimming); with consensus_trim_single_read,
    # those bases must also be covered by two reads or more.
    consensus_trim_run: int = 20
    consensus_trim_quality: int = 20
    consensus_trim_single_read: bool = False
    # Assemblies: the viewer steps through a disagreement when the voting reads
    # against the consensus add up to this quality (a Phred sum), or the
    # consensus is N or a mixed base there; it counts the rest.
    disagreement_min_quality: int = 20
    # Assemblies: call a mixed base (R, Y, S, W, K, M) where the reads agree
    # less than mixed_agreement percent on one base and the next base is held
    # by mixed_min_reads reads or more on both strands, worth
    # min_consensus_quality or more (abi_sauce.consensus_calling).
    call_mixed_bases: bool = False
    mixed_agreement: float = 80.0
    mixed_min_reads: int = 2

    def mixed_base_rule(self) -> MixedBaseRule | None:
        """The rule for mixed bases, when they are called."""
        from abi_sauce.consensus_calling import MixedBaseRule

        if not self.call_mixed_bases:
            return None
        return MixedBaseRule(
            agreement=self.mixed_agreement,
            min_reads=self.mixed_min_reads,
            min_quality=self.min_consensus_quality,
        )


@dataclass(frozen=True, slots=True)
class AssemblyConflict:
    """One consensus-support column worth surfacing in the UI."""

    column_index: int
    left_base: str
    right_base: str
    consensus_base: str
    resolution: ConflictResolution
    left_query_pos: int | None
    right_query_pos: int | None
    left_quality: int | None
    right_quality: int | None
    left_trace_x: int | None
    right_trace_x: int | None


@dataclass(frozen=True, slots=True)
class AssemblyColumn:
    """One gapped alignment column carrying enough state for downstream views."""

    column_index: int
    left_base: str
    right_base: str
    consensus_base: str
    resolution: ConflictResolution
    left_query_index: int | None
    right_query_index: int | None
    left_query_pos: int | None
    right_query_pos: int | None
    left_quality: int | None
    right_quality: int | None
    left_trace_x: int | None
    right_trace_x: int | None
    is_overlap: bool
    is_match: bool
    # Phred-like: the consensus allele's summed read qualities less the
    # runner-up's (see abi_sauce.consensus_calling).
    consensus_quality: int | None = None


@dataclass(frozen=True, slots=True)
class AssemblyResult:
    """Derived pairwise assembly result for two trimmed reads."""

    left_source_filename: str
    right_source_filename: str
    left_display_name: str
    right_display_name: str
    chosen_right_orientation: AssemblyStrand
    score: float
    accepted: bool
    rejection_reason: str | None
    overlap_length: int
    percent_identity: float
    mismatch_count: int
    aligned_left: str
    match_line: str
    aligned_right: str
    gapped_consensus: str
    consensus_sequence: str
    columns: tuple[AssemblyColumn, ...] = ()
    conflicts: tuple[AssemblyConflict, ...] = ()
    # One per base of consensus_sequence.
    consensus_qualities: tuple[int, ...] = ()
    consensus_depths: tuple[int, ...] = ()

    @property
    def conflict_count(self) -> int:
        return len(self.conflicts)


@dataclass(frozen=True, slots=True)
class MultiAssemblyMember:
    """One member selected for a multi-read assembly attempt."""

    member_index: int
    source_filename: str
    display_name: str
    chosen_orientation: AssemblyStrand
    included: bool
    inclusion_reason: str | None
    trimmed_length: int
    has_trace_data: bool
    has_qualities: bool
    is_seed: bool = False
    alignment_score: float | None = None
    overlap_length: int | None = None
    percent_identity: float | None = None


@dataclass(frozen=True, slots=True)
class MultiAssemblyMemberCell:
    """One included-member cell projected onto the multi-read alignment grid."""

    member_index: int
    base: str
    query_index: int | None
    query_pos: int | None
    quality: int | None
    trace_x: int | None
    is_gap: bool


@dataclass(frozen=True, slots=True)
class MultiAssemblyColumn:
    """One global alignment column for a multi-read assembly."""

    column_index: int
    consensus_base: str
    resolution: ConflictResolution
    member_cells: tuple[MultiAssemblyMemberCell, ...]
    support_counts: tuple[tuple[str, int], ...] = ()
    quality_sums: tuple[tuple[str, int], ...] = ()
    non_gap_member_count: int = 0
    gap_member_count: int = 0
    ambiguous: bool = False
    consensus_quality: int | None = None


@dataclass(frozen=True, slots=True)
class MultiAssemblyResult:
    """Derived anchored multi-read assembly result."""

    members: tuple[MultiAssemblyMember, ...]
    seed_member_index: int
    accepted: bool
    rejection_reason: str | None
    included_member_indices: tuple[int, ...]
    aligned_member_sequences: tuple[str, ...]
    gapped_consensus: str
    consensus_sequence: str
    columns: tuple[MultiAssemblyColumn, ...] = ()
    included_member_count: int = 0
    excluded_member_count: int = 0
    ambiguous_column_count: int = 0
    # One per base of consensus_sequence.
    consensus_qualities: tuple[int, ...] = ()
    consensus_depths: tuple[int, ...] = ()
    # Reads (file names) left out that join each other: contigs of their own.
    other_contigs: tuple[tuple[str, ...], ...] = ()
    # A multiple alignment with no reference (abi_sauce.msa): which aligner
    # built the columns ("MAFFT v7.505", "built-in"), and why it isn't MAFFT
    # when MAFFT was looked for. None for an assembly.
    aligner: str | None = None
    aligner_note: str | None = None

    @property
    def conflict_count(self) -> int:
        return self.ambiguous_column_count


AssemblyComputationResult: TypeAlias = AssemblyResult | MultiAssemblyResult
