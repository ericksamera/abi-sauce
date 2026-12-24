from __future__ import annotations

from dataclasses import replace
from collections.abc import Callable, Iterable, Sequence
import hashlib
from typing import Any, TypeAlias, TypeVar, cast

import streamlit as st

from abi_sauce.alignment_state import AlignmentDefinition
from abi_sauce.alignment_viewer import (
    ALIGNMENT_VIEWER_PAYLOAD_VERSION,
    AlignmentGrid,
    build_alignment_viewer_payload,
    grid_for_computed_alignment,
    grid_for_computed_assembly,
    grid_from_multi_assembly,
    crop_to_kept,
    reverse_complement_grid,
    trimmed_disagreement_count,
    with_kept_consensus,
    read_on_strand,
    reference_record_for,
    rows_as_samples,
)
from abi_sauce.assembly_compare import (
    ComparedMember,
    assembly_id_of,
    compare_members,
    members_digest,
)
from abi_sauce.assembly_types import AssemblyConfig, AssemblyStrand, MultiAssemblyResult
from abi_sauce.assembly_state import AssemblyDefinition
from abi_sauce.assembly_trace import (
    AssemblyTraceRowSource,
    AssemblyTraceView,
    build_assembly_trace_row_source,
    build_multi_assembly_trace_view,
    build_pairwise_assembly_trace_view,
)
from abi_sauce.chromatogram import (
    ChromatogramColumnView,
    ChromatogramView,
    build_chromatogram_column_view,
    build_chromatogram_view,
)
from abi_sauce.home_results import (
    alignment_findings,
    assembly_findings,
    merge_findings,
)
from abi_sauce.home_samples import SampleRow, build_sample_rows
from abi_sauce.models import SequenceRecord, encode_int_sequence, is_sequence_only
from abi_sauce.msa import aligner_label, find_mafft
from abi_sauce.reference_alignment import normalize_reference
from abi_sauce.services.alignment_compute import (
    ComputedAlignment,
    compute_saved_alignment,
)
from abi_sauce.services.assembly_compute import (
    ComputedAssembly,
    compute_saved_assemblies,
)
from abi_sauce.services.batch_parse import (
    BatchSignature,
    ParsedBatch,
)
from abi_sauce.services.batch_trim import (
    PreparedBatch,
    build_prepared_batch,
    resolve_effective_trim_configs,
)
from abi_sauce.read_qc import (
    ReadQc,
    SecondaryPeaks,
    measure_secondary_peaks,
    summarize_read_qc,
)
from abi_sauce.trace_viewer import (
    build_call_edit_marks,
    build_trace_viewer_payload,
    read_run_details,
)
from abi_sauce.trim_state import (
    BatchTrimState,
    ResolvedBatchTrimInputs,
    resolve_batch_trim_inputs,
)
from abi_sauce.trimming import TrimConfig, TrimResult, trim_sequence_record

# Caching strategy
# ----------------
# * Cache keys are content digests. Trace arrays dominate record size, so their
#   digest is memoized on ``TraceData`` (see ``TraceData.content_digest``); every
#   other record field is hashed on each call, which costs microseconds.
# * Large, read-only results use ``st.cache_resource`` so a cache hit returns the
#   stored object instead of unpickling a copy (``st.cache_data`` deep-copies the
#   whole PreparedBatch, including every trace, on each hit). Callers must treat
#   these results as immutable.
# * Per-record trimming is not cached: trimming a 96-read plate takes a few
#   milliseconds, which is cheaper than any cache lookup for it.
# * Views and figures that pages rebuild on every rerun (chromatogram views,
#   alignment/assembly figures) are cached per input key via
#   ``build_chromatogram_views`` and ``build_cached_figure``, so a click elsewhere
#   on a page does not resample traces or rebuild Plotly figures.

ParsedBatchCacheKey: TypeAlias = tuple[
    BatchSignature,
    tuple[tuple[str, str], ...],
    tuple[tuple[str, str], ...],
]
TrimInputsCacheKey: TypeAlias = tuple[
    TrimConfig | None,
    tuple[tuple[str, TrimConfig], ...],
]
PreparedBatchCacheKey: TypeAlias = tuple[
    ParsedBatchCacheKey,
    tuple[tuple[str, str], ...],
]
AssemblyDefinitionsCacheKey: TypeAlias = tuple[AssemblyDefinition, ...]
ComputedAssemblyCacheKey: TypeAlias = tuple[
    AssemblyDefinition,
    str,
    str | None,
    str | None,
    str | None,
]
AssemblyTraceRowSourceCacheKey: TypeAlias = tuple[str, str, AssemblyStrand]
FigureCacheKey: TypeAlias = tuple[object, ...]
ChromatogramCacheKey: TypeAlias = tuple[str, str]
_Built = TypeVar("_Built")

_PREPARED_BATCH_CACHE_VERSION = 4
_COMPUTED_ASSEMBLIES_CACHE_VERSION = 2
_COMPUTED_ALIGNMENT_CACHE_VERSION = 1
_FIGURE_CACHE_VERSION = 1
_CHROMATOGRAM_VIEWS_CACHE_VERSION = 1
_TRACE_VIEWER_PAYLOAD_CACHE_VERSION = 4
_SECONDARY_PEAKS_CACHE_VERSION = 2
_READ_QC_CACHE_VERSION = 1
_SAMPLE_ROWS_CACHE_VERSION = 2
_ASSEMBLY_TRACE_ROW_SOURCE_CACHE_VERSION = 1
_ASSEMBLY_TRACE_VIEW_CACHE_VERSION = 2
_JOB_FINDINGS_CACHE_VERSION = 1


def build_parsed_batch_cache_key(
    parsed_batch: ParsedBatch,
) -> ParsedBatchCacheKey:
    """Return a stable cache key for one parsed batch."""
    return (
        parsed_batch.signature,
        tuple(
            sorted(
                (
                    source_filename,
                    _sequence_record_cache_digest(record),
                )
                for source_filename, record in parsed_batch.parsed_records.items()
            )
        ),
        tuple(sorted(parsed_batch.parse_errors.items())),
    )


def build_trim_inputs_cache_key(
    resolved_trim_inputs: ResolvedBatchTrimInputs,
) -> TrimInputsCacheKey:
    """Return a stable hashable cache key for resolved batch trim inputs."""
    return (
        resolved_trim_inputs.default_trim_config,
        tuple(sorted(resolved_trim_inputs.trim_configs_by_name.items())),
    )


def build_prepared_batch_cache_key(
    prepared_batch: PreparedBatch,
) -> PreparedBatchCacheKey:
    """Return a stable cache key for one prepared batch."""
    return (
        build_parsed_batch_cache_key(
            ParsedBatch(
                uploads=prepared_batch.uploads,
                parsed_records=prepared_batch.parsed_records,
                parse_errors=prepared_batch.parse_errors,
                signature=prepared_batch.signature,
            )
        ),
        tuple(
            sorted(
                (
                    source_filename,
                    _trim_result_cache_digest(trim_result),
                )
                for source_filename, trim_result in prepared_batch.trim_results.items()
            )
        ),
    )


def build_assembly_definitions_cache_key(
    definitions: Iterable[AssemblyDefinition],
) -> AssemblyDefinitionsCacheKey:
    """Return a stable cache key for saved assembly definitions."""
    return tuple(definitions)


def build_computed_assembly_cache_key(
    computed_assembly: ComputedAssembly,
) -> ComputedAssemblyCacheKey:
    """Return a stable cache key for one computed assembly result."""
    return (
        computed_assembly.definition,
        computed_assembly.status,
        computed_assembly.status_reason,
        (
            None
            if computed_assembly.result is None
            else _stable_repr_digest(computed_assembly.result)
        ),
        (
            None
            if computed_assembly.consensus_record is None
            else _sequence_record_cache_digest(computed_assembly.consensus_record)
        ),
    )


def build_assembly_trace_row_source_cache_key(
    raw_record: SequenceRecord,
    trim_result: TrimResult,
    *,
    strand: AssemblyStrand,
) -> AssemblyTraceRowSourceCacheKey:
    """Return a stable cache key for one aligned-trace row source."""
    return (
        _sequence_record_cache_digest(raw_record),
        _trim_result_cache_digest(trim_result),
        strand,
    )


def clear_streamlit_caches() -> None:
    """Clear every cache used by this module (data and resource caches)."""
    st.cache_data.clear()
    st.cache_resource.clear()


# Large alignment figures hold ~25 MB each; a handful covers the active views.
@st.cache_resource(show_spinner=False, max_entries=8)
def _build_figure_cached(
    *,
    cache_version: int,
    figure_key: FigureCacheKey,
    _build: Callable[[], object],
) -> object:
    """Build one figure per key (see ``build_cached_figure``)."""
    return _build()


def build_cached_figure(
    *,
    figure_key: FigureCacheKey,
    build: Callable[[], _Built],
) -> _Built:
    """Build a Plotly figure once per key and reuse it on later reruns.

    ``figure_key`` must capture every input ``build`` depends on. The figure is
    shared across reruns and sessions, so apply all layout changes inside
    ``build`` and never mutate the returned figure. ``build`` may return
    ``None`` (e.g. when its view cannot be built); that result is cached too.
    """
    return cast(
        _Built,
        _build_figure_cached(
            cache_version=_FIGURE_CACHE_VERSION,
            figure_key=figure_key,
            _build=build,
        ),
    )


def _viewer_payload(
    grid: AlignmentGrid,
    prepared_batch: PreparedBatch,
    *,
    item_id: str,
    title: str,
    reference_record: SequenceRecord | None = None,
    sample_name: str | None = None,
    position_offset: int = 0,
    hidden_disagreements: int = 0,
    group_by_name: bool = True,
) -> dict[str, Any]:
    """The viewer payload of ``grid``, with each read's trace and trims."""
    row_sources = {
        row.source_filename: build_assembly_trace_row_source_for_member(
            prepared_batch.parsed_records[row.source_filename],
            prepared_batch.trim_results[row.source_filename],
            strand=cast(AssemblyStrand, row.strand),
        )
        for row in grid.rows
        if row.source_filename in prepared_batch.parsed_records
        and row.source_filename in prepared_batch.trim_results
        and prepared_batch.parsed_records[row.source_filename].trace_data is not None
    }
    row_reads = {
        row.source_filename: read_on_strand(
            prepared_batch.parsed_records[row.source_filename],
            prepared_batch.trim_results[row.source_filename],
            strand=row.strand,
        )
        for row in grid.rows
        if row.source_filename in prepared_batch.parsed_records
        and row.source_filename in prepared_batch.trim_results
    }
    return build_alignment_viewer_payload(
        grid,
        alignment_id=item_id,
        title=title,
        row_sources=row_sources,
        reference_record=reference_record,
        row_reads=row_reads,
        sample_name=sample_name,
        position_offset=position_offset,
        hidden_disagreements=hidden_disagreements,
        group_by_name=group_by_name,
    )


def build_alignment_viewer_payload_for(
    computed_alignment: ComputedAlignment,
    prepared_batch: PreparedBatch,
) -> dict[str, Any] | None:
    """The alignment viewer's payload for one computed alignment, cached.

    The reference's features come from a loaded FASTA/GenBank/ApE record with
    the same sequence, if there is one.
    """
    grid = grid_for_computed_alignment(computed_alignment)
    if grid is None:
        return None
    definition = computed_alignment.definition
    # Judged by the same rule as assemblies: which disagreements are worth a look.
    grid = replace(
        grid,
        disagreement_min_quality=definition.assembly_config.disagreement_min_quality,
        mixed_min_reads=definition.assembly_config.mixed_min_reads,
    )
    reference_record: SequenceRecord | None = None
    if definition.reference_text:
        try:
            _name, reference_sequence = normalize_reference(definition.reference_text)
        except ValueError:
            reference_sequence = ""
        if reference_sequence:
            reference_record = reference_record_for(
                reference_sequence, prepared_batch.parsed_records
            )

    return build_cached_figure(
        figure_key=(
            "alignment_viewer",
            ALIGNMENT_VIEWER_PAYLOAD_VERSION,
            build_prepared_batch_cache_key(prepared_batch),
            definition,
            (
                None
                if reference_record is None
                else _sequence_record_cache_digest(reference_record)
            ),
        ),
        build=lambda: _viewer_payload(
            grid,
            prepared_batch,
            item_id=definition.alignment_id,
            title=definition.name,
            reference_record=reference_record,
            group_by_name=definition.group_by_name,
        ),
    )


def build_assembly_viewer_payload_for(
    computed_assembly: ComputedAssembly,
    prepared_batch: PreparedBatch,
    *,
    show_trimmed_ends: bool = True,
) -> dict[str, Any] | None:
    """The alignment viewer's payload for one computed assembly, cached.

    An assembly's reads are one template, so they are one sample, named after
    the assembly; reads disagreeing are conflicts within it. Its consensus
    ends, once trimmed, are greyed, or left out with ``show_trimmed_ends``
    False; positions count the whole consensus either way.
    """
    grid = grid_for_computed_assembly(computed_assembly)
    if grid is None:
        return None
    grid = replace(
        with_kept_consensus(grid, computed_assembly.kept),
        disagreement_min_quality=(
            computed_assembly.definition.config.disagreement_min_quality
        ),
        mixed_min_reads=computed_assembly.definition.config.mixed_min_reads,
    )
    if computed_assembly.flipped:
        grid = reverse_complement_grid(
            grid,
            kept_lengths={
                row.source_filename: prepared_batch.trim_results[
                    row.source_filename
                ].trimmed_length
                for row in grid.rows
                if row.source_filename in prepared_batch.trim_results
            },
        )
    position_offset = hidden_disagreements = 0
    if not show_trimmed_ends:
        hidden_disagreements = trimmed_disagreement_count(grid)
        grid, position_offset = crop_to_kept(grid)
    definition = computed_assembly.definition
    return build_cached_figure(
        figure_key=(
            "assembly_viewer",
            ALIGNMENT_VIEWER_PAYLOAD_VERSION,
            build_prepared_batch_cache_key(prepared_batch),
            definition,
            show_trimmed_ends,
        ),
        build=lambda: _viewer_payload(
            grid,
            prepared_batch,
            item_id=definition.assembly_id,
            title=definition.name,
            sample_name=definition.name,
            position_offset=position_offset,
            hidden_disagreements=hidden_disagreements,
        ),
    )


COMPARE_VIEWER_ID = "assemblies.compare"


def build_assembly_comparison(
    members: Sequence[ComparedMember],
) -> tuple[MultiAssemblyResult, dict[str, Any] | None]:
    """Compare assemblies (abi_sauce.assembly_compare), cached: the multiple
    alignment of the members, and the viewer's payload (None when nothing
    could be aligned). The viewer opens on the Samples tab."""
    aligner = aligner_label(find_mafft())

    def build() -> tuple[MultiAssemblyResult, dict[str, Any] | None]:
        result = compare_members(members)
        if not result.columns:
            return result, None
        grid = replace(
            grid_from_multi_assembly(result),
            kind="msa",
            disagreement_min_quality=AssemblyConfig().disagreement_min_quality,
            mixed_min_reads=AssemblyConfig().mixed_min_reads,
        )
        about = {member.name: member.about for member in members}
        # Each assembly is its own sample: their names are not guessed at.
        payload = build_alignment_viewer_payload(
            grid,
            alignment_id=COMPARE_VIEWER_ID,
            title="Assemblies compared",
            sample_abouts=[
                about.get(sample.name, "") for sample in rows_as_samples(grid.rows)
            ],
            group_by_name=False,
        )
        payload["open_labels"] = {
            member.key: "Open this assembly"
            for member in members
            if assembly_id_of(member.key) is not None
        }
        payload["open_tab"] = "tree"
        payload["row_noun"] = "sequence"
        return result, payload

    return build_cached_figure(
        figure_key=(
            "assembly_compare",
            ALIGNMENT_VIEWER_PAYLOAD_VERSION,
            aligner,
            members_digest(members),
        ),
        build=build,
    )


def build_chromatogram_cache_key(
    record: SequenceRecord,
    trim_result: TrimResult,
) -> ChromatogramCacheKey:
    """Return a stable cache key for one record's chromatogram views."""
    return (
        _sequence_record_cache_digest(record),
        _trim_result_cache_digest(trim_result),
    )


@st.cache_resource(show_spinner=False, max_entries=32)
def _build_chromatogram_views_cached(
    *,
    cache_version: int,
    chromatogram_key: ChromatogramCacheKey,
    _record: SequenceRecord,
    _trim_result: TrimResult,
) -> tuple[ChromatogramView, ChromatogramColumnView]:
    """Return the raw and column chromatogram views for one record and trim."""
    raw_view = build_chromatogram_view(_record, _trim_result)
    return (
        raw_view,
        build_chromatogram_column_view(_record, _trim_result, raw_view=raw_view),
    )


def build_chromatogram_views(
    record: SequenceRecord,
    trim_result: TrimResult,
) -> tuple[ChromatogramView, ChromatogramColumnView]:
    """Return cached raw and column chromatogram views (treat as read-only)."""
    return _build_chromatogram_views_cached(
        cache_version=_CHROMATOGRAM_VIEWS_CACHE_VERSION,
        chromatogram_key=build_chromatogram_cache_key(record, trim_result),
        _record=record,
        _trim_result=trim_result,
    )


@st.cache_resource(show_spinner=False, max_entries=32)
def _build_trace_viewer_payload_cached(
    *,
    cache_version: int,
    chromatogram_key: ChromatogramCacheKey,
    record_name: str,
    min_length: int,
    _record: SequenceRecord,
    _trim_result: TrimResult,
) -> tuple[dict[str, object] | None, str | None]:
    """Return the trace viewer payload (or the reason it can't be drawn)."""
    raw_view = build_chromatogram_view(_record, _trim_result)
    if not raw_view.is_renderable:
        return (None, raw_view.render_failure_reason)
    secondary_peaks = secondary_peaks_for_record(_record)
    return (
        build_trace_viewer_payload(
            raw_view,
            _trim_result,
            record_name=record_name,
            display_name=_record.name,
            orientation=_record.orientation,
            qualities=_record.qualities,
            min_length=min_length,
            secondary_peaks=secondary_peaks,
            flags=summarize_read_qc(
                _record,
                _trim_result,
                secondary_peaks=secondary_peaks,
            ).flags,
            call_marks=build_call_edit_marks(
                _record, trace_length=raw_view.trace_length
            ),
            run=read_run_details(_record),
        ),
        None,
    )


@st.cache_resource(show_spinner=False, max_entries=512)
def _secondary_peaks_cached(
    *,
    cache_version: int,
    record_digest: str,
    _record: SequenceRecord,
) -> SecondaryPeaks:
    return measure_secondary_peaks(_record)


def secondary_peaks_for_record(record: SequenceRecord) -> SecondaryPeaks:
    """Return cached secondary-peak measurements (independent of the trim)."""
    return _secondary_peaks_cached(
        cache_version=_SECONDARY_PEAKS_CACHE_VERSION,
        record_digest=_sequence_record_cache_digest(record),
        _record=record,
    )


@st.cache_resource(show_spinner=False, max_entries=8)
def _read_qc_by_record_cached(
    *,
    cache_version: int,
    prepared_batch_key: PreparedBatchCacheKey,
    _prepared_batch: PreparedBatch,
) -> dict[str, ReadQc]:
    return {
        name: summarize_read_qc(
            record,
            _prepared_batch.trim_results[name],
            secondary_peaks=secondary_peaks_for_record(record),
        )
        for name, record in _prepared_batch.parsed_records.items()
    }


def read_qc_by_record(prepared_batch: PreparedBatch) -> dict[str, ReadQc]:
    """Return the cached QC summary of every read in a prepared batch."""
    return _read_qc_by_record_cached(
        cache_version=_READ_QC_CACHE_VERSION,
        prepared_batch_key=build_prepared_batch_cache_key(prepared_batch),
        _prepared_batch=prepared_batch,
    )


@st.cache_resource(show_spinner=False, max_entries=8)
def _sample_rows_cached(
    *,
    cache_version: int,
    prepared_batch_key: PreparedBatchCacheKey,
    _prepared_batch: PreparedBatch,
) -> tuple[SampleRow, ...]:
    reads = [
        name
        for name, record in _prepared_batch.parsed_records.items()
        if not is_sequence_only(record)
    ]
    return build_sample_rows(
        reads,
        qc_by_read=read_qc_by_record(_prepared_batch),
        kept={
            name: _prepared_batch.trim_results[name].record.sequence for name in reads
        },
        edits={
            name: edits.count
            for name in reads
            if (edits := _prepared_batch.parsed_records[name].call_edits) is not None
        },
    )


def sample_rows_for_batch(prepared_batch: PreparedBatch) -> tuple[SampleRow, ...]:
    """Return the Home page's sample rows for a prepared batch (cached)."""
    return _sample_rows_cached(
        cache_version=_SAMPLE_ROWS_CACHE_VERSION,
        prepared_batch_key=build_prepared_batch_cache_key(prepared_batch),
        _prepared_batch=prepared_batch,
    )


def build_trace_viewer_payload_for_record(
    record: SequenceRecord,
    trim_result: TrimResult,
    *,
    record_name: str,
    min_length: int,
) -> tuple[dict[str, object] | None, str | None]:
    """Return the cached sample-viewer payload (treat as read-only).

    The second item is the render-failure reason when the record has no
    drawable trace.
    """
    return _build_trace_viewer_payload_cached(
        cache_version=_TRACE_VIEWER_PAYLOAD_CACHE_VERSION,
        chromatogram_key=build_chromatogram_cache_key(record, trim_result),
        record_name=record_name,
        min_length=min_length,
        _record=record,
        _trim_result=trim_result,
    )


@st.cache_resource(show_spinner=False, max_entries=64)
def _build_assembly_trace_row_source_cached(
    *,
    cache_version: int,
    row_source_key: AssemblyTraceRowSourceCacheKey,
    _raw_record: SequenceRecord,
    _trim_result: TrimResult,
) -> AssemblyTraceRowSource:
    """Return a cached aligned-trace row source for one member."""
    _record_digest, _trim_digest, strand = row_source_key
    return build_assembly_trace_row_source(
        raw_record=_raw_record,
        trim_result=_trim_result,
        strand=strand,
    )


def build_assembly_trace_row_source_for_member(
    raw_record: SequenceRecord,
    trim_result: TrimResult,
    *,
    strand: AssemblyStrand,
) -> AssemblyTraceRowSource:
    """Return a cached aligned-trace row source for one assembly member."""
    return _build_assembly_trace_row_source_cached(
        cache_version=_ASSEMBLY_TRACE_ROW_SOURCE_CACHE_VERSION,
        row_source_key=build_assembly_trace_row_source_cache_key(
            raw_record,
            trim_result,
            strand=strand,
        ),
        _raw_record=raw_record,
        _trim_result=trim_result,
    )


@st.cache_resource(show_spinner=False, max_entries=16)
def _prepare_batch_cached(
    *,
    cache_version: int,
    parsed_batch_key: ParsedBatchCacheKey,
    trim_inputs_key: TrimInputsCacheKey,
    _parsed_batch: ParsedBatch,
    _resolved_trim_inputs: ResolvedBatchTrimInputs,
) -> PreparedBatch:
    """Return one prepared batch for a parsed batch plus resolved trim inputs.

    Cached as a shared resource: the returned PreparedBatch must not be mutated.
    """
    effective_trim_configs_by_name = resolve_effective_trim_configs(
        _parsed_batch,
        default_trim_config=_resolved_trim_inputs.default_trim_config,
        trim_configs_by_name=_resolved_trim_inputs.trim_configs_by_name,
    )
    trim_results = {
        source_filename: trim_sequence_record(
            _parsed_batch.parsed_records[source_filename],
            effective_trim_configs_by_name[source_filename],
        )
        for source_filename in _parsed_batch.parsed_records
    }
    return build_prepared_batch(
        _parsed_batch,
        trim_results=trim_results,
    )


def prepare_batch_for_trim_inputs(
    parsed_batch: ParsedBatch,
    resolved_trim_inputs: ResolvedBatchTrimInputs,
) -> PreparedBatch:
    """Return a cached prepared batch for the current parsed batch and trim inputs."""
    return _prepare_batch_cached(
        cache_version=_PREPARED_BATCH_CACHE_VERSION,
        parsed_batch_key=build_parsed_batch_cache_key(parsed_batch),
        trim_inputs_key=build_trim_inputs_cache_key(resolved_trim_inputs),
        _parsed_batch=parsed_batch,
        _resolved_trim_inputs=resolved_trim_inputs,
    )


def prepare_batch_for_trim_state(
    parsed_batch: ParsedBatch,
    trim_state: BatchTrimState,
) -> PreparedBatch:
    """Resolve batch trim state and return the cached prepared batch."""
    return prepare_batch_for_trim_inputs(
        parsed_batch,
        resolve_batch_trim_inputs(trim_state),
    )


@st.cache_resource(show_spinner=False, max_entries=16)
def _compute_saved_assemblies_cached(
    *,
    cache_version: int,
    prepared_batch_key: PreparedBatchCacheKey,
    definitions_key: AssemblyDefinitionsCacheKey,
    _prepared_batch: PreparedBatch,
    _definitions: tuple[AssemblyDefinition, ...],
) -> dict[str, ComputedAssembly]:
    """Return saved assemblies recomputed against one prepared batch."""
    return compute_saved_assemblies(_prepared_batch, _definitions)


def compute_saved_assemblies_for_definitions(
    prepared_batch: PreparedBatch,
    definitions: Iterable[AssemblyDefinition],
) -> dict[str, ComputedAssembly]:
    """Return cached saved-assembly results for the current prepared batch."""
    definitions_tuple = tuple(definitions)
    return _compute_saved_assemblies_cached(
        cache_version=_COMPUTED_ASSEMBLIES_CACHE_VERSION,
        prepared_batch_key=build_prepared_batch_cache_key(prepared_batch),
        definitions_key=build_assembly_definitions_cache_key(definitions_tuple),
        _prepared_batch=prepared_batch,
        _definitions=definitions_tuple,
    )


# A multi-read reference result with trace views is ~20-25 MB, so keep few entries.
@st.cache_resource(show_spinner=False, max_entries=16)
def _compute_saved_alignment_cached(
    *,
    cache_version: int,
    prepared_batch_key: PreparedBatchCacheKey,
    definition: AlignmentDefinition,
    _prepared_batch: PreparedBatch,
) -> ComputedAlignment:
    """Return one saved alignment resolved against one prepared batch.

    Cached as a shared resource: the returned ComputedAlignment must not be mutated.
    """
    return compute_saved_alignment(_prepared_batch, definition)


def compute_saved_alignment_for_definition(
    prepared_batch: PreparedBatch,
    definition: AlignmentDefinition,
) -> ComputedAlignment:
    """Return the cached result for one saved alignment definition."""
    return _compute_saved_alignment_cached(
        cache_version=_COMPUTED_ALIGNMENT_CACHE_VERSION,
        prepared_batch_key=build_prepared_batch_cache_key(prepared_batch),
        definition=definition,
        _prepared_batch=prepared_batch,
    )


@st.cache_resource(show_spinner=False, max_entries=16)
def _assembly_findings_cached(
    *,
    cache_version: int,
    prepared_batch_key: PreparedBatchCacheKey,
    definitions_key: AssemblyDefinitionsCacheKey,
    _prepared_batch: PreparedBatch,
    _definitions: tuple[AssemblyDefinition, ...],
) -> tuple[dict[str, str], ...]:
    computed = compute_saved_assemblies_for_definitions(_prepared_batch, _definitions)
    return tuple(
        assembly_findings(computed[definition.assembly_id])
        for definition in _definitions
        if definition.assembly_id in computed
    )


# Small: only the text each sample gets, not the alignment.
@st.cache_resource(show_spinner=False, max_entries=128)
def _alignment_findings_cached(
    *,
    cache_version: int,
    prepared_batch_key: PreparedBatchCacheKey,
    definition: AlignmentDefinition,
    _prepared_batch: PreparedBatch,
) -> dict[str, str]:
    return alignment_findings(
        compute_saved_alignment_for_definition(_prepared_batch, definition)
    )


def job_findings_for_samples(
    prepared_batch: PreparedBatch,
    *,
    assemblies: Iterable[AssemblyDefinition],
    alignments: Iterable[AlignmentDefinition],
) -> dict[str, tuple[str, ...]]:
    """What each sample's assemblies and alignments on a reference found, for Home.

    An alignment is computed here only the first time (its findings are kept),
    as the Alignments page would when it is opened.
    """
    prepared_batch_key = build_prepared_batch_cache_key(prepared_batch)
    assembly_definitions = tuple(assemblies)
    found: list[dict[str, str]] = list(
        _assembly_findings_cached(
            cache_version=_JOB_FINDINGS_CACHE_VERSION,
            prepared_batch_key=prepared_batch_key,
            definitions_key=build_assembly_definitions_cache_key(assembly_definitions),
            _prepared_batch=prepared_batch,
            _definitions=assembly_definitions,
        )
        if assembly_definitions
        else ()
    )
    for definition in alignments:
        if not definition.reference_text:
            continue
        found.append(
            _alignment_findings_cached(
                cache_version=_JOB_FINDINGS_CACHE_VERSION,
                prepared_batch_key=prepared_batch_key,
                definition=definition,
                _prepared_batch=prepared_batch,
            )
        )
    return merge_findings(found)


@st.cache_resource(show_spinner=False, max_entries=16)
def _build_selected_assembly_trace_view_cached(
    *,
    cache_version: int,
    prepared_batch_key: PreparedBatchCacheKey,
    computed_assembly_key: ComputedAssemblyCacheKey,
    cell_width: float,
    samples_per_cell: int | None,
    trace_row_height: float,
    _prepared_batch: PreparedBatch,
    _computed_assembly: ComputedAssembly,
) -> AssemblyTraceView | None:
    """Return a cached aligned trace view for one selected computed assembly."""
    result = _computed_assembly.result
    if result is None:
        return None

    if isinstance(result, MultiAssemblyResult):
        row_sources_by_member_index = {
            member.member_index: build_assembly_trace_row_source_for_member(
                _prepared_batch.parsed_records[member.source_filename],
                _prepared_batch.trim_results[member.source_filename],
                strand=member.chosen_orientation,
            )
            for member in result.members
            if member.included
        }
        return build_multi_assembly_trace_view(
            result=result,
            raw_records_by_source_filename=_prepared_batch.parsed_records,
            trim_results_by_source_filename=_prepared_batch.trim_results,
            cell_width=cell_width,
            samples_per_cell=samples_per_cell,
            trace_row_height=trace_row_height,
            row_sources_by_member_index=row_sources_by_member_index,
        )

    source_filenames = _computed_assembly.definition.source_filenames
    if len(source_filenames) != 2:
        return None
    left_source_filename, right_source_filename = source_filenames
    left_row_source = build_assembly_trace_row_source_for_member(
        _prepared_batch.parsed_records[left_source_filename],
        _prepared_batch.trim_results[left_source_filename],
        strand="forward",
    )
    right_row_source = build_assembly_trace_row_source_for_member(
        _prepared_batch.parsed_records[right_source_filename],
        _prepared_batch.trim_results[right_source_filename],
        strand=result.chosen_right_orientation,
    )
    return build_pairwise_assembly_trace_view(
        result=result,
        left_source_filename=left_source_filename,
        left_raw_record=_prepared_batch.parsed_records[left_source_filename],
        left_trim_result=_prepared_batch.trim_results[left_source_filename],
        right_source_filename=right_source_filename,
        right_raw_record=_prepared_batch.parsed_records[right_source_filename],
        right_trim_result=_prepared_batch.trim_results[right_source_filename],
        cell_width=cell_width,
        samples_per_cell=samples_per_cell,
        trace_row_height=trace_row_height,
        left_row_source=left_row_source,
        right_row_source=right_row_source,
    )


def build_selected_assembly_trace_view(
    prepared_batch: PreparedBatch,
    computed_assembly: ComputedAssembly,
    *,
    cell_width: float = 1.0,
    samples_per_cell: int | None = None,
    trace_row_height: float = 3.0,
) -> AssemblyTraceView | None:
    """Return a cached aligned trace view for the selected assembly."""
    return _build_selected_assembly_trace_view_cached(
        cache_version=_ASSEMBLY_TRACE_VIEW_CACHE_VERSION,
        prepared_batch_key=build_prepared_batch_cache_key(prepared_batch),
        computed_assembly_key=build_computed_assembly_cache_key(computed_assembly),
        cell_width=cell_width,
        samples_per_cell=samples_per_cell,
        trace_row_height=trace_row_height,
        _prepared_batch=prepared_batch,
        _computed_assembly=computed_assembly,
    )


def _sequence_record_cache_digest(record: SequenceRecord) -> str:
    hasher = hashlib.blake2b(digest_size=16)
    hasher.update(
        repr(
            (
                record.record_id,
                record.name,
                record.description,
                record.sequence,
                record.source_format,
                record.orientation,
                record.topology,
                record.features,
                record.call_edits,
            )
        ).encode("utf-8")
    )
    hasher.update(b"\x00qualities\x00")
    hasher.update(
        b"none" if record.qualities is None else encode_int_sequence(record.qualities)
    )
    hasher.update(b"\x00trace\x00")
    hasher.update(
        b"none"
        if record.trace_data is None
        else record.trace_data.content_digest().encode("ascii")
    )
    hasher.update(b"\x00annotations\x00")
    hasher.update(repr(_annotations_cache_snapshot(record.annotations)).encode("utf-8"))
    return hasher.hexdigest()


def _trim_result_cache_digest(trim_result: TrimResult) -> str:
    snapshot = (
        _sequence_record_cache_digest(trim_result.record),
        trim_result.original_length,
        trim_result.trimmed_length,
        trim_result.bases_removed_left,
        trim_result.bases_removed_right,
        trim_result.passed_min_length,
        trim_result.fixed_bases_removed_left,
        trim_result.fixed_bases_removed_right,
        trim_result.quality_bases_removed_left,
        trim_result.quality_bases_removed_right,
    )
    return _stable_repr_digest(snapshot)


def _annotations_cache_snapshot(
    annotations: dict[str, object],
) -> tuple[tuple[str, str], ...]:
    return tuple(
        sorted(
            (
                str(key),
                _stable_repr_digest(value),
            )
            for key, value in annotations.items()
        )
    )


def _stable_repr_digest(value: object) -> str:
    return hashlib.blake2b(
        repr(value).encode("utf-8"),
        digest_size=16,
    ).hexdigest()
