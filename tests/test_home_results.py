from __future__ import annotations

import random

from abi_sauce.alignment_state import AlignmentDefinition
from abi_sauce.assembly_state import AssemblyDefinition
from abi_sauce.home_results import (
    alignment_findings,
    assembly_findings,
    merge_findings,
)
from abi_sauce.home_samples import SampleRow, result_text
from abi_sauce.models import SequenceRecord, SequenceUpload, TraceData
from abi_sauce.services.alignment_compute import compute_saved_alignment
from abi_sauce.services.assembly_compute import compute_saved_assemblies
from abi_sauce.services.batch_parse import ParsedBatch, build_batch_signature
from abi_sauce.services.batch_trim import apply_trim_configs

_RANDOM = random.Random(11)
TEMPLATE = "".join(_RANDOM.choice("ACGT") for _ in range(400))
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _reverse(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


def _record(name: str, sequence: str) -> SequenceRecord:
    return SequenceRecord(
        record_id=name,
        name=name,
        description="",
        sequence=sequence,
        source_format="abi",
        qualities=[50] * len(sequence),
        trace_data=TraceData(
            channels={
                key: [1] * (10 * len(sequence) + 10)
                for key in ("DATA9", "DATA10", "DATA11", "DATA12")
            },
            base_positions=list(range(5, 5 + 10 * len(sequence), 10)),
            channel_order="GATC",
        ),
    )


def _batch(reads: dict[str, str]):
    uploads = tuple(
        SequenceUpload(filename=name, content=name.encode()) for name in reads
    )
    parsed = ParsedBatch(
        uploads=uploads,
        parsed_records={
            name: _record(name.removesuffix(".ab1"), bases)
            for name, bases in reads.items()
        },
        parse_errors={},
        signature=build_batch_signature(uploads),
    )
    return apply_trim_configs(parsed, trim_configs_by_name={})


# S-2's forward read has one base changed at 101 (1-based), under both reads.
_CHANGED = TEMPLATE[:100] + ("A" if TEMPLATE[100] != "A" else "C") + TEMPLATE[101:300]
READS = {
    "S-1_27-F_A1.ab1": TEMPLATE[:300],
    "S-1_1492-R_B1.ab1": _reverse(TEMPLATE[60:400]),
    "S-2_27-F_C1.ab1": _CHANGED,
    "S-2_1492-R_D1.ab1": _reverse(TEMPLATE[60:400]),
    "S-3_27-F_E1.ab1": "".join(_RANDOM.choice("ACGT") for _ in range(300)),
}


def test_each_sample_gets_what_its_assembly_found() -> None:
    batch = _batch(READS)
    definitions = (
        AssemblyDefinition("a1", "S-1", ("S-1_27-F_A1.ab1", "S-1_1492-R_B1.ab1")),
        AssemblyDefinition("a2", "Both", ("S-2_27-F_C1.ab1", "S-2_1492-R_D1.ab1")),
    )
    computed = compute_saved_assemblies(batch, definitions)
    assert assembly_findings(computed["a1"]) == {
        "S-1": "Assembled: 400 bp, no disagreements"
    }
    # Named otherwise than its sample, the assembly says which it is.
    ((sample, text),) = assembly_findings(computed["a2"]).items()
    assert sample == "S-2"
    assert text.startswith("Both: Assembled: 400 bp, ")
    assert text.endswith("1 disagreement")


def test_each_sample_on_a_reference_gets_its_own_count() -> None:
    batch = _batch(READS)
    definition = AlignmentDefinition(
        alignment_id="r1",
        name="Run · ref",
        source_filenames=tuple(READS),
        engine_kind="reference_multi",
        reference_name="ref",
        reference_text=f">ref\n{TEMPLATE}\n",
    )
    findings = alignment_findings(compute_saved_alignment(batch, definition))
    assert findings["S-1"] == "ref: no disagreements"
    assert findings["S-2"] == "ref: 1 disagreement"
    assert findings["S-3"] == "Not placed on ref"


def test_the_result_column_keeps_the_problems_first() -> None:
    merged = merge_findings(
        [
            {"S-1": "Assembled: 400 bp, no disagreements"},
            {"S-1": "ref: no disagreements"},
            # A second alignment on the same reference, agreeing: said once.
            {"S-1": "ref: no disagreements"},
        ]
    )
    row = SampleRow(sample="S-1", reads=(), problems=("Mixed peaks in both reads",))
    assert result_text(row, merged["S-1"]) == (
        "Mixed peaks in both reads · Assembled: 400 bp, no disagreements · "
        "ref: no disagreements"
    )
    assert result_text(row) == "Mixed peaks in both reads"
