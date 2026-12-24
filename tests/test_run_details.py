from __future__ import annotations

from abi_sauce.models import SequenceRecord
from abi_sauce.trace_viewer import read_run_details


def _record(annotations: dict[str, object]) -> SequenceRecord:
    return SequenceRecord(
        record_id="r",
        name="r",
        description="",
        sequence="ACGT",
        source_format="abi",
        qualities=None,
        trace_data=None,
        annotations=annotations,
    )


def test_read_details_name_the_run_and_the_base_callers_scores() -> None:
    # Biopython gives the instrument and well as bytes, and a blank run start
    # as " " when the file has none.
    record = _record(
        {
            "machine_model": b"3730",
            "sample_well": b"B1",
            "run_start": "2024-03-12 09:41:07",
            "trace_score": 48,
            "pup_score": 31,
            "crl_score": 820,
        }
    )
    assert read_run_details(record) == {
        "instrument": "3730",
        "well": "B1",
        "run_start": "2024-03-12 09:41:07",
        "trace_score": 48,
        "pup_score": 31,
        "crl_score": 820,
    }
    assert read_run_details(_record({"run_start": " ", "crl_score": None})) == {}
