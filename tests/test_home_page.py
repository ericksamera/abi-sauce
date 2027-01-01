"""The Home page with reads loaded: its header row and the samples table."""

from __future__ import annotations

from pathlib import Path

from streamlit.testing.v1 import AppTest

from abi_sauce.models import SequenceRecord, SequenceUpload, TraceData
from abi_sauce.services.batch_parse import ParsedBatch, build_batch_signature
from abi_sauce.upload_state import set_active_parsed_batch

_HOME_PAGE = str(Path(__file__).parents[1] / "pages" / "00_home.py")


def _home(reads: dict[str, int]) -> AppTest:
    """Home with reads by file name, each of one quality throughout."""
    uploads = tuple(SequenceUpload(filename=name, content=b"x") for name in reads)
    batch = ParsedBatch(
        uploads=uploads,
        parsed_records={
            name: SequenceRecord(
                record_id=name,
                name=name,
                description="",
                sequence="ACGT" * 50,
                source_format="abi",
                qualities=[quality] * 200,
                trace_data=TraceData(
                    channels={f"DATA{index}": [1] * 2010 for index in range(9, 13)},
                    base_positions=list(range(5, 2005, 10)),
                    channel_order="GATC",
                ),
            )
            for name, quality in reads.items()
        },
        parse_errors={},
        signature=build_batch_signature(uploads),
    )
    state: dict[str, object] = {}
    set_active_parsed_batch(state, batch)
    app = AppTest.from_file(_HOME_PAGE, default_timeout=30)
    for key, value in state.items():
        app.session_state[key] = value
    return app.run()


def test_only_samples_with_a_problem_say_so() -> None:
    app = _home({"S-1_27-F.ab1": 50, "S-2_27-F.ab1": 2})
    assert not app.exception

    table = app.dataframe[0].value
    assert list(table["sample"]) == ["S-1", "S-2"]
    assert "result" not in table
    problems = dict(zip(table["sample"], table["problems"]))
    assert "27-F kept nothing" in problems["S-2"]
    assert "kept nothing" not in problems["S-1"]
    assert all(url.startswith("data:image/svg+xml,") for url in table["kept"])


def test_the_naming_rule_is_shown_only_when_no_primer_was_found() -> None:
    def captions(app: AppTest) -> str:
        return " ".join(caption.value for caption in app.caption)

    assert "file names" not in captions(_home({"S-1_27-F.ab1": 50}))
    assert "No primer label was found" in captions(_home({"colony.ab1": 50}))
