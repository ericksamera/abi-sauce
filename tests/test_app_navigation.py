from __future__ import annotations

from pathlib import Path
from typing import Any
from unittest.mock import patch

import streamlit as st
from streamlit.testing.v1 import AppTest

from abi_sauce.models import SequenceUpload
from abi_sauce.services.batch_parse import parse_uploads
from abi_sauce.upload_state import set_active_parsed_batch
from tests.test_trace_viewer import _make_record

_APP = str(Path(__file__).resolve().parents[1] / "app.py")
_VIEWER = "pages/01_sequence_viewer.py"


def _run_and_list_pages(app: AppTest) -> dict[str, str]:
    """Run the app and return each page it gives st.navigation, with its visibility."""
    calls: list[Any] = []
    navigation = st.navigation

    def spy(pages: Any, **kwargs: Any) -> Any:
        calls.append(pages)
        return navigation(pages, **kwargs)

    with patch.object(st, "navigation", spy):
        app.run()
    return {page.title: page.visibility for page in calls[-1]}


def _loaded_state() -> dict[str, Any]:
    records = {"a.ab1": _make_record(length=60, seed=1)}
    batch = parse_uploads(
        [SequenceUpload(name, b"x") for name in records],
        parse_upload=lambda upload: records[upload.filename],
    )
    state: dict[str, Any] = {}
    set_active_parsed_batch(state, batch)
    return state


def test_with_nothing_loaded_the_sequence_viewer_is_hidden() -> None:
    app = AppTest.from_file(_APP, default_timeout=30)

    pages = _run_and_list_pages(app)

    assert pages == {"Home": "visible", "Sequence Viewer": "hidden"}
    assert not app.exception
    assert any(
        "appear at the top once files are loaded" in caption.value
        for caption in app.caption
    )


def test_a_reload_on_the_hidden_viewer_goes_home() -> None:
    app = AppTest.from_file(_APP, default_timeout=30).run()

    app.switch_page(_VIEWER).run()

    assert not app.exception
    assert [title.value for title in app.title] == ["ABI Sauce"]
    assert any(
        "appear at the top once files are loaded" in caption.value
        for caption in app.caption
    )


def test_with_files_loaded_every_page_is_listed() -> None:
    app = AppTest.from_file(_APP, default_timeout=30)
    for key, value in _loaded_state().items():
        app.session_state[key] = value

    pages = _run_and_list_pages(app)

    assert pages == {
        "Home": "visible",
        "Sequence Viewer": "visible",
        "Alignments": "visible",
        "Assembly": "visible",
    }
    app.switch_page(_VIEWER).run()
    assert not app.exception
