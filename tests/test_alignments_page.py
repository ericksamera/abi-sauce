"""The Alignments page: which alignment it shows."""

from __future__ import annotations

import json

from streamlit.testing.v1 import AppTest

from abi_sauce.alignment_state import create_alignment_definition
from abi_sauce.upload_state import set_active_parsed_batch
from tests.test_alignment_viewer import _ALIGNMENTS_PAGE, _alignment_batch


def test_a_new_alignment_is_shown_once_created() -> None:
    batch, reference = _alignment_batch()
    state: dict[str, object] = {}
    set_active_parsed_batch(state, batch)
    app = AppTest.from_file(_ALIGNMENTS_PAGE, default_timeout=30)
    for key, value in state.items():
        app.session_state[key] = value
    app.run()

    def shown_title() -> str:
        (viewer,) = [
            element
            for element in app.main
            if element.type == "bidi_component"
            and element.proto.component_name == "abi_sauce_alignment_viewer"  # type: ignore[attr-defined]
        ]
        return str(json.loads(viewer.proto.json)["title"])  # type: ignore[attr-defined]

    for name, reads in (("first", ("a.ab1", "b.ab1")), ("second", ("a.ab1",))):
        create_alignment_definition(
            app.session_state,
            name=name,
            source_filenames=reads,
            engine_kind="reference_multi" if len(reads) > 1 else "reference_single",
            reference_name="ref",
            reference_text=f">ref\n{reference}",
        )
        app.run()
        assert not app.exception
        # Before, the picker kept showing the first alignment.
        assert shown_title() == name

    # Picking from the selectbox still works.
    app.selectbox(key="alignments.selected_alignment_widget").select_index(0).run()
    assert shown_title() == "first"
