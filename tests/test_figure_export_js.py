"""The figure export script goes ahead of the trace and alignment viewers'.

Its top-level names are then the viewers' too, so none may clash; and each
component must load it.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

FRONTEND = Path(__file__).resolve().parents[1] / "abi_sauce" / "trace_viewer_frontend"
_TOP_LEVEL = re.compile(r"^(?:const|let|var|function|class)\s+([A-Za-z_$][\w$]*)", re.M)


def _names(path: Path) -> set[str]:
    return set(_TOP_LEVEL.findall(path.read_text(encoding="utf-8")))


@pytest.mark.parametrize("viewer", ["trace_viewer.js", "alignment_viewer.js"])
def test_figure_export_names_do_not_clash_with_the_viewer(viewer: str) -> None:
    shared = _names(FRONTEND / "figure_export.js")
    assert {"FigureExportPanel", "FigureSvgContext"} <= shared
    assert shared.isdisjoint(_names(FRONTEND / viewer))


@pytest.mark.parametrize(
    ("module", "viewer"),
    [
        ("trace_viewer_component.py", "trace_viewer.js"),
        ("alignment_viewer_component.py", "alignment_viewer.js"),
    ],
)
def test_each_viewer_loads_the_figure_export_first(module: str, viewer: str) -> None:
    source = (FRONTEND.parent / module).read_text(encoding="utf-8")
    shared = source.index('"figure_export.js"')
    assert shared < source.index(f'"{viewer}"')
