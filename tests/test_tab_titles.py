from __future__ import annotations

from abi_sauce.tab_titles import APP_NAME, read_subject, tab_title


def test_a_tab_names_what_is_open_then_the_page() -> None:
    assert (
        tab_title("Sequence Viewer", read_subject("SMP-50_27-F_A1_20221104.ab1"))
        == "SMP-50_27-F · Sequence Viewer"
    )
    assert tab_title("Alignments", "Run 2022-11-04") == "Run 2022-11-04 · Alignments"
    assert tab_title("Sequence Viewer", read_subject("pTEST.gb")) == (
        "pTEST · Sequence Viewer"
    )


def test_a_tab_with_nothing_open_has_the_page_or_the_app() -> None:
    assert tab_title("Assembly", None) == "Assembly"
    assert tab_title("Assembly", "  ") == "Assembly"
    assert tab_title(None) == APP_NAME
    assert read_subject(None) is None


def test_a_long_name_is_cut_so_the_page_still_shows() -> None:
    title = tab_title("Alignments", "x" * 80)
    assert title.endswith("… · Alignments")
    assert len(title) < 70
