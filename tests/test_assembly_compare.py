"""Compare assemblies: each assembly's consensus, aligned with the others."""

from __future__ import annotations

import random

from abi_sauce.assembly_compare import (
    assembly_id_of,
    assembly_key,
    compare_members,
    compared_members,
    format_compared_fasta,
)
from abi_sauce.assembly_state import (
    create_assembly_definition,
    read_assembly_session_state,
)
from abi_sauce.assembly_types import AssemblyConfig
from abi_sauce.models import SequenceRecord, SequenceUpload
from abi_sauce.services.assembly_compute import ComputedAssembly
from abi_sauce.services.batch_parse import parse_uploads
from abi_sauce.upload_state import set_active_parsed_batch
from tests.test_alignment_viewer import _read
from tests.test_assembly_page import _ASSEMBLY_PAGE, _reverse
from tests.test_read_navigation import _component_payload


def _consensus(name: str, sequence: str, quality: int = 50) -> SequenceRecord:
    return SequenceRecord(
        record_id=name,
        name=name,
        description="",
        sequence=sequence,
        source_format="assembly",
        qualities=[quality] * len(sequence),
        trace_data=None,
    )


def _computed(assembly_id: str, name: str, record: SequenceRecord | None):
    from abi_sauce.assembly_state import AssemblyDefinition

    return ComputedAssembly(
        definition=AssemblyDefinition(
            assembly_id=assembly_id,
            name=name,
            source_filenames=("a.ab1", "b.ab1"),
        ),
        result=None,
        status="ok" if record is not None else "rejected",
        status_reason=None if record is not None else "no overlap",
        consensus_record=record,
    )


def _isolates(seed: int = 9) -> dict[str, str]:
    rng = random.Random(seed)
    root = [rng.choice("ACGT") for _ in range(600)]

    def mutate(sequence: list[str], count: int) -> list[str]:
        out = list(sequence)
        for _ in range(count):
            index = rng.randrange(30, 570)
            out[index] = rng.choice([b for b in "ACGT" if b != out[index]])
        return out

    a, b = mutate(root, 20), mutate(root, 20)
    return {
        "TBG-03": "".join(mutate(a, 2)),
        "TBG-15": "".join(mutate(a, 2)),
        "TBG-40": "".join(mutate(b, 2)),
    }


def test_members_are_named_once_and_unusable_picks_say_why() -> None:
    computed = {
        "x": _computed("x", "TBG-03", _consensus("TBG-03", "ACGT" * 30)),
        "y": _computed("y", "TBG-03", _consensus("TBG-03", "ACGA" * 30)),
        "z": _computed("z", "TBG-99", None),
    }
    strain = SequenceRecord(
        record_id="Bsub",
        name="B_subtilis_T",
        description="",
        sequence="ACGT" * 30,
        source_format="fasta",
    )
    members, unusable = compared_members(
        computed, ["x", "y", "z"], {"strains.fasta": strain}, ["strains.fasta"]
    )
    assert [member.name for member in members] == [
        "TBG-03",
        "TBG-03 (2)",
        "B_subtilis_T",
    ]
    assert [member.key for member in members] == [
        assembly_key("x"),
        assembly_key("y"),
        "strains.fasta",
    ]
    assert members[0].about == "an assembly of 2 reads"
    assert members[2].about == "a loaded sequence"
    assert members[2].record.qualities is None
    assert [(item.name, item.reason) for item in unusable] == [("TBG-99", "no overlap")]
    assert assembly_id_of(assembly_key("y")) == "y"
    assert assembly_id_of("strains.fasta") is None


def test_consensus_sequences_are_aligned_with_each_other() -> None:
    isolates = _isolates()
    computed = {
        name: _computed(name, name, _consensus(name, sequence))
        for name, sequence in isolates.items()
    }
    # One assembly reads on the other strand: it is turned round.
    computed["TBG-40"] = _computed(
        "TBG-40", "TBG-40", _consensus("TBG-40", _reverse(isolates["TBG-40"]))
    )
    members, _unusable = compared_members(computed, list(computed), {}, [])
    result = compare_members(members, look_for_mafft=False)
    assert result.accepted
    assert result.included_member_count == 3
    fasta = format_compared_fasta(result)
    assert fasta.count(">") == 3
    assert ">TBG-40" in fasta


def _compare_app():
    from streamlit.testing.v1 import AppTest

    isolates = _isolates(11)
    records = {}
    for index, (name, sequence) in enumerate(isolates.items()):
        records[f"{'ABC'[index]}1_{name}_27F.ab1"] = _read(name, sequence[:380])
        records[f"{'ABC'[index]}2_{name}_1492R.ab1"] = _read(
            name, _reverse(sequence[220:])
        )
    records["strains.fasta"] = SequenceRecord(
        record_id="Bsub",
        name="B_subtilis_T",
        description="",
        sequence=isolates["TBG-03"][:300] + "A" + isolates["TBG-03"][301:],
        source_format="fasta",
    )
    batch = parse_uploads(
        [SequenceUpload(name, b"x") for name in records],
        parse_upload=lambda upload: records[upload.filename],
    )
    state: dict[str, object] = {}
    set_active_parsed_batch(state, batch)
    app = AppTest.from_file(_ASSEMBLY_PAGE, default_timeout=60)
    for key, value in state.items():
        app.session_state[key] = value
    app.session_state["abi_sauce.assembly.auto_prompted_signature"] = "skip"
    app.run()
    for index, name in enumerate(isolates):
        create_assembly_definition(
            app.session_state,
            name=name,
            source_filenames=(
                f"{'ABC'[index]}1_{name}_27F.ab1",
                f"{'ABC'[index]}2_{name}_1492R.ab1",
            ),
            config=AssemblyConfig(),
            engine_kind="pairwise",
        )
    app.run()
    assert not app.exception
    return app


def test_compare_assemblies_opens_on_a_tree_of_the_assemblies() -> None:
    app = _compare_app()
    [compare] = [b for b in app.button if b.label == "Compare assemblies…"]
    assert not compare.disabled
    compare.click().run()
    assert not app.exception

    picked = app.multiselect(key="assembly.compare.assemblies")
    assert len(picked.value) == 3
    summary = next(
        str(caption.value)
        for caption in app.caption
        if "compared" in str(caption.value)
    )
    assert summary.startswith("3 compared")
    payload = _component_payload(app, "abi_sauce_alignment_viewer")
    assert payload["open_tab"] == "tree"
    assert payload["row_noun"] == "sequence"
    tree = payload["tree"]
    assert [tip["name"] for tip in tree["tips"]] == ["TBG-03", "TBG-15", "TBG-40"]
    assert tree["tips"][0]["about"] == "an assembly of 2 reads"
    assert set(payload["open_labels"].values()) == {"Open this assembly"}
    # TBG-03 and TBG-15 come from one parent, TBG-40 from another.
    events = tree["events"]
    assert events[0][1] < events[0][2]

    # A loaded sequence joins as a fourth tip.
    app.multiselect(key="assembly.compare.sequences").select("strains.fasta").run()
    assert not app.exception
    payload = _component_payload(app, "abi_sauce_alignment_viewer")
    names = [tip["name"] for tip in payload["tree"]["tips"]]
    assert names == ["TBG-03", "TBG-15", "TBG-40", "B_subtilis_T"]
    assert payload["tree"]["events"][0][3] == 1

    # Back to one assembly at a time.
    [back] = [b for b in app.button if b.label == "Assemblies"]
    back.click().run()
    assert not app.exception
    assert app.selectbox(key="assembly.selected_assembly_widget") is not None
    assert len(read_assembly_session_state(app.session_state).assemblies_by_id) == 3
