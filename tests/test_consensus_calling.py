"""Calling an assembly's consensus from its reads' qualities, gaps voting."""

from __future__ import annotations

from abi_sauce.consensus_calling import (
    ConsensusCall,
    Vote,
    call_column,
    call_consensus,
    column_votes,
)


def test_qualities_add_up_and_the_lead_is_the_consensus_quality() -> None:
    # Two Q15 reads say A, one Q40 read says G: G leads by 10.
    votes = [Vote("A", 15), Vote("A", 15), Vote("G", 40)]
    assert call_column(votes, min_quality=0) == ConsensusCall(
        "G", 10, "quality_resolved"
    )
    # Not sure enough at Q20: N.
    assert call_column(votes) == ConsensusCall("N", 10, "ambiguous")
    # Agreeing reads add up; one read alone keeps its own quality.
    assert call_column([Vote("C", 30), Vote("C", 25)]) == ConsensusCall(
        "C", 55, "concordant"
    )
    assert call_column([Vote("C", 35)]) == ConsensusCall("C", 35, "single_read")
    assert call_column([Vote("C", 15)]) == ConsensusCall("N", 15, "ambiguous")
    # More reads and more quality: a majority.
    assert call_column([Vote("T", 30), Vote("T", 30), Vote("A", 40)]).resolution == (
        "majority_resolved"
    )
    # N carries nothing; a tie is N.
    assert call_column([Vote("N", 40), Vote("A", 30)]).base == "A"
    assert call_column([Vote("A", 30), Vote("G", 30)]) == ConsensusCall(
        "N", 0, "ambiguous"
    )


def test_gaps_vote_inside_a_read_with_the_quality_around_them() -> None:
    rows = [
        # An extra base (Q35) in the middle read only.
        [("A", 40), ("C", 40), ("-", None), ("G", 30), ("T", 40)],
        [("-", None), ("C", 20), ("A", 35), ("G", 20), ("-", None)],
        [("A", 30), ("C", 30), ("-", None), ("G", 10), ("T", 30)],
    ]
    votes = column_votes(rows)
    # Outside the middle read (its first and last columns): no vote.
    assert [vote.base for vote in votes[0]] == ["A", "A"]
    # The gaps take the lower of the bases either side.
    assert votes[2] == [Vote("-", 30), Vote("A", 35), Vote("-", 10)]
    calls = call_consensus(rows)
    assert "".join(call.base for call in calls) == "AC-GT"
    assert calls[2] == ConsensusCall("-", 5, "ambiguous")  # 40 - 35: not sure
    # The extra base wins when the reads around it are poor there.
    rows[0][1] = ("C", 5)
    rows[2][3] = ("G", 4)
    assert call_consensus(rows, min_quality=0)[2].base == "A"


def test_reads_without_qualities_count_as_q20() -> None:
    calls = call_consensus([[("A", None), ("C", None)], [("A", None), ("G", None)]])
    assert [call.base for call in calls] == ["A", "N"]
    assert calls[0].quality == 40
