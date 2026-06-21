"""
Tests for src/fm_index.py — FM-index construction and backward search.

All tests use build_suffix_array_naive() + build_bwt() as a trusted
foundation, and validate the FM-index structures and backward search
against naive_search() as ground truth.
"""

import pytest
from src.fm_index import FMIndex, build_occ, build_C, backward_search, locate
from src.naive import naive_search


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

GENOMES = [
    "ACGTACGTACGT",
    "AAAAACCCCCGGGGG",
    "GATTACAGATTACA",
    "AAAA",
]


def make_index(genome: str) -> FMIndex:
    return FMIndex(genome)


# ---------------------------------------------------------------------------
# OCC table tests
# ---------------------------------------------------------------------------

def test_build_occ_prefix_counts():
    bwt = "annb$aa"    # BWT of "banana$"
    occ, totals = build_occ(bwt)
    # occ[c][0] must always be 0
    for c in occ:
        assert occ[c][0] == 0
    # occ[c][len(bwt)] must equal totals[c]
    for c, total in totals.items():
        assert occ[c][len(bwt)] == total


def test_build_occ_monotone():
    bwt = "annb$aa"
    occ, _ = build_occ(bwt)
    for c in occ:
        for i in range(len(bwt)):
            assert occ[c][i+1] >= occ[c][i], \
                f"OCC[{c!r}] decreased at position {i}"


# ---------------------------------------------------------------------------
# C array tests
# ---------------------------------------------------------------------------

def test_build_C_keys():
    bwt = "annb$aa"
    _, totals = build_occ(bwt)
    C = build_C(totals)
    assert set(C.keys()) == set(bwt)


def test_build_C_dollar_is_zero():
    bwt = "annb$aa"
    _, totals = build_occ(bwt)
    C = build_C(totals)
    assert C["$"] == 0    # '$' is lexicographically smallest


def test_build_C_sum():
    bwt = "annb$aa"
    _, totals = build_occ(bwt)
    C = build_C(totals)
    # C[c] + totals[c] == C[next_char] for sorted chars
    sorted_chars = sorted(C.keys())
    for i in range(len(sorted_chars) - 1):
        c     = sorted_chars[i]
        c_next = sorted_chars[i+1]
        assert C[c] + totals[c] == C[c_next], \
            f"C array inconsistency at {c!r} → {c_next!r}"


# ---------------------------------------------------------------------------
# backward_search + locate tests (against naive ground truth)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("genome", GENOMES)
@pytest.mark.parametrize("pattern_len", [1, 2, 4])
def test_locate_matches_naive(genome, pattern_len):
    if pattern_len > len(genome):
        pytest.skip("pattern longer than genome")
    index = make_index(genome)
    # Test every unique substring of length pattern_len
    for i in range(len(genome) - pattern_len + 1):
        pattern = genome[i:i+pattern_len]
        fm_hits   = sorted(locate(index, pattern))
        naive_hits = sorted(naive_search(genome, pattern))
        assert fm_hits == naive_hits, (
            f"Mismatch for pattern={pattern!r} in genome={genome!r}: "
            f"FM={fm_hits} vs naive={naive_hits}"
        )


@pytest.mark.parametrize("genome", GENOMES)
def test_locate_absent_pattern_returns_empty(genome):
    index = make_index(genome)
    absent = "NNNN"    # N not in DNA alphabet used by genomes above
    assert locate(index, absent) == []


def test_backward_search_returns_interval():
    genome = "ACGTACGT"
    index = make_index(genome)
    sp, ep = backward_search(index, "ACG")
    assert ep > sp    # at least one occurrence
    assert ep - sp == len(naive_search(genome, "ACG"))


def test_backward_search_empty_pattern():
    genome = "ACGT"
    index = make_index(genome)
    sp, ep = backward_search(index, "")
    # Empty pattern matches everywhere: interval should span full SA
    assert ep - sp == len(genome) + 1
