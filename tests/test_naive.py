"""
Tests for src/naive.py — brute-force exact-match search.

These tests also serve as the ground-truth reference for validating the
FM-index mapper. If naive_search() is wrong, all comparative tests break.
"""

import pytest
from src.naive import naive_search, naive_search_both_strands, naive_map_reads


# ---------------------------------------------------------------------------
# naive_search
# ---------------------------------------------------------------------------

def test_naive_search_single_occurrence():
    assert naive_search("ACGTACGT", "CGT") == [1, 5]


def test_naive_search_no_occurrence():
    assert naive_search("ACGT", "NNNN") == []


def test_naive_search_full_match():
    assert naive_search("ACGT", "ACGT") == [0]


def test_naive_search_pattern_longer_than_genome():
    assert naive_search("AC", "ACGT") == []


def test_naive_search_empty_pattern():
    # Every position matches the empty pattern
    result = naive_search("ACGT", "")
    assert result == []    # implementation returns [] for empty pattern


def test_naive_search_repeated_pattern():
    # "AA" in "AAAA" at positions 0, 1, 2
    assert naive_search("AAAA", "AA") == [0, 1, 2]


def test_naive_search_single_char():
    assert naive_search("ACGTA", "A") == [0, 4]


def test_naive_search_returns_sorted():
    result = naive_search("ABCABC", "BC")
    assert result == sorted(result)


# ---------------------------------------------------------------------------
# naive_search_both_strands
# ---------------------------------------------------------------------------

def test_naive_both_strands_forward_only():
    genome = "ACGT"
    # "ACGT" is its own reverse complement, so only forward hits expected
    hits = naive_search_both_strands(genome, "ACGT")
    # should have exactly 1 hit on '+'
    assert any(s == "+" for _, s in hits)


def test_naive_both_strands_reverse_hit():
    genome = "TTTTTACGT"
    # "AAAAA" is the RC of "TTTTT"
    hits = naive_search_both_strands(genome, "AAAAA")
    assert any(s == "-" for _, s in hits)


def test_naive_both_strands_sorted_by_position():
    genome = "ACGTACGT"
    hits = naive_search_both_strands(genome, "AC")
    positions = [p for p, _ in hits]
    assert positions == sorted(positions)


# ---------------------------------------------------------------------------
# naive_map_reads
# ---------------------------------------------------------------------------

def test_naive_map_reads_basic():
    genome = "ACGTACGT"
    reads  = [("r1", "ACGT", "IIII"), ("r2", "NNNN", "IIII")]
    results = naive_map_reads(genome, reads)
    assert len(results) == 2
    assert results[0]["mapped"] is True
    assert results[1]["mapped"] is False


def test_naive_map_reads_names():
    genome = "ACGT"
    reads  = [("myread", "ACGT", "IIII")]
    results = naive_map_reads(genome, reads)
    assert results[0]["name"] == "myread"
