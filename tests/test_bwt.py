"""
Tests for src/bwt.py — Burrows-Wheeler Transform.
"""

import pytest
from src.bwt import build_bwt
from src.suffix_array import build_suffix_array_naive


# Known BWT values from the literature
# banana$ → SA = [6,5,3,1,0,4,2], BWT = "annb$aa"
CASES = [
    ("banana",  "annb$aa"),
    ("abracadabra", "ard$rcaaaabb"),
    ("aaa",     "aaa$"),
    ("ACGT",    "T$ACG"),    # single occurrence of each base; '$' (ASCII 36) < 'A'
]


@pytest.mark.parametrize("text,expected_bwt", CASES)
def test_build_bwt_known_values(text, expected_bwt):
    sa = build_suffix_array_naive(text)
    bwt = build_bwt(text + "$", sa)
    assert bwt == expected_bwt, (
        f"BWT of {text!r}: expected {expected_bwt!r}, got {bwt!r}"
    )


def test_build_bwt_length_equals_text():
    text = "GATTACA"
    sa = build_suffix_array_naive(text)
    bwt = build_bwt(text + "$", sa)
    assert len(bwt) == len(text) + 1    # text includes '$'


def test_build_bwt_contains_dollar():
    text = "ACGT"
    sa = build_suffix_array_naive(text)
    bwt = build_bwt(text + "$", sa)
    assert "$" in bwt


def test_build_bwt_requires_sentinel():
    with pytest.raises(ValueError, match="sentinel"):
        build_bwt("ACGT", [3, 2, 1, 0])   # no '$'


def test_build_bwt_single_char():
    text = "A"
    sa = build_suffix_array_naive(text)
    bwt = build_bwt(text + "$", sa)
    assert len(bwt) == 2
    assert "$" in bwt
    assert "A" in bwt
