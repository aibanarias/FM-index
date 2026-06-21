"""
Tests for src/mapper.py — ReadMapper class.

Ground truth: naive_search (forward) and naive_search_strand_aware
(forward-first, RC fallback) from src/naive.py.
"""

import pytest
from src.mapper import ReadMapper, classify_mapping
from src.naive import naive_search, naive_search_strand_aware
from src.utils import reverse_complement


# ---------------------------------------------------------------------------
# 1. Unique match on forward strand
# ---------------------------------------------------------------------------

def test_unique_forward_match():
    mapper = ReadMapper("ACGTTTTTGGGGG")
    result = mapper.map_read("r1", "TTTTT")
    assert result["mapped"] is True
    assert result["status"] == "unique"
    assert result["strand"] == "+"
    assert result["num_hits"] == 1
    assert result["positions"] == [3]
    assert result["best_position"] == 3


# ---------------------------------------------------------------------------
# 2. Multiple matches on forward strand
# ---------------------------------------------------------------------------

def test_multi_forward_match():
    mapper = ReadMapper("ACGTACGTACGT")
    result = mapper.map_read("r1", "ACGT")
    assert result["mapped"] is True
    assert result["status"] == "multi"
    assert result["num_hits"] > 1
    assert result["strand"] == "+"


def test_multi_forward_positions_count():
    # "AAA" occurs at positions 0,1,2 in "AAAACCCC"
    mapper = ReadMapper("AAAACCCC")
    result = mapper.map_read("r1", "AAA")
    assert result["num_hits"] == 2    # pos 0 and 1
    assert result["status"] == "multi"


# ---------------------------------------------------------------------------
# 3. Unmapped read
# ---------------------------------------------------------------------------

def test_unmapped_read():
    mapper = ReadMapper("ACGTACGT")
    result = mapper.map_read("r1", "NNNN")
    assert result["mapped"] is False
    assert result["status"] == "unmapped"
    assert result["positions"] == []
    assert result["best_position"] is None
    assert result["strand"] is None
    assert result["num_hits"] == 0


def test_unmapped_read_too_long():
    mapper = ReadMapper("ACGT")
    result = mapper.map_read("r1", "ACGTACGTACGT")    # longer than reference
    assert result["mapped"] is False
    assert result["status"] == "unmapped"


def test_unmapped_empty_sequence():
    mapper = ReadMapper("ACGTACGT")
    result = mapper.map_read("r1", "")
    assert result["mapped"] is False
    assert result["read_length"] == 0


# ---------------------------------------------------------------------------
# 4. Match only on reverse complement strand
# ---------------------------------------------------------------------------

def test_reverse_complement_only():
    # "AAAAA" is the RC of "TTTTT"; genome has "TTTTT" but not "AAAAA"
    mapper = ReadMapper("ACGTTTTTGGGGG")
    result = mapper.map_read("r1", "AAAAA")
    assert result["mapped"] is True
    assert result["strand"] == "-"
    assert result["status"] in ("unique", "multi")


def test_reverse_complement_position():
    # RC("AAAAA") = "TTTTT"; "TTTTT" starts at pos 3 in "ACGTTTTTGGGGG"
    mapper = ReadMapper("ACGTTTTTGGGGG")
    result = mapper.map_read("r1", "AAAAA")
    assert result["positions"] == [3]


# ---------------------------------------------------------------------------
# 5. Forward match prevents RC search
# ---------------------------------------------------------------------------

def test_forward_match_no_rc_reported():
    # "ACGT" exists on forward; result strand must be "+" even though RC
    # might also be present somewhere
    mapper = ReadMapper("ACGTACGT", allow_reverse_complement=True)
    result = mapper.map_read("r1", "ACGT")
    assert result["strand"] == "+"


def test_rc_disabled_no_fallback():
    # "AAAAA" only found on RC; with RC disabled → unmapped
    mapper = ReadMapper("ACGTTTTTGGGGG", allow_reverse_complement=False)
    result = mapper.map_read("r1", "AAAAA")
    assert result["mapped"] is False
    assert result["status"] == "unmapped"


# ---------------------------------------------------------------------------
# 6. Positions match naive_search ground truth
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("genome,pattern", [
    ("ACGTACGTACGT",     "ACGT"),
    ("AAAAACCCCCGGGGG",  "AAAAA"),
    ("GATTACAGATTACA",   "GATTACA"),
    ("AAAACCCCGGGGTTTT", "CCCC"),
    ("ACGTTTTTGGGGG",    "TTTTT"),
])
def test_forward_positions_match_naive(genome, pattern):
    mapper = ReadMapper(genome, allow_reverse_complement=False)
    result = mapper.map_read("r1", pattern)
    naive_hits = sorted(naive_search(genome, pattern.upper()))
    assert result["positions"] == naive_hits


@pytest.mark.parametrize("genome,pattern", [
    ("ACGTTTTTGGGGG",  "AAAAA"),       # RC("AAAAA") = "TTTTT" → pos 4
    ("ATGCGTAC",       "GTACGCAT"),    # RC = "ATGCGTAC" = full genome → pos 0
])
def test_rc_positions_match_naive(genome, pattern):
    mapper = ReadMapper(genome, allow_reverse_complement=True)
    result = mapper.map_read("r1", pattern)
    fwd_hits = naive_search(genome, pattern.upper())
    # Only check RC logic when forward yields nothing
    if not fwd_hits:
        rc_seq = reverse_complement(pattern.upper())
        expected = sorted(naive_search(genome, rc_seq))
        assert result["positions"] == expected
        assert result["strand"] == "-"


@pytest.mark.parametrize("genome,pattern", [
    ("ACGTACGTACGT",    "ACGT"),
    ("AAAACCCCGGGGTTTT","TTTT"),
    ("GATTACAGATTACA",  "GATTACA"),
    ("ACGTTTTTGGGGG",   "AAAAA"),    # RC-only hit
])
def test_positions_match_strand_aware_naive(genome, pattern):
    mapper = ReadMapper(genome, allow_reverse_complement=True)
    result = mapper.map_read("r1", pattern)
    expected_positions, expected_strand = naive_search_strand_aware(
        genome, pattern, allow_rc=True
    )
    assert result["positions"] == expected_positions
    assert result["strand"] == expected_strand


# ---------------------------------------------------------------------------
# 7. Output dict field validation
# ---------------------------------------------------------------------------

REQUIRED_FIELDS = {
    "read_id", "sequence", "mapped", "status", "positions",
    "best_position", "strand", "num_hits", "mismatches", "read_length",
}


def test_output_fields_present():
    mapper = ReadMapper("ACGTACGT")
    result = mapper.map_read("read1", "ACGT")
    assert REQUIRED_FIELDS.issubset(result.keys())


def test_output_field_types():
    mapper = ReadMapper("ACGTACGTACGT")
    result = mapper.map_read("r1", "ACGT")
    assert isinstance(result["mapped"], bool)
    assert isinstance(result["positions"], list)
    assert isinstance(result["num_hits"], int)
    assert isinstance(result["read_length"], int)
    assert result["read_length"] == 4


def test_mismatches_always_zero():
    mapper = ReadMapper("ACGTACGT")
    for pattern in ("ACGT", "NNNN", "CGTA"):
        result = mapper.map_read("r1", pattern)
        assert result["mismatches"] == 0


def test_sequence_uppercased_in_result():
    mapper = ReadMapper("ACGTACGT")
    result = mapper.map_read("r1", "acgt")
    assert result["sequence"] == "ACGT"


def test_positions_sorted_ascending():
    mapper = ReadMapper("ACGTACGTACGT")
    result = mapper.map_read("r1", "ACGT")
    assert result["positions"] == sorted(result["positions"])


def test_best_position_is_first():
    mapper = ReadMapper("ACGTACGTACGT")
    result = mapper.map_read("r1", "ACGT")
    if result["positions"]:
        assert result["best_position"] == result["positions"][0]
    else:
        assert result["best_position"] is None


def test_num_hits_equals_len_positions():
    mapper = ReadMapper("ACGTACGTACGT")
    for pattern in ("ACGT", "CGTA", "NNNN"):
        result = mapper.map_read("r1", pattern)
        assert result["num_hits"] == len(result["positions"])


def test_status_unique():
    mapper = ReadMapper("ACGTTTTTGGGGG")
    result = mapper.map_read("r1", "TTTTT")
    assert result["status"] == "unique"
    assert result["num_hits"] == 1


def test_status_multi():
    mapper = ReadMapper("ACGTACGTACGT")
    result = mapper.map_read("r1", "ACGT")
    assert result["status"] == "multi"
    assert result["num_hits"] > 1


def test_status_unmapped():
    mapper = ReadMapper("ACGT")
    result = mapper.map_read("r1", "NNNN")
    assert result["status"] == "unmapped"
    assert result["mapped"] is False


# ---------------------------------------------------------------------------
# 8. map_reads batch method
# ---------------------------------------------------------------------------

def test_map_reads_returns_list():
    mapper = ReadMapper("ACGTACGTACGT")
    reads = [
        {"id": "r1", "sequence": "ACGT"},
        {"id": "r2", "sequence": "NNNN"},
    ]
    results = mapper.map_reads(reads)
    assert isinstance(results, list)
    assert len(results) == 2


def test_map_reads_preserves_order_and_ids():
    mapper = ReadMapper("ACGTACGTACGT")
    reads = [
        {"id": "read_A", "sequence": "ACGT"},
        {"id": "read_B", "sequence": "CGTA"},
        {"id": "read_C", "sequence": "NNNN"},
    ]
    results = mapper.map_reads(reads)
    assert results[0]["read_id"] == "read_A"
    assert results[1]["read_id"] == "read_B"
    assert results[2]["read_id"] == "read_C"


def test_map_reads_empty_input():
    mapper = ReadMapper("ACGTACGT")
    assert mapper.map_reads([]) == []


def test_map_reads_uses_name_key_fallback():
    mapper = ReadMapper("ACGTACGT")
    reads = [{"name": "read_X", "sequence": "ACGT"}]
    results = mapper.map_reads(reads)
    assert results[0]["read_id"] == "read_X"


def test_map_reads_individual_results_correct():
    mapper = ReadMapper("ACGTTTTTGGGGG")
    reads = [
        {"id": "r1", "sequence": "TTTTT"},
        {"id": "r2", "sequence": "ZZZZZ"},
    ]
    results = mapper.map_reads(reads)
    assert results[0]["mapped"] is True
    assert results[1]["mapped"] is False


# ---------------------------------------------------------------------------
# classify_mapping helper
# ---------------------------------------------------------------------------

def test_classify_mapping_unmapped():
    assert classify_mapping([]) == "unmapped"


def test_classify_mapping_unique():
    assert classify_mapping([5]) == "unique"


def test_classify_mapping_multi():
    assert classify_mapping([1, 4, 7]) == "multi"
