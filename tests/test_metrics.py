"""
Tests for src/metrics.py — precision/recall/F1 evaluation.

Ground truth is constructed by hand so every assertion is exact.
Integration tests also exercise the simulator → mapper → evaluate pipeline.
"""

import json
import pytest
import tempfile
from pathlib import Path

from src.metrics import (
    EvaluationResult,
    precision_recall_f1,
    evaluate_mapping,
    save_evaluation,
    load_evaluation,
    save_predictions,
    load_predictions,
)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def make_pred(read_id: str, mapped: bool, positions: list[int],
              strand: str | None, status: str) -> dict:
    return {
        "read_id":       read_id,
        "mapped":        mapped,
        "positions":     positions,
        "best_position": positions[0] if positions else None,
        "strand":        strand,
        "status":        status,
        "num_hits":      len(positions),
        "mismatches":    0,
    }


def make_gt(read_id: str, position: int, strand: str = "+",
            mappable: bool = True) -> dict:
    return {
        "read_id":  read_id,
        "position": position,
        "strand":   strand,
        "mappable": mappable,
    }


# ---------------------------------------------------------------------------
# precision_recall_f1 — standalone function
# ---------------------------------------------------------------------------

def test_prf_perfect():
    m = precision_recall_f1(10, 0, 0)
    assert m["precision"] == 1.0
    assert m["recall"] == 1.0
    assert m["f1"] == 1.0


def test_prf_zero_tp():
    m = precision_recall_f1(0, 5, 5)
    assert m["precision"] == 0.0
    assert m["recall"] == 0.0
    assert m["f1"] == 0.0


def test_prf_no_fp():
    m = precision_recall_f1(3, 0, 3)
    assert m["precision"] == 1.0
    assert abs(m["recall"] - 0.5) < 1e-9
    assert abs(m["f1"] - 2/3) < 1e-9


def test_prf_no_fn():
    m = precision_recall_f1(3, 3, 0)
    assert abs(m["precision"] - 0.5) < 1e-9
    assert m["recall"] == 1.0
    assert abs(m["f1"] - 2/3) < 1e-9


def test_prf_division_by_zero_all_zeros():
    m = precision_recall_f1(0, 0, 0)
    assert m["precision"] == 0.0
    assert m["recall"] == 0.0
    assert m["f1"] == 0.0


def test_prf_symmetric():
    # precision and recall should match when TP+FP == TP+FN
    m = precision_recall_f1(2, 1, 1)
    assert abs(m["precision"] - m["recall"]) < 1e-12
    assert abs(m["f1"] - m["precision"]) < 1e-12


# ---------------------------------------------------------------------------
# 1. Perfect mapping — all reads correctly mapped
# ---------------------------------------------------------------------------

def test_perfect_mapping():
    gt   = [make_gt("r1", 5), make_gt("r2", 10), make_gt("r3", 20)]
    preds = [
        make_pred("r1", True, [5],  "+", "unique"),
        make_pred("r2", True, [10], "+", "unique"),
        make_pred("r3", True, [20], "+", "unique"),
    ]
    r = evaluate_mapping(preds, gt)
    assert r.true_positives  == 3
    assert r.false_positives == 0
    assert r.false_negatives == 0
    assert r.precision == 1.0
    assert r.recall    == 1.0
    assert r.f1        == 1.0
    assert r.accuracy  == 1.0


# ---------------------------------------------------------------------------
# 2. False positive — read mapped but to wrong position
# ---------------------------------------------------------------------------

def test_false_positive():
    gt    = [make_gt("r1", 5)]
    preds = [make_pred("r1", True, [99], "+", "unique")]   # wrong position
    r = evaluate_mapping(preds, gt)
    assert r.true_positives  == 0
    assert r.false_positives == 1
    assert r.false_negatives == 0
    assert r.precision == 0.0
    assert r.recall    == 0.0   # no TP, denominator 0+1 → 0
    assert r.f1        == 0.0


# ---------------------------------------------------------------------------
# 3. False negative — read not mapped
# ---------------------------------------------------------------------------

def test_false_negative_unmapped():
    gt    = [make_gt("r1", 5)]
    preds = [make_pred("r1", False, [], None, "unmapped")]
    r = evaluate_mapping(preds, gt)
    assert r.true_positives  == 0
    assert r.false_negatives == 1
    assert r.recall    == 0.0
    assert r.unmapped_rate == 1.0


def test_false_negative_missing_prediction():
    gt    = [make_gt("r1", 5), make_gt("r2", 10)]
    preds = [make_pred("r1", True, [5], "+", "unique")]   # r2 missing
    r = evaluate_mapping(preds, gt)
    assert r.true_positives  == 1
    assert r.false_negatives == 1
    assert abs(r.recall - 0.5) < 1e-9


# ---------------------------------------------------------------------------
# 4. Multi-hit where one position is correct → TP
# ---------------------------------------------------------------------------

def test_multi_hit_correct_position_is_tp():
    gt    = [make_gt("r1", 5)]
    preds = [make_pred("r1", True, [0, 5, 20], "+", "multi")]
    r = evaluate_mapping(preds, gt)
    assert r.true_positives  == 1
    assert r.false_positives == 0
    assert r.multi_hit_rate  == 1.0


# ---------------------------------------------------------------------------
# 5. Multi-hit where no position is correct → FP
# ---------------------------------------------------------------------------

def test_multi_hit_no_correct_position_is_fp():
    gt    = [make_gt("r1", 5)]
    preds = [make_pred("r1", True, [0, 20, 50], "+", "multi")]
    r = evaluate_mapping(preds, gt)
    assert r.true_positives  == 0
    assert r.false_positives == 1
    assert r.multi_hit_rate  == 1.0


# ---------------------------------------------------------------------------
# 6. No predictions
# ---------------------------------------------------------------------------

def test_no_predictions():
    gt = [make_gt("r1", 5), make_gt("r2", 10)]
    r  = evaluate_mapping([], gt)
    assert r.true_positives  == 0
    assert r.false_negatives == 2
    assert r.recall    == 0.0
    assert r.unmapped_rate == 1.0


def test_empty_ground_truth_and_predictions():
    r = evaluate_mapping([], [])
    assert r.total_reads     == 0
    assert r.true_positives  == 0
    assert r.precision == 0.0
    assert r.recall    == 0.0
    assert r.f1        == 0.0


# ---------------------------------------------------------------------------
# 7. Tolerance = 0: exact position match required
# ---------------------------------------------------------------------------

def test_tolerance_zero_exact_match():
    gt    = [make_gt("r1", 5)]
    preds = [make_pred("r1", True, [5], "+", "unique")]
    r = evaluate_mapping(preds, gt, tolerance=0)
    assert r.true_positives == 1


def test_tolerance_zero_off_by_one_is_fp():
    gt    = [make_gt("r1", 5)]
    preds = [make_pred("r1", True, [6], "+", "unique")]   # off by 1
    r = evaluate_mapping(preds, gt, tolerance=0)
    assert r.true_positives  == 0
    assert r.false_positives == 1


# ---------------------------------------------------------------------------
# 8. Tolerance > 0 allows nearby hits
# ---------------------------------------------------------------------------

def test_tolerance_one_allows_adjacent():
    gt    = [make_gt("r1", 5)]
    preds = [make_pred("r1", True, [6], "+", "unique")]   # off by 1
    r = evaluate_mapping(preds, gt, tolerance=1)
    assert r.true_positives == 1


def test_tolerance_ten():
    gt    = [make_gt("r1", 100)]
    preds = [make_pred("r1", True, [107], "+", "unique")]  # off by 7
    assert evaluate_mapping(preds, gt, tolerance=5).true_positives  == 0
    assert evaluate_mapping(preds, gt, tolerance=10).true_positives == 1


# ---------------------------------------------------------------------------
# 9. Precision / recall / F1 arithmetic
# ---------------------------------------------------------------------------

def test_metrics_arithmetic():
    # 1 TP, 1 FP, 1 FN → P=0.5, R=0.5, F1=0.5
    gt = [make_gt("r1", 5), make_gt("r2", 10), make_gt("r3", 20)]
    preds = [
        make_pred("r1", True,  [5],  "+", "unique"),   # TP
        make_pred("r2", True,  [99], "+", "unique"),   # FP (wrong pos)
        make_pred("r3", False, [],   None, "unmapped"), # FN
    ]
    r = evaluate_mapping(preds, gt)
    assert r.true_positives  == 1
    assert r.false_positives == 1
    assert r.false_negatives == 1
    assert abs(r.precision - 0.5) < 1e-9
    assert abs(r.recall    - 0.5) < 1e-9
    assert abs(r.f1        - 0.5) < 1e-9


def test_metrics_high_recall_low_precision():
    # All reads found (high recall) but many FP (low precision)
    gt = [make_gt(f"r{i}", i*10) for i in range(5)]
    preds = [make_pred(f"r{i}", True, [i*10, 999], "+", "multi") for i in range(5)]
    r = evaluate_mapping(preds, gt)
    assert r.true_positives == 5
    assert r.recall == 1.0


# ---------------------------------------------------------------------------
# 10. Strand evaluation (optional but checked when present)
# ---------------------------------------------------------------------------

def test_strand_correct():
    gt    = [make_gt("r1", 5, strand="+"), make_gt("r2", 10, strand="-")]
    preds = [
        make_pred("r1", True, [5],  "+", "unique"),
        make_pred("r2", True, [10], "-", "unique"),
    ]
    r = evaluate_mapping(preds, gt)
    assert r.strand_correct  == 2
    assert r.strand_accuracy == 1.0


def test_strand_incorrect_still_tp_but_strand_wrong():
    # Position matches → TP, but strand differs → strand_correct stays low
    gt    = [make_gt("r1", 5, strand="+")]
    preds = [make_pred("r1", True, [5], "-", "unique")]
    r = evaluate_mapping(preds, gt)
    assert r.true_positives  == 1   # position matches → TP
    assert r.strand_correct  == 0
    assert r.strand_accuracy == 0.0


def test_strand_absent_in_gt_skipped():
    # GT without strand field: strand evaluation should be skipped
    gt    = [{"read_id": "r1", "position": 5}]   # no strand key
    preds = [make_pred("r1", True, [5], "+", "unique")]
    r = evaluate_mapping(preds, gt)
    assert r.true_positives  == 1
    assert r.strand_correct  == 0
    assert r.strand_accuracy == 0.0


# ---------------------------------------------------------------------------
# 11. Rates
# ---------------------------------------------------------------------------

def test_unique_hit_rate():
    gt    = [make_gt("r1", 5), make_gt("r2", 10)]
    preds = [
        make_pred("r1", True,  [5],  "+", "unique"),
        make_pred("r2", False, [],   None, "unmapped"),
    ]
    r = evaluate_mapping(preds, gt)
    assert r.unique_hit_rate == 0.5
    assert r.unmapped_rate   == 0.5
    assert r.multi_hit_rate  == 0.0


def test_multi_hit_rate():
    gt    = [make_gt("r1", 5), make_gt("r2", 10)]
    preds = [
        make_pred("r1", True, [5, 20], "+", "multi"),
        make_pred("r2", True, [10],    "+", "unique"),
    ]
    r = evaluate_mapping(preds, gt)
    assert r.multi_hit_rate  == 0.5
    assert r.unique_hit_rate == 0.5


# ---------------------------------------------------------------------------
# 12. TN case (non-mappable reads)
# ---------------------------------------------------------------------------

def test_true_negative():
    gt    = [make_gt("r1", 5, mappable=False)]
    preds = [make_pred("r1", False, [], None, "unmapped")]
    r = evaluate_mapping(preds, gt)
    assert r.true_negatives  == 1
    assert r.false_positives == 0


def test_non_mappable_read_that_maps_is_fp():
    gt    = [make_gt("r1", 5, mappable=False)]
    preds = [make_pred("r1", True, [5], "+", "unique")]
    r = evaluate_mapping(preds, gt)
    assert r.false_positives == 1
    assert r.true_negatives  == 0


# ---------------------------------------------------------------------------
# 13. Integration: simulator → ReadMapper → evaluate_mapping
# ---------------------------------------------------------------------------

def test_integration_exact_reads():
    """End-to-end: simulate exact reads, map them, evaluate."""
    from src.simulator import simulate_reads
    from src.mapper import ReadMapper

    genome = "ACGTACGTACGTTTTTGGGGCCCCAAAA"
    reads  = simulate_reads(genome, "chr1", n_reads=20, read_len=6,
                             mutation_rate=0.0, both_strands=False, seed=99)

    mapper = ReadMapper(genome, allow_reverse_complement=False)
    preds  = mapper.map_reads([{"id": r.name, "sequence": r.sequence} for r in reads])

    gt = [{"read_id": r.name, "position": r.true_pos, "strand": r.strand}
          for r in reads]

    result = evaluate_mapping(preds, gt, tolerance=0)
    # Exact reads on forward strand should all map to the correct position
    assert result.total_reads    == 20
    assert result.true_positives == 20
    assert result.false_negatives == 0
    assert result.precision == 1.0
    assert result.recall    == 1.0
    assert result.f1        == 1.0


def test_integration_both_strands():
    """Exact reads from both strands; RC search must be enabled."""
    from src.simulator import simulate_reads
    from src.mapper import ReadMapper

    genome = "ACGTTTTTGGGGGCCCCAAAA"
    reads  = simulate_reads(genome, "chr1", n_reads=30, read_len=5,
                             mutation_rate=0.0, both_strands=True, seed=7)

    mapper = ReadMapper(genome, allow_reverse_complement=True)
    preds  = mapper.map_reads([{"id": r.name, "sequence": r.sequence} for r in reads])

    gt = [{"read_id": r.name, "position": r.true_pos, "strand": r.strand}
          for r in reads]

    result = evaluate_mapping(preds, gt, tolerance=0)
    # All reads should map; precision/recall may be < 1 for multi-hit reads
    # but TP + FP + FN must equal total
    assert result.total_reads == 30
    assert (result.true_positives + result.false_positives
            + result.false_negatives) == 30
    # Recall must be 1.0: exact reads always find at least the correct position
    assert result.recall == 1.0


# ---------------------------------------------------------------------------
# 14. I/O round-trip
# ---------------------------------------------------------------------------

def test_save_load_evaluation(tmp_path):
    gt    = [make_gt("r1", 5), make_gt("r2", 10)]
    preds = [
        make_pred("r1", True, [5],  "+", "unique"),
        make_pred("r2", True, [10], "+", "unique"),
    ]
    result = evaluate_mapping(preds, gt)
    out    = tmp_path / "eval.json"
    save_evaluation(result, out)
    loaded = load_evaluation(out)
    assert loaded.true_positives  == result.true_positives
    assert loaded.precision       == result.precision
    assert loaded.f1              == result.f1


def test_save_load_predictions(tmp_path):
    preds = [make_pred("r1", True, [5, 10], "+", "multi")]
    out   = tmp_path / "preds.json"
    save_predictions(preds, out)
    loaded = load_predictions(out)
    assert loaded[0]["read_id"]  == "r1"
    assert loaded[0]["positions"] == [5, 10]
    assert loaded[0]["mapped"]   is True
