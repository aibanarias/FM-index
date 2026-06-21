"""
metrics.py — Precision / recall / F1 evaluation for read mapping.

Compares ReadMapper predictions against the known ground-truth positions
produced by simulator.py and computes standard retrieval metrics.
"""

from __future__ import annotations

import csv
import json
from dataclasses import dataclass, asdict
from pathlib import Path


# ---------------------------------------------------------------------------
# Result dataclass
# ---------------------------------------------------------------------------

@dataclass
class EvaluationResult:
    """Accuracy metrics for one mapping experiment.

    Fields
    ------
    total_reads     : total GT reads evaluated
    true_positives  : mapped AND a position hits within tolerance
    false_positives : mapped BUT no position hits the GT position
    false_negatives : unmapped (or missing prediction) when GT expects a hit
    true_negatives  : correctly left unmapped (only when GT marks a read as
                      non-mappable via mappable=False; rare in practice)
    precision       : TP / (TP + FP)
    recall          : TP / (TP + FN)
    f1              : harmonic mean of precision and recall
    accuracy        : (TP + TN) / total
    unmapped_rate   : fraction of GT reads that appeared as unmapped
    multi_hit_rate  : fraction of GT reads with status == 'multi'
    unique_hit_rate : fraction of GT reads with status == 'unique'
    strand_correct  : reads where predicted strand matched GT strand
    strand_accuracy : strand_correct / reads_with_strand_info
    """
    total_reads: int
    true_positives: int
    false_positives: int
    false_negatives: int
    true_negatives: int
    precision: float
    recall: float
    f1: float
    accuracy: float
    unmapped_rate: float
    multi_hit_rate: float
    unique_hit_rate: float
    strand_correct: int = 0
    strand_accuracy: float = 0.0

    def summary(self) -> str:
        return (
            f"Reads={self.total_reads} | "
            f"TP={self.true_positives} FP={self.false_positives} "
            f"FN={self.false_negatives} TN={self.true_negatives} | "
            f"P={self.precision:.4f} R={self.recall:.4f} F1={self.f1:.4f} "
            f"Acc={self.accuracy:.4f}"
        )


# ---------------------------------------------------------------------------
# Core metric functions
# ---------------------------------------------------------------------------

def precision_recall_f1(tp: int, fp: int, fn: int) -> dict:
    """Compute precision, recall and F1 from raw counts.

    Parameters
    ----------
    tp, fp, fn:
        True positives, false positives, false negatives.

    Returns
    -------
    dict with keys 'precision', 'recall', 'f1' — all floats in [0, 1].
    Division by zero yields 0.0.
    """
    precision = tp / (tp + fp) if (tp + fp) > 0 else 0.0
    recall    = tp / (tp + fn) if (tp + fn) > 0 else 0.0
    denom_f1  = precision + recall
    f1        = 2 * precision * recall / denom_f1 if denom_f1 > 0 else 0.0
    return {"precision": precision, "recall": recall, "f1": f1}


def evaluate_mapping(
    predictions: list[dict],
    ground_truth: list[dict],
    tolerance: int = 0,
) -> EvaluationResult:
    """Compare mapper predictions against ground-truth positions.

    Parameters
    ----------
    predictions:
        List of dicts from ReadMapper.map_read() or map_reads().
        Required keys: 'read_id' (or 'read_name'), 'mapped', 'positions',
        'status'.  Optional: 'strand'.
    ground_truth:
        List of dicts describing the true origin of each read.
        Required keys: 'read_id' (or 'read_name'), 'position' (or 'true_pos').
        Optional: 'strand', 'mappable' (bool, default True).
    tolerance:
        Maximum allowed coordinate deviation (bp) to count a position match
        as a true positive.  0 = exact match required.

    Returns
    -------
    EvaluationResult

    TP/FP/FN logic
    --------------
    For each GT read (with mappable=True, the default):
      * Prediction absent or mapped=False  → FN
      * Mapped, any position within tolerance of true_pos  → TP
      * Mapped, no position within tolerance               → FP
    For GT reads marked mappable=False:
      * Prediction absent or mapped=False  → TN
      * Prediction present and mapped      → FP

    Multi-hit reads: if ANY predicted position is within tolerance the read
    still counts as TP (but contributes to multi_hit_rate).
    """
    # Index predictions by read_id (accept both 'read_id' and 'read_name')
    pred_by_id: dict[str, dict] = {}
    for p in predictions:
        rid = p.get("read_id") or p.get("read_name") or ""
        pred_by_id[rid] = p

    tp = fp = fn = tn = 0
    n_unmapped = n_unique = n_multi = 0
    strand_correct = strand_evaluated = 0

    for gt in ground_truth:
        rid       = gt.get("read_id") or gt.get("read_name") or ""
        true_pos  = gt.get("position") if gt.get("position") is not None \
                    else gt.get("true_pos")
        true_strand = gt.get("strand")
        mappable  = gt.get("mappable", True)

        pred  = pred_by_id.get(rid)
        mapped = pred is not None and pred.get("mapped", False)

        # ---- TN case: GT says this read should NOT map ----
        if not mappable:
            if mapped:
                fp += 1
            else:
                tn += 1
            continue

        # ---- Expected to map ----
        if not mapped:
            fn += 1
            n_unmapped += 1
            continue

        # ---- Mapped: check positions ----
        positions: list[int] = pred.get("positions", [])
        if true_pos is not None:
            hit = any(abs(p - true_pos) <= tolerance for p in positions)
        else:
            hit = bool(positions)   # no GT position → treat as hit if mapped

        if hit:
            tp += 1
        else:
            fp += 1

        status = pred.get("status", "")
        if status == "unique":
            n_unique += 1
        elif status == "multi":
            n_multi += 1

        # ---- Strand check (optional) ----
        pred_strand = pred.get("strand")
        if true_strand is not None and pred_strand is not None:
            strand_evaluated += 1
            if pred_strand == true_strand:
                strand_correct += 1

    total = len(ground_truth)
    metrics = precision_recall_f1(tp, fp, fn)
    accuracy        = (tp + tn) / total if total > 0 else 0.0
    unmapped_rate   = n_unmapped / total if total > 0 else 0.0
    multi_hit_rate  = n_multi / total if total > 0 else 0.0
    unique_hit_rate = n_unique / total if total > 0 else 0.0
    s_acc           = strand_correct / strand_evaluated if strand_evaluated > 0 else 0.0

    return EvaluationResult(
        total_reads     = total,
        true_positives  = tp,
        false_positives = fp,
        false_negatives = fn,
        true_negatives  = tn,
        precision       = metrics["precision"],
        recall          = metrics["recall"],
        f1              = metrics["f1"],
        accuracy        = accuracy,
        unmapped_rate   = unmapped_rate,
        multi_hit_rate  = multi_hit_rate,
        unique_hit_rate = unique_hit_rate,
        strand_correct  = strand_correct,
        strand_accuracy = s_acc,
    )


# ---------------------------------------------------------------------------
# I/O helpers
# ---------------------------------------------------------------------------

def load_ground_truth(path: str | Path) -> list[dict]:
    """Load ground-truth from a TSV (simulator format) or JSON file.

    TSV columns (simulator.write_ground_truth format):
        read_name, ref_name, true_pos, strand, n_mutations

    Returned dicts use the canonical keys expected by evaluate_mapping:
        read_id, ref_name, position, strand, n_mutations
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Ground truth file not found: {path}")

    suffix = path.suffix.lower()
    if suffix == ".json":
        with path.open() as fh:
            return json.load(fh)

    # Default: TSV / CSV
    delimiter = "\t" if suffix in (".tsv", ".txt", "") else ","
    with path.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        rows = []
        for row in reader:
            rows.append({
                "read_id":      row.get("read_id") or row.get("read_name", ""),
                "ref_name":     row.get("ref_name", ""),
                "position":     int(row["true_pos"]) if "true_pos" in row
                                else int(row["position"]),
                "strand":       row.get("strand"),
                "n_mutations":  int(row.get("n_mutations", 0)),
            })
        return rows


def load_predictions(path: str | Path) -> list[dict]:
    """Load mapper predictions from a JSON or CSV file.

    JSON is the preferred format since prediction dicts contain list fields
    (positions) that do not round-trip cleanly through CSV.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Predictions file not found: {path}")

    suffix = path.suffix.lower()
    if suffix == ".json":
        with path.open() as fh:
            return json.load(fh)

    # CSV: positions stored as JSON-encoded string
    delimiter = "\t" if suffix in (".tsv", ".txt") else ","
    with path.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        rows = []
        for row in reader:
            row = dict(row)
            if "positions" in row:
                row["positions"] = json.loads(row["positions"])
            if "mapped" in row:
                row["mapped"] = row["mapped"].lower() == "true"
            if "num_hits" in row:
                row["num_hits"] = int(row["num_hits"])
            if "read_length" in row:
                row["read_length"] = int(row["read_length"])
            if "best_position" in row and row["best_position"] not in ("", "None", "null"):
                row["best_position"] = int(row["best_position"])
            else:
                row["best_position"] = None
            rows.append(row)
        return rows


def save_predictions(predictions: list[dict], path: str | Path) -> None:
    """Save mapper prediction dicts to a JSON file."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        json.dump(predictions, fh, indent=2)


def save_evaluation(result: EvaluationResult, path: str | Path) -> None:
    """Save an EvaluationResult to a JSON file."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        json.dump(asdict(result), fh, indent=2)


def load_evaluation(path: str | Path) -> EvaluationResult:
    """Load an EvaluationResult previously saved with save_evaluation()."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Evaluation file not found: {path}")
    with path.open() as fh:
        data = json.load(fh)
    return EvaluationResult(**data)
