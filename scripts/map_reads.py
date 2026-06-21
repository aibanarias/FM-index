#!/usr/bin/env python3
"""
map_reads.py — Map short reads against a pre-built FM-index.

Usage (basic)
-------------
    python scripts/map_reads.py \\
        --index   results/index/fm_index.pkl \\
        --reads   data/synthetic/reads.fastq \\
        --output  results/mappings/mapping_results.csv \\
        --log     results/logs/map_reads_log.json

Usage (with evaluation)
-----------------------
    python scripts/map_reads.py \\
        --index        results/index/fm_index.pkl \\
        --reads        data/synthetic/reads.fastq \\
        --output       results/mappings/mapping_results.csv \\
        --log          results/logs/map_reads_log.json \\
        --ground-truth data/synthetic/ground_truth.csv \\
        --evaluation   results/logs/evaluation.json
"""

import argparse
import csv
import json
import pickle
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

from src.io_utils import load_fastq_list
from src.fm_index import FMIndex
from src.mapper import ReadMapper


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _load_index(path: Path) -> tuple[FMIndex, str, int]:
    """Load a pickle produced by build_index.py."""
    with path.open("rb") as fh:
        data = pickle.load(fh)
    return data["fmindex"], data["ref_name"], data["ref_len"]


def _mapper_from_index(index: FMIndex, allow_rc: bool = True) -> ReadMapper:
    """Create a ReadMapper wrapping a pre-built FMIndex (no re-indexing)."""
    mapper = ReadMapper.__new__(ReadMapper)
    mapper._index = index
    mapper.allow_reverse_complement = allow_rc
    return mapper


def _write_csv(results: list[dict], path: Path) -> None:
    """Write mapping results to a CSV file.
    The 'positions' list is JSON-encoded so it fits in a single cell.
    """
    if not results:
        path.write_text("")
        return
    fields = [
        "read_id", "mapped", "status", "best_position",
        "positions", "strand", "num_hits", "mismatches", "read_length",
    ]
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for r in results:
            row = dict(r)
            row["positions"] = json.dumps(r.get("positions", []))
            writer.writerow(row)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Map short reads against a pre-built FM-index.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--index",        required=True,
                   help="Pickle index file produced by build_index.py")
    p.add_argument("--reads",        required=True,
                   help="Input FASTQ file")
    p.add_argument("--output",       default="results/mappings/mapping_results.csv",
                   help="Output CSV for mapping results")
    p.add_argument("--log",          default=None,
                   help="Optional JSON log file")
    p.add_argument("--no-reverse",   action="store_true",
                   help="Disable reverse-complement search")
    p.add_argument("--ground-truth", default=None,
                   help="Optional ground-truth CSV (enables evaluation)")
    p.add_argument("--evaluation",   default=None,
                   help="Output JSON for evaluation results (requires --ground-truth)")
    return p.parse_args()


def main() -> None:
    args = parse_args()

    # ---- Load index ----
    index_path = Path(args.index)
    if not index_path.exists():
        print(f"[map_reads] ERROR: index file not found: {index_path}", file=sys.stderr)
        sys.exit(1)
    print(f"[map_reads] Loading FM-index: {index_path}")
    fmindex, ref_name, ref_len = _load_index(index_path)
    print(f"[map_reads] Reference: {ref_name!r}  Length: {ref_len:,} bp")

    # ---- Load reads ----
    reads_path = Path(args.reads)
    if not reads_path.exists():
        print(f"[map_reads] ERROR: reads file not found: {reads_path}", file=sys.stderr)
        sys.exit(1)
    print(f"[map_reads] Loading reads: {reads_path}")
    names, seqs, quals = load_fastq_list(reads_path)
    n_reads = len(names)
    print(f"[map_reads] Reads loaded: {n_reads:,}")

    # ---- Map reads ----
    allow_rc = not args.no_reverse
    mapper   = _mapper_from_index(fmindex, allow_rc=allow_rc)
    read_dicts = [{"id": n, "sequence": s, "quality": q}
                  for n, s, q in zip(names, seqs, quals)]

    print(f"[map_reads] Mapping {n_reads:,} reads (allow_rc={allow_rc}) …")
    t0      = time.perf_counter()
    results = mapper.map_reads(read_dicts)
    elapsed = time.perf_counter() - t0
    print(f"[map_reads] Done in {elapsed:.3f} s  "
          f"({elapsed / n_reads * 1000:.3f} ms/read)")

    # ---- Count stats ----
    n_mapped   = sum(1 for r in results if r["mapped"])
    n_unique   = sum(1 for r in results if r["status"] == "unique")
    n_multi    = sum(1 for r in results if r["status"] == "multi")
    n_unmapped = sum(1 for r in results if not r["mapped"])

    print(f"\n[map_reads] Mapping summary:")
    print(f"  Total reads:  {n_reads:,}")
    print(f"  Mapped:       {n_mapped:,}  ({100*n_mapped/n_reads:.1f}%)")
    print(f"    Unique:     {n_unique:,}  ({100*n_unique/n_reads:.1f}%)")
    print(f"    Multi-hit:  {n_multi:,}  ({100*n_multi/n_reads:.1f}%)")
    print(f"  Unmapped:     {n_unmapped:,}  ({100*n_unmapped/n_reads:.1f}%)")
    print(f"  Throughput:   {n_reads/elapsed:.0f} reads/s")

    # ---- Save results CSV ----
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    _write_csv(results, out_path)
    print(f"\n[map_reads] Results saved to: {out_path}")

    # ---- Optional evaluation ----
    eval_result = None
    if args.ground_truth:
        from src.metrics import load_ground_truth, evaluate_mapping, save_evaluation
        gt_path = Path(args.ground_truth)
        if not gt_path.exists():
            print(f"[map_reads] WARNING: ground truth not found: {gt_path}", file=sys.stderr)
        else:
            print(f"[map_reads] Evaluating against ground truth: {gt_path}")
            gt          = load_ground_truth(gt_path)
            eval_result = evaluate_mapping(results, gt, tolerance=0)
            print(f"\n[map_reads] Evaluation results:")
            print(f"  {eval_result.summary()}")
            print(f"  Precision:    {eval_result.precision:.4f}")
            print(f"  Recall:       {eval_result.recall:.4f}")
            print(f"  F1:           {eval_result.f1:.4f}")
            print(f"  Accuracy:     {eval_result.accuracy:.4f}")
            if eval_result.strand_accuracy > 0:
                print(f"  Strand acc.:  {eval_result.strand_accuracy:.4f}")

            if args.evaluation:
                eval_path = Path(args.evaluation)
                eval_path.parent.mkdir(parents=True, exist_ok=True)
                save_evaluation(eval_result, eval_path)
                print(f"[map_reads] Evaluation saved to: {eval_path}")

    # ---- Write log ----
    log_data: dict = {
        "index_path":          str(index_path.resolve()),
        "reads_path":          str(reads_path.resolve()),
        "ref_name":            ref_name,
        "ref_len":             ref_len,
        "n_reads":             n_reads,
        "n_mapped":            n_mapped,
        "n_unique":            n_unique,
        "n_multi":             n_multi,
        "n_unmapped":          n_unmapped,
        "elapsed_seconds":     round(elapsed, 6),
        "ms_per_read":         round(elapsed / n_reads * 1000, 6) if n_reads else 0,
        "reads_per_second":    round(n_reads / elapsed) if elapsed > 0 else 0,
        "allow_rc":            allow_rc,
        "output_csv":          str(out_path.resolve()),
    }
    if eval_result:
        from dataclasses import asdict
        log_data["evaluation"] = asdict(eval_result)

    if args.log:
        log_path = Path(args.log)
        log_path.parent.mkdir(parents=True, exist_ok=True)
        with log_path.open("w") as fh:
            json.dump(log_data, fh, indent=2)
        print(f"[map_reads] Log saved to: {log_path}")


if __name__ == "__main__":
    main()
