#!/usr/bin/env python3
"""
build_index.py — Build and persist an FM-index for a reference genome.

Usage
-----
    python scripts/build_index.py \\
        --reference example1.fasta \\
        --output    results/index/fm_index.pkl \\
        --log       results/logs/build_index_log.json

The FM-index is serialised with pickle.  Load it back with:
    import pickle
    with open("results/index/fm_index.pkl", "rb") as f:
        data = pickle.load(f)
    # data["fmindex"]  → FMIndex instance
    # data["ref_name"] → str
    # data["ref_len"]  → int

Note on performance:
    The current suffix-array construction is an academic O(n² log n) sort.
    It is fast enough for genomes up to ~50 Kbp; for larger references the
    index may take minutes.  Use --max-length to truncate for demos.
    A warning is printed when the reference exceeds 50 000 bp.
"""

import argparse
import json
import pickle
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

from src.io_utils import load_fasta
from src.fm_index import FMIndex

_WARN_LEN = 50_000   # warn above this genome length


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Build an FM-index and save it to disk.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--reference",  required=True,
                   help="Reference FASTA file")
    p.add_argument("--output",     default="results/index/fm_index.pkl",
                   help="Pickle file for the FM-index")
    p.add_argument("--log",        default=None,
                   help="Optional JSON log file")
    p.add_argument("--max-length", type=int, default=None,
                   help="Truncate reference to this many bp before indexing")
    return p.parse_args()


def main() -> None:
    args = parse_args()

    # ---- Load reference ----
    print(f"[build_index] Loading reference: {args.reference}")
    contigs      = load_fasta(args.reference)
    contig_names = list(contigs.keys())
    ref_name     = contig_names[0]
    genome       = contigs[ref_name]

    if len(contig_names) > 1:
        print(f"[build_index] WARNING: {len(contig_names)} contigs found — "
              f"using only first: {ref_name!r}")

    if args.max_length and len(genome) > args.max_length:
        print(f"[build_index] Truncating genome to {args.max_length:,} bp (--max-length)")
        genome = genome[: args.max_length]

    ref_len = len(genome)
    print(f"[build_index] Contig: {ref_name!r}  Length: {ref_len:,} bp")

    if ref_len > _WARN_LEN:
        print(f"[build_index] WARNING: reference length ({ref_len:,} bp) > {_WARN_LEN:,} bp. "
              f"The academic O(n² log n) suffix-array construction may be slow. "
              f"Consider --max-length for a quick demo.")

    # ---- Build index ----
    print(f"[build_index] Building FM-index …")
    t0    = time.perf_counter()
    index = FMIndex(genome)
    elapsed = time.perf_counter() - t0
    print(f"[build_index] FM-index built in {elapsed:.3f} s")

    # ---- Save to disk ----
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    payload = {
        "ref_name": ref_name,
        "ref_len":  ref_len,
        "fmindex":  index,
    }
    with out_path.open("wb") as fh:
        pickle.dump(payload, fh, protocol=pickle.HIGHEST_PROTOCOL)

    index_size = out_path.stat().st_size
    print(f"[build_index] Index saved to: {out_path}  ({index_size / 1e6:.1f} MB)")

    # ---- Write log ----
    log_data = {
        "reference_path":    str(Path(args.reference).resolve()),
        "contig_name":       ref_name,
        "reference_length":  ref_len,
        "build_time_seconds": round(elapsed, 6),
        "index_output_path": str(out_path.resolve()),
        "index_size_bytes":  index_size,
    }
    if args.log:
        log_path = Path(args.log)
        log_path.parent.mkdir(parents=True, exist_ok=True)
        with log_path.open("w") as fh:
            json.dump(log_data, fh, indent=2)
        print(f"[build_index] Log saved to:   {log_path}")

    print(f"\n[build_index] Done.")
    print(f"  Reference:    {ref_name}")
    print(f"  Length:       {ref_len:,} bp")
    print(f"  Build time:   {elapsed:.3f} s")
    print(f"  Index size:   {index_size / 1e6:.2f} MB")


if __name__ == "__main__":
    main()
