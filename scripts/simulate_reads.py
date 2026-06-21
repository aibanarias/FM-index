#!/usr/bin/env python3
"""
simulate_reads.py — Generate synthetic short reads from a reference FASTA.

Usage
-----
    python scripts/simulate_reads.py \\
        --reference example1.fasta \\
        --num-reads 500 --read-length 100 --error-rate 0.0 --seed 42 \\
        --output-fastq  data/synthetic/reads.fastq \\
        --output-truth  data/synthetic/ground_truth.csv

If the FASTA contains multiple contigs only the first is used (warning printed).
Use --max-length to truncate the reference (useful for quick demos).
"""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

from src.io_utils import load_fasta
from src.simulator import simulate_reads, write_fastq


# ---------------------------------------------------------------------------
# Ground truth CSV writer (canonical key names for metrics.py)
# ---------------------------------------------------------------------------

def _write_ground_truth_csv(reads, path: Path) -> None:
    """Write ground truth as comma-separated CSV (metrics.load_ground_truth compatible)."""
    with path.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["read_id", "ref_name", "position", "strand", "n_mutations"])
        for r in reads:
            writer.writerow([r.name, r.ref_name, r.true_pos, r.strand, r.n_mutations])


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Generate synthetic short reads from a reference FASTA.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--reference",    required=True,  help="Reference FASTA file")
    p.add_argument("--num-reads",    type=int,   default=1000, help="Number of reads to generate")
    p.add_argument("--read-length",  type=int,   default=100,  help="Read length in bp")
    p.add_argument("--error-rate",   type=float, default=0.0,  help="Per-base substitution rate (0 = exact)")
    p.add_argument("--seed",         type=int,   default=42,   help="Random seed for reproducibility")
    p.add_argument("--no-reverse",   action="store_true",      help="Sample only from forward strand")
    p.add_argument("--max-length",   type=int,   default=None,
                   help="Truncate reference to this many bp (for demos / fast tests)")
    p.add_argument("--output-fastq", default="data/synthetic/reads.fastq",
                   help="Output FASTQ path")
    p.add_argument("--output-truth", default="data/synthetic/ground_truth.csv",
                   help="Output ground truth CSV path")
    return p.parse_args()


def main() -> None:
    args = parse_args()

    # ---- Load reference ----
    print(f"[simulate] Loading reference: {args.reference}")
    contigs = load_fasta(args.reference)
    contig_names = list(contigs.keys())
    ref_name = contig_names[0]
    genome   = contigs[ref_name]

    if len(contig_names) > 1:
        print(f"[simulate] WARNING: {len(contig_names)} contigs found — "
              f"using only first: {ref_name!r}")

    if args.max_length and len(genome) > args.max_length:
        print(f"[simulate] Truncating genome to {args.max_length:,} bp (--max-length)")
        genome = genome[: args.max_length]

    print(f"[simulate] Contig: {ref_name!r}  Length: {len(genome):,} bp")

    if args.read_length > len(genome):
        print(f"[simulate] ERROR: --read-length ({args.read_length}) > genome length ({len(genome)})",
              file=sys.stderr)
        sys.exit(1)

    # ---- Generate reads ----
    both_strands = not args.no_reverse
    print(f"[simulate] Generating {args.num_reads} reads × {args.read_length} bp  "
          f"(error_rate={args.error_rate}, seed={args.seed}, "
          f"both_strands={both_strands})")

    reads = simulate_reads(
        genome        = genome,
        ref_name      = ref_name,
        n_reads       = args.num_reads,
        read_len      = args.read_length,
        mutation_rate = args.error_rate,
        both_strands  = both_strands,
        seed          = args.seed,
    )

    # ---- Write outputs ----
    fastq_path = Path(args.output_fastq)
    truth_path = Path(args.output_truth)
    fastq_path.parent.mkdir(parents=True, exist_ok=True)
    truth_path.parent.mkdir(parents=True, exist_ok=True)

    write_fastq(reads, fastq_path)
    _write_ground_truth_csv(reads, truth_path)

    # ---- Summary ----
    n_fwd = sum(1 for r in reads if r.strand == "+")
    n_rev = len(reads) - n_fwd
    print(f"\n[simulate] Done.")
    print(f"  Reference:        {ref_name}")
    print(f"  Reference length: {len(genome):,} bp")
    print(f"  Reads:            {len(reads):,}  (+{n_fwd} fwd / -{n_rev} rev)")
    print(f"  Read length:      {args.read_length} bp")
    print(f"  Error rate:       {args.error_rate}")
    print(f"  Seed:             {args.seed}")
    print(f"  FASTQ output:     {fastq_path}")
    print(f"  Truth output:     {truth_path}")


if __name__ == "__main__":
    main()
