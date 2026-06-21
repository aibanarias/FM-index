"""
simulator.py — Synthetic short-read generator.

Generates short reads from a reference genome with known ground-truth
mapping positions. This is essential for precision/recall evaluation and
reproducible benchmarks.

Supports configurable read length, error rate, strand bias, and reproducible seeds.
"""

from __future__ import annotations

import random
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

from .utils import reverse_complement


# ---------------------------------------------------------------------------
# Data class for a simulated read
# ---------------------------------------------------------------------------

@dataclass
class SimulatedRead:
    """A synthetic read with known origin.

    Attributes
    ----------
    name        : unique read identifier
    sequence    : the read sequence (after optional mutation)
    quality     : ASCII quality string (all '~' = phred 61 for synthetic reads)
    ref_name    : name of the source contig
    true_pos    : 0-based start position on the forward strand
    strand      : '+' if sampled from the forward strand, '-' if reverse
    n_mutations : number of substitutions introduced (0 for exact reads)
    """
    name: str
    sequence: str
    quality: str
    ref_name: str
    true_pos: int
    strand: str
    n_mutations: int = 0

    def to_fastq_lines(self) -> str:
        """Return the four FASTQ lines for this read."""
        return f"@{self.name}\n{self.sequence}\n+\n{self.quality}\n"


# ---------------------------------------------------------------------------
# Core simulation function
# ---------------------------------------------------------------------------

def simulate_reads(
    genome: str,
    ref_name: str,
    n_reads: int,
    read_len: int,
    mutation_rate: float = 0.0,
    both_strands: bool = True,
    seed: Optional[int] = 42,
) -> list[SimulatedRead]:
    """Sample short reads uniformly from *genome*.

    Parameters
    ----------
    genome:
        Reference sequence (uppercase, no '$').
    ref_name:
        Contig name used in read identifiers.
    n_reads:
        Number of reads to generate.
    read_len:
        Length of each read in bp.
    mutation_rate:
        Fraction of bases to mutate (substitute) per read.
        0.0 = exact reads; 0.01 = ~1% substitution rate.
    both_strands:
        If True, reads may be sampled from either strand with equal
        probability. If False, all reads are from the forward strand.
    seed:
        Random seed for reproducibility. None = non-deterministic.

    Returns
    -------
    list[SimulatedRead]
        One SimulatedRead per sampled position.

    Raises
    ------
    ValueError
        If *read_len* > len(*genome*).
    """
    if read_len > len(genome):
        raise ValueError(
            f"read_len ({read_len}) cannot exceed genome length ({len(genome)})"
        )
    if not (0.0 <= mutation_rate <= 1.0):
        raise ValueError(f"mutation_rate must be in [0, 1], got {mutation_rate}")

    rng = random.Random(seed)
    dna_bases = ["A", "C", "G", "T"]
    max_start = len(genome) - read_len
    reads: list[SimulatedRead] = []

    for i in range(n_reads):
        pos = rng.randint(0, max_start)
        seq = genome[pos : pos + read_len]
        strand = "+"
        if both_strands and rng.random() < 0.5:
            seq = reverse_complement(seq)
            strand = "-"

        # Introduce substitutions
        n_mut = 0
        if mutation_rate > 0.0:
            seq = list(seq)
            for j in range(len(seq)):
                if rng.random() < mutation_rate:
                    original = seq[j]
                    alternatives = [b for b in dna_bases if b != original]
                    seq[j] = rng.choice(alternatives)
                    n_mut += 1
            seq = "".join(seq)

        qual = "~" * read_len   # Phred 61 — synthetic, high quality

        reads.append(SimulatedRead(
            name=f"sim_{ref_name}_{i:06d}_pos{pos}_{strand}",
            sequence=seq,
            quality=qual,
            ref_name=ref_name,
            true_pos=pos,
            strand=strand,
            n_mutations=n_mut,
        ))

    return reads


# ---------------------------------------------------------------------------
# I/O helpers
# ---------------------------------------------------------------------------

def write_fastq(reads: list[SimulatedRead], path: str | Path) -> None:
    """Write simulated reads to a FASTQ file."""
    path = Path(path)
    with path.open("w") as fh:
        for r in reads:
            fh.write(r.to_fastq_lines())


def write_ground_truth(reads: list[SimulatedRead], path: str | Path) -> None:
    """Write ground-truth positions to a TSV file for evaluation.

    Columns: read_name, ref_name, true_pos (0-based), strand, n_mutations
    """
    path = Path(path)
    with path.open("w") as fh:
        fh.write("read_name\tref_name\ttrue_pos\tstrand\tn_mutations\n")
        for r in reads:
            fh.write(
                f"{r.name}\t{r.ref_name}\t{r.true_pos}\t{r.strand}\t{r.n_mutations}\n"
            )
