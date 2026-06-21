"""
Tests for src/simulator.py — synthetic short-read generator.
"""

import tempfile
from pathlib import Path

import pytest
from src.simulator import simulate_reads, write_fastq, write_ground_truth, SimulatedRead
from src.io_utils import load_fastq_list
from src.naive import naive_search


GENOME = "ACGTACGTACGTACGTACGT"   # 20 bp for quick tests


def test_simulate_correct_number_of_reads():
    reads = simulate_reads(GENOME, "chr1", n_reads=10, read_len=5)
    assert len(reads) == 10


def test_simulate_correct_read_length():
    reads = simulate_reads(GENOME, "chr1", n_reads=5, read_len=8)
    for r in reads:
        assert len(r.sequence) == 8, f"Read {r.name} has wrong length"


def test_simulate_reads_are_substrings_of_genome():
    """Exact reads (mutation_rate=0) must be findable in the genome."""
    reads = simulate_reads(GENOME, "chr1", n_reads=20, read_len=5,
                           mutation_rate=0.0, both_strands=False)
    for r in reads:
        hits = naive_search(GENOME, r.sequence)
        assert r.true_pos in hits, (
            f"Read at true_pos={r.true_pos} not found in genome"
        )


def test_simulate_reproducible_with_same_seed():
    r1 = simulate_reads(GENOME, "chr1", n_reads=5, read_len=5, seed=42)
    r2 = simulate_reads(GENOME, "chr1", n_reads=5, read_len=5, seed=42)
    assert [r.sequence for r in r1] == [r.sequence for r in r2]


def test_simulate_different_seeds_differ():
    r1 = simulate_reads(GENOME, "chr1", n_reads=20, read_len=5, seed=1)
    r2 = simulate_reads(GENOME, "chr1", n_reads=20, read_len=5, seed=2)
    # Very unlikely to be identical with different seeds
    assert [r.sequence for r in r1] != [r.sequence for r in r2]


def test_simulate_mutation_rate_zero_no_mutations():
    reads = simulate_reads(GENOME, "chr1", n_reads=20, read_len=5,
                           mutation_rate=0.0)
    for r in reads:
        assert r.n_mutations == 0


def test_simulate_high_mutation_rate_introduces_mutations():
    reads = simulate_reads(GENOME, "chr1", n_reads=50, read_len=10,
                           mutation_rate=0.5, seed=99)
    total_mutations = sum(r.n_mutations for r in reads)
    assert total_mutations > 0


def test_simulate_read_len_exceeds_genome_raises():
    with pytest.raises(ValueError, match="read_len"):
        simulate_reads(GENOME, "chr1", n_reads=1, read_len=len(GENOME) + 1)


def test_write_fastq_readable(tmp_path):
    reads = simulate_reads(GENOME, "chr1", n_reads=5, read_len=5)
    fq_path = tmp_path / "test.fastq"
    write_fastq(reads, fq_path)
    names, seqs, quals = load_fastq_list(fq_path)
    assert len(names) == 5
    assert all(len(s) == 5 for s in seqs)


def test_write_ground_truth_readable(tmp_path):
    from src.metrics import load_ground_truth
    reads = simulate_reads(GENOME, "chr1", n_reads=3, read_len=5)
    gt_path = tmp_path / "gt.tsv"
    write_ground_truth(reads, gt_path)
    truth = load_ground_truth(gt_path)
    assert len(truth) == 3
    assert all("position" in row for row in truth)   # load_ground_truth normalises true_pos → position
