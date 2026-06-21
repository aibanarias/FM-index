"""
Lightweight tests for src/benchmark.py (ExperimentResult, run_single_experiment,
NaiveReadMapper, save/load) and scripts/run_benchmark.py.

All tests use tiny inline genomes — no internet or external files required.
"""

import csv
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).parent.parent
PYTHON = sys.executable

TINY_GENOME = "ACGTACGTACGTTTTTGGGGCCCCAAAAGATTACAGATTACAGATTACAAAAAGGGG"
TINY_REF_NAME = "tiny_ref"


# ────────────────────────────────────────────────────────────────────────────
# Unit tests — src/benchmark.py
# ────────────────────────────────────────────────────────────────────────────

def test_run_single_experiment_returns_result():
    from src.benchmark import run_single_experiment, ExperimentResult
    r = run_single_experiment(
        TINY_GENOME, TINY_REF_NAME, "test_exp",
        reference_length=40, num_reads=5, read_length=8,
        error_rate=0.0, seed=42, run_naive=True,
    )
    assert isinstance(r, ExperimentResult)


def test_run_single_experiment_total_reads():
    from src.benchmark import run_single_experiment
    r = run_single_experiment(
        TINY_GENOME, TINY_REF_NAME, "test_nr",
        reference_length=50, num_reads=10, read_length=8,
        error_rate=0.0, seed=42, run_naive=False,
    )
    assert r.total_reads == 10
    assert r.mapped_reads + r.unmapped_reads == 10


def test_run_single_experiment_perfect_recall_no_errors():
    """Exact reads (error_rate=0.0) must always map → recall=1.0.

    Note: precision may be < 1.0 when a read's sequence also occurs at other
    positions (multi-hit), so we only assert recall here.
    """
    from src.benchmark import run_single_experiment
    r = run_single_experiment(
        TINY_GENOME, TINY_REF_NAME, "test_recall",
        reference_length=50, num_reads=20, read_length=8,
        error_rate=0.0, seed=42, run_naive=False,
    )
    assert r.recall == 1.0
    assert r.mapped_reads == r.total_reads


def test_run_single_experiment_recall_drops_with_errors():
    """Mutated reads cannot map with exact search → recall < 1.0."""
    from src.benchmark import run_single_experiment
    r = run_single_experiment(
        TINY_GENOME, TINY_REF_NAME, "test_er",
        reference_length=50, num_reads=30, read_length=8,
        error_rate=0.5,   # high rate → most reads mutated
        seed=42, run_naive=False,
    )
    assert r.recall < 1.0


def test_run_single_experiment_speedup_no_division_by_zero():
    """speedup must be a non-negative finite float."""
    from src.benchmark import run_single_experiment
    r = run_single_experiment(
        TINY_GENOME, TINY_REF_NAME, "test_speedup",
        reference_length=50, num_reads=5, read_length=8,
        error_rate=0.0, seed=42, run_naive=True,
    )
    assert isinstance(r.speedup, float)
    assert r.speedup >= 0.0
    assert not (r.speedup != r.speedup)  # not NaN


def test_run_single_experiment_correctness_verified():
    """When error_rate=0, FM-index and naive must agree on all positions."""
    from src.benchmark import run_single_experiment
    r = run_single_experiment(
        TINY_GENOME, TINY_REF_NAME, "test_correctness",
        reference_length=50, num_reads=10, read_length=8,
        error_rate=0.0, seed=1, run_naive=True,
    )
    assert "correctness_verified" in r.notes


def test_run_single_experiment_build_time_positive():
    from src.benchmark import run_single_experiment
    r = run_single_experiment(
        TINY_GENOME, TINY_REF_NAME, "test_build",
        reference_length=50, num_reads=5, read_length=8,
        error_rate=0.0, seed=42, run_naive=False,
    )
    assert r.build_time_seconds > 0


def test_run_single_experiment_counts_consistent():
    from src.benchmark import run_single_experiment
    r = run_single_experiment(
        TINY_GENOME, TINY_REF_NAME, "test_counts",
        reference_length=50, num_reads=15, read_length=8,
        error_rate=0.0, seed=42, run_naive=False,
    )
    assert r.unique_reads + r.multi_reads + r.unmapped_reads == r.total_reads
    assert r.mapped_reads == r.unique_reads + r.multi_reads


def test_naive_read_mapper_agrees_with_fm():
    """NaiveReadMapper must return the same positions as ReadMapper on exact reads."""
    from src.benchmark import NaiveReadMapper
    from src.mapper import ReadMapper

    genome = TINY_GENOME[:50]
    fm_mapper    = ReadMapper(genome)
    naive_mapper = NaiveReadMapper(genome)

    reads = [
        {"id": "r0", "sequence": genome[5:13]},
        {"id": "r1", "sequence": genome[20:28]},
    ]
    fm_results    = fm_mapper.map_reads(reads)
    naive_results = naive_mapper.map_reads(reads)

    for fm, na in zip(fm_results, naive_results):
        assert set(fm["positions"]) == set(na["positions"]), (
            f"Position mismatch for {fm['read_id']}: FM={fm['positions']}, naive={na['positions']}"
        )


def test_naive_read_mapper_output_fields():
    from src.benchmark import NaiveReadMapper
    genome = TINY_GENOME[:50]
    mapper = NaiveReadMapper(genome)
    result = mapper.map_read("r0", genome[5:13])
    required = {"read_id", "sequence", "mapped", "status", "positions",
                "best_position", "strand", "num_hits", "mismatches", "read_length"}
    assert required.issubset(result.keys())


def test_save_and_load_experiment_results(tmp_path):
    from src.benchmark import run_single_experiment, save_experiment_results, load_experiment_results
    r = run_single_experiment(
        TINY_GENOME, TINY_REF_NAME, "test_io",
        reference_length=40, num_reads=5, read_length=8,
        error_rate=0.0, seed=42, run_naive=False,
    )
    out = tmp_path / "bench.csv"
    save_experiment_results([r], out)
    loaded = load_experiment_results(out)
    assert len(loaded) == 1
    assert loaded[0].experiment_name == "test_io"
    assert loaded[0].total_reads == 5


def test_save_experiment_results_csv_columns(tmp_path):
    from src.benchmark import run_single_experiment, save_experiment_results, _EXPERIMENT_FIELDS
    r = run_single_experiment(
        TINY_GENOME, TINY_REF_NAME, "test_cols",
        reference_length=40, num_reads=5, read_length=8,
        error_rate=0.0, seed=42, run_naive=False,
    )
    out = tmp_path / "bench.csv"
    save_experiment_results([r], out)
    with out.open() as fh:
        reader = csv.DictReader(fh)
        headers = reader.fieldnames or []
    for col in _EXPERIMENT_FIELDS:
        assert col in headers, f"Missing column: {col}"


# ────────────────────────────────────────────────────────────────────────────
# Integration tests — scripts/run_benchmark.py
# ────────────────────────────────────────────────────────────────────────────

def _run(cmd: list, **kwargs) -> subprocess.CompletedProcess:
    return subprocess.run(
        [PYTHON] + [str(c) for c in cmd],
        capture_output=True, text=True, **kwargs,
    )


@pytest.fixture
def benchmark_dir(tmp_path):
    """Minimal FASTA reference and config for benchmark tests."""
    fasta = tmp_path / "ref.fasta"
    fasta.write_text(f">{TINY_REF_NAME}\n{TINY_GENOME}\n")
    cfg = tmp_path / "cfg.json"
    cfg.write_text(
        '{"reference_lengths":[40],"num_reads":[5],'
        '"read_lengths":[8],"error_rates":[0.0],'
        '"seeds":[42],"run_naive":true}'
    )
    return tmp_path


def test_benchmark_script_help():
    result = _run([REPO / "scripts/run_benchmark.py", "--help"])
    assert result.returncode == 0
    assert "--reference" in result.stdout
    assert "--config"    in result.stdout
    assert "--output"    in result.stdout
    assert "--summary"   in result.stdout


def test_benchmark_script_creates_csv(benchmark_dir):
    out  = benchmark_dir / "results.csv"
    summ = benchmark_dir / "summary.md"
    result = _run([
        REPO / "scripts/run_benchmark.py",
        "--reference",    benchmark_dir / "ref.fasta",
        "--config",       benchmark_dir / "cfg.json",
        "--output",       out,
        "--summary",      summ,
        "--no-multihit",
    ])
    assert result.returncode == 0, result.stderr
    assert out.exists()


def test_benchmark_script_creates_summary_md(benchmark_dir):
    out  = benchmark_dir / "results.csv"
    summ = benchmark_dir / "summary.md"
    _run([
        REPO / "scripts/run_benchmark.py",
        "--reference",    benchmark_dir / "ref.fasta",
        "--config",       benchmark_dir / "cfg.json",
        "--output",       out,
        "--summary",      summ,
        "--no-multihit",
    ])
    assert summ.exists()
    text = summ.read_text()
    assert "Benchmark Summary" in text
    assert "Speed-up" in text


def test_benchmark_csv_expected_columns(benchmark_dir):
    from src.benchmark import _EXPERIMENT_FIELDS
    out  = benchmark_dir / "results.csv"
    summ = benchmark_dir / "summary.md"
    _run([
        REPO / "scripts/run_benchmark.py",
        "--reference",    benchmark_dir / "ref.fasta",
        "--config",       benchmark_dir / "cfg.json",
        "--output",       out,
        "--summary",      summ,
        "--no-multihit",
    ])
    with out.open() as fh:
        headers = csv.DictReader(fh).fieldnames or []
    for col in _EXPERIMENT_FIELDS:
        assert col in headers, f"Missing column in benchmark CSV: {col}"


def test_benchmark_recall_is_one_no_errors(benchmark_dir):
    """With error_rate=0.0 on a valid genome, recall must be 1.0."""
    out  = benchmark_dir / "results.csv"
    summ = benchmark_dir / "summary.md"
    _run([
        REPO / "scripts/run_benchmark.py",
        "--reference",    benchmark_dir / "ref.fasta",
        "--config",       benchmark_dir / "cfg.json",
        "--output",       out,
        "--summary",      summ,
        "--no-multihit",
    ])
    with out.open() as fh:
        rows = list(csv.DictReader(fh))
    exact_rows = [r for r in rows if float(r["error_rate"]) == 0.0]
    assert len(exact_rows) > 0
    for row in exact_rows:
        assert float(row["recall"]) == 1.0, (
            f"recall should be 1.0 when error_rate=0.0, got {row['recall']}"
        )


def test_benchmark_accepts_official_reference_path(tmp_path):
    """--reference path matching the official dataset path is accepted."""
    official_path = Path("data/reference/ecoli_k12_mg1655_NC_000913_3.fasta")
    cfg = tmp_path / "cfg.json"
    cfg.write_text(
        '{"reference_lengths":[1000],"num_reads":[5],'
        '"read_lengths":[50],"error_rates":[0.0],'
        '"seeds":[42],"run_naive":false}'
    )
    if not official_path.exists():
        pytest.skip("Official reference not downloaded — run scripts/prepare_dataset.py")
    out  = tmp_path / "results.csv"
    summ = tmp_path / "summary.md"
    result = _run([
        REPO / "scripts/run_benchmark.py",
        "--reference",    official_path,
        "--config",       cfg,
        "--output",       out,
        "--summary",      summ,
        "--no-multihit",
    ])
    assert result.returncode == 0, result.stderr
    assert out.exists()


def test_benchmark_multihit_experiment(benchmark_dir):
    """Multi-hit special experiment runs and reports multi_hit_rate > 0."""
    # Use a repetitive genome to trigger the experiment
    rep_fasta = benchmark_dir / "rep_ref.fasta"
    rep_genome = "ATCGATCG" * 125
    rep_fasta.write_text(f">rep_ref\n{rep_genome}\n")
    cfg = benchmark_dir / "rep_cfg.json"
    cfg.write_text(
        '{"reference_lengths":[100],"num_reads":[5],'
        '"read_lengths":[8],"error_rates":[0.0],'
        '"seeds":[42],"run_naive":false}'
    )
    out  = benchmark_dir / "rep_results.csv"
    summ = benchmark_dir / "rep_summary.md"
    result = _run([
        REPO / "scripts/run_benchmark.py",
        "--reference",   rep_fasta,
        "--config",      cfg,
        "--output",      out,
        "--summary",     summ,
    ])
    assert result.returncode == 0, result.stderr
    with out.open() as fh:
        rows = list(csv.DictReader(fh))
    special_rows = [r for r in rows if r["experiment_name"].startswith("special_")]
    assert len(special_rows) == 1
    mh_row = special_rows[0]
    assert float(mh_row["multi_hit_rate"]) > 0.5, (
        "Expected high multi-hit rate for repetitive genome"
    )
