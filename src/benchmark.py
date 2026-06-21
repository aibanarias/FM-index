"""
benchmark.py — Timing and memory measurement utilities.

Provides lightweight wrappers around Python's standard time and memory
profiling tools, producing structured results that can be saved to CSV
for reproducible benchmarks.

Designed for reproducible academic benchmarks comparing FM-index vs. naive search.
"""

from __future__ import annotations

import time
import tracemalloc
import csv
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Callable, Any


# ---------------------------------------------------------------------------
# Result dataclass
# ---------------------------------------------------------------------------

@dataclass
class BenchmarkResult:
    """Measurements from a single timed run.

    Attributes
    ----------
    label       : human-readable name for this run (e.g. 'fm_index_n=100')
    elapsed_s   : wall-clock time in seconds
    peak_mem_mb : peak traced Python heap allocation in MiB, measured with
                  tracemalloc (not full process RSS)
    n_reads     : number of reads processed (for throughput calculation)
    genome_len  : length of the reference genome
    read_len    : length of each read (0 if variable)
    extra       : any extra metadata (k mismatches, tool name, etc.)
    """
    label: str
    elapsed_s: float
    peak_mem_mb: float
    n_reads: int = 0
    genome_len: int = 0
    read_len: int = 0
    extra: str = ""

    @property
    def reads_per_second(self) -> float:
        if self.elapsed_s == 0:
            return float("inf")
        return self.n_reads / self.elapsed_s


# ---------------------------------------------------------------------------
# Measurement helpers
# ---------------------------------------------------------------------------

def measure(
    func: Callable[..., Any],
    *args,
    label: str = "",
    n_reads: int = 0,
    genome_len: int = 0,
    read_len: int = 0,
    extra: str = "",
    **kwargs,
) -> tuple[BenchmarkResult, Any]:
    """Run *func(*args, **kwargs)* and measure elapsed time and peak memory.

    Parameters
    ----------
    func:
        The function to benchmark.
    *args, **kwargs:
        Arguments forwarded to *func*.
    label:
        Identifier for this measurement (stored in BenchmarkResult).
    n_reads, genome_len, read_len, extra:
        Metadata stored in BenchmarkResult for later analysis.

    Returns
    -------
    tuple[BenchmarkResult, Any]
        (result_metadata, return_value_of_func)

    Example
    -------
    >>> result, sa = measure(build_suffix_array, genome, label="build_sa")
    >>> print(f"SA built in {result.elapsed_s:.3f}s, {result.peak_mem_mb:.1f} MiB")
    """
    tracemalloc.start()
    t0 = time.perf_counter()

    return_value = func(*args, **kwargs)

    elapsed = time.perf_counter() - t0
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    result = BenchmarkResult(
        label=label,
        elapsed_s=round(elapsed, 6),
        peak_mem_mb=round(peak / 1024 / 1024, 3),
        n_reads=n_reads,
        genome_len=genome_len,
        read_len=read_len,
        extra=extra,
    )
    return result, return_value


# ---------------------------------------------------------------------------
# Persistence
# ---------------------------------------------------------------------------

def save_results(results: list[BenchmarkResult], path: str | Path) -> None:
    """Append benchmark results to a CSV file.

    If the file does not exist it is created with a header row.
    If it exists, results are appended without rewriting the header.

    Parameters
    ----------
    results:
        List of BenchmarkResult objects to save.
    path:
        Output CSV path.
    """
    path = Path(path)
    write_header = not path.exists()
    with path.open("a", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(asdict(results[0]).keys()))
        if write_header:
            writer.writeheader()
        for r in results:
            writer.writerow(asdict(r))


def load_results(path: str | Path) -> list[dict]:
    """Load benchmark results from a CSV file."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Benchmark results file not found: {path}")
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


# ---------------------------------------------------------------------------
# Accuracy integration hook
# ---------------------------------------------------------------------------

def benchmark_with_evaluation(
    mapper,
    reads: list[dict],
    ground_truth: list[dict],
    label: str = "fm_mapper",
    tolerance: int = 0,
) -> tuple["BenchmarkResult", "object"]:
    """Run map_reads() under measurement and immediately evaluate accuracy.

    Parameters
    ----------
    mapper:
        A ReadMapper instance (from src.mapper).
    reads:
        List of dicts with 'id'/'sequence' keys.
    ground_truth:
        List of GT dicts as accepted by metrics.evaluate_mapping().
    label:
        Label stored in the BenchmarkResult.
    tolerance:
        Position tolerance passed to evaluate_mapping().

    Returns
    -------
    (BenchmarkResult, EvaluationResult)

    Example
    -------
    >>> bench, accuracy = benchmark_with_evaluation(mapper, reads, gt)
    >>> print(bench.reads_per_second, accuracy.f1)
    """
    from .metrics import evaluate_mapping

    bench_result, predictions = measure(
        mapper.map_reads,
        reads,
        label=label,
        n_reads=len(reads),
    )
    eval_result = evaluate_mapping(predictions, ground_truth, tolerance=tolerance)
    return bench_result, eval_result


# ---------------------------------------------------------------------------
# NaiveReadMapper — same interface as ReadMapper, uses brute-force search
# ---------------------------------------------------------------------------

class NaiveReadMapper:
    """Brute-force mapper with the same map_reads() interface as ReadMapper.

    Used as a benchmark baseline: no index is built, each query scans the
    full reference in O(n·m) time.
    """

    def __init__(self, reference: str, allow_reverse_complement: bool = True) -> None:
        self._reference = reference
        self.allow_reverse_complement = allow_reverse_complement

    def map_read(self, read_id: str, sequence: str) -> dict:
        from .naive import naive_search_strand_aware
        from .mapper import classify_mapping

        seq = sequence.upper() if sequence else ""
        if not seq:
            return {
                "read_id": read_id, "sequence": "", "mapped": False,
                "status": "unmapped", "positions": [], "best_position": None,
                "strand": None, "num_hits": 0, "mismatches": 0, "read_length": 0,
            }
        positions, strand = naive_search_strand_aware(
            self._reference, seq, allow_rc=self.allow_reverse_complement
        )
        return {
            "read_id": read_id,
            "sequence": seq,
            "mapped": bool(positions),
            "status": classify_mapping(positions),
            "positions": positions,
            "best_position": positions[0] if positions else None,
            "strand": strand,
            "num_hits": len(positions),
            "mismatches": 0,
            "read_length": len(seq),
        }

    def map_reads(self, reads: list[dict]) -> list[dict]:
        results: list[dict] = []
        for read in reads:
            read_id: str = read.get("id") or read.get("name") or ""
            sequence: str = read.get("sequence") or read.get("seq") or ""
            results.append(self.map_read(read_id, sequence))
        return results


# ---------------------------------------------------------------------------
# ExperimentResult — one row of the benchmark CSV
# ---------------------------------------------------------------------------

@dataclass
class ExperimentResult:
    """All measurements from one benchmark experiment.

    Each row corresponds to one (reference_length, num_reads, read_length,
    error_rate, seed) combination, mapping with the FM-index mapper.
    """
    experiment_name: str
    reference_length: int
    num_reads: int
    read_length: int
    error_rate: float
    seed: int
    mapper: str               # always "fm_index"
    build_time_seconds: float
    mapping_time_seconds: float
    mean_time_per_read_ms: float
    memory_peak_mb: float
    naive_time_seconds: float  # 0.0 if run_naive=False
    speedup: float             # naive_time / mapping_time; 0.0 if not measured
    total_reads: int
    mapped_reads: int
    unique_reads: int
    multi_reads: int
    unmapped_reads: int
    precision: float
    recall: float
    f1: float
    multi_hit_rate: float
    notes: str


# ---------------------------------------------------------------------------
# run_single_experiment — core experiment function
# ---------------------------------------------------------------------------

def run_single_experiment(
    genome: str,
    ref_name: str,
    experiment_name: str,
    reference_length: int,
    num_reads: int,
    read_length: int,
    error_rate: float,
    seed: int,
    run_naive: bool = True,
) -> ExperimentResult:
    """Run one benchmark experiment and return an ExperimentResult.

    Parameters
    ----------
    genome:
        Full reference genome string (will be truncated to reference_length).
    ref_name:
        Contig / sequence name.
    experiment_name:
        Unique identifier for this run (stored in the CSV).
    reference_length:
        Number of bp to use (prefix of genome).
    num_reads:
        Number of reads to simulate.
    read_length:
        Length of each simulated read.
    error_rate:
        Substitution rate for simulated reads (0.0 = exact).
    seed:
        Random seed for reproducibility.
    run_naive:
        If True, also time the naive brute-force mapper and compute speedup.

    Returns
    -------
    ExperimentResult

    Notes
    -----
    - When error_rate > 0 the FM-index (exact search) cannot map mutated reads,
      so recall drops intentionally. This is documented in the 'notes' field.
    - Speedup = naive_mapping_time / fm_mapping_time  (build time excluded).
    """
    from .fm_index import FMIndex
    from .mapper import ReadMapper
    from .simulator import simulate_reads
    from .metrics import evaluate_mapping

    genome_prefix = genome[:reference_length]
    notes_parts: list[str] = []

    # ---- Build FM-index (timed + memory) ----
    build_result, index = measure(
        FMIndex, genome_prefix,
        label=f"build_{reference_length}",
        genome_len=reference_length,
    )

    # ---- Create mapper (inject pre-built index, no re-indexing) ----
    mapper = ReadMapper.__new__(ReadMapper)
    mapper._index = index
    mapper._reference = genome_prefix
    mapper.allow_reverse_complement = True

    # ---- Simulate reads ----
    reads_sim = simulate_reads(
        genome_prefix, ref_name, num_reads, read_length,
        mutation_rate=error_rate, both_strands=True, seed=seed,
    )

    read_dicts = [{"id": r.name, "sequence": r.sequence} for r in reads_sim]
    ground_truth = [
        {
            "read_id": r.name,
            "position": r.true_pos,
            "strand": r.strand,
            "mappable": True,
        }
        for r in reads_sim
    ]

    # ---- Map with FM-index (timed) ----
    map_result, predictions = measure(
        mapper.map_reads, read_dicts,
        label=f"map_fm_{reference_length}",
        n_reads=num_reads,
        genome_len=reference_length,
        read_len=read_length,
    )

    # ---- Evaluate FM-index ----
    eval_result = evaluate_mapping(predictions, ground_truth, tolerance=0)

    mapped_reads   = sum(1 for p in predictions if p["mapped"])
    unique_reads   = sum(1 for p in predictions if p["status"] == "unique")
    multi_reads    = sum(1 for p in predictions if p["status"] == "multi")
    unmapped_reads = sum(1 for p in predictions if not p["mapped"])

    # ---- Naive baseline (optional) ----
    naive_time = 0.0
    speedup = 0.0
    if run_naive:
        naive_mapper = NaiveReadMapper(genome_prefix)
        naive_result, naive_preds = measure(
            naive_mapper.map_reads, read_dicts,
            label=f"map_naive_{reference_length}",
            n_reads=num_reads,
        )
        naive_time = naive_result.elapsed_s
        if map_result.elapsed_s > 0:
            speedup = naive_time / map_result.elapsed_s

        # Correctness check (error_rate=0 only — mutations intentionally break exact search)
        if error_rate == 0.0:
            matches = sum(
                1
                for fm_p, na_p in zip(predictions, naive_preds)
                if set(fm_p["positions"]) == set(na_p["positions"])
            )
            if matches == num_reads:
                notes_parts.append("correctness_verified")
            else:
                notes_parts.append(f"correctness_mismatch_{matches}/{num_reads}")

    if error_rate > 0:
        notes_parts.append(
            f"error_rate={error_rate}:reduced_recall_expected_exact_search"
        )

    mean_time_ms = (
        map_result.elapsed_s / num_reads * 1000 if num_reads > 0 else 0.0
    )

    return ExperimentResult(
        experiment_name=experiment_name,
        reference_length=reference_length,
        num_reads=num_reads,
        read_length=read_length,
        error_rate=error_rate,
        seed=seed,
        mapper="fm_index",
        build_time_seconds=round(build_result.elapsed_s, 6),
        mapping_time_seconds=round(map_result.elapsed_s, 6),
        mean_time_per_read_ms=round(mean_time_ms, 6),
        memory_peak_mb=round(build_result.peak_mem_mb, 3),
        naive_time_seconds=round(naive_time, 6),
        speedup=round(speedup, 3),
        total_reads=num_reads,
        mapped_reads=mapped_reads,
        unique_reads=unique_reads,
        multi_reads=multi_reads,
        unmapped_reads=unmapped_reads,
        precision=round(eval_result.precision, 4),
        recall=round(eval_result.recall, 4),
        f1=round(eval_result.f1, 4),
        multi_hit_rate=round(eval_result.multi_hit_rate, 4),
        notes="; ".join(notes_parts) if notes_parts else "ok",
    )


# ---------------------------------------------------------------------------
# Persistence for ExperimentResult
# ---------------------------------------------------------------------------

_EXPERIMENT_FIELDS = [
    "experiment_name", "reference_length", "num_reads", "read_length",
    "error_rate", "seed", "mapper", "build_time_seconds",
    "mapping_time_seconds", "mean_time_per_read_ms", "memory_peak_mb",
    "naive_time_seconds", "speedup", "total_reads", "mapped_reads",
    "unique_reads", "multi_reads", "unmapped_reads",
    "precision", "recall", "f1", "multi_hit_rate", "notes",
]


def save_experiment_results(
    results: list[ExperimentResult], path: str | Path
) -> None:
    """Write experiment results to a CSV (overwrites existing file)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=_EXPERIMENT_FIELDS)
        writer.writeheader()
        for r in results:
            writer.writerow(asdict(r))


def load_experiment_results(path: str | Path) -> list[ExperimentResult]:
    """Load experiment results from a CSV produced by save_experiment_results."""
    path = Path(path)
    results: list[ExperimentResult] = []
    with path.open(newline="") as fh:
        for row in csv.DictReader(fh):
            results.append(ExperimentResult(
                experiment_name=row["experiment_name"],
                reference_length=int(row["reference_length"]),
                num_reads=int(row["num_reads"]),
                read_length=int(row["read_length"]),
                error_rate=float(row["error_rate"]),
                seed=int(row["seed"]),
                mapper=row["mapper"],
                build_time_seconds=float(row["build_time_seconds"]),
                mapping_time_seconds=float(row["mapping_time_seconds"]),
                mean_time_per_read_ms=float(row["mean_time_per_read_ms"]),
                memory_peak_mb=float(row["memory_peak_mb"]),
                naive_time_seconds=float(row["naive_time_seconds"]),
                speedup=float(row["speedup"]),
                total_reads=int(row["total_reads"]),
                mapped_reads=int(row["mapped_reads"]),
                unique_reads=int(row["unique_reads"]),
                multi_reads=int(row["multi_reads"]),
                unmapped_reads=int(row["unmapped_reads"]),
                precision=float(row["precision"]),
                recall=float(row["recall"]),
                f1=float(row["f1"]),
                multi_hit_rate=float(row["multi_hit_rate"]),
                notes=row["notes"],
            ))
    return results
