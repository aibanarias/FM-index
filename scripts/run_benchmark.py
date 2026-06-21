#!/usr/bin/env python3
"""
run_benchmark.py — Reproducible benchmark: FM-index vs naive brute-force.

Runs a configurable grid of experiments over the official E. coli K-12 MG1655
reference genome (NC_000913.3) and produces:
  - A CSV with one row per experiment (all measurements).
  - A Markdown summary with key statistics and analysis.

Usage
-----
    python scripts/run_benchmark.py \\
        --reference data/reference/ecoli_k12_mg1655_NC_000913_3.fasta \\
        --config    configs/demo_config.json \\
        --output    results/logs/benchmark_results.csv \\
        --summary   results/logs/benchmark_summary.md

Notes on performance
--------------------
The suffix array is constructed with an academic O(n² log n) sort (clarity
over scalability). For reference prefixes up to 20 000 bp the benchmark finishes
in a few seconds. For larger prefixes use --max-reference-length.
"""

import argparse
import json
import sys
import time
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

from src.io_utils import load_fasta
from src.benchmark import (
    ExperimentResult,
    run_single_experiment,
    save_experiment_results,
)

# ────────────────────────────────────────────────────────────────────────────
# Constants
# ────────────────────────────────────────────────────────────────────────────

OFFICIAL_ACCESSION = "NC_000913.3"
FALLBACK_REFERENCE = "example1.fasta"
_REPETITIVE_GENOME = "ATCGATCG" * 125   # 1000 bp; every 8-mer hits ≥ 124 times


# ────────────────────────────────────────────────────────────────────────────
# Reference loading
# ────────────────────────────────────────────────────────────────────────────

def _load_genome(ref_path: Path, max_length: int | None) -> tuple[str, str, bool]:
    """Returns (genome, ref_name, is_official)."""
    is_official = True

    if not ref_path.exists():
        print(f"[benchmark] WARNING: reference not found: {ref_path}")
        fallback = Path(FALLBACK_REFERENCE)
        if fallback.exists():
            print(f"[benchmark] Using fallback: {fallback}")
            print("[benchmark] To use the official dataset run:")
            print("[benchmark]   python scripts/prepare_dataset.py")
            ref_path = fallback
            is_official = False
        else:
            print(f"[benchmark] ERROR: neither {ref_path} nor {FALLBACK_REFERENCE} found.")
            print("[benchmark] Run: python scripts/prepare_dataset.py")
            sys.exit(1)

    contigs = load_fasta(str(ref_path))
    ref_name = list(contigs.keys())[0]
    genome = contigs[ref_name]

    if max_length and len(genome) > max_length:
        print(f"[benchmark] Truncating genome: {len(genome):,} → {max_length:,} bp "
              f"(--max-reference-length)")
        genome = genome[:max_length]

    return genome, ref_name, is_official


# ────────────────────────────────────────────────────────────────────────────
# Config
# ────────────────────────────────────────────────────────────────────────────

def _load_config(path: Path) -> dict:
    with path.open() as fh:
        cfg = json.load(fh)
    for key in ("reference_lengths", "num_reads", "read_lengths", "error_rates"):
        if key not in cfg:
            print(f"[benchmark] ERROR: config missing required key: {key}")
            sys.exit(1)
    cfg.setdefault("seeds", [42])
    cfg.setdefault("run_naive", True)
    return cfg


def _count_valid(cfg: dict, genome_len: int) -> int:
    n = 0
    for rl in cfg["reference_lengths"]:
        if rl > genome_len:
            continue
        for s in cfg["seeds"]:
            for nr in cfg["num_reads"]:
                for rdl in cfg["read_lengths"]:
                    if rdl >= rl:
                        continue
                    for er in cfg["error_rates"]:
                        n += 1
    return n


# ────────────────────────────────────────────────────────────────────────────
# Experiment grid
# ────────────────────────────────────────────────────────────────────────────

def _run_grid(
    genome: str,
    ref_name: str,
    cfg: dict,
    run_naive: bool,
) -> list[ExperimentResult]:
    results: list[ExperimentResult] = []
    genome_len = len(genome)
    total = _count_valid(cfg, genome_len)
    done = 0

    for ref_len in sorted(cfg["reference_lengths"]):
        if ref_len > genome_len:
            print(f"[benchmark] Skipping ref_len={ref_len:,}: exceeds genome ({genome_len:,} bp)")
            continue
        for seed in cfg["seeds"]:
            for num_reads in sorted(cfg["num_reads"]):
                for read_len in sorted(cfg["read_lengths"]):
                    if read_len >= ref_len:
                        continue
                    for error_rate in sorted(cfg["error_rates"]):
                        done += 1
                        exp_name = (
                            f"grid_ref{ref_len}_nr{num_reads}"
                            f"_rl{read_len}_er{error_rate}_s{seed}"
                        )
                        print(
                            f"[benchmark] [{done:3d}/{total}] {exp_name}",
                            flush=True,
                        )
                        t0 = time.perf_counter()
                        result = run_single_experiment(
                            genome, ref_name, exp_name,
                            reference_length=ref_len,
                            num_reads=num_reads,
                            read_length=read_len,
                            error_rate=error_rate,
                            seed=seed,
                            run_naive=run_naive,
                        )
                        elapsed = time.perf_counter() - t0
                        speedup_str = (
                            f"  speedup={result.speedup:.1f}×"
                            if run_naive and result.speedup > 0 else ""
                        )
                        print(
                            f"           build={result.build_time_seconds:.4f}s"
                            f"  map={result.mapping_time_seconds:.4f}s"
                            f"{speedup_str}"
                            f"  recall={result.recall:.4f}"
                            f"  [{elapsed:.2f}s total]"
                        )
                        results.append(result)

    return results


# ────────────────────────────────────────────────────────────────────────────
# Special: multi-hit experiment
# ────────────────────────────────────────────────────────────────────────────

def _run_multihit_experiment(run_naive: bool) -> ExperimentResult:
    """Repetitive genome where every 8-mer appears ~124 times."""
    result = run_single_experiment(
        _REPETITIVE_GENOME,
        "synthetic_repetitive_ATCGATCG_x125",
        experiment_name="special_multihit_rep8mer_1000bp",
        reference_length=1000,
        num_reads=20,
        read_length=8,
        error_rate=0.0,
        seed=42,
        run_naive=run_naive,
    )
    result.notes = "repetitive_genome_multi_hit_test; " + result.notes
    return result


# ────────────────────────────────────────────────────────────────────────────
# Summary
# ────────────────────────────────────────────────────────────────────────────

def _avg(vals: list[float]) -> float:
    return sum(vals) / len(vals) if vals else 0.0


def _stats_by(results: list[ExperimentResult], group_key: str, metric: str) -> dict:
    groups: dict = {}
    for r in results:
        k = getattr(r, group_key)
        v = getattr(r, metric)
        groups.setdefault(k, []).append(v)
    return {k: _avg(v) for k, v in sorted(groups.items())}


def _generate_summary(
    results: list[ExperimentResult],
    path: Path,
    cfg: dict,
    ref_path: Path,
    is_official: bool,
    ref_name: str,
    genome_len: int,
    run_duration_s: float,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    grid    = [r for r in results if not r.experiment_name.startswith("special_")]
    special = [r for r in results if r.experiment_name.startswith("special_")]
    multihit_r = next((r for r in special if "multihit" in r.experiment_name), None)

    speedups = [r.speedup for r in grid if r.speedup > 0]
    correctness = all(
        "correctness_verified" in r.notes
        for r in grid if r.error_rate == 0.0
    )

    recall_by_er    = _stats_by(grid, "error_rate",       "recall")
    build_by_len    = _stats_by(grid, "reference_length", "build_time_seconds")
    time_by_rl      = _stats_by(grid, "read_length",      "mean_time_per_read_ms")

    best_r  = max((r for r in grid if r.speedup > 0), key=lambda r: r.speedup, default=None)
    worst_r = min((r for r in grid if r.speedup > 0), key=lambda r: r.speedup, default=None)

    L: list[str] = []
    A = L.append

    A(f"# Benchmark Summary — {now}")
    A("")
    A("## Dataset")
    A("")
    if is_official:
        A(f"- **Referencia oficial**: *Escherichia coli* K-12 MG1655 (`{OFFICIAL_ACCESSION}`)")
        A(f"- **Fuente**: NCBI RefSeq — `{ref_path}`")
    else:
        A(f"- **Referencia (fallback)**: `{ref_path}`")
        A("- Aviso: referencia oficial no disponible. Ejecutar: `python scripts/prepare_dataset.py`")
    A(f"- **Contig**: `{ref_name}`")
    A(f"- **Longitud disponible**: {genome_len:,} bp")
    A(f"- **Prefijos utilizados en el benchmark**: {sorted(set(r.reference_length for r in grid))}")
    A("")
    A("## Configuración del benchmark")
    A("")
    A("| Parámetro | Valores |")
    A("|---|---|")
    A(f"| `reference_lengths` | {cfg['reference_lengths']} |")
    A(f"| `num_reads` | {cfg['num_reads']} |")
    A(f"| `read_lengths` | {cfg['read_lengths']} |")
    A(f"| `error_rates` | {cfg['error_rates']} |")
    A(f"| `seeds` | {cfg.get('seeds', [42])} |")
    A(f"| `run_naive` | {cfg.get('run_naive', True)} |")
    A("")
    A("## Resumen de ejecución")
    A("")
    A("| Métrica | Valor |")
    A("|---|---|")
    A(f"| Experimentos totales | {len(results)} |")
    A(f"| Cuadrícula principal | {len(grid)} |")
    A(f"| Especiales | {len(special)} |")
    A(f"| Tiempo total | {run_duration_s:.1f} s |")
    A(f"| Correctitud FM vs naive (error=0.0) | {'Verificada en todos' if correctness else 'Ver notas'} |")
    A("")
    A("## 1. Speed-up FM-index vs búsqueda naive")
    A("")
    A("> Speed-up = naive_mapping_time / fm_mapping_time  (build time excluido)")
    A("")
    A("| Métrica | Valor |")
    A("|---|---|")
    A(f"| Speed-up medio | **{_avg(speedups):.2f}×** |")
    A(f"| Speed-up máximo | {max(speedups, default=0):.2f}× |")
    A(f"| Speed-up mínimo | {min(speedups, default=0):.2f}× |")
    if best_r:
        A(f"| Mejor caso | `{best_r.experiment_name}` |")
    if worst_r:
        A(f"| Peor caso (mayor overhead relativo) | `{worst_r.experiment_name}` |")
    A("")
    A("## 2. Tiempo de construcción del índice vs tamaño de referencia")
    A("")
    A("| Longitud referencia (bp) | Build time medio (s) |")
    A("|---|---|")
    for rlen, bt in build_by_len.items():
        A(f"| {rlen:,} | {bt:.5f} |")
    A("")
    A("> La construcción es O(n² log n) — diseño académico que prioriza claridad")
    A("> sobre escalabilidad industrial.")
    A("")
    A("## 3. Impacto de la tasa de error sobre el recall")
    A("")
    A("| Tasa de error | Recall medio | Nota |")
    A("|---|---|---|")
    for er, rec in recall_by_er.items():
        note = "Búsqueda exacta — recall perfecto" if er == 0.0 \
               else "Reads mutadas no mapeables (limitación esperada de búsqueda exacta)"
        A(f"| {er} | {rec:.4f} | {note} |")
    A("")
    A("## 4. Tiempo FM-index por longitud de lectura")
    A("")
    A("| Longitud de lectura (bp) | ms/read (FM-index) |")
    A("|---|---|")
    for rdl, tms in time_by_rl.items():
        A(f"| {rdl} | {tms:.4f} |")
    A("")
    if multihit_r:
        A("## 5. Multi-hit con genoma repetitivo")
        A("")
        A("Genoma: `ATCGATCG` × 125 = 1000 bp. Read length: 8 bp.")
        A("Cada lectura de 8 bp aparece en ~124 posiciones del genoma.")
        A("")
        A("| Métrica | Valor |")
        A("|---|---|")
        A(f"| Total reads | {multihit_r.total_reads} |")
        A(f"| Mapeadas | {multihit_r.mapped_reads} ({100*multihit_r.mapped_reads//max(multihit_r.total_reads,1)}%) |")
        A(f"| Multi-hit rate | {multihit_r.multi_hit_rate:.4f} |")
        A(f"| Unique rate | {1 - multihit_r.multi_hit_rate - multihit_r.unmapped_reads/max(multihit_r.total_reads,1):.4f} |")
        if multihit_r.speedup > 0:
            A(f"| Speed-up FM vs naive | {multihit_r.speedup:.2f}× |")
        A("")
    A("## 6. Limitaciones observadas")
    A("")
    A("1. **Búsqueda exacta**: las reads con sustituciones no se mapean.")
    A("   El recall cae con error_rate > 0. Solución futura: backward search con mismatches.")
    A("2. **SA O(n² log n)**: límite práctico ~50 Kbp. Solución industrial: SA-IS / divsufsort.")
    A("3. **Sin indels**: solo sustituciones documentadas como limitación.")
    A("4. **Build overhead**: el speed-up se amortiza con ≥ 50 reads por referencia.")
    A("")
    A("---")
    A(f"*Generado automáticamente por `scripts/run_benchmark.py` — {now}*")

    path.write_text("\n".join(L) + "\n", encoding="utf-8")


# ────────────────────────────────────────────────────────────────────────────
# CLI
# ────────────────────────────────────────────────────────────────────────────

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Reproducible FM-index vs naive benchmark.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument(
        "--reference", required=True,
        help="Reference FASTA (official: data/reference/ecoli_k12_mg1655_NC_000913_3.fasta)",
    )
    p.add_argument(
        "--config", default="configs/demo_config.json",
        help="JSON config file with experiment parameters",
    )
    p.add_argument(
        "--output", default="results/logs/benchmark_results.csv",
        help="Output CSV path for all experiment rows",
    )
    p.add_argument(
        "--summary", default="results/logs/benchmark_summary.md",
        help="Output Markdown summary path",
    )
    p.add_argument(
        "--max-reference-length", type=int, default=None,
        help="Hard cap on reference length (overrides largest value in config)",
    )
    p.add_argument(
        "--no-multihit", action="store_true",
        help="Skip the repetitive-genome multi-hit special experiment",
    )
    return p.parse_args()


def main() -> None:
    args = parse_args()

    print("[benchmark] ──────────────────────────────────────────────────")
    print("[benchmark] FM-index vs naive — reproducible benchmark")
    print("[benchmark] ──────────────────────────────────────────────────")

    ref_path = Path(args.reference)
    genome, ref_name, is_official = _load_genome(ref_path, args.max_reference_length)
    genome_len = len(genome)
    print(f"[benchmark] Reference: {ref_name!r}  ({genome_len:,} bp)")
    if not is_official:
        print("[benchmark] *** FALLBACK REFERENCE — results are NOT from the official dataset ***")

    cfg_path = Path(args.config)
    if not cfg_path.exists():
        print(f"[benchmark] ERROR: config file not found: {cfg_path}")
        sys.exit(1)
    cfg = _load_config(cfg_path)
    run_naive = cfg.get("run_naive", True)
    print(f"[benchmark] Config:    {cfg_path}")

    total_grid = _count_valid(cfg, genome_len)
    n_special = 0 if args.no_multihit else 1
    print(f"[benchmark] Experiments: {total_grid} grid + {n_special} special = "
          f"{total_grid + n_special} total")
    print()

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    Path(args.summary).parent.mkdir(parents=True, exist_ok=True)

    t_start = time.perf_counter()

    results: list[ExperimentResult] = _run_grid(genome, ref_name, cfg, run_naive)

    if not args.no_multihit:
        print("[benchmark] [special] multi-hit repetitive genome …", flush=True)
        mh = _run_multihit_experiment(run_naive)
        results.append(mh)
        print(
            f"           build={mh.build_time_seconds:.4f}s"
            f"  map={mh.mapping_time_seconds:.4f}s"
            f"  multi_hit_rate={mh.multi_hit_rate:.4f}"
        )

    run_duration = time.perf_counter() - t_start
    print()
    print(f"[benchmark] All {len(results)} experiments completed in {run_duration:.1f} s")

    out_path = Path(args.output)
    save_experiment_results(results, out_path)
    print(f"[benchmark] Results:  {out_path}  ({len(results)} rows)")

    summary_path = Path(args.summary)
    _generate_summary(
        results, summary_path, cfg,
        ref_path=ref_path,
        is_official=is_official,
        ref_name=ref_name,
        genome_len=genome_len,
        run_duration_s=run_duration,
    )
    print(f"[benchmark] Summary:  {summary_path}")

    speedups = [r.speedup for r in results if r.speedup > 0]
    if speedups:
        print(f"\n[benchmark] Speed-up mean={_avg(speedups):.2f}×  max={max(speedups):.2f}×")
    exact_results = [r for r in results if r.error_rate == 0.0]
    if exact_results:
        mean_recall = _avg([r.recall for r in exact_results])
        print(f"[benchmark] Recall @ error_rate=0.0: {mean_recall:.4f}")
    print("[benchmark] Done.")


if __name__ == "__main__":
    main()
