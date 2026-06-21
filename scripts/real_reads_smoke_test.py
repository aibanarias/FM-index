#!/usr/bin/env python3
"""
real_reads_smoke_test.py — Qualitative validation with real Illumina reads.

Maps real reads against the reference genome and reports mapping rate metrics.
Does NOT compute precision, recall or F1 (no ground truth available).

Usage
-----
    python scripts/real_reads_smoke_test.py \\
        --reads data/real/SRR826444_subset.fastq \\
        --reference data/reference/ecoli_k12_mg1655_NC_000913_3.fasta \\
        --output results/logs/real_reads_smoke_test.md

Notes
-----
- Requires the reads FASTQ file to exist. Run prepare_real_reads.py first.
- No precision/recall/F1 are computed — real reads have no known ground truth.
- The mapping rate gives a qualitative indication of compatibility.
- Low mapping rate with exact search is expected due to sequencing errors.
"""

import argparse
import sys
import time
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

from src.io_utils import load_fasta, load_fastq
from src.mapper import ReadMapper


# ---------------------------------------------------------------------------
# Metrics
# ---------------------------------------------------------------------------

def _summarise(results: list[dict], elapsed: float) -> dict:
    total = len(results)
    mapped = sum(1 for r in results if r["mapped"])
    unique = sum(1 for r in results if r["status"] == "unique")
    multi  = sum(1 for r in results if r["status"] == "multi")
    unmapped = total - mapped
    mapping_rate = mapped / total if total > 0 else 0.0
    return {
        "total_reads": total,
        "mapped": mapped,
        "unique": unique,
        "multi_hit": multi,
        "unmapped": unmapped,
        "mapping_rate": round(mapping_rate, 4),
        "elapsed_time_s": round(elapsed, 3),
    }


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

def _save_report(summary: dict, reads_path: Path, ref_path: Path,
                 ref_len: int, out_path: Path) -> None:
    now = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    L: list[str] = []
    A = L.append

    A(f"# Real reads smoke test — {now}")
    A("")
    A("## Configuración")
    A("")
    A(f"| Campo | Valor |")
    A("|---|---|")
    A(f"| Reads FASTQ | `{reads_path}` |")
    A(f"| Referencia | `{ref_path}` |")
    A(f"| Longitud referencia usada | {ref_len:,} bp |")
    A(f"| Mapeador | FM-index exacto (backward search O(m)) |")
    A(f"| Mismatches/indels | No soportados |")
    A(f"| Ground truth | No disponible — reads reales |")
    A("")
    A("## Resultados")
    A("")
    A("| Métrica | Valor |")
    A("|---|---|")
    A(f"| Total reads | {summary['total_reads']:,} |")
    A(f"| Mapeadas | {summary['mapped']:,} |")
    A(f"| Unique | {summary['unique']:,} |")
    A(f"| Multi-hit | {summary['multi_hit']:,} |")
    A(f"| Sin mapear | {summary['unmapped']:,} |")
    A(f"| Mapping rate | {summary['mapping_rate']:.2%} |")
    A(f"| Tiempo de mapeo | {summary['elapsed_time_s']:.2f} s |")
    A("")
    A("## Interpretación")
    A("")
    A("El mapeador utiliza búsqueda exacta (backward search). Las reads Illumina")
    A("contienen errores de secuenciación (~0.1–1%), lo que reduce el mapping rate")
    A("respecto al 100% que se obtiene con reads sintéticas sin errores.")
    A("")
    A("Esta validación confirma compatibilidad con reads reales pero NO es")
    A("equivalente a un benchmark de calidad: el mapping rate bajo con búsqueda exacta")
    A("es una consecuencia esperada del diseño, no un error.")
    A("")
    A("**Métricas de calidad** (precision, recall, F1) solo se computan con reads")
    A("sintéticas que tienen ground truth conocido. Ver `scripts/run_benchmark.py`.")
    A("")
    A("---")
    A(f"*Generado por `scripts/real_reads_smoke_test.py` — {now}*")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"[smoke-test] Report: {out_path}")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Map real reads and report mapping rate (no P/R/F1).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--reads", required=True,
                   help="FASTQ file with real reads (from prepare_real_reads.py)")
    p.add_argument("--reference", required=True,
                   help="Reference FASTA file")
    p.add_argument("--output",
                   default="results/logs/real_reads_smoke_test.md",
                   help="Output Markdown report path")
    p.add_argument("--max-reference-length", type=int, default=5000,
                   help="Use this prefix of the reference (O(n² log n) SA limit)")
    return p.parse_args()


def main() -> None:
    args = parse_args()

    reads_path = Path(args.reads)
    if not reads_path.exists():
        print(f"[smoke-test] ERROR: reads file not found: {reads_path}")
        print("[smoke-test] Run: python scripts/prepare_real_reads.py --run SRR826444 --download")
        sys.exit(1)

    ref_path = Path(args.reference)
    if not ref_path.exists():
        print(f"[smoke-test] ERROR: reference not found: {ref_path}")
        print("[smoke-test] Run: python scripts/prepare_dataset.py")
        sys.exit(1)

    # Load reference
    contigs = load_fasta(str(ref_path))
    ref_name = list(contigs.keys())[0]
    genome = contigs[ref_name][:args.max_reference_length]
    print(f"[smoke-test] Reference: {ref_name!r} ({len(genome):,} bp prefix)")

    # Build index
    print("[smoke-test] Building FM-index …", flush=True)
    t_build = time.perf_counter()
    mapper = ReadMapper(genome)
    build_elapsed = time.perf_counter() - t_build
    print(f"[smoke-test] Index built in {build_elapsed:.3f}s")

    # Load reads
    reads_raw = load_fastq(str(reads_path))
    read_dicts = [{"id": r[0], "sequence": r[1]} for r in reads_raw]
    print(f"[smoke-test] Reads: {len(read_dicts):,}")

    # Map
    print("[smoke-test] Mapping …", flush=True)
    t_map = time.perf_counter()
    results = mapper.map_reads(read_dicts)
    elapsed = time.perf_counter() - t_map

    summary = _summarise(results, elapsed)
    print(f"[smoke-test] Total: {summary['total_reads']:,}  "
          f"Mapped: {summary['mapped']:,} ({summary['mapping_rate']:.2%})  "
          f"Unique: {summary['unique']:,}  Multi: {summary['multi_hit']:,}  "
          f"Unmapped: {summary['unmapped']:,}")
    print(f"[smoke-test] Mapping time: {elapsed:.3f}s")

    _save_report(summary, reads_path, ref_path, len(genome), Path(args.output))


if __name__ == "__main__":
    main()
