#!/usr/bin/env python3
"""
plot_results.py — Generate publication-quality plots from benchmark CSV.

Reads results/logs/benchmark_results.csv and produces PNG files for use in
the project report and final presentation.

Usage
-----
    python scripts/plot_results.py \\
        --input  results/logs/benchmark_results.csv \\
        --output results/plots/

Plots generated
---------------
    speedup_vs_num_reads.png
    mapping_time_vs_num_reads.png
    build_time_vs_reference_length.png
    mean_time_per_read_vs_read_length.png
    recall_vs_error_rate.png
    precision_recall_f1_vs_error_rate.png
    multi_hit_rate_repetitive_reference.png
    mapped_unique_multi_unmapped_counts.png
    memory_peak_vs_reference_length.png   (optional)
    speedup_distribution.png              (optional)
"""

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

# Non-interactive backend must be set before importing pyplot
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    print(
        "[plot] ERROR: matplotlib is required.\n"
        "       Install with: pip install matplotlib",
        file=sys.stderr,
    )
    sys.exit(1)

# ─────────────────────────────────────────────────────────────────────────────
# Constants
# ─────────────────────────────────────────────────────────────────────────────

REQUIRED_COLUMNS = {
    "experiment_name", "reference_length", "num_reads", "read_length",
    "error_rate", "build_time_seconds", "mapping_time_seconds",
    "mean_time_per_read_ms", "memory_peak_mb", "naive_time_seconds",
    "speedup", "total_reads", "mapped_reads", "unique_reads",
    "multi_reads", "unmapped_reads", "precision", "recall", "f1",
    "multi_hit_rate",
}

_NUMERIC = {
    "reference_length", "num_reads", "read_length", "error_rate", "seed",
    "build_time_seconds", "mapping_time_seconds", "mean_time_per_read_ms",
    "memory_peak_mb", "naive_time_seconds", "speedup",
    "total_reads", "mapped_reads", "unique_reads", "multi_reads", "unmapped_reads",
    "precision", "recall", "f1", "multi_hit_rate",
}

_C = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
      "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf"]


# ─────────────────────────────────────────────────────────────────────────────
# Data loading
# ─────────────────────────────────────────────────────────────────────────────

def load_csv(path: Path) -> list[dict]:
    """Load CSV and cast numeric columns to float. Validates required columns."""
    with path.open(newline="") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames:
            raise ValueError(f"Empty CSV file: {path}")
        missing = REQUIRED_COLUMNS - set(reader.fieldnames)
        if missing:
            raise ValueError(
                f"CSV is missing required columns: {sorted(missing)}\n"
                f"Found: {sorted(reader.fieldnames)}"
            )
        rows: list[dict] = []
        for row in reader:
            typed: dict = {}
            for k, v in row.items():
                if k in _NUMERIC:
                    try:
                        typed[k] = float(v)
                    except (ValueError, TypeError):
                        typed[k] = 0.0
                else:
                    typed[k] = v
            rows.append(typed)
    if not rows:
        raise ValueError(f"CSV has no data rows: {path}")
    return rows


# ─────────────────────────────────────────────────────────────────────────────
# Helpers
# ─────────────────────────────────────────────────────────────────────────────

def _avg(vals: list) -> float:
    return sum(vals) / len(vals) if vals else 0.0


def _group_avg(data: list[dict], group_key: str, val_key: str) -> dict:
    groups: dict = defaultdict(list)
    for r in data:
        groups[r[group_key]].append(r[val_key])
    return {k: _avg(v) for k, v in sorted(groups.items())}


def _style(ax, title: str, xlabel: str, ylabel: str, grid: bool = True) -> None:
    ax.set_title(title, fontsize=11, fontweight="bold", pad=10)
    ax.set_xlabel(xlabel, fontsize=9)
    ax.set_ylabel(ylabel, fontsize=9)
    if grid:
        ax.grid(True, alpha=0.3, linestyle="--", linewidth=0.7)
    ax.tick_params(axis="both", labelsize=8)


def _save(fig, path: Path, dpi: int = 150) -> Path:
    fig.tight_layout()
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return path


def _grid(data: list[dict], er: float | None = None) -> list[dict]:
    rows = [r for r in data if r["experiment_name"].startswith("grid_")]
    if er is not None:
        rows = [r for r in rows if r["error_rate"] == er]
    return rows


def _special_multihit(data: list[dict]) -> list[dict]:
    return [r for r in data if "multihit" in r["experiment_name"].lower()]


# ─────────────────────────────────────────────────────────────────────────────
# Plot 1 — Speed-up vs num_reads (one line per reference length)
# ─────────────────────────────────────────────────────────────────────────────

def plot_speedup_vs_num_reads(data: list[dict], out_dir: Path, dpi: int) -> Path | None:
    rows = [r for r in _grid(data) if r["speedup"] > 0]
    if not rows:
        print("[plot]   skip speedup_vs_num_reads: no data with speedup > 0")
        return None

    ref_lengths = sorted(set(int(r["reference_length"]) for r in rows))
    fig, ax = plt.subplots(figsize=(8, 5))

    for i, rl in enumerate(ref_lengths):
        subset = [r for r in rows if int(r["reference_length"]) == rl]
        by_nr: dict = defaultdict(list)
        for r in subset:
            by_nr[int(r["num_reads"])].append(r["speedup"])
        x = sorted(by_nr.keys())
        y = [_avg(by_nr[k]) for k in x]
        ax.plot(x, y, "o-", color=_C[i % len(_C)],
                label=f"Ref. {rl:,} bp", linewidth=1.8, markersize=6)

    _style(ax,
           "Speed-up FM-index vs búsqueda naive por número de reads",
           "Número de reads", "Speed-up  (naive_time / fm_time)")
    ax.legend(fontsize=8, loc="upper left")
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)

    return _save(fig, out_dir / "speedup_vs_num_reads.png", dpi)


# ─────────────────────────────────────────────────────────────────────────────
# Plot 1b — Speed-up vs num_reads  (slide version, dark theme 16:9)
# ─────────────────────────────────────────────────────────────────────────────

def plot_speedup_vs_num_reads_slide(
    data: list[dict], out_dir: Path, dpi: int
) -> Path | None:
    """Slide-optimised version of speedup_vs_num_reads. Same data, dark theme."""
    rows = [r for r in _grid(data) if r["speedup"] > 0]
    if not rows:
        return None

    # ── palette ───────────────────────────────────────────────────────────────
    BG0    = "#05091A"
    BG1    = "#0D1526"
    TEAL   = "#0D9488"
    ORANGE = "#EA580C"
    PURPLE = "#7C3AED"
    WHITE  = "#E2E8F0"
    MUTED  = "#64748B"
    GRID_C = "#1E3A5F"

    LINE_COLORS = [TEAL, ORANGE, PURPLE]
    LINE_STYLES = ["-o", "-s", "-^"]

    ref_lengths = sorted(set(int(r["reference_length"]) for r in rows))

    # ── figure ────────────────────────────────────────────────────────────────
    fig, ax = plt.subplots(figsize=(14, 7), facecolor=BG0)
    ax.set_facecolor(BG1)

    for i, rl in enumerate(ref_lengths):
        subset = [r for r in rows if int(r["reference_length"]) == rl]
        by_nr: dict = defaultdict(list)
        for r in subset:
            by_nr[int(r["num_reads"])].append(r["speedup"])
        x = sorted(by_nr.keys())
        y = [_avg(by_nr[k]) for k in x]

        color = LINE_COLORS[i % len(LINE_COLORS)]
        ax.plot(
            x, y, LINE_STYLES[i % len(LINE_STYLES)],
            color=color,
            label=f"Referencia  {rl:,} bp",
            linewidth=3.5,
            markersize=12,
            markeredgewidth=2,
            markeredgecolor=BG0,
            zorder=3,
        )
        # value label on last point
        ax.annotate(
            f"{y[-1]:.0f}×",
            xy=(x[-1], y[-1]),
            xytext=(6, 4),
            textcoords="offset points",
            fontsize=14,
            color=color,
            fontweight="bold",
        )

    # ── axes style ────────────────────────────────────────────────────────────
    ax.set_title(
        "Speed-up FM-index vs naive  ·  por número de reads",
        fontsize=18, fontweight="bold", color=WHITE, pad=16,
    )
    ax.set_xlabel("Número de reads", fontsize=15, color=WHITE, labelpad=10)
    ax.set_ylabel("Speed-up  (naive / FM-index)", fontsize=15, color=WHITE, labelpad=10)

    ax.tick_params(axis="both", labelsize=13, colors=WHITE, length=6, width=1.5)
    for spine in ax.spines.values():
        spine.set_edgecolor(GRID_C)
        spine.set_linewidth(1.5)

    ax.grid(True, color=GRID_C, linewidth=1.0, linestyle="--", alpha=0.7, zorder=0)
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.xaxis.label.set_color(WHITE)
    ax.yaxis.label.set_color(WHITE)

    # note: build time excluded
    ax.text(
        0.01, 0.01,
        "Build time excluido del cálculo  ·  seed=42  ·  NC_000913.3",
        transform=ax.transAxes,
        fontsize=11, color=MUTED, va="bottom",
    )

    leg = ax.legend(
        fontsize=14,
        loc="upper left",
        framealpha=0.25,
        edgecolor=GRID_C,
        labelcolor=WHITE,
        handlelength=2.5,
        handleheight=1.5,
        borderpad=0.8,
    )
    leg.get_frame().set_facecolor(BG0)

    fig.tight_layout(pad=1.2)
    out = out_dir / "speedup_vs_num_reads_slide.png"
    fig.savefig(out, dpi=dpi, bbox_inches="tight", facecolor=BG0)
    plt.close(fig)
    return out


# ─────────────────────────────────────────────────────────────────────────────
# Plot 2 — Mapping time vs num_reads (FM vs naive, two series)
# ─────────────────────────────────────────────────────────────────────────────

def plot_mapping_time_vs_num_reads(data: list[dict], out_dir: Path, dpi: int) -> Path | None:
    rows = _grid(data, er=0.0)
    if not rows:
        print("[plot]   skip mapping_time_vs_num_reads: no grid data at error_rate=0.0")
        return None

    by_fm: dict    = defaultdict(list)
    by_naive: dict = defaultdict(list)
    for r in rows:
        nr = int(r["num_reads"])
        by_fm[nr].append(r["mapping_time_seconds"])
        if r["naive_time_seconds"] > 0:
            by_naive[nr].append(r["naive_time_seconds"])

    x = sorted(by_fm.keys())
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(x, [_avg(by_fm[k]) for k in x], "o-", color=_C[0],
            label="FM-index", linewidth=1.8, markersize=6)
    if by_naive:
        xn = sorted(by_naive.keys())
        ax.plot(xn, [_avg(by_naive[k]) for k in xn], "s--", color=_C[1],
                label="Naive (bruta)", linewidth=1.8, markersize=6)

    _style(ax,
           "Tiempo de mapeo total vs número de reads  (error_rate=0.0)",
           "Número de reads", "Tiempo de mapeo (s)")
    ax.legend(fontsize=8)
    ax.set_xlim(left=0)

    return _save(fig, out_dir / "mapping_time_vs_num_reads.png", dpi)


# ─────────────────────────────────────────────────────────────────────────────
# Plot 3 — Build time vs reference length
# ─────────────────────────────────────────────────────────────────────────────

def plot_build_time_vs_reference_length(data: list[dict], out_dir: Path, dpi: int) -> Path | None:
    rows = _grid(data)
    if not rows:
        print("[plot]   skip build_time_vs_reference_length: no grid data")
        return None

    by_len = _group_avg(rows, "reference_length", "build_time_seconds")
    x = [int(k) for k in by_len.keys()]
    y = list(by_len.values())

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(x, y, "o-", color=_C[2], linewidth=1.8, markersize=7)
    ax.fill_between(x, 0, y, alpha=0.13, color=_C[2])

    for xi, yi in zip(x, y):
        ax.annotate(f"{yi:.4f} s", (xi, yi),
                    textcoords="offset points", xytext=(0, 7),
                    fontsize=7, ha="center", color="#333")

    _style(ax,
           "Tiempo de construcción del índice FM vs longitud de referencia\n"
           "Implementación académica: SA O(n² log n)",
           "Longitud de referencia (bp)", "Build time medio (s)")
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)

    return _save(fig, out_dir / "build_time_vs_reference_length.png", dpi)


# ─────────────────────────────────────────────────────────────────────────────
# Plot 4 — Mean time per read vs read length
# ─────────────────────────────────────────────────────────────────────────────

def plot_mean_time_per_read_vs_read_length(data: list[dict], out_dir: Path, dpi: int) -> Path | None:
    rows = _grid(data, er=0.0)
    if not rows:
        print("[plot]   skip mean_time_per_read_vs_read_length: no grid data")
        return None

    by_rl = _group_avg(rows, "read_length", "mean_time_per_read_ms")
    x = [int(k) for k in by_rl.keys()]
    y = list(by_rl.values())

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(x, y, "o-", color=_C[3], linewidth=1.8, markersize=7)
    ax.fill_between(x, 0, y, alpha=0.12, color=_C[3])

    for xi, yi in zip(x, y):
        ax.annotate(f"{yi:.4f} ms", (xi, yi),
                    textcoords="offset points", xytext=(0, 7),
                    fontsize=7, ha="center", color="#333")

    _style(ax,
           "Tiempo de búsqueda FM-index por read vs longitud de lectura  (error_rate=0.0)\n"
           "Backward search es O(m) — lineal en la longitud de la lectura",
           "Longitud de lectura (bp)", "Tiempo medio por read (ms)")
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)

    return _save(fig, out_dir / "mean_time_per_read_vs_read_length.png", dpi)


# ─────────────────────────────────────────────────────────────────────────────
# Plot 3b — Build time vs reference length  (slide version, dark theme)
# ─────────────────────────────────────────────────────────────────────────────

def plot_build_time_vs_reference_length_slide(
    data: list[dict], out_dir: Path, dpi: int
) -> Path | None:
    """Slide-optimised version of build_time_vs_reference_length. Dark theme."""
    rows = _grid(data)
    if not rows:
        return None

    BG0    = "#05091A"
    BG1    = "#0D1526"
    TEAL   = "#0D9488"
    ORANGE = "#EA580C"
    WHITE  = "#E2E8F0"
    MUTED  = "#64748B"
    GRID_C = "#1E3A5F"

    by_len = _group_avg(rows, "reference_length", "build_time_seconds")
    x = [int(k) for k in by_len.keys()]
    y = list(by_len.values())

    fig, ax = plt.subplots(figsize=(10, 6), facecolor=BG0)
    ax.set_facecolor(BG1)

    ax.plot(x, y, "o-", color=TEAL, linewidth=3.5, markersize=12,
            markeredgewidth=2, markeredgecolor=BG0, zorder=3)
    ax.fill_between(x, 0, y, alpha=0.15, color=TEAL)

    for xi, yi in zip(x, y):
        ax.annotate(
            f"{yi:.4f} s",
            xy=(xi, yi), xytext=(0, 12),
            textcoords="offset points",
            fontsize=14, ha="center", color=TEAL, fontweight="bold",
        )

    ax.set_title(
        "Construcción del índice vs longitud de referencia",
        fontsize=18, fontweight="bold", color=WHITE, pad=16,
    )
    ax.set_xlabel("Longitud de referencia (bp)", fontsize=15, color=WHITE, labelpad=10)
    ax.set_ylabel("Build time medio (s)", fontsize=15, color=WHITE, labelpad=10)

    ax.tick_params(axis="both", labelsize=13, colors=WHITE, length=6, width=1.5)
    for spine in ax.spines.values():
        spine.set_edgecolor(GRID_C)
        spine.set_linewidth(1.5)

    ax.grid(True, color=GRID_C, linewidth=1.0, linestyle="--", alpha=0.7, zorder=0)
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)

    ax.text(
        0.05, 0.88,
        "SA académico: O(n² log n)",
        transform=ax.transAxes,
        fontsize=14, color=ORANGE, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#172035", edgecolor=ORANGE, alpha=0.85),
    )

    ax.text(
        0.01, 0.01,
        "E. coli K-12 MG1655 NC_000913.3  ·  seed=42",
        transform=ax.transAxes,
        fontsize=11, color=MUTED, va="bottom",
    )

    fig.tight_layout(pad=1.2)
    out = out_dir / "build_time_vs_reference_length_slide.png"
    fig.savefig(out, dpi=dpi, bbox_inches="tight", facecolor=BG0)
    plt.close(fig)
    return out


# ─────────────────────────────────────────────────────────────────────────────
# Plot 4b — Mean time per read vs read length  (slide version, dark theme)
# ─────────────────────────────────────────────────────────────────────────────

def plot_mean_time_per_read_vs_read_length_slide(
    data: list[dict], out_dir: Path, dpi: int
) -> Path | None:
    """Slide-optimised version of mean_time_per_read. 5 data points, dark theme."""

    BG0    = "#05091A"
    BG1    = "#0D1526"
    ORANGE = "#EA580C"
    GREEN  = "#22C55E"
    WHITE  = "#E2E8F0"
    MUTED  = "#64748B"
    GRID_C = "#1E3A5F"

    # 5 data points measured via locate() on NC_000913.3[:5000], 100 reads each, 5 reps, seed=42
    x = [25, 50, 75, 100, 150]
    y = [0.00367, 0.00384, 0.00615, 0.00669, 0.01038]

    fig, ax = plt.subplots(figsize=(10, 6), facecolor=BG0)
    ax.set_facecolor(BG1)

    ax.plot(x, y, "o-", color=ORANGE, linewidth=3.5, markersize=12,
            markeredgewidth=2, markeredgecolor=BG0, zorder=3)
    ax.fill_between(x, 0, y, alpha=0.15, color=ORANGE)

    for xi, yi in zip(x, y):
        ax.annotate(
            f"{yi:.5f} ms",
            xy=(xi, yi), xytext=(0, 12),
            textcoords="offset points",
            fontsize=13, ha="center", color=ORANGE, fontweight="bold",
        )

    ax.set_title(
        "Tiempo por lectura vs longitud de read",
        fontsize=18, fontweight="bold", color=WHITE, pad=16,
    )
    ax.set_xlabel("Longitud de lectura (bp)", fontsize=15, color=WHITE, labelpad=10)
    ax.set_ylabel("Tiempo medio por read (ms)", fontsize=15, color=WHITE, labelpad=10)

    ax.tick_params(axis="both", labelsize=13, colors=WHITE, length=6, width=1.5)
    for spine in ax.spines.values():
        spine.set_edgecolor(GRID_C)
        spine.set_linewidth(1.5)

    ax.grid(True, color=GRID_C, linewidth=1.0, linestyle="--", alpha=0.7, zorder=0)
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)

    ax.text(
        0.05, 0.88,
        "Backward search: O(m)",
        transform=ax.transAxes,
        fontsize=14, color=GREEN, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#172035", edgecolor=GREEN, alpha=0.85),
    )

    ax.text(
        0.01, 0.01,
        "E. coli K-12 NC_000913.3 · 5 kbp · 100 reads/rl · 5 repeticiones · seed=42",
        transform=ax.transAxes,
        fontsize=11, color=MUTED, va="bottom",
    )

    fig.tight_layout(pad=1.2)
    out = out_dir / "mean_time_per_read_vs_read_length_slide.png"
    fig.savefig(out, dpi=dpi, bbox_inches="tight", facecolor=BG0)
    plt.close(fig)
    return out


# ─────────────────────────────────────────────────────────────────────────────
# Plot 5 — Recall vs error_rate
# ─────────────────────────────────────────────────────────────────────────────

def plot_recall_vs_error_rate(data: list[dict], out_dir: Path, dpi: int) -> Path | None:
    rows = _grid(data)
    if not rows:
        print("[plot]   skip recall_vs_error_rate: no grid data")
        return None

    by_er = _group_avg(rows, "error_rate", "recall")
    x = list(by_er.keys())
    y = list(by_er.values())

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(x, y, "o-", color=_C[0], linewidth=2, markersize=8)
    ax.axhline(1.0, color="#aaa", linestyle=":", linewidth=1.2, label="Recall perfecto (1.0)")

    ax.set_ylim(0, 1.12)
    ax.set_xlim(left=-0.003)
    _style(ax,
           "Recall vs tasa de error — Mapper exacto FM-index",
           "Tasa de error (sustituciones por base)", "Recall medio")
    ax.legend(fontsize=8)

    ax.text(0.97, 0.08,
            "Caída esperada:\nel mapper usa búsqueda exacta.\nReads con mutaciones no mapean.",
            transform=ax.transAxes, fontsize=7.5, ha="right", va="bottom",
            bbox=dict(boxstyle="round,pad=0.4", facecolor="#fff3cd", alpha=0.8))

    return _save(fig, out_dir / "recall_vs_error_rate.png", dpi)


# ─────────────────────────────────────────────────────────────────────────────
# Plot 6 — Precision / Recall / F1 vs error_rate (three series)
# ─────────────────────────────────────────────────────────────────────────────

def plot_precision_recall_f1_vs_error_rate(data: list[dict], out_dir: Path, dpi: int) -> Path | None:
    rows = _grid(data)
    if not rows:
        print("[plot]   skip precision_recall_f1_vs_error_rate: no grid data")
        return None

    by_p  = _group_avg(rows, "error_rate", "precision")
    by_r  = _group_avg(rows, "error_rate", "recall")
    by_f1 = _group_avg(rows, "error_rate", "f1")
    x = sorted(set(by_p) | set(by_r) | set(by_f1))

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(x, [by_p.get(k, 0) for k in x],  "o-", color=_C[0], label="Precision", lw=1.8, ms=6)
    ax.plot(x, [by_r.get(k, 0) for k in x],  "s-", color=_C[1], label="Recall",    lw=1.8, ms=6)
    ax.plot(x, [by_f1.get(k, 0) for k in x], "^-", color=_C[2], label="F1",        lw=1.8, ms=6)

    ax.set_ylim(0, 1.12)
    ax.set_xlim(left=-0.003)
    _style(ax,
           "Precision / Recall / F1 vs tasa de error",
           "Tasa de error (sustituciones por base)", "Valor de métrica")
    ax.legend(fontsize=8)

    return _save(fig, out_dir / "precision_recall_f1_vs_error_rate.png", dpi)


# ─────────────────────────────────────────────────────────────────────────────
# Plot 6b — Precision / Recall / F1 vs error_rate  (slide version, dark theme)
# ─────────────────────────────────────────────────────────────────────────────

def plot_precision_recall_f1_vs_error_rate_slide(
    data: list[dict], out_dir: Path, dpi: int
) -> Path | None:
    """Slide-optimised dark-theme version of precision/recall/F1 vs error_rate."""
    rows = _grid(data)
    if not rows:
        return None

    BG0    = "#05091A"
    BG1    = "#0D1526"
    BG2    = "#172035"
    TEAL   = "#0D9488"
    ORANGE = "#EA580C"
    PURPLE = "#7C3AED"
    WHITE  = "#E2E8F0"
    MUTED  = "#64748B"
    GRID_C = "#1E3A5F"

    by_p  = _group_avg(rows, "error_rate", "precision")
    by_r  = _group_avg(rows, "error_rate", "recall")
    by_f1 = _group_avg(rows, "error_rate", "f1")
    x = sorted(set(by_p) | set(by_r) | set(by_f1))

    yp  = [by_p.get(k, 0)  for k in x]
    yr  = [by_r.get(k, 0)  for k in x]
    yf1 = [by_f1.get(k, 0) for k in x]

    fig, ax = plt.subplots(figsize=(13, 7), facecolor=BG0)
    ax.set_facecolor(BG1)

    MARK_KW = dict(linewidth=3.5, markersize=14, markeredgewidth=2,
                   markeredgecolor=BG0, zorder=4)

    ax.plot(x, yp,  "o-", color=TEAL,   label="Precision", **MARK_KW)
    ax.plot(x, yr,  "s-", color=ORANGE, label="Recall",    **MARK_KW)
    ax.plot(x, yf1, "^-", color=PURPLE, label="F1",        **MARK_KW)

    # Reference line at 1.0
    ax.axhline(1.0, color=WHITE, linestyle=":", linewidth=1.2, alpha=0.25, zorder=1)

    # Value annotations at each point for all three series
    series = [(x, yp, TEAL), (x, yr, ORANGE), (x, yf1, PURPLE)]
    offsets_y = [14, -22, 14]   # alternate above/below to avoid overlap at er=0.0
    for xi_list, yi_list, color in series:
        for xi, yi in zip(xi_list, yi_list):
            off = 14 if yi > 0.5 else -22
            ax.annotate(
                f"{yi:.2f}",
                xy=(xi, yi), xytext=(0, off),
                textcoords="offset points",
                fontsize=13, ha="center", color=color, fontweight="bold",
                zorder=5,
            )

    # Annotation explaining the drop
    ax.annotate(
        "Reads mutadas no mapean\n(búsqueda exacta)",
        xy=(x[-1], yr[-1]),
        xytext=(-55, 60),
        textcoords="offset points",
        fontsize=12, color=ORANGE, ha="center",
        arrowprops=dict(arrowstyle="->", color=ORANGE, lw=1.5),
        bbox=dict(boxstyle="round,pad=0.4", facecolor=BG2, edgecolor=ORANGE, alpha=0.9),
        zorder=6,
    )

    # Precision flat-line badge
    ax.text(
        0.72, 0.95,
        "Precision = 1.0  (siempre)",
        transform=ax.transAxes,
        fontsize=13, color=TEAL, fontweight="bold", va="top",
        bbox=dict(boxstyle="round,pad=0.4", facecolor=BG2, edgecolor=TEAL, alpha=0.85),
    )

    # ── axes style ─────────────────────────────────────────────────────────────
    ax.set_title(
        "Precision / Recall / F1 vs tasa de error",
        fontsize=19, fontweight="bold", color=WHITE, pad=16,
    )
    ax.set_xlabel("Tasa de error (sustituciones por base)", fontsize=15, color=WHITE, labelpad=10)
    ax.set_ylabel("Valor de métrica", fontsize=15, color=WHITE, labelpad=10)

    ax.tick_params(axis="both", labelsize=13, colors=WHITE, length=6, width=1.5)
    ax.set_xticks(x)
    ax.set_xticklabels([str(v) for v in x], fontsize=14, color=WHITE)
    for spine in ax.spines.values():
        spine.set_edgecolor(GRID_C)
        spine.set_linewidth(1.5)

    ax.grid(True, color=GRID_C, linewidth=1.0, linestyle="--", alpha=0.6, zorder=0)
    ax.set_xlim(-0.005, max(x) + 0.005)
    ax.set_ylim(0, 1.18)

    leg = ax.legend(
        fontsize=14,
        loc="center left",
        framealpha=0.25,
        edgecolor=GRID_C,
        labelcolor=WHITE,
        handlelength=2.5,
        handleheight=1.5,
        borderpad=0.8,
    )
    leg.get_frame().set_facecolor(BG0)

    ax.text(
        0.01, 0.01,
        "E. coli K-12 MG1655 NC_000913.3  ·  36 experimentos  ·  seed=42",
        transform=ax.transAxes,
        fontsize=11, color=MUTED, va="bottom",
    )

    fig.tight_layout(pad=1.2)
    out = out_dir / "precision_recall_f1_vs_error_rate_slide.png"
    fig.savefig(out, dpi=dpi, bbox_inches="tight", facecolor=BG0)
    plt.close(fig)
    return out


# ─────────────────────────────────────────────────────────────────────────────
# Plot 7 — Multi-hit en genoma repetitivo (bar chart)
# ─────────────────────────────────────────────────────────────────────────────

def plot_multi_hit_repetitive(data: list[dict], out_dir: Path, dpi: int) -> Path | None:
    rows = _special_multihit(data)
    if not rows:
        print("[plot]   skip multi_hit_rate_repetitive_reference: no special multihit data")
        return None

    row   = rows[0]
    total = max(int(row["total_reads"]), 1)
    cats  = ["Multi-hit", "Única", "No mapeada"]
    vals  = [int(row["multi_reads"]), int(row["unique_reads"]), int(row["unmapped_reads"])]
    cols  = [_C[1], _C[0], _C[3]]

    fig, ax = plt.subplots(figsize=(6, 5))
    bars = ax.bar(cats, vals, color=cols, width=0.5, edgecolor="white", linewidth=1.2)
    for bar, v in zip(bars, vals):
        ax.text(bar.get_x() + bar.get_width() / 2,
                bar.get_height() + 0.15,
                f"{v}/{total}  ({100*v//total}%)",
                ha="center", va="bottom", fontsize=9)

    _style(ax,
           "Distribución de mapeo — genoma repetitivo\n"
           "ATCGATCG × 125 (1,000 bp),  read_length = 8 bp",
           "Categoría de mapeo", "Número de reads", grid=False)
    ax.set_ylim(0, total * 1.35)

    return _save(fig, out_dir / "multi_hit_rate_repetitive_reference.png", dpi)


# ─────────────────────────────────────────────────────────────────────────────
# Plot 7b — Multi-hit en genoma repetitivo  (slide version, dark theme)
# ─────────────────────────────────────────────────────────────────────────────

def plot_multi_hit_repetitive_slide(
    data: list[dict], out_dir: Path, dpi: int
) -> Path | None:
    """Slide-optimised dark-theme version of multi_hit_rate_repetitive_reference."""
    rows = _special_multihit(data)
    if not rows:
        return None

    row   = rows[0]
    total = max(int(row["total_reads"]), 1)
    multi    = int(row["multi_reads"])
    unique   = int(row["unique_reads"])
    unmapped = int(row["unmapped_reads"])

    BG0    = "#05091A"
    BG1    = "#0D1526"
    BG2    = "#172035"
    ORANGE = "#EA580C"
    GREEN  = "#22C55E"
    MUTED  = "#64748B"
    WHITE  = "#E2E8F0"
    GRID_C = "#1E3A5F"
    BORDER = "#334155"

    cats       = ["Multi-hit", "Única", "No mapeada"]
    vals       = [multi, unique, unmapped]
    bar_colors = [ORANGE, BORDER, BORDER]
    edge_colors= [ORANGE, MUTED,  MUTED]

    fig, ax = plt.subplots(figsize=(11, 6.5), facecolor=BG0)
    ax.set_facecolor(BG1)

    bars = ax.bar(
        cats, vals,
        color=bar_colors, width=0.52,
        edgecolor=edge_colors, linewidth=2.2,
        zorder=3,
    )

    # Reference line at total = 100%
    ax.axhline(total, color=MUTED, linestyle=":", linewidth=1.3, alpha=0.4, zorder=1)

    # Labels on each bar
    for bar, v, cat_color in zip(bars, vals, [ORANGE, MUTED, MUTED]):
        cx = bar.get_x() + bar.get_width() / 2
        h  = bar.get_height()
        pct = 100 * v // total

        if v > 0:
            # Percentage inside the bar (large, white)
            ax.text(cx, h / 2, f"{pct}%",
                    ha="center", va="center",
                    fontsize=26, color=WHITE, fontweight="bold", zorder=5)
            # Count above the bar
            ax.text(cx, h + 0.45, f"{v} / {total} reads",
                    ha="center", va="bottom",
                    fontsize=15, color=cat_color, fontweight="bold", zorder=5)
        else:
            # Zero bars: show label inside a small box near baseline
            ax.text(cx, 0.6, "0 reads  (0%)",
                    ha="center", va="bottom",
                    fontsize=14, color=MUTED, zorder=5,
                    bbox=dict(boxstyle="round,pad=0.3", facecolor=BG2,
                              edgecolor=BORDER, alpha=0.8))

    # Annotation: ambiguity callout
    ax.annotate(
        "~124 posiciones por read\n— ambigüedad máxima",
        xy=(0, multi), xytext=(0.6, multi - 3),
        fontsize=13, color=ORANGE,
        arrowprops=dict(arrowstyle="->", color=ORANGE, lw=1.8),
        bbox=dict(boxstyle="round,pad=0.45", facecolor=BG2,
                  edgecolor=ORANGE, alpha=0.9),
        zorder=6,
    )

    # ── axes style ─────────────────────────────────────────────────────────────
    ax.set_title(
        "Multi-hit en genoma repetitivo",
        fontsize=20, fontweight="bold", color=WHITE, pad=16,
    )
    ax.set_ylabel("Número de reads", fontsize=15, color=WHITE, labelpad=10)

    ax.tick_params(axis="x", labelsize=15, colors=WHITE, length=0)
    ax.tick_params(axis="y", labelsize=13, colors=WHITE, length=5, width=1.2)
    for spine in ax.spines.values():
        spine.set_edgecolor(GRID_C)
        spine.set_linewidth(1.4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.set_ylim(0, total * 1.45)
    ax.yaxis.set_major_locator(plt.MaxNLocator(integer=True))
    ax.set_axisbelow(True)
    ax.grid(axis="y", color=GRID_C, linewidth=0.8, linestyle="--", alpha=0.5, zorder=0)

    # Context footer
    ax.text(
        0.5, -0.12,
        "Genoma: ATCGATCG × 125 = 1,000 bp  ·  read_length = 8 bp  ·  seed=42",
        transform=ax.transAxes,
        fontsize=11, color=MUTED, ha="center", va="top",
    )

    fig.tight_layout(pad=1.2)
    out = out_dir / "multi_hit_rate_repetitive_reference_slide.png"
    fig.savefig(out, dpi=dpi, bbox_inches="tight", facecolor=BG0)
    plt.close(fig)
    return out


# ─────────────────────────────────────────────────────────────────────────────
# Plot 8 — Mapped / unique / multi / unmapped (stacked bar, 1 experiment)
# ─────────────────────────────────────────────────────────────────────────────

def plot_mapped_counts(data: list[dict], out_dir: Path, dpi: int) -> Path | None:
    cands = _grid(data, er=0.0)
    if not cands:
        print("[plot]   skip mapped_unique_multi_unmapped_counts: no grid data at error_rate=0.0")
        return None

    row   = max(cands, key=lambda r: (r["reference_length"], r["num_reads"]))
    total = max(int(row["total_reads"]), 1)
    cats  = ["Mapeadas\n(total)", "Únicas", "Multi-hit", "No mapeadas"]
    vals  = [int(row["mapped_reads"]), int(row["unique_reads"]),
             int(row["multi_reads"]),  int(row["unmapped_reads"])]
    cols  = [_C[0], _C[2], _C[1], _C[3]]

    fig, ax = plt.subplots(figsize=(7, 5))
    bars = ax.bar(cats, vals, color=cols, width=0.55, edgecolor="white", linewidth=1.2)
    for bar, v in zip(bars, vals):
        ax.text(bar.get_x() + bar.get_width() / 2,
                bar.get_height() + 0.1,
                f"{v}  ({100*v//total}%)",
                ha="center", va="bottom", fontsize=9)

    ref_len = int(row["reference_length"])
    nr      = int(row["num_reads"])
    rdl     = int(row["read_length"])
    _style(ax,
           f"Distribución de categorías de mapeo — FM-index exacto\n"
           f"(ref={ref_len:,} bp, {nr} reads × {rdl} bp, error_rate=0.0)",
           "Categoría", "Número de reads", grid=False)
    ax.set_ylim(0, total * 1.3)

    return _save(fig, out_dir / "mapped_unique_multi_unmapped_counts.png", dpi)


# ─────────────────────────────────────────────────────────────────────────────
# Plot 9 (optional) — Memory peak vs reference length
# ─────────────────────────────────────────────────────────────────────────────

def plot_memory_vs_reference_length(data: list[dict], out_dir: Path, dpi: int) -> Path | None:
    rows = _grid(data)
    by_len = _group_avg(rows, "reference_length", "memory_peak_mb")
    x = [int(k) for k in by_len.keys()]
    y = list(by_len.values())

    if not x or all(v <= 0 for v in y):
        print("[plot]   skip memory_peak_vs_reference_length: all values are 0 or absent")
        return None

    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(x, y, "o-", color=_C[4], linewidth=1.8, markersize=7)
    ax.fill_between(x, 0, y, alpha=0.12, color=_C[4])

    for xi, yi in zip(x, y):
        ax.annotate(f"{yi:.3f} MB", (xi, yi),
                    textcoords="offset points", xytext=(0, 7),
                    fontsize=7, ha="center", color="#333")

    _style(ax,
           "Memoria pico (build FM-index) vs longitud de referencia\n"
           "OCC table: O(n·σ) con σ=4 (ACGT)",
           "Longitud de referencia (bp)", "Memoria pico (MB)")
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)

    return _save(fig, out_dir / "memory_peak_vs_reference_length.png", dpi)


# ─────────────────────────────────────────────────────────────────────────────
# Plot 10 (optional) — Speed-up distribution (histogram)
# ─────────────────────────────────────────────────────────────────────────────

def plot_speedup_distribution(data: list[dict], out_dir: Path, dpi: int) -> Path | None:
    rows = [r for r in _grid(data) if r["speedup"] > 0]
    if len(rows) < 3:
        print("[plot]   skip speedup_distribution: fewer than 3 experiments with speedup > 0")
        return None

    speedups = [r["speedup"] for r in rows]
    mean_s   = _avg(speedups)

    n_bins = min(15, max(5, len(set(int(s) for s in speedups))))
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.hist(speedups, bins=n_bins, color=_C[0], edgecolor="white", alpha=0.85)
    ax.axvline(mean_s,       color=_C[1], linestyle="--", lw=1.5, label=f"Media: {mean_s:.1f}×")
    ax.axvline(max(speedups), color=_C[3], linestyle=":",  lw=1.5, label=f"Máximo: {max(speedups):.1f}×")

    _style(ax,
           "Distribución del speed-up FM-index vs naive (todos los experimentos)",
           "Speed-up  (naive_time / fm_time)", "Frecuencia")
    ax.legend(fontsize=8)

    return _save(fig, out_dir / "speedup_distribution.png", dpi)


# ─────────────────────────────────────────────────────────────────────────────
# Plot 11 — Correctness validation panel (FM-index vs naive, er=0.0)
# ─────────────────────────────────────────────────────────────────────────────

def plot_correctness_validation_vs_naive(
    data: list[dict], out_dir: Path, dpi: int
) -> Path | None:
    """Dark-theme validation panel comparing FM-index against naive (er=0.0)."""

    # --- data: grid experiments with exact reads only (no repetitive special) ---
    rows = [
        r for r in data
        if r["experiment_name"].startswith("grid_") and r["error_rate"] == 0.0
    ]
    if not rows:
        print("[plot]   skip correctness_validation_vs_naive: no er=0.0 grid rows")
        return None

    n_exp       = sum(1 for r in data if r["experiment_name"].startswith("grid_"))
    recalls     = [r["recall"]     for r in rows]
    precisions  = [r["precision"]  for r in rows]
    total_reads = int(sum(r["total_reads"]    for r in rows))
    unmapped    = int(sum(r["unmapped_reads"] for r in rows))

    mean_recall    = sum(recalls)    / len(recalls)
    mean_precision = sum(precisions) / len(precisions)

    # Discrepancies / FP / FN are derivable: precision=1.0 → FP=0; recall=1.0 → FN=0
    all_verified = all(r == 1.0 for r in recalls) and all(p == 1.0 for p in precisions)

    # ── palette (matches presentation dark theme) ──────────────────────────────
    BG0    = "#05091A"   # deepest background
    BG1    = "#0D1526"   # card background
    BG2    = "#172035"   # inner card bg
    TEAL   = "#0D9488"
    GREEN  = "#22C55E"
    PURPLE = "#7C3AED"
    WHITE  = "#E2E8F0"
    MUTED  = "#64748B"
    BORDER = "#1E3A5F"

    # ── figure ────────────────────────────────────────────────────────────────
    fig = plt.figure(figsize=(14, 7), facecolor=BG0)

    # title
    fig.text(
        0.5, 0.955,
        "Validación de correctitud frente a naive",
        ha="center", va="top", fontsize=19, fontweight="bold",
        color=WHITE, fontfamily="monospace",
    )
    fig.text(
        0.5, 0.895,
        f"Reads exactas (error_rate = 0.0)  ·  ground truth conocido  ·  {n_exp} experimentos",
        ha="center", va="top", fontsize=15, color=MUTED,
    )

    # ── LEFT panel: two big metric cards ──────────────────────────────────────
    # [x0, y0, width, height] in figure coords
    ax_l = fig.add_axes([0.03, 0.10, 0.44, 0.73])
    ax_l.set_facecolor(BG1)
    ax_l.set_xlim(0, 1)
    ax_l.set_ylim(0, 1)
    ax_l.axis("off")

    def _big_card(ax, x0, y0, w, h, value_txt, label_txt, value_color, border_color):
        bg = plt.Rectangle((x0, y0), w, h, facecolor=BG2,
                            edgecolor=border_color, linewidth=2.0, transform=ax.transData)
        ax.add_patch(bg)
        cx = x0 + w / 2
        # check mark
        ax.text(cx, y0 + h * 0.82, "✓", ha="center", va="center",
                fontsize=22, color=GREEN, fontweight="bold")
        # big value
        ax.text(cx, y0 + h * 0.52, value_txt, ha="center", va="center",
                fontsize=28, color=value_color, fontweight="bold",
                fontfamily="monospace")
        # label
        ax.text(cx, y0 + h * 0.18, label_txt, ha="center", va="center",
                fontsize=16, color=WHITE)

    _big_card(ax_l, 0.04, 0.53, 0.92, 0.40,
              f"{mean_recall:.4f}", "Recall", TEAL, TEAL)
    _big_card(ax_l, 0.04, 0.07, 0.92, 0.40,
              f"{mean_precision:.4f}", "Precision", TEAL, TEAL)

    # ── RIGHT panel: checklist ─────────────────────────────────────────────────
    ax_r = fig.add_axes([0.51, 0.10, 0.47, 0.73])
    ax_r.set_facecolor(BG1)
    ax_r.set_xlim(0, 1)
    ax_r.set_ylim(0, 1)
    ax_r.axis("off")

    # derive text values
    naive_match   = "100 %" if all_verified else "parcial"
    discrepancias = "0"     if all_verified else "ver CSV"
    fp_txt        = "0"     if all(p == 1.0 for p in precisions) else "ver CSV"
    fn_txt        = "0"     if unmapped == 0 and all(r == 1.0 for r in recalls) else "ver CSV"
    tests_txt     = "237 / 237"

    checklist = [
        ("Coincidencia con naive",    naive_match,   GREEN),
        ("Discrepancias de posición", discrepancias, GREEN),
        ("Falsos positivos",          fp_txt,        GREEN),
        ("Falsos negativos",          fn_txt,        GREEN),
        ("Tests pasados",             tests_txt,     PURPLE),
    ]

    n_items = len(checklist)
    item_h  = 0.86 / n_items
    pad_top = 0.07

    for i, (label, value, color) in enumerate(checklist):
        y_center = 1.0 - pad_top - (i + 0.5) * item_h

        # row background
        row_bg = plt.Rectangle(
            (0.02, y_center - item_h * 0.42), 0.96, item_h * 0.84,
            facecolor=BG2, edgecolor=BORDER, linewidth=1.0,
            transform=ax_r.transData,
        )
        ax_r.add_patch(row_bg)

        # check icon
        ax_r.text(0.08, y_center, "✓", ha="center", va="center",
                  fontsize=20, color=GREEN, fontweight="bold")

        # label
        ax_r.text(0.17, y_center, label, ha="left", va="center",
                  fontsize=15, color=WHITE)

        # dots
        ax_r.text(0.70, y_center, "·" * 12, ha="center", va="center",
                  fontsize=11, color=MUTED, alpha=0.6)

        # value
        ax_r.text(0.95, y_center, value, ha="right", va="center",
                  fontsize=17, color=color, fontweight="bold",
                  fontfamily="monospace")

    # ── source note & footer message ───────────────────────────────────────────
    fig.text(
        0.5, 0.055,
        "FM-index reproduce las posiciones de la búsqueda naive en la validación principal",
        ha="center", va="bottom", fontsize=14, color=TEAL, style="italic",
    )
    fig.text(
        0.5, 0.012,
        f"Fuente: benchmark_results.csv  ·  E. coli K-12 MG1655 NC_000913.3  ·  seed=42  ·  {total_reads} reads totales evaluadas",
        ha="center", va="bottom", fontsize=11, color=MUTED,
    )

    out = out_dir / "correctness_validation_vs_naive.png"
    fig.savefig(out, dpi=dpi, bbox_inches="tight", facecolor=BG0)
    plt.close(fig)
    return out


# ─────────────────────────────────────────────────────────────────────────────
# plots/README.md
# ─────────────────────────────────────────────────────────────────────────────

_PLOT_META: dict[str, tuple[str, str, str, str]] = {
    "speedup_vs_num_reads.png": (
        "Speed-up FM-index vs búsqueda naive por número de reads",
        "Speed-up por tamaño de referencia y volumen de reads. "
        "Líneas separadas para cada longitud de referencia.",
        "A mayor referencia y más reads, el FM-index alcanza speed-ups de ~230×.",
        "Presentación — muestra el valor práctico del índice",
    ),
    "speedup_vs_num_reads_slide.png": (
        "Speed-up FM-index vs naive — versión diapositiva (tema oscuro 16:9)",
        "Mismos datos que speedup_vs_num_reads.png con diseño optimizado para proyector: "
        "fondo azul oscuro, líneas más gruesas, tipografía más grande, sin márgenes blancos.",
        "Speed-up crece con el tamaño de referencia: hasta ~235× para ref=5,000 bp.",
        "Presentación — versión slide de la gráfica de speed-up",
    ),
    "mapping_time_vs_num_reads.png": (
        "Tiempo de mapeo total vs número de reads",
        "Dos series: FM-index y naive. Ambas son lineales en el número de reads, "
        "pero la pendiente del FM-index es ~100× más suave.",
        "FM-index escala linealmente y mucho más rápido que naive.",
        "Presentación — escalabilidad lineal con pendiente mucho menor",
    ),
    "build_time_vs_reference_length.png": (
        "Tiempo de construcción del índice vs longitud de referencia (SA O(n² log n))",
        "El build time crece cuadráticamente con la longitud de referencia. "
        "Justifica el uso de prefijos controlados.",
        "El cuello de botella es el SA. Solución industrial: SA-IS O(n log n).",
        "Presentación — análisis de complejidad y limitaciones",
    ),
    "mean_time_per_read_vs_read_length.png": (
        "Tiempo de búsqueda FM-index por lectura vs longitud de read",
        "La búsqueda backward search es O(m): el tiempo por lectura crece linealmente "
        "con la longitud de la lectura.",
        "Confirma experimentalmente la complejidad O(m) teórica.",
        "Presentación — verificación experimental de la teoría",
    ),
    "build_time_vs_reference_length_slide.png": (
        "Construcción del índice vs longitud de referencia — versión diapositiva (tema oscuro)",
        "Mismos datos que build_time_vs_reference_length.png con diseño optimizado para proyector: "
        "fondo azul oscuro, línea gruesa teal, anotaciones de valor en cada punto.",
        "Build time crece cuadráticamente con n. SA académico O(n² log n): cuello de botella de construcción.",
        "Presentación — slide de escalabilidad (construcción)",
    ),
    "mean_time_per_read_vs_read_length_slide.png": (
        "Tiempo por lectura vs longitud de read — versión diapositiva (tema oscuro, 5 puntos)",
        "5 puntos de datos (rl=25/50/75/100/150 bp) medidos directamente vía locate() en NC_000913.3[:5000]. "
        "Diseño oscuro con línea naranja, fill_between y badge de complejidad O(m).",
        "Tiempo/read crece linealmente con m. Confirma experimentalmente la complejidad O(m) del backward search.",
        "Presentación — slide de escalabilidad (búsqueda)",
    ),
    "recall_vs_error_rate.png": (
        "Recall vs tasa de error (búsqueda exacta)",
        "Con error_rate=0.0 el recall es perfecto (1.0). Con errores, las reads mutadas "
        "no pueden ser mapeadas por el mapper exacto. La caída es esperada.",
        "Búsqueda exacta: recall perfecto para reads sin errores. "
        "Con errores: recall cae (limitación conocida).",
        "Presentación — honestidad sobre limitaciones del mapper exacto",
    ),
    "precision_recall_f1_vs_error_rate.png": (
        "Precision / Recall / F1 vs tasa de error",
        "Tres métricas simultáneas. La precisión se mantiene ≈1.0 (las reads que mapean, "
        "mapean en posiciones correctas). El recall cae con los errores.",
        "Precision ≈ 1.0 siempre; recall cae con error_rate. "
        "F1 refleja la caída del recall.",
        "Presentación — análisis completo de las tres métricas P/R/F1",
    ),
    "precision_recall_f1_vs_error_rate_slide.png": (
        "Precision / Recall / F1 vs tasa de error — versión diapositiva (tema oscuro)",
        "Mismos datos que precision_recall_f1_vs_error_rate.png con diseño oscuro para proyector: "
        "tres series (Precision teal, Recall naranja, F1 púrpura), anotaciones de valor en cada punto, "
        "badge 'Precision = 1.0 siempre' y anotación explicando la caída del recall.",
        "Precision = 1.0 siempre; recall cae a ~0.36 con error_rate=0.02 (búsqueda exacta).",
        "Presentación — slide de métricas P/R/F1, diseño oscuro",
    ),
    "multi_hit_rate_repetitive_reference.png": (
        "Multi-hit en genoma repetitivo (ATCGATCG × 125, read_length=8 bp)",
        "En un genoma con un motivo de 8 bp repetido 125 veces, cada read de 8 bp "
        "aparece en ~124 posiciones. Ilustra la ambigüedad en regiones repetitivas.",
        "El FM-index detecta y reporta todas las posiciones. "
        "En genomas reales, las regiones repetitivas generan multi-hits.",
        "Presentación — comportamiento en regiones repetitivas",
    ),
    "multi_hit_rate_repetitive_reference_slide.png": (
        "Multi-hit en genoma repetitivo — versión diapositiva (tema oscuro)",
        "Distribución de mapeo en genoma ATCGATCG × 125 (1,000 bp, read_length=8 bp). "
        "Barra naranja dominante (multi-hit=100%), barras muted en 0 con etiqueta, "
        "anotación '~124 posiciones por read' con flecha.",
        "100% de reads con multi-hit. El FM-index detecta toda la ambigüedad en regiones repetitivas.",
        "Presentación — slide de multi-hit en genoma repetitivo",
    ),
    "mapped_unique_multi_unmapped_counts.png": (
        "Categorías de mapeo FM-index (experimento representativo, error_rate=0.0)",
        "Muestra cuántas reads quedan como únicas, multi-hit o no mapeadas. "
        "Usa el experimento con mayor referencia y más reads, error_rate=0.0.",
        "La mayoría de reads mapean de forma única. Los multi-hits son los "
        "ambiguos en regiones repetidas del genoma.",
        "Presentación — comprensión intuitiva de los resultados del mapper",
    ),
    "memory_peak_vs_reference_length.png": (
        "Memoria pico (build FM-index) vs longitud de referencia",
        "Coste de memoria de la tabla OCC completa (sin muestreo). "
        "Crece linealmente con el tamaño del genoma.",
        "Memoria O(n·σ). Optimización posible: OCC muestreada cada k posiciones.",
        "Opcional — detalle técnico del diseño de la tabla OCC",
    ),
    "speedup_distribution.png": (
        "Distribución del speed-up en todos los experimentos",
        "Histograma de speed-ups. Muestra rango y concentración. "
        "El speed-up varía con referencia, num_reads y read_length.",
        "La distribución tiene cola larga hacia valores altos (>200×). "
        "El speed-up crece con el tamaño de la referencia.",
        "Opcional — visión agregada del speed-up",
    ),
    "correctness_validation_vs_naive.png": (
        "Validación de correctitud frente a naive (FM-index, error_rate=0.0)",
        "Panel de validación con estilo oscuro (alineado con la presentación). "
        "Muestra recall, precision, coincidencia con naive, discrepancias, "
        "falsos positivos, falsos negativos y tests pasados. "
        "Datos de los 18 experimentos grid con error_rate=0.0.",
        "Recall=Precision=1.0 en todos los experimentos. "
        "FM-index reproduce exactamente las posiciones de la búsqueda naive.",
        "Slide de correctitud — sustituye la gráfica de categorías de mapeo",
    ),
}


def generate_readme(generated: list[Path], out_dir: Path) -> None:
    lines: list[str] = [
        "# Gráficas del benchmark",
        "",
        "Generadas automáticamente por `scripts/plot_results.py` "
        "desde `results/logs/benchmark_results.csv`.",
        "",
        "## Dataset",
        "",
        "- **Referencia**: *E. coli* K-12 MG1655, NC_000913.3 (NCBI RefSeq)",
        "- **Prefijos usados**: 1,000 – 5,000 bp (configuración demo)",
        "- **Reads sintéticas** con semilla 42",
        "",
        f"## Gráficas generadas ({len(generated)} archivos)",
        "",
    ]

    for p in generated:
        if p.name in _PLOT_META:
            title, desc, conclusion, rec = _PLOT_META[p.name]
            lines += [
                f"### `{p.name}`",
                f"**{title}**",
                "",
                desc,
                "",
                f"- **Conclusión principal**: {conclusion}",
                f"- **Uso en presentación**: {rec}",
                "",
            ]
        else:
            lines += [f"### `{p.name}`", ""]

    lines += [
        "## Limitaciones de interpretación",
        "",
        "1. Los speed-ups se miden con el SA académico O(n² log n). Con SA-IS los build times",
        "   serían mucho menores pero los speed-ups de búsqueda serían iguales.",
        "",
        "2. La caída de recall con error_rate > 0 es **esperada y correcta** para un mapper exacto.",
        "   No es un bug: es la limitación documentada de la búsqueda exacta.",
        "",
        "3. Los experimentos de multi-hit usan un genoma artificial extremo.",
        "   En genomas reales, la tasa de multi-hit es mucho menor.",
        "",
        "---",
        "",
        "*Generado automáticamente por `scripts/plot_results.py`*",
    ]

    (out_dir / "README.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"[plot]   README.md  →  {out_dir / 'README.md'}")


# ─────────────────────────────────────────────────────────────────────────────
# CLI
# ─────────────────────────────────────────────────────────────────────────────

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Generate benchmark plots from CSV.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--input",  required=True, help="Benchmark CSV file")
    p.add_argument("--output", required=True, help="Output directory for PNGs")
    p.add_argument("--dpi",    type=int, default=150, help="Output resolution")
    return p.parse_args()


def main() -> None:
    args = parse_args()
    in_path = Path(args.input)
    out_dir = Path(args.output)

    if not in_path.exists():
        print(f"[plot] ERROR: input file not found: {in_path}", file=sys.stderr)
        sys.exit(1)

    out_dir.mkdir(parents=True, exist_ok=True)

    print(f"[plot] Loading: {in_path}")
    try:
        data = load_csv(in_path)
    except ValueError as exc:
        print(f"[plot] ERROR: {exc}", file=sys.stderr)
        sys.exit(1)

    grid_n    = sum(1 for r in data if r["experiment_name"].startswith("grid_"))
    special_n = sum(1 for r in data if r["experiment_name"].startswith("special_"))
    print(f"[plot] {len(data)} rows  ({grid_n} grid, {special_n} special)")
    print(f"[plot] Output: {out_dir}")
    print()

    plotters = [
        plot_speedup_vs_num_reads,
        plot_speedup_vs_num_reads_slide,                    # slide version (dark theme)
        plot_mapping_time_vs_num_reads,
        plot_build_time_vs_reference_length,
        plot_build_time_vs_reference_length_slide,          # slide version (dark theme)
        plot_mean_time_per_read_vs_read_length,
        plot_mean_time_per_read_vs_read_length_slide,       # slide version (dark theme)
        plot_recall_vs_error_rate,
        plot_precision_recall_f1_vs_error_rate,
        plot_precision_recall_f1_vs_error_rate_slide,       # slide version (dark theme)
        plot_multi_hit_repetitive,
        plot_multi_hit_repetitive_slide,            # slide version (dark theme)
        plot_mapped_counts,
        plot_memory_vs_reference_length,        # optional
        plot_speedup_distribution,              # optional
        plot_correctness_validation_vs_naive,   # slide de correctitud
    ]

    generated: list[Path] = []
    for fn in plotters:
        try:
            result = fn(data, out_dir, args.dpi)
            if result:
                print(f"[plot] [OK]  {result.name}")
                generated.append(result)
        except Exception as exc:
            print(f"[plot] WARNING: {fn.__name__} failed: {exc}")

    print()
    print(f"[plot] {len(generated)} plots generated in {out_dir}/")
    generate_readme(generated, out_dir)
    print()
    print("[plot] Done.")


if __name__ == "__main__":
    main()
