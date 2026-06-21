"""
Lightweight tests for scripts/plot_results.py.

All tests use a minimal inline CSV — no internet access or large files required.
"""

import subprocess
import sys
from pathlib import Path

import pytest

REPO   = Path(__file__).parent.parent
PYTHON = sys.executable

# ─────────────────────────────────────────────────────────────────────────────
# Minimal benchmark CSV fixture (all 23 required columns, 4 rows)
# ─────────────────────────────────────────────────────────────────────────────

_HEADER = (
    "experiment_name,reference_length,num_reads,read_length,error_rate,seed,mapper,"
    "build_time_seconds,mapping_time_seconds,mean_time_per_read_ms,memory_peak_mb,"
    "naive_time_seconds,speedup,total_reads,mapped_reads,unique_reads,multi_reads,"
    "unmapped_reads,precision,recall,f1,multi_hit_rate,notes"
)

_ROWS = [
    "grid_ref1000_nr10_rl50_er0.0_s42,1000,10,50,0.0,42,fm_index,"
    "0.004,0.001,0.10,0.50,0.020,20.0,10,10,8,2,0,1.0,1.0,1.0,0.2,correctness_verified",

    "grid_ref1000_nr10_rl50_er0.02_s42,1000,10,50,0.02,42,fm_index,"
    "0.004,0.001,0.10,0.50,0.020,20.0,10,5,4,1,5,1.0,0.5,0.667,0.1,error_rate=0.02",

    "grid_ref2500_nr10_rl50_er0.0_s42,2500,10,50,0.0,42,fm_index,"
    "0.013,0.001,0.10,1.20,0.050,50.0,10,10,9,1,0,1.0,1.0,1.0,0.1,correctness_verified",

    "grid_ref2500_nr20_rl50_er0.0_s42,2500,20,50,0.0,42,fm_index,"
    "0.013,0.002,0.10,1.20,0.100,50.0,20,20,18,2,0,1.0,1.0,1.0,0.1,correctness_verified",

    "special_multihit_rep8mer_1000bp,1000,20,8,0.0,42,fm_index,"
    "0.004,0.0003,0.015,0.004,0.100,333.0,20,20,0,20,0,1.0,1.0,1.0,1.0,"
    "repetitive_genome_multi_hit_test; correctness_verified",
]

MINIMAL_CSV = _HEADER + "\n" + "\n".join(_ROWS) + "\n"


def _run(cmd: list, **kw) -> subprocess.CompletedProcess:
    return subprocess.run([PYTHON] + [str(c) for c in cmd],
                          capture_output=True, text=True, **kw)


@pytest.fixture
def csv_file(tmp_path) -> Path:
    p = tmp_path / "bench.csv"
    p.write_text(MINIMAL_CSV, encoding="utf-8")
    return p


@pytest.fixture
def plots_dir(tmp_path) -> Path:
    return tmp_path / "plots"


# ─────────────────────────────────────────────────────────────────────────────
# --help
# ─────────────────────────────────────────────────────────────────────────────

def test_help():
    result = _run([REPO / "scripts/plot_results.py", "--help"])
    assert result.returncode == 0, result.stderr
    assert "--input"  in result.stdout
    assert "--output" in result.stdout


# ─────────────────────────────────────────────────────────────────────────────
# Script runs and creates plots
# ─────────────────────────────────────────────────────────────────────────────

def test_creates_output_directory(csv_file, plots_dir):
    assert not plots_dir.exists()
    result = _run([
        REPO / "scripts/plot_results.py",
        "--input",  csv_file,
        "--output", plots_dir,
    ])
    assert result.returncode == 0, result.stderr
    assert plots_dir.exists()


def test_generates_at_least_one_png(csv_file, plots_dir):
    _run([
        REPO / "scripts/plot_results.py",
        "--input",  csv_file,
        "--output", plots_dir,
    ])
    pngs = list(plots_dir.glob("*.png"))
    assert len(pngs) >= 1, f"No PNG files found in {plots_dir}"


def test_generates_readme(csv_file, plots_dir):
    _run([
        REPO / "scripts/plot_results.py",
        "--input",  csv_file,
        "--output", plots_dir,
    ])
    readme = plots_dir / "README.md"
    assert readme.exists(), "plots/README.md not created"
    text = readme.read_text(encoding="utf-8")
    assert "Gráficas del benchmark" in text


# ─────────────────────────────────────────────────────────────────────────────
# Required plots are generated
# ─────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("expected_png", [
    "speedup_vs_num_reads.png",
    "mapping_time_vs_num_reads.png",
    "build_time_vs_reference_length.png",
    "mean_time_per_read_vs_read_length.png",
    "recall_vs_error_rate.png",
    "precision_recall_f1_vs_error_rate.png",
    "multi_hit_rate_repetitive_reference.png",
    "mapped_unique_multi_unmapped_counts.png",
])
def test_required_plot_exists(expected_png, csv_file, plots_dir):
    result = _run([
        REPO / "scripts/plot_results.py",
        "--input",  csv_file,
        "--output", plots_dir,
    ])
    assert result.returncode == 0, result.stderr
    assert (plots_dir / expected_png).exists(), (
        f"Required plot not generated: {expected_png}"
    )


# ─────────────────────────────────────────────────────────────────────────────
# Missing columns → clear error
# ─────────────────────────────────────────────────────────────────────────────

def test_missing_columns_fail_clearly(tmp_path):
    bad_csv = tmp_path / "bad.csv"
    bad_csv.write_text("col_a,col_b\n1,2\n3,4\n", encoding="utf-8")
    result = _run([
        REPO / "scripts/plot_results.py",
        "--input",  bad_csv,
        "--output", tmp_path / "plots",
    ])
    assert result.returncode != 0
    combined = result.stdout + result.stderr
    assert "missing" in combined.lower() or "column" in combined.lower(), (
        f"Expected clear error about missing columns. Got:\n{combined}"
    )


def test_empty_csv_fails_clearly(tmp_path):
    empty_csv = tmp_path / "empty.csv"
    empty_csv.write_text("", encoding="utf-8")
    result = _run([
        REPO / "scripts/plot_results.py",
        "--input",  empty_csv,
        "--output", tmp_path / "plots",
    ])
    assert result.returncode != 0


def test_missing_input_file_fails(tmp_path):
    result = _run([
        REPO / "scripts/plot_results.py",
        "--input",  tmp_path / "nonexistent.csv",
        "--output", tmp_path / "plots",
    ])
    assert result.returncode != 0
    assert "not found" in result.stderr.lower() or "error" in result.stderr.lower()


# ─────────────────────────────────────────────────────────────────────────────
# Unit tests for data loading
# ─────────────────────────────────────────────────────────────────────────────

def test_load_csv_returns_dicts(csv_file):
    from scripts.plot_results import load_csv
    data = load_csv(csv_file)
    assert isinstance(data, list)
    assert len(data) == 5   # 4 grid + 1 special
    assert isinstance(data[0], dict)


def test_load_csv_numeric_conversion(csv_file):
    from scripts.plot_results import load_csv
    data = load_csv(csv_file)
    row = data[0]
    assert isinstance(row["reference_length"], float)
    assert isinstance(row["recall"], float)
    assert row["recall"] == 1.0


def test_load_csv_raises_on_missing_columns(tmp_path):
    import pytest
    from scripts.plot_results import load_csv
    bad = tmp_path / "bad.csv"
    bad.write_text("col_a,col_b\n1,2\n")
    with pytest.raises(ValueError, match="missing"):
        load_csv(bad)
