"""
test_multi_reference_benchmark.py — Test multi-reference benchmark with synthetic data.

No network access required: uses synthetic genomes in tmp_path.
"""

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent.parent))

from scripts.run_multi_reference_benchmark import (
    _gc_content,
    _n_count,
    _run_reference,
    _save_csv,
    _generate_summary,
    _COLUMNS,
)

# ---------------------------------------------------------------------------
# Unit tests
# ---------------------------------------------------------------------------

def test_gc_content_empty():
    assert _gc_content("") == 0.0


def test_gc_content_all_gc():
    assert _gc_content("GCGC") == 1.0


def test_gc_content_all_at():
    assert _gc_content("ATAT") == 0.0


def test_gc_content_mixed():
    val = _gc_content("ACGT")  # 2 GC out of 4
    assert abs(val - 0.5) < 0.01


def test_n_count_zero():
    assert _n_count("ACGTACGT") == 0


def test_n_count_some():
    assert _n_count("ACNTN") == 2


# ---------------------------------------------------------------------------
# Integration test with synthetic manifest
# ---------------------------------------------------------------------------

SYNTHETIC_GENOME = "ATCGATCGATCGATCG" * 200  # 3200 bp, simple, no Ns


@pytest.fixture
def synthetic_manifest(tmp_path: Path) -> tuple[Path, Path]:
    """Create a minimal FASTA + manifest in tmp_path. Returns (manifest_path, fasta_path)."""
    fasta_path = tmp_path / "synth_ref.fasta"
    fasta_path.write_text(f">synth_test\n{SYNTHETIC_GENOME}\n")

    entry = {
        "name": "synth_test",
        "organism": "Synthetic Test Genome",
        "accession": "SYN001.1",
        "source": "synthetic",
        "path": str(fasta_path),
        "max_length": 500,
        "role": "test_reference",
        "description": "Tiny synthetic genome for unit testing.",
    }
    manifest_path = tmp_path / "test_manifest.json"
    manifest_path.write_text(json.dumps([entry]))
    return manifest_path, fasta_path


def test_run_reference_produces_rows(synthetic_manifest, tmp_path):
    manifest_path, fasta_path = synthetic_manifest
    from src.io_utils import load_fasta
    contigs = load_fasta(str(fasta_path))
    contig = list(contigs.keys())[0]
    genome = contigs[contig][:500]

    entry = {
        "name": "synth_test",
        "organism": "Synthetic Test Genome",
        "accession": "SYN001.1",
        "path": str(fasta_path),
        "max_length": 500,
    }
    rows = _run_reference(entry, genome, contig, num_reads=10, seed=42)
    assert len(rows) > 0
    for row in rows:
        assert row["reference_name"] == "synth_test"
        assert float(row["recall"]) >= 0.0
        assert float(row["speedup"]) >= 0.0


def test_save_csv_and_reload(synthetic_manifest, tmp_path):
    manifest_path, fasta_path = synthetic_manifest
    from src.io_utils import load_fasta
    contigs = load_fasta(str(fasta_path))
    contig = list(contigs.keys())[0]
    genome = contigs[contig][:500]

    entry = {
        "name": "synth_test",
        "organism": "Synthetic",
        "accession": "SYN001.1",
        "path": str(fasta_path),
        "max_length": 500,
    }
    rows = _run_reference(entry, genome, contig, num_reads=10, seed=42)

    csv_path = tmp_path / "test_multi.csv"
    _save_csv(rows, csv_path)

    assert csv_path.exists()
    with csv_path.open() as fh:
        reader = csv.DictReader(fh)
        loaded = list(reader)
    assert len(loaded) == len(rows)


def test_generate_summary(synthetic_manifest, tmp_path):
    manifest_path, fasta_path = synthetic_manifest
    from src.io_utils import load_fasta
    contigs = load_fasta(str(fasta_path))
    contig = list(contigs.keys())[0]
    genome = contigs[contig][:500]

    entry = {
        "name": "synth_test",
        "organism": "Synthetic",
        "accession": "SYN001.1",
        "path": str(fasta_path),
        "max_length": 500,
    }
    rows = _run_reference(entry, genome, contig, num_reads=10, seed=42)

    summary_path = tmp_path / "test_summary.md"
    _generate_summary(rows, summary_path, [entry])

    assert summary_path.exists()
    content = summary_path.read_text()
    assert "synth_test" in content
    assert "SYN001.1" in content


def test_cli_with_synthetic_manifest(synthetic_manifest, tmp_path):
    manifest_path, _ = synthetic_manifest
    csv_out = tmp_path / "out.csv"
    summary_out = tmp_path / "out.md"

    result = subprocess.run(
        [
            sys.executable,
            str(Path(__file__).parent.parent / "scripts" / "run_multi_reference_benchmark.py"),
            "--manifest", str(manifest_path),
            "--output", str(csv_out),
            "--summary", str(summary_out),
            "--no-plots",
            "--num-reads", "5",
        ],
        capture_output=True, text=True, timeout=60,
    )
    assert result.returncode == 0, f"stderr: {result.stderr}"
    assert csv_out.exists()
    assert summary_out.exists()


def test_cli_skip_missing(tmp_path):
    """With --skip-missing and a nonexistent path, should succeed with 0 rows."""
    manifest = [{"name": "ghost", "organism": "Ghost", "accession": "XX_999.1",
                 "source": "none", "path": str(tmp_path / "nonexistent.fasta"),
                 "max_length": None, "role": "test", "description": ""}]
    manifest_path = tmp_path / "ghost_manifest.json"
    manifest_path.write_text(json.dumps(manifest))
    csv_out = tmp_path / "ghost.csv"
    summary_out = tmp_path / "ghost.md"

    result = subprocess.run(
        [
            sys.executable,
            str(Path(__file__).parent.parent / "scripts" / "run_multi_reference_benchmark.py"),
            "--manifest", str(manifest_path),
            "--output", str(csv_out),
            "--summary", str(summary_out),
            "--skip-missing",
            "--no-plots",
        ],
        capture_output=True, text=True, timeout=30,
    )
    # Should exit with code 1 (no rows) or 0 (handled gracefully)
    assert result.returncode in (0, 1)
