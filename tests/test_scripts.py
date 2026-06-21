"""
Lightweight tests for the CLI scripts.

These tests verify:
  - Each script prints useful --help output.
  - A small end-to-end pipeline (tiny synthetic genome) produces all
    expected output files without errors.

Heavy genome-scale runs are left to the demo pipeline (not automated tests).
"""

import csv
import json
import pickle
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).parent.parent
PYTHON = sys.executable


# ---------------------------------------------------------------------------
# --help smoke tests
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("script", [
    "scripts/simulate_reads.py",
    "scripts/build_index.py",
    "scripts/map_reads.py",
    "scripts/prepare_dataset.py",
])
def test_help(script):
    result = subprocess.run(
        [PYTHON, str(REPO / script), "--help"],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    assert "--help" in result.stdout or "usage" in result.stdout.lower()


def test_simulate_help_shows_key_args():
    result = subprocess.run(
        [PYTHON, str(REPO / "scripts/simulate_reads.py"), "--help"],
        capture_output=True, text=True,
    )
    out = result.stdout
    assert "--reference"   in out
    assert "--num-reads"   in out
    assert "--read-length" in out
    assert "--output-fastq" in out
    assert "--output-truth" in out


def test_build_index_help_shows_key_args():
    result = subprocess.run(
        [PYTHON, str(REPO / "scripts/build_index.py"), "--help"],
        capture_output=True, text=True,
    )
    out = result.stdout
    assert "--reference" in out
    assert "--output"    in out
    assert "--log"       in out


def test_map_reads_help_shows_key_args():
    result = subprocess.run(
        [PYTHON, str(REPO / "scripts/map_reads.py"), "--help"],
        capture_output=True, text=True,
    )
    out = result.stdout
    assert "--index"        in out
    assert "--reads"        in out
    assert "--output"       in out
    assert "--ground-truth" in out
    assert "--evaluation"   in out


# ---------------------------------------------------------------------------
# End-to-end pipeline (tiny inline genome — fast)
# ---------------------------------------------------------------------------

TINY_GENOME = "ACGTACGTACGTTTTTGGGGCCCCAAAAGATTACAGATTACA"


@pytest.fixture
def pipeline_dir(tmp_path):
    """Set up a minimal FASTA and return the temp directory."""
    fasta = tmp_path / "ref.fasta"
    fasta.write_text(f">tiny_ref\n{TINY_GENOME}\n")
    return tmp_path


def _run(cmd: list, **kwargs) -> subprocess.CompletedProcess:
    return subprocess.run(
        [PYTHON] + [str(c) for c in cmd],
        capture_output=True, text=True, **kwargs
    )


def test_prepare_dataset_help_shows_key_args():
    result = subprocess.run(
        [PYTHON, str(REPO / "scripts/prepare_dataset.py"), "--help"],
        capture_output=True, text=True,
    )
    out = result.stdout
    assert "--accession"  in out
    assert "--output"     in out
    assert "--email"      in out
    assert "--dry-run"    in out
    assert "--max-length" in out


def test_prepare_dataset_dry_run(tmp_path):
    """--dry-run must exit 0 and never create a file."""
    out = tmp_path / "ref.fasta"
    result = subprocess.run(
        [PYTHON, str(REPO / "scripts/prepare_dataset.py"),
         "--dry-run",
         "--accession", "NC_000913.3",
         "--output",    str(out)],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    assert "DRY RUN" in result.stdout
    assert not out.exists(), "dry-run must not write any file"


def test_simulate_reads_creates_files(pipeline_dir):
    fastq = pipeline_dir / "reads.fastq"
    truth = pipeline_dir / "truth.csv"
    result = _run([
        REPO / "scripts/simulate_reads.py",
        "--reference",    pipeline_dir / "ref.fasta",
        "--num-reads",    "10",
        "--read-length",  "8",
        "--error-rate",   "0.0",
        "--seed",         "1",
        "--output-fastq", fastq,
        "--output-truth", truth,
    ])
    assert result.returncode == 0, result.stderr
    assert fastq.exists()
    assert truth.exists()


def test_simulate_reads_fastq_format(pipeline_dir):
    fastq = pipeline_dir / "reads.fastq"
    truth = pipeline_dir / "truth.csv"
    _run([
        REPO / "scripts/simulate_reads.py",
        "--reference",    pipeline_dir / "ref.fasta",
        "--num-reads",    "5",
        "--read-length",  "8",
        "--output-fastq", fastq,
        "--output-truth", truth,
    ])
    lines = fastq.read_text().splitlines()
    assert len(lines) == 20         # 5 reads × 4 FASTQ lines each
    assert all(lines[i].startswith("@") for i in range(0, 20, 4))


def test_simulate_reads_truth_csv_format(pipeline_dir):
    fastq = pipeline_dir / "reads.fastq"
    truth = pipeline_dir / "truth.csv"
    _run([
        REPO / "scripts/simulate_reads.py",
        "--reference",    pipeline_dir / "ref.fasta",
        "--num-reads",    "5",
        "--read-length",  "8",
        "--output-fastq", fastq,
        "--output-truth", truth,
    ])
    with truth.open() as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 5
    assert "read_id"   in rows[0]
    assert "position"  in rows[0]
    assert "strand"    in rows[0]


def test_build_index_creates_pickle(pipeline_dir):
    pkl = pipeline_dir / "index.pkl"
    log = pipeline_dir / "log.json"
    result = _run([
        REPO / "scripts/build_index.py",
        "--reference", pipeline_dir / "ref.fasta",
        "--output",    pkl,
        "--log",       log,
    ])
    assert result.returncode == 0, result.stderr
    assert pkl.exists()
    assert log.exists()


def test_build_index_pickle_structure(pipeline_dir):
    pkl = pipeline_dir / "index.pkl"
    _run([
        REPO / "scripts/build_index.py",
        "--reference", pipeline_dir / "ref.fasta",
        "--output",    pkl,
    ])
    with pkl.open("rb") as fh:
        data = pickle.load(fh)
    assert "fmindex"  in data
    assert "ref_name" in data
    assert "ref_len"  in data
    assert data["ref_len"] == len(TINY_GENOME)


def test_build_index_log_fields(pipeline_dir):
    pkl = pipeline_dir / "index.pkl"
    log = pipeline_dir / "log.json"
    _run([
        REPO / "scripts/build_index.py",
        "--reference", pipeline_dir / "ref.fasta",
        "--output",    pkl,
        "--log",       log,
    ])
    with log.open() as fh:
        log_data = json.load(fh)
    assert "build_time_seconds" in log_data
    assert "reference_length"   in log_data
    assert "index_size_bytes"   in log_data
    assert log_data["reference_length"] == len(TINY_GENOME)


def test_full_pipeline_map_reads(pipeline_dir):
    """Simulate → index → map → check CSV output."""
    fastq = pipeline_dir / "reads.fastq"
    truth = pipeline_dir / "truth.csv"
    pkl   = pipeline_dir / "index.pkl"
    csv_  = pipeline_dir / "results.csv"

    _run([
        REPO / "scripts/simulate_reads.py",
        "--reference",    pipeline_dir / "ref.fasta",
        "--num-reads",    "10",
        "--read-length",  "8",
        "--no-reverse",
        "--output-fastq", fastq,
        "--output-truth", truth,
    ])
    _run([
        REPO / "scripts/build_index.py",
        "--reference", pipeline_dir / "ref.fasta",
        "--output",    pkl,
    ])
    result = _run([
        REPO / "scripts/map_reads.py",
        "--index",    pkl,
        "--reads",    fastq,
        "--output",   csv_,
        "--no-reverse",
    ])
    assert result.returncode == 0, result.stderr
    assert csv_.exists()
    with csv_.open() as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 10
    assert "read_id"       in rows[0]
    assert "mapped"        in rows[0]
    assert "status"        in rows[0]
    assert "best_position" in rows[0]


def test_full_pipeline_with_evaluation(pipeline_dir):
    """Full pipeline including evaluation against ground truth."""
    fastq    = pipeline_dir / "reads.fastq"
    truth    = pipeline_dir / "truth.csv"
    pkl      = pipeline_dir / "index.pkl"
    csv_out  = pipeline_dir / "results.csv"
    eval_out = pipeline_dir / "eval.json"

    _run([
        REPO / "scripts/simulate_reads.py",
        "--reference",    pipeline_dir / "ref.fasta",
        "--num-reads",    "15",
        "--read-length",  "8",
        "--no-reverse",
        "--output-fastq", fastq,
        "--output-truth", truth,
    ])
    _run([
        REPO / "scripts/build_index.py",
        "--reference", pipeline_dir / "ref.fasta",
        "--output",    pkl,
    ])
    result = _run([
        REPO / "scripts/map_reads.py",
        "--index",        pkl,
        "--reads",        fastq,
        "--output",       csv_out,
        "--ground-truth", truth,
        "--evaluation",   eval_out,
        "--no-reverse",
    ])
    assert result.returncode == 0, result.stderr
    assert eval_out.exists()
    with eval_out.open() as fh:
        eval_data = json.load(fh)
    assert "precision"       in eval_data
    assert "recall"          in eval_data
    assert "f1"              in eval_data
    assert eval_data["recall"] == 1.0    # exact reads on forward → perfect recall


def test_map_reads_log_fields(pipeline_dir):
    fastq = pipeline_dir / "reads.fastq"
    pkl   = pipeline_dir / "index.pkl"
    log   = pipeline_dir / "map_log.json"

    _run([
        REPO / "scripts/simulate_reads.py",
        "--reference",    pipeline_dir / "ref.fasta",
        "--num-reads",    "5",
        "--read-length",  "8",
        "--no-reverse",
        "--output-fastq", fastq,
        "--output-truth", pipeline_dir / "truth.csv",
    ])
    _run([
        REPO / "scripts/build_index.py",
        "--reference", pipeline_dir / "ref.fasta",
        "--output",    pkl,
    ])
    _run([
        REPO / "scripts/map_reads.py",
        "--index",  pkl,
        "--reads",  fastq,
        "--output", pipeline_dir / "results.csv",
        "--log",    log,
    ])
    with log.open() as fh:
        log_data = json.load(fh)
    assert "n_reads"          in log_data
    assert "n_mapped"         in log_data
    assert "elapsed_seconds"  in log_data
    assert "reads_per_second" in log_data
    assert log_data["n_reads"] == 5
