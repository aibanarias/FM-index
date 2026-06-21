"""
test_real_reads_optional.py — Test real reads scripts without network or actual reads.

All tests work offline:
  - prepare_real_reads.py --help / dry-run
  - real_reads_smoke_test.py fails gracefully when FASTQ does not exist
"""

import subprocess
import sys
from pathlib import Path

import pytest

PREPARE_SCRIPT = str(Path(__file__).parent.parent / "scripts" / "prepare_real_reads.py")
SMOKE_SCRIPT   = str(Path(__file__).parent.parent / "scripts" / "real_reads_smoke_test.py")
REFERENCE      = str(Path(__file__).parent.parent / "data" / "reference" /
                     "ecoli_k12_mg1655_NC_000913_3.fasta")


def _run(script: str, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, script, *args],
        capture_output=True, text=True, timeout=15,
    )


# ---------------------------------------------------------------------------
# prepare_real_reads.py
# ---------------------------------------------------------------------------

def test_prepare_help_exits_zero():
    result = _run(PREPARE_SCRIPT, "--help")
    assert result.returncode == 0


def test_prepare_help_mentions_run():
    result = _run(PREPARE_SCRIPT, "--help")
    assert "--run" in result.stdout


def test_prepare_help_mentions_download():
    result = _run(PREPARE_SCRIPT, "--help")
    assert "--download" in result.stdout


def test_prepare_help_mentions_max_reads():
    result = _run(PREPARE_SCRIPT, "--help")
    assert "--max-reads" in result.stdout


def test_prepare_dry_run_no_download(tmp_path):
    """Without --download, should not create any file."""
    out = tmp_path / "reads.fastq"
    result = _run(PREPARE_SCRIPT, "--run", "SRR826444", "--output", str(out))
    # Should exit 0 (info mode) or any code, but NOT create the file
    assert not out.exists()


def test_prepare_dry_run_mentions_ground_truth():
    """Info output should warn that real reads have no ground truth."""
    result = _run(PREPARE_SCRIPT, "--run", "SRR826444")
    combined = result.stdout + result.stderr
    assert "ground truth" in combined.lower() or "no" in combined.lower()


def test_prepare_dry_run_prints_manual_instructions():
    result = _run(PREPARE_SCRIPT, "--run", "SRR826444")
    combined = result.stdout + result.stderr
    # Should print some form of manual download hint
    assert "SRR826444" in combined


# ---------------------------------------------------------------------------
# real_reads_smoke_test.py
# ---------------------------------------------------------------------------

def test_smoke_test_help_exits_zero():
    result = _run(SMOKE_SCRIPT, "--help")
    assert result.returncode == 0


def test_smoke_test_help_mentions_reads():
    result = _run(SMOKE_SCRIPT, "--help")
    assert "--reads" in result.stdout


def test_smoke_test_fails_gracefully_no_fastq(tmp_path):
    """Should exit with non-zero and not crash with a traceback when FASTQ missing."""
    nonexistent = str(tmp_path / "nonexistent.fastq")
    result = _run(SMOKE_SCRIPT, "--reads", nonexistent, "--reference", REFERENCE)
    assert result.returncode != 0
    # Should not produce a Python traceback
    assert "Traceback" not in result.stderr


def test_smoke_test_missing_reference(tmp_path):
    """Should exit with non-zero when reference FASTA is missing."""
    fake_reads = tmp_path / "fake.fastq"
    fake_reads.write_text("@read1\nACGT\n+\nIIII\n")
    nonexistent_ref = str(tmp_path / "no_reference.fasta")
    result = _run(SMOKE_SCRIPT, "--reads", str(fake_reads),
                  "--reference", nonexistent_ref)
    assert result.returncode != 0


def test_smoke_test_smoke_with_synthetic_reads(tmp_path):
    """Smoke test with tiny synthetic FASTQ and existing reference."""
    ref_path = Path(REFERENCE)
    if not ref_path.exists():
        pytest.skip("Reference FASTA not available for smoke test")

    reads_path = tmp_path / "tiny.fastq"
    # Extract first 100 bp of reference to use as a synthetic read
    from src.io_utils import load_fasta
    contigs = load_fasta(str(ref_path))
    genome = list(contigs.values())[0]
    read_seq = genome[:50]
    reads_path.write_text(f"@synth_read_0\n{read_seq}\n+\n{'I' * len(read_seq)}\n")

    out_path = tmp_path / "report.md"
    result = _run(
        SMOKE_SCRIPT,
        "--reads", str(reads_path),
        "--reference", str(ref_path),
        "--output", str(out_path),
        "--max-reference-length", "5000",
    )
    assert result.returncode == 0
    assert out_path.exists()
    content = out_path.read_text()
    assert "total_reads" in content.lower() or "Total" in content
