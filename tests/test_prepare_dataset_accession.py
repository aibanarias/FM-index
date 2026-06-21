"""
test_prepare_dataset_accession.py — Test prepare_dataset.py CLI without network.

All tests are offline: --help and --dry-run only.
"""

import subprocess
import sys
from pathlib import Path

import pytest


SCRIPT = str(Path(__file__).parent.parent / "scripts" / "prepare_dataset.py")


def _run(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, SCRIPT, *args],
        capture_output=True, text=True, timeout=15,
    )


def test_help_exits_zero():
    result = _run("--help")
    assert result.returncode == 0


def test_help_mentions_accession():
    result = _run("--help")
    assert "--accession" in result.stdout


def test_help_mentions_output():
    result = _run("--help")
    assert "--output" in result.stdout


def test_help_mentions_max_length():
    result = _run("--help")
    assert "--max-length" in result.stdout


def test_help_mentions_dry_run():
    result = _run("--help")
    assert "--dry-run" in result.stdout


def test_dry_run_phix174_exits_zero():
    result = _run("--dry-run", "--accession", "NC_001422.1",
                  "--output", "/tmp/phix_test.fasta")
    assert result.returncode == 0


def test_dry_run_lambda_exits_zero():
    result = _run("--dry-run", "--accession", "NC_001416.1",
                  "--output", "/tmp/lambda_test.fasta")
    assert result.returncode == 0


def test_dry_run_prints_accession():
    result = _run("--dry-run", "--accession", "NC_001422.1",
                  "--output", "/tmp/phix_test.fasta")
    combined = result.stdout + result.stderr
    assert "NC_001422.1" in combined


def test_dry_run_does_not_download(tmp_path):
    out = tmp_path / "should_not_exist.fasta"
    _run("--dry-run", "--accession", "NC_001422.1", "--output", str(out))
    assert not out.exists(), "dry-run should not create any file"


def test_dry_run_with_max_length():
    result = _run("--dry-run", "--accession", "NC_001422.1",
                  "--output", "/tmp/phix_test.fasta", "--max-length", "3000")
    assert result.returncode == 0


def test_default_accession_is_ecoli():
    result = _run("--dry-run")
    combined = result.stdout + result.stderr
    assert "NC_000913.3" in combined
