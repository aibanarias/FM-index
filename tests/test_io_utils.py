"""
Tests for src/io_utils.py — FASTA/FASTQ parsers and SAM output helpers.
"""

import io
import pytest
import tempfile
from pathlib import Path

from src.io_utils import (
    load_fasta,
    load_fasta_single,
    load_fastq,
    load_fastq_list,
    write_sam_header,
    write_sam_record,
)


# ---------------------------------------------------------------------------
# FASTA tests
# ---------------------------------------------------------------------------

FASTA_SINGLE = ">chr1 test sequence\nACGTACGT\nACGT\n"
FASTA_MULTI  = ">chr1\nAAAA\n>chr2\nCCCC\n"
FASTA_EMPTY  = ""


def _write_tmp(content: str, suffix: str = ".fasta") -> Path:
    f = tempfile.NamedTemporaryFile(mode="w", suffix=suffix, delete=False)
    f.write(content)
    f.flush()
    return Path(f.name)


def test_load_fasta_single_contig():
    path = _write_tmp(FASTA_SINGLE)
    records = load_fasta(path)
    assert list(records.keys()) == ["chr1"]
    assert records["chr1"] == "ACGTACGTACGT"


def test_load_fasta_multi_contig():
    path = _write_tmp(FASTA_MULTI)
    records = load_fasta(path)
    assert set(records.keys()) == {"chr1", "chr2"}
    assert records["chr1"] == "AAAA"
    assert records["chr2"] == "CCCC"


def test_load_fasta_uppercase():
    path = _write_tmp(">seq\nacgtacgt\n")
    records = load_fasta(path)
    assert records["seq"] == "ACGTACGT"


def test_load_fasta_missing_file():
    with pytest.raises(FileNotFoundError):
        load_fasta("/nonexistent/path/genome.fasta")


def test_load_fasta_empty_file():
    path = _write_tmp(FASTA_EMPTY)
    with pytest.raises(ValueError, match="No FASTA records"):
        load_fasta(path)


def test_load_fasta_single_multi_raises():
    path = _write_tmp(FASTA_MULTI)
    with pytest.raises(ValueError, match="single-contig"):
        load_fasta_single(path)


# ---------------------------------------------------------------------------
# FASTQ tests
# ---------------------------------------------------------------------------

FASTQ_VALID = (
    "@read1 comment\nACGT\n+\nIIII\n"
    "@read2\nTTTT\n+\n!!!!\n"
)
FASTQ_BAD_QUAL_LEN = "@read1\nACGT\n+\nII\n"


def test_load_fastq_basic():
    path = _write_tmp(FASTQ_VALID, suffix=".fastq")
    reads = list(load_fastq(path))
    assert len(reads) == 2
    assert reads[0] == ("read1", "ACGT", "IIII")
    assert reads[1] == ("read2", "TTTT", "!!!!")


def test_load_fastq_name_strips_comment():
    path = _write_tmp("@r1 extra info\nAAAA\n+\nIIII\n", suffix=".fastq")
    reads = list(load_fastq(path))
    assert reads[0][0] == "r1"


def test_load_fastq_uppercase_sequence():
    path = _write_tmp("@r1\nacgt\n+\nIIII\n", suffix=".fastq")
    reads = list(load_fastq(path))
    assert reads[0][1] == "ACGT"


def test_load_fastq_quality_length_mismatch():
    path = _write_tmp(FASTQ_BAD_QUAL_LEN, suffix=".fastq")
    with pytest.raises(ValueError, match="length mismatch"):
        list(load_fastq(path))


def test_load_fastq_list():
    path = _write_tmp(FASTQ_VALID, suffix=".fastq")
    names, seqs, quals = load_fastq_list(path)
    assert names == ["read1", "read2"]
    assert seqs  == ["ACGT", "TTTT"]


# ---------------------------------------------------------------------------
# SAM output tests
# ---------------------------------------------------------------------------

def test_write_sam_header_uses_tabs():
    buf = io.StringIO()
    write_sam_header(buf, ref_name="chr1", ref_len=1000)
    lines = buf.getvalue().splitlines()
    assert lines[0].startswith("@HD")
    # All fields must be tab-separated
    for line in lines:
        assert "\t" in line, f"Expected tab in SAM header line: {line!r}"


def test_write_sam_record_uses_tabs():
    buf = io.StringIO()
    write_sam_record(buf, "r1", 0, "chr1", 1, 255, "100M", "ACGT"*25, "I"*100)
    line = buf.getvalue().strip()
    fields = line.split("\t")
    assert len(fields) == 11
    assert fields[0] == "r1"
    assert fields[3] == "1"    # pos 1-based


def test_write_sam_record_pos_is_1based():
    buf = io.StringIO()
    write_sam_record(buf, "r1", 0, "chr1", 5, 255, "10M", "A"*10, "I"*10)
    fields = buf.getvalue().strip().split("\t")
    assert fields[3] == "5"
