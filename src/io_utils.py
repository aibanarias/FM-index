"""
io_utils.py — FASTA and FASTQ parsers.

Design notes:
  - load_fasta() returns a dict {name: sequence} supporting multi-contig references.
  - load_fastq() is a generator to avoid loading all reads into RAM at once.
  - N bases are NOT silently replaced or removed; callers decide how to handle them.
  - Proper error handling on missing / malformed files.
"""

from __future__ import annotations
from pathlib import Path
from typing import Generator


# ---------------------------------------------------------------------------
# FASTA
# ---------------------------------------------------------------------------

def load_fasta(path: str | Path) -> dict[str, str]:
    """Parse a FASTA file and return a mapping of sequence name → sequence.

    Parameters
    ----------
    path:
        Path to the FASTA file (plain text, not gzipped).

    Returns
    -------
    dict[str, str]
        Keys are the first word of each header line (without the leading '>').
        Values are the concatenated sequence in uppercase.

    Raises
    ------
    FileNotFoundError
        If *path* does not exist.
    ValueError
        If the file is empty or contains no valid FASTA records.

    """
    # TODO: add support for gzipped .fa.gz files
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"FASTA file not found: {path}")

    sequences: dict[str, str] = {}
    current_name: str | None = None
    current_seq: list[str] = []

    with path.open() as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_name is not None:
                    sequences[current_name] = "".join(current_seq).upper()
                current_name = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)

    if current_name is not None:
        sequences[current_name] = "".join(current_seq).upper()

    if not sequences:
        raise ValueError(f"No FASTA records found in {path}")

    return sequences


def load_fasta_single(path: str | Path) -> tuple[str, str]:
    """Convenience wrapper for single-contig FASTA files.

    Returns
    -------
    tuple[str, str]
        (contig_name, sequence)

    Raises
    ------
    ValueError
        If the file contains more than one contig.
    """
    records = load_fasta(path)
    if len(records) != 1:
        raise ValueError(
            f"Expected a single-contig FASTA, got {len(records)} contigs in {path}"
        )
    name, seq = next(iter(records.items()))
    return name, seq


# ---------------------------------------------------------------------------
# FASTQ
# ---------------------------------------------------------------------------

def load_fastq(path: str | Path) -> Generator[tuple[str, str, str], None, None]:
    """Lazily parse a FASTQ file, yielding one read at a time.

    Yields
    ------
    tuple[str, str, str]
        (read_name, sequence, quality_string)
        read_name is the first word of the '@' header (without '@').

    Raises
    ------
    FileNotFoundError
        If *path* does not exist.
    ValueError
        If a record is malformed (wrong number of lines, length mismatch).

    """
    # TODO: add support for gzipped .fastq.gz files
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"FASTQ file not found: {path}")

    with path.open() as fh:
        while True:
            header = fh.readline().strip()
            if not header:
                break
            seq = fh.readline().strip()
            plus = fh.readline().strip()
            qual = fh.readline().strip()

            if not header.startswith("@"):
                raise ValueError(f"Expected '@' header, got: {header!r}")
            if plus != "+" and not plus.startswith("+"):
                raise ValueError(f"Expected '+' separator, got: {plus!r}")
            if len(seq) != len(qual):
                raise ValueError(
                    f"Sequence/quality length mismatch for read {header!r}: "
                    f"{len(seq)} vs {len(qual)}"
                )

            name = header[1:].split()[0]
            yield name, seq.upper(), qual


def load_fastq_list(path: str | Path) -> tuple[list[str], list[str], list[str]]:
    """Load all reads from a FASTQ file into three parallel lists.

    Returns
    -------
    tuple[list[str], list[str], list[str]]
        (names, sequences, qualities)

    Notes
    -----
    Use load_fastq() instead when the file is large, to avoid RAM pressure.
    """
    names, seqs, quals = [], [], []
    for name, seq, qual in load_fastq(path):
        names.append(name)
        seqs.append(seq)
        quals.append(qual)
    return names, seqs, quals


# ---------------------------------------------------------------------------
# SAM output helpers (minimal, spec-compliant subset)
# ---------------------------------------------------------------------------

SAM_HEADER_VERSION = "1.6"


def write_sam_header(fh, ref_name: str, ref_len: int, command: str = "") -> None:
    """Write the three mandatory SAM header lines to *fh*.

    Fields are tab-separated ('\\t') as required by the SAM specification.
    """
    fh.write(f"@HD\tVN:{SAM_HEADER_VERSION}\tSO:unsorted\n")
    fh.write(f"@SQ\tSN:{ref_name}\tLN:{ref_len}\n")
    fh.write(f"@PG\tID:fmindex-mapper\tPN:fmindex-mapper\tVN:0.1\tCL:{command}\n")


def write_sam_record(
    fh,
    read_name: str,
    flag: int,
    ref_name: str,
    pos: int,
    mapq: int,
    cigar: str,
    seq: str,
    qual: str,
) -> None:
    """Write one SAM alignment record to *fh*.

    Fields are tab-separated ('\\t') as required by the SAM specification.
    pos is 1-based as required by the SAM specification.
    """
    fields = [
        read_name,
        str(flag),
        ref_name,
        str(pos),        # 1-based
        str(mapq),
        cigar,
        "*",             # RNEXT
        "0",             # PNEXT
        "0",             # TLEN
        seq,
        qual,
    ]
    fh.write("\t".join(fields) + "\n")
