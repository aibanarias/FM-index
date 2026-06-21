"""
utils.py — Shared helpers used across multiple modules.
"""

from __future__ import annotations

import re

# Mapping table for complement: A↔T, C↔G, upper and lower case.
_COMPLEMENT: dict[int, int] = str.maketrans("ACGTacgt", "TGCAtgca")


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence.

    Parameters
    ----------
    seq:
        DNA sequence (may contain ACGT, lowercase, and N).

    Returns
    -------
    str
        Reverse complement. N is complemented to N.

    """
    return seq.translate(_COMPLEMENT)[::-1]


def add_sentinel(text: str, sentinel: str = "$") -> str:
    """Append *sentinel* to *text* if not already present.

    The suffix array algorithms require that the text ends with a
    character that is lexicographically smaller than all others.
    '$' (ASCII 36) is smaller than 'A' (65), satisfying this.
    """
    if text.endswith(sentinel):
        return text
    return text + sentinel


def strip_sentinel(text: str, sentinel: str = "$") -> str:
    """Remove the trailing sentinel character from *text*."""
    if text.endswith(sentinel):
        return text[:-1]
    return text


def replace_n(seq: str, replacement: str = "A") -> str:
    """Replace all N (ambiguous) bases with *replacement*.

    Uses a deterministic replacement (default 'A') to ensure reproducibility.

    Parameters
    ----------
    seq:
        Input sequence, may contain N or n.
    replacement:
        Character to substitute. Must be one of {A, C, G, T}.
    """
    if replacement not in {"A", "C", "G", "T"}:
        raise ValueError(f"replacement must be A/C/G/T, got {replacement!r}")
    return re.sub(r"[Nn]", replacement, seq)


def remove_n(seq: str) -> str:
    """Remove all N (ambiguous) bases from *seq*.

    Note: this changes sequence coordinates. Use with caution when
    positions need to correspond to the original genome.
    """
    return re.sub(r"[Nn]", "", seq)


def count_mismatches(seq1: str, seq2: str) -> int:
    """Count the number of positions where *seq1* and *seq2* differ.

    Parameters
    ----------
    seq1, seq2:
        Sequences of the same length.

    Raises
    ------
    ValueError
        If the sequences have different lengths.
    """
    if len(seq1) != len(seq2):
        raise ValueError(
            f"Sequences must be the same length ({len(seq1)} vs {len(seq2)})"
        )
    return sum(a != b for a, b in zip(seq1, seq2))


def hamming_distance(seq1: str, seq2: str) -> int:
    """Alias for count_mismatches(); more descriptive name for use in
    mismatch-tolerant search contexts."""
    return count_mismatches(seq1, seq2)
