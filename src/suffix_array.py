"""
suffix_array.py — Suffix array construction and persistence.

Implementation notes:
  - N bases are NOT randomised; caller must pre-process the sequence.
  - The SA is saved/loaded as a binary NumPy array (.npy) for compact
    storage and fast loading on large genomes.
  - build_suffix_array() exposes the algorithm as a pure function that
    returns a list[int] without side effects.
  - build_suffix_array_naive() is an O(n² log n) reference implementation
    used in unit tests to validate the main construction.

  Academic note: the current construction uses Python's built-in sort
  (Timsort), which is O(n² log n) in the worst case for suffix arrays.
  This prioritises clarity over industrial scalability; it is practical
  for reference prefixes up to ~50,000 bp.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def build_suffix_array(text: str, substring_len: int = 100) -> list[int]:
    """Build a suffix array for *text*.

    Uses Python's built-in Timsort on explicit suffix slices:
        SA = sorted(range(n), key=lambda i: text[i:])

    Complexity: O(n² log n) in the worst case — O(n log n) comparisons
    (Timsort), each suffix comparison O(n) in the worst case for Python
    string slices.  Practical limit: ~50,000 bp on a standard laptop.

    The *substring_len* parameter is accepted for API compatibility but
    has no effect on this implementation.

    Parameters
    ----------
    text:
        The reference sequence. Must end with '$' (appended internally if
        missing). Should not contain 'N'; replace/remove them beforehand.
    substring_len:
        Accepted for API compatibility; not used in this implementation.

    Returns
    -------
    list[int]
        Suffix array: SA[i] is the start position of the i-th
        lexicographically smallest suffix.
    """
    if not text.endswith("$"):
        text = text + "$"
    n = len(text)
    return sorted(range(n), key=lambda i: text[i:])


def build_suffix_array_naive(text: str) -> list[int]:
    """Build a suffix array by sorting all suffixes directly.

    Complexity: O(n² log n) time, O(n) extra space.
    Only suitable for short sequences (≤ ~50 000 characters).
    Used in unit tests to validate build_suffix_array().

    Parameters
    ----------
    text:
        The reference sequence. '$' is appended internally if missing.
    """
    if not text.endswith("$"):
        text = text + "$"
    n = len(text)
    return sorted(range(n), key=lambda i: text[i:])


# ---------------------------------------------------------------------------
# Persistence
# ---------------------------------------------------------------------------

def save_suffix_array(sa: list[int], path: str | Path) -> None:
    """Save a suffix array to a binary NumPy file (.npy).

    Uses NumPy binary format for compact storage and fast loading.

    Parameters
    ----------
    sa:
        The suffix array to save.
    path:
        Destination file. The '.npy' extension is added if absent.
    """
    path = Path(path)
    if path.suffix != ".npy":
        path = path.with_suffix(".npy")
    np.save(path, np.array(sa, dtype=np.int32))


def load_suffix_array(path: str | Path) -> list[int]:
    """Load a suffix array previously saved with save_suffix_array().

    Parameters
    ----------
    path:
        Path to the .npy file.

    Returns
    -------
    list[int]
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Suffix array file not found: {path}")
    return np.load(path).tolist()
