"""
naive.py — Brute-force (naive) exact-match search.

This module provides a sliding-window exact-match search that runs in
O(n·m) time and O(1) extra space. It serves two purposes:

  1. Benchmark baseline: establishes the "without index" cost that the
     FM-index is measured against.
  2. Ground truth: because it is trivially correct, it is used to validate
     the FM-index mapper during testing.
"""

from __future__ import annotations

from .utils import reverse_complement


def naive_search(genome: str, pattern: str) -> list[int]:
    """Find all exact occurrences of *pattern* in *genome*.

    Parameters
    ----------
    genome:
        The reference sequence (uppercase DNA, no '$' sentinel).
    pattern:
        The query string (short read or seed).

    Returns
    -------
    list[int]
        Sorted list of 0-based start positions. Empty list if not found.

    Complexity
    ----------
    Time:  O(n · m)  where n = len(genome), m = len(pattern)
    Space: O(1)  (excluding the output list)
    """
    if not pattern or len(pattern) > len(genome):
        return []
    n, m = len(genome), len(pattern)
    return [i for i in range(n - m + 1) if genome[i : i + m] == pattern]


def naive_search_both_strands(
    genome: str, pattern: str
) -> list[tuple[int, str]]:
    """Search *pattern* on both the forward and reverse-complement strands.

    Returns
    -------
    list[tuple[int, str]]
        List of (position, strand) tuples. position is 0-based.
        strand is '+' for forward, '-' for reverse complement.
        Sorted by position.
    """
    results: list[tuple[int, str]] = []
    for pos in naive_search(genome, pattern):
        results.append((pos, "+"))
    rc = reverse_complement(pattern)
    if rc != pattern:
        for pos in naive_search(genome, rc):
            results.append((pos, "-"))
    results.sort(key=lambda x: x[0])
    return results


def naive_search_strand_aware(
    genome: str,
    pattern: str,
    allow_rc: bool = True,
) -> tuple[list[int], str | None]:
    """Mirror ReadMapper's strand priority: forward first, RC only as fallback.

    Returns
    -------
    (positions, strand)
        positions: sorted list of 0-based hit positions
        strand: '+', '-', or None (unmapped)
    """
    fwd = naive_search(genome, pattern.upper())
    if fwd:
        return sorted(fwd), "+"
    if allow_rc:
        rc = reverse_complement(pattern.upper())
        rev = naive_search(genome, rc)
        if rev:
            return sorted(rev), "-"
    return [], None


def naive_map_reads(
    genome: str,
    reads: list[tuple[str, str, str]],
) -> list[dict]:
    """Map a list of reads against *genome* using naive search.

    Parameters
    ----------
    genome:
        Reference sequence (no '$').
    reads:
        List of (read_name, sequence, quality) tuples.

    Returns
    -------
    list[dict]
        One entry per read:
        {'name': str, 'hits': list[tuple[int, str]], 'mapped': bool}
    """
    results = []
    for read_name, seq, _qual in reads:
        hits = naive_search_both_strands(genome, seq)
        results.append({
            "name": read_name,
            "hits": hits,
            "mapped": len(hits) > 0,
        })
    return results
