"""
fm_index.py — FM-index construction and exact backward search.

Implements the standard backward search algorithm at O(m) time with O(1)
rank queries via the OCC prefix-count table. Key design decisions:
  - The full LF array is NOT precomputed; rank queries are answered
    directly from occ[c][i] to keep construction at O(n) space.
  - FMIndex is a plain class whose __init__ accepts the raw genome text
    and builds all structures (SA, BWT, OCC, C) internally.

Structures
----------
  occ[c][i]  — number of occurrences of character c in BWT[0..i-1]
               (prefix count; occ[c][0] == 0 always)
  C[c]       — total number of characters lexicographically < c in BWT
"""

from __future__ import annotations


# ---------------------------------------------------------------------------
# FMIndex class
# ---------------------------------------------------------------------------

class FMIndex:
    """All FM-index structures for a reference sequence.

    Attributes
    ----------
    sa      : suffix array — sa[i] is the start of the i-th smallest suffix
    bwt     : Burrows-Wheeler Transform string
    occ     : prefix-count table — occ[c][i] = # of c in bwt[0..i-1]
    C       : C[c] = # chars in bwt lexicographically < c
    alphabet: set of characters present in the BWT
    """

    def __init__(self, text: str) -> None:
        """Build all FM-index structures from *text* (genome with or without '$')."""
        if not text.endswith("$"):
            text = text + "$"
        n = len(text)
        self.sa: list[int] = sorted(range(n), key=lambda i: text[i:])
        self.bwt: str = "".join(
            text[s - 1] if s > 0 else "$" for s in self.sa
        )
        self.occ, _totals = build_occ(self.bwt)
        self.C: dict[str, int] = build_C(_totals)
        self.alphabet: frozenset[str] = frozenset(self.bwt)


# ---------------------------------------------------------------------------
# Construction helpers
# ---------------------------------------------------------------------------

def build_occ(bwt: str) -> tuple[dict[str, list[int]], dict[str, int]]:
    """Build the OCC prefix-count table and character totals from *bwt*.

    Returns
    -------
    occ:
        occ[c] is a list of length len(bwt)+1 where occ[c][i] is the number
        of occurrences of c in bwt[0..i-1].  occ[c][0] == 0 always.
    totals:
        totals[c] == occ[c][len(bwt)] — total count of c in bwt.

    """
    totals: dict[str, int] = {c: 0 for c in set(bwt)}
    occ: dict[str, list[int]] = {c: [0] * (len(bwt) + 1) for c in totals}
    for i, char in enumerate(bwt):
        for c in totals:
            occ[c][i + 1] = occ[c][i]
        occ[char][i + 1] += 1
        totals[char] += 1
    return occ, totals


def build_C(totals: dict[str, int]) -> dict[str, int]:
    """Build C[c] = # characters in BWT lexicographically strictly < c.

    """
    C: dict[str, int] = {}
    cumulative = 0
    for c in sorted(totals.keys()):
        C[c] = cumulative
        cumulative += totals[c]
    return C


def build_fm_index(bwt: str, sa: list[int]) -> FMIndex:
    """Create an FMIndex from a pre-built BWT and suffix array.

    Useful when BWT/SA have already been computed externally (e.g., loaded
    from disk).  For new construction prefer FMIndex(genome_text) directly.
    """
    idx: FMIndex = object.__new__(FMIndex)
    idx.bwt = bwt
    idx.sa = sa
    idx.occ, _totals = build_occ(bwt)
    idx.C = build_C(_totals)
    idx.alphabet = frozenset(bwt)
    return idx


# ---------------------------------------------------------------------------
# Backward search — O(m) exact matching
# ---------------------------------------------------------------------------

def backward_search(index: FMIndex, pattern: str) -> tuple[int, int]:
    """Find the SA interval [sp, ep) of all occurrences of *pattern*.

    Uses the standard O(m) backward search (Ferragina & Manzini, 2000):

        sp, ep = 0, n
        for c in reversed(pattern):
            sp = C[c] + occ[c][sp]
            ep = C[c] + occ[c][ep]
            if sp >= ep: return (0, 0)
        return (sp, ep)

    occ[c][i] is the prefix-count convention (# of c in bwt[0..i-1]).

    Returns
    -------
    (sp, ep) half-open interval; ep - sp is the number of occurrences.
    Returns (0, 0) when the pattern is absent.

    Standard O(m) backward search (Ferragina & Manzini, 2000).
    """
    sp = 0
    ep = len(index.bwt)
    for c in reversed(pattern):
        if c not in index.C:
            return (0, 0)
        sp = index.C[c] + index.occ[c][sp]
        ep = index.C[c] + index.occ[c][ep]
        if sp >= ep:
            return (0, 0)
    return (sp, ep)


def locate(index: FMIndex, pattern: str) -> list[int]:
    """Return all 0-based genome positions where *pattern* occurs exactly.

    Returns an empty list when the pattern is absent.
    """
    sp, ep = backward_search(index, pattern)
    if ep <= sp:
        return []
    return sorted(index.sa[sp:ep])
