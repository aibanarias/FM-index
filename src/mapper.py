"""
mapper.py — Exact-match short-read mapper using FM-index.

Design notes:
  - Needleman-Wunsch, seed clustering, and mismatch search are NOT used.
    For Illumina short reads, an exact match at O(m) is both sufficient
    and orders of magnitude faster.
  - Both strands are supported: forward is tried first; reverse complement
    is only tried if the forward search yields no hits.
  - All state is encapsulated in the ReadMapper class (no global variables).
  - MAPQ semantics: "unique" ↔ 255, "multi" ↔ 0 (simplified, no full
    mapping-quality calculation needed for this project).
"""

from __future__ import annotations

from .fm_index import FMIndex, locate
from .utils import reverse_complement


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def classify_mapping(positions: list[int]) -> str:
    """Return 'unique', 'multi', or 'unmapped' based on hit count."""
    if not positions:
        return "unmapped"
    return "unique" if len(positions) == 1 else "multi"


# ---------------------------------------------------------------------------
# ReadMapper class
# ---------------------------------------------------------------------------

class ReadMapper:
    """Exact-match short-read mapper backed by an FM-index.

    Parameters
    ----------
    reference:
        Reference genome (without '$' sentinel).
    allow_reverse_complement:
        When True, the reverse complement of the read is searched whenever
        the forward search yields no hits.
    """

    def __init__(self, reference: str, allow_reverse_complement: bool = True) -> None:
        self._reference = reference
        self._index = FMIndex(reference)
        self.allow_reverse_complement = allow_reverse_complement

    # ------------------------------------------------------------------
    # Single-read mapping
    # ------------------------------------------------------------------

    def map_read(self, read_id: str, sequence: str) -> dict:
        """Map one read against the reference.

        Parameters
        ----------
        read_id:
            Read identifier (from FASTQ header).
        sequence:
            Read sequence (any case; converted to uppercase internally).

        Returns
        -------
        dict with keys:
            read_id, sequence, mapped, status, positions, best_position,
            strand, num_hits, mismatches, read_length.
        """
        if not sequence:
            return {
                "read_id": read_id,
                "sequence": "",
                "mapped": False,
                "status": "unmapped",
                "positions": [],
                "best_position": None,
                "strand": None,
                "num_hits": 0,
                "mismatches": 0,
                "read_length": 0,
            }

        seq = sequence.upper()

        # Forward strand
        positions = sorted(locate(self._index, seq))
        strand: str | None = "+" if positions else None

        # Reverse complement (only if forward yielded nothing)
        if not positions and self.allow_reverse_complement:
            rc_seq = reverse_complement(seq)
            positions = sorted(locate(self._index, rc_seq))
            if positions:
                strand = "-"

        return {
            "read_id": read_id,
            "sequence": seq,
            "mapped": bool(positions),
            "status": classify_mapping(positions),
            "positions": positions,
            "best_position": positions[0] if positions else None,
            "strand": strand,
            "num_hits": len(positions),
            "mismatches": 0,
            "read_length": len(seq),
        }

    # ------------------------------------------------------------------
    # Batch mapping
    # ------------------------------------------------------------------

    def map_reads(self, reads: list[dict]) -> list[dict]:
        """Map a list of reads.

        Parameters
        ----------
        reads:
            Each element is a dict with at least 'id' (or 'name') and
            'sequence' (or 'seq') keys, compatible with the dicts
            produced by io_utils or simulator.

        Returns
        -------
        list[dict]
            One result dict per read (same order as input).
        """
        results: list[dict] = []
        for read in reads:
            read_id: str = read.get("id") or read.get("name") or ""
            sequence: str = read.get("sequence") or read.get("seq") or ""
            results.append(self.map_read(read_id, sequence))
        return results
