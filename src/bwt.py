"""
bwt.py — Burrows-Wheeler Transform.

The BWT is derived from the suffix array using the standard formula:
  BWT[i] = text[SA[i] - 1]  (with '$' when SA[i] == 0)

Extracted as a standalone module to improve testability and separation
of concerns.
"""

from __future__ import annotations


def build_bwt(text: str, suffix_array: list[int]) -> str:
    """Derive the Burrows-Wheeler Transform from *text* and its suffix array.

    Parameters
    ----------
    text:
        The reference sequence. Must end with '$'.
    suffix_array:
        The suffix array of *text* (as returned by build_suffix_array()).

    Returns
    -------
    str
        The BWT string, same length as *text*.

    Examples
    --------
    >>> sa = build_suffix_array_naive("banana$")
    >>> build_bwt("banana$", sa)
    'annb$aa'

    """
    if not text.endswith("$"):
        raise ValueError("text must end with the sentinel character '$'")
    bwt_chars: list[str] = []
    for sa_val in suffix_array:
        if sa_val == 0:
            bwt_chars.append("$")
        else:
            bwt_chars.append(text[sa_val - 1])
    return "".join(bwt_chars)
