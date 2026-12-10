"""Amino acid composition and diversity metrics."""

from __future__ import annotations

import math
from collections import Counter

__all__ = [
    "shannon_entropy_bits",
    "top_n_fraction",
    "alanine_fraction",
    "composition",
    "NATURAL_GLOBULAR_ENTROPY_BITS",
    "MAX_ENTROPY_BITS",
]

NATURAL_GLOBULAR_ENTROPY_BITS = 4.1

MAX_ENTROPY_BITS = math.log2(20)


def shannon_entropy_bits(sequence: str) -> float:
    """Return composition entropy in bits. Residue order has no effect."""
    if not sequence:
        return 0.0
    counts = Counter(sequence)
    n = len(sequence)
    return -sum((c / n) * math.log2(c / n) for c in counts.values())


def top_n_fraction(sequence: str, n: int = 2) -> float:
    """Fraction of the sequence taken by its ``n`` most common residues."""
    if not sequence:
        return 0.0
    counts = Counter(sequence).most_common(n)
    return sum(c for _, c in counts) / len(sequence)


def alanine_fraction(sequence: str) -> float:
    """Return the fraction of alanine residues."""
    if not sequence:
        return 0.0
    return sequence.count("A") / len(sequence)


def composition(sequence: str) -> dict[str, float]:
    """Per-residue frequencies, highest first."""
    if not sequence:
        return {}
    n = len(sequence)
    counts = Counter(sequence).most_common()
    return {aa: c / n for aa, c in counts}
