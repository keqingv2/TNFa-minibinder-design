"""Measure backbone geometry from alpha-carbon coordinates."""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass

__all__ = [
    "Coord",
    "BackboneGeometry",
    "end_to_end_a",
    "radius_of_gyration_a",
    "expected_rg_a",
    "ideal_rod_length_a",
    "helical_mask",
    "helical_segments",
    "helix_fraction",
    "chain_breaks",
    "describe",
    "RISE_PER_RESIDUE_A",
    "HELIX_I_TO_I4_A",
]

Coord = tuple[float, float, float]

# Use the original 93 Å reference for a 58-residue helix.
RISE_PER_RESIDUE_A = 1.60

# CA spacing between residues i and i+4 in an alpha helix.
HELIX_I_TO_I4_A = 6.2
HELIX_I_TO_I4_TOL_A = 1.3

# Expected spacing between consecutive CA atoms.
CA_CA_A = 3.80
CA_CA_TOL_A = 0.5


@dataclass(frozen=True)
class BackboneGeometry:
    """Geometry measurements for one backbone."""

    n_residues: int
    end_to_end_a: float
    rg_a: float
    expected_rg_a: float
    ideal_rod_a: float
    n_segments: int
    helix_fraction: float
    n_chain_breaks: int

    @property
    def end_to_end_ratio(self) -> float:
        """Observed extension over an ideal rod. Rod ~0.95, bundle ~0.2-0.3."""
        return self.end_to_end_a / self.ideal_rod_a if self.ideal_rod_a else 0.0

    @property
    def rg_ratio(self) -> float:
        """Observed Rg over the globular expectation. 1.0 is compact."""
        return self.rg_a / self.expected_rg_a if self.expected_rg_a else 0.0

    @property
    def is_single_helix(self) -> bool:
        """Check for a single helical segment with near-rod extension."""
        return self.n_segments <= 1 and self.end_to_end_ratio >= 0.85


def _dist(a: Coord, b: Coord) -> float:
    return math.dist(a, b)


def end_to_end_a(coords: Sequence[Coord]) -> float:
    """First CA to last CA."""
    if len(coords) < 2:
        return 0.0
    return _dist(coords[0], coords[-1])


def radius_of_gyration_a(coords: Sequence[Coord]) -> float:
    """Root mean square distance of CA atoms from their centroid."""
    if not coords:
        return 0.0
    n = len(coords)
    centre = tuple(sum(c[i] for c in coords) / n for i in range(3))
    return math.sqrt(sum(_dist(c, centre) ** 2 for c in coords) / n)


def expected_rg_a(n_residues: int) -> float:
    """Globular expectation, ``2.2 * N**0.38``."""
    return 2.2 * (n_residues ** 0.38) if n_residues > 0 else 0.0


def ideal_rod_length_a(
    n_residues: int, rise_a: float = RISE_PER_RESIDUE_A
) -> float:
    """End-to-end length of a straight helix of this many residues."""
    return n_residues * rise_a


def helical_mask(
    coords: Sequence[Coord],
    target_a: float = HELIX_I_TO_I4_A,
    tol_a: float = HELIX_I_TO_I4_TOL_A,
) -> list[bool]:
    """Flag helices by i to i+4 CA distance. The last four residues default to False."""
    mask = [False] * len(coords)
    for i in range(len(coords) - 4):
        if abs(_dist(coords[i], coords[i + 4]) - target_a) <= tol_a:
            mask[i] = True
    return mask


def helical_segments(
    coords: Sequence[Coord],
    min_run: int = 4,
    min_gap: int = 2,
) -> int:
    """Count helical runs of at least ``min_run``, separated by ``min_gap``."""
    mask = helical_mask(coords)
    runs: list[tuple[int, int]] = []
    start: int | None = None
    for i, flag in enumerate(mask):
        if flag and start is None:
            start = i
        elif not flag and start is not None:
            runs.append((start, i - 1))
            start = None
    if start is not None:
        runs.append((start, len(mask) - 1))

    runs = [r for r in runs if (r[1] - r[0] + 1) >= min_run]
    if not runs:
        return 0

    merged = 1
    for prev, cur in zip(runs, runs[1:], strict=False):
        if (cur[0] - prev[1] - 1) >= min_gap:
            merged += 1
    return merged


def helix_fraction(coords: Sequence[Coord]) -> float:
    """Fraction of residues flagged as helical."""
    mask = helical_mask(coords)
    return sum(mask) / len(mask) if mask else 0.0


def chain_breaks(
    coords: Sequence[Coord], spacing_a: float = CA_CA_A, tol_a: float = CA_CA_TOL_A
) -> int:
    """Consecutive CA pairs outside the expected spacing."""
    return sum(
        1
        for a, b in zip(coords, coords[1:], strict=False)
        if abs(_dist(a, b) - spacing_a) > tol_a
    )


def describe(coords: Sequence[Coord]) -> BackboneGeometry:
    """Compute geometry metrics for one backbone."""
    n = len(coords)
    return BackboneGeometry(
        n_residues=n,
        end_to_end_a=end_to_end_a(coords),
        rg_a=radius_of_gyration_a(coords),
        expected_rg_a=expected_rg_a(n),
        ideal_rod_a=ideal_rod_length_a(n),
        n_segments=helical_segments(coords),
        helix_fraction=helix_fraction(coords),
        n_chain_breaks=chain_breaks(coords),
    )
