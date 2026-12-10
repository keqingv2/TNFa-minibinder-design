"""Estimate detection probability and upper bounds for runs with zero passes."""

from __future__ import annotations

import math
from dataclasses import dataclass

__all__ = [
    "PowerReport",
    "rule_of_three_bound",
    "probability_of_zero",
    "designs_for_detection",
    "effective_n",
    "assess",
    "SEQUENCE_LEVEL_CORRELATION",
    "BACKBONE_LEVEL_CORRELATION",
]

# Correlation between Rg ratio and RMSD at each sampling level.
SEQUENCE_LEVEL_CORRELATION = 0.68
BACKBONE_LEVEL_CORRELATION = 0.83


@dataclass(frozen=True)
class PowerReport:
    """Detection probabilities and pass rate bounds."""

    n_designs: int
    n_backbones: int
    n_passing: int
    smallest_detectable_rate: float
    bound_on_sequences: float
    bound_on_backbones: float

    @property
    def honest_bound(self) -> float:
        """Return the upper bound based on independent backbones."""
        return self.bound_on_backbones

    @property
    def is_informative(self) -> bool:
        """True if a design passed or the chance of zero passes at the target rate is at most 5%."""
        if self.n_passing:
            return True
        return probability_of_zero(self.smallest_detectable_rate, self.n_designs) <= 0.05


def rule_of_three_bound(n_trials: int) -> float:
    """Approximate the 95% upper bound after zero passes. Return 1.0 for zero trials."""
    if n_trials <= 0:
        return 1.0
    return min(3.0 / n_trials, 1.0)


def probability_of_zero(rate: float, n_trials: int) -> float:
    """Probability of seeing no passes in ``n_trials`` at this true rate."""
    if not 0.0 <= rate <= 1.0:
        raise ValueError(f"rate must be in [0, 1], got {rate}")
    if n_trials <= 0:
        return 1.0
    return (1.0 - rate) ** n_trials


def designs_for_detection(rate: float, confidence: float = 0.95) -> int:
    """Designs needed for a ``confidence`` chance of at least one pass."""
    if not 0.0 < rate < 1.0:
        raise ValueError(f"rate must be in (0, 1), got {rate}")
    if not 0.0 < confidence < 1.0:
        raise ValueError(f"confidence must be in (0, 1), got {confidence}")
    return math.ceil(math.log(1.0 - confidence) / math.log(1.0 - rate))


def effective_n(n_designs: int, n_backbones: int) -> int:
    """Count shared backbones once when the backbone count is available."""
    if n_backbones <= 0:
        return n_designs
    return min(n_designs, n_backbones)


def assess(
    n_designs: int,
    n_backbones: int,
    n_passing: int = 0,
    smallest_detectable_rate: float = 0.001,
) -> PowerReport:
    """Estimate detection power using counts before filtering."""
    return PowerReport(
        n_designs=n_designs,
        n_backbones=n_backbones,
        n_passing=n_passing,
        smallest_detectable_rate=smallest_detectable_rate,
        bound_on_sequences=rule_of_three_bound(n_designs),
        bound_on_backbones=rule_of_three_bound(effective_n(n_designs, n_backbones)),
    )
