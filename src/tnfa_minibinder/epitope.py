"""Evaluate candidate hotspot sets against the receptor footprint and structural constraints."""

from __future__ import annotations

from dataclasses import dataclass, field
from itertools import combinations
from pathlib import Path

from .conservation import OrthologTable
from .constants import RECEPTOR_SITE_STRETCH, TNFR2_GROUP_32, TNFR2_GROUP_86

__all__ = [
    "Residue",
    "HotspotSet",
    "Constraint",
    "load_residues",
    "load_distances",
    "find_hotspot_sets",
    "CONSTRAINTS",
]

GROUPS = {"32": frozenset(TNFR2_GROUP_32), "86": frozenset(TNFR2_GROUP_86)}


@dataclass(frozen=True)
class Residue:
    """Candidate residue with relative SASA by chain. Missing measurements are None."""

    resnum: int
    aa: str
    mouse_aa: str
    exposure: tuple[float | None, float | None, float | None]
    group: str | None  # "32", "86" or None
    fab: str  # "3WD5", "4G3Y", "both" or "none"
    conserved: bool | None = None

    @property
    def in_footprint(self) -> bool:
        return self.group is not None

    @property
    def in_receptor_stretch(self) -> bool:
        """Inside the 84-89 stretch named as the receptor site."""
        return self.resnum in RECEPTOR_SITE_STRETCH

    CHAIN_INDEX = {"A": 0, "B": 1, "C": 2}

    @property
    def min_exposure(self) -> float | None:
        """Lowest measured exposure across chains, or None if unmeasured."""
        measured = [e for e in self.exposure if e is not None]
        return min(measured) if measured else None

    def exposure_on(self, chain: str) -> float | None:
        """Exposure on one specific chain, or None if that chain is unmeasured."""
        index = self.CHAIN_INDEX.get(chain.upper())
        if index is None:
            return None
        return self.exposure[index]

    def exposed(self, min_exposure: float, chain: str | None = None) -> bool:
        """Check the specified chain or the minimum across chains. Missing exposure fails."""
        floor = self.min_exposure if chain is None else self.exposure_on(chain)
        return floor is not None and floor >= min_exposure


@dataclass(frozen=True)
class Constraint:
    """A named hotspot constraint and its explanation for the report."""

    name: str
    rationale: str


CONSTRAINTS: tuple[Constraint, ...] = (
    Constraint(
        "in_receptor_footprint",
        "Every member is a TNFR2 contact in 3ALQ. The antibody footprints "
        "were used first as a proxy and proved partial: no residue of the "
        "84-89 receptor stretch comes within 8 A of either Fab.",
    ),
    Constraint(
        "conserved_in_mouse",
        "Mouse cross-reactivity is the second-ranked criterion and the one "
        "secondary criterion with a defensible cheap proxy. Divergent "
        "positions are excluded before any backbone is generated, not "
        "filtered for afterwards.",
    ),
    Constraint(
        "solvent_exposed",
        "A binder cannot reach a buried residue. A84 reads 3-16% and Y141 "
        "~13%, which is what a partly buried residue gives; the chosen set "
        "is 68-97%.",
    ),
    Constraint(
        "mutually_reachable",
        "One 55-85 aa minibinder presents a finite interface. The ~25 A "
        "reach figure is an estimate, not a measured limit -- but the "
        "margin is comfortable in both directions, so the conclusion holds "
        "even if the true limit is 20 A or 35 A.",
    ),
    Constraint(
        "spans_protomer_junction",
        "The receptor site sits at the junction between two protomers, so a "
        "set confined to one chain does not address it. A33 is the only "
        "residue on any neighbouring protomer within 8 A of the C85-88 "
        "patch, which is why an alanine is in the set.",
    ),
)


@dataclass
class HotspotSet:
    """A candidate set of hotspots and the constraints it meets."""

    members: list[Residue] = field(default_factory=list)
    chains: dict[int, str] = field(default_factory=dict)
    max_span_a: float | None = None
    # True if any pair uses a patch bound in place of a measured distance.
    span_is_bounded: bool = False

    @property
    def labels(self) -> list[str]:
        return [f"{self.chains.get(r.resnum, '?')}{r.resnum}" for r in self.members]

    @property
    def in_footprint(self) -> list[Residue]:
        return [r for r in self.members if r.in_footprint]

    @property
    def divergent(self) -> list[Residue]:
        return [r for r in self.members if r.conserved is False]

    @property
    def unrecorded(self) -> list[Residue]:
        return [r for r in self.members if r.conserved is None]

    @property
    def min_exposure(self) -> float | None:
        """Lowest exposure in the set, each member read on its own chain."""
        floors = [
            r.exposure_on(self.chains.get(r.resnum, ""))
            for r in self.members
        ]
        measured = [f for f in floors if f is not None]
        return min(measured) if measured else None

    def spans_junction(self) -> bool:
        return len({self.chains.get(r.resnum) for r in self.members}) > 1

    def failures(
        self,
        min_exposure: float,
        max_span_a: float,
        require_junction: bool = True,
    ) -> list[str]:
        """Return all failed constraint names."""
        failed: list[str] = []
        if len(self.in_footprint) < len(self.members):
            failed.append("in_receptor_footprint")
        if self.divergent:
            failed.append("conserved_in_mouse")
        if not all(
            r.exposed(min_exposure, self.chains.get(r.resnum)) for r in self.members
        ):
            failed.append("solvent_exposed")
        if self.max_span_a is None or self.max_span_a > max_span_a:
            failed.append("mutually_reachable")
        if require_junction and not self.spans_junction():
            failed.append("spans_protomer_junction")
        return failed


def _parse_exposure(value: str) -> float | None:
    return None if value == "." else float(value)


def load_residues(
    path: str | Path, orthologs: OrthologTable | None = None
) -> list[Residue]:
    """Read the per-residue table, optionally annotating conservation."""
    residues: list[Residue] = []
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        resnum, aa, mouse, exp_a, exp_b, exp_c, group, fab = line.split("\t")
        conserved: bool | None = None
        if orthologs is not None:
            pos = orthologs.get(int(resnum))
            if pos is not None:
                conserved = pos.identical
        residues.append(
            Residue(
                resnum=int(resnum),
                aa=aa,
                mouse_aa=mouse,
                exposure=(
                    _parse_exposure(exp_a),
                    _parse_exposure(exp_b),
                    _parse_exposure(exp_c),
                ),
                group=None if group == "none" else group,
                fab=fab,
                conserved=conserved,
            )
        )
    return residues


def load_distances(path: str | Path) -> dict[frozenset[str], float]:
    """Read unordered CA pairs. Range labels such as C85-88 give upper bounds."""
    out: dict[frozenset[str], float] = {}
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        res_i, res_j, dist, _note = line.split("\t", 3)
        out[frozenset({res_i, res_j})] = float(dist)
    return out


def _parse_patch(label: str) -> tuple[str, int, int] | None:
    """Parse a patch label like ``C85-88`` into ``(chain, first, last)``."""
    if "-" not in label or len(label) < 2:
        return None
    chain, rest = label[0], label[1:]
    first, _, last = rest.partition("-")
    try:
        lo, hi = int(first), int(last)
    except ValueError:
        return None
    return chain, lo, hi


def _patch_bound(
    a: str, b: str, distances: dict[frozenset[str], float]
) -> float | None:
    """Return the patch upper bound for an unmeasured pair, if available."""
    for key, value in distances.items():
        if len(key) != 2:
            continue
        for member, other in ((x, y) for x in key for y in key if x != y):
            patch = _parse_patch(other)
            if patch is None:
                continue
            chain, lo, hi = patch
            for one, two in ((a, b), (b, a)):
                if one != member or not two.startswith(chain):
                    continue
                try:
                    resnum = int(two[1:])
                except ValueError:
                    continue
                if lo <= resnum <= hi:
                    return value
    return None


def _span(
    labels: list[str], distances: dict[frozenset[str], float]
) -> tuple[float | None, bool]:
    """Return (span, used_bound). The span is None if any pair lacks a distance or bound."""
    worst = 0.0
    bounded = False
    for a, b in combinations(labels, 2):
        dist = distances.get(frozenset({a, b}))
        if dist is None:
            dist = _patch_bound(a, b, distances)
            if dist is None:
                return None, bounded
            bounded = True
        worst = max(worst, dist)
    return worst, bounded


def find_hotspot_sets(
    residues: list[Residue],
    distances: dict[frozenset[str], float],
    chains: dict[int, str],
    set_size: int = 4,
    min_exposure: float = 60.0,
    max_span_a: float = 25.0,
    require_junction: bool = True,
) -> list[tuple[HotspotSet, list[str]]]:
    """Return candidate sets and failed constraints, sorted by failure count and span."""
    by_resnum = {r.resnum: r for r in residues}
    candidates = [r for r in residues if r.resnum in chains]

    results: list[tuple[HotspotSet, list[str]]] = []
    for combo in combinations(candidates, set_size):
        hs = HotspotSet(
            members=list(combo),
            chains={r.resnum: chains[r.resnum] for r in combo},
        )
        hs.max_span_a, hs.span_is_bounded = _span(hs.labels, distances)
        results.append((hs, hs.failures(min_exposure, max_span_a, require_junction)))

    results.sort(key=lambda t: (len(t[1]), t[0].max_span_a or 1e9))
    assert by_resnum
    return results


def groups_of(resnum: int) -> str | None:
    """Which receptor group a residue number belongs to, if any."""
    for name, members in GROUPS.items():
        if resnum in members:
            return name
    return None
