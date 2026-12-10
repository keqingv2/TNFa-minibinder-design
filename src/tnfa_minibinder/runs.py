"""Summarise design metrics by run."""

from __future__ import annotations

import statistics
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

from .degeneracy import shannon_entropy_bits, top_n_fraction
from .filters import meets_prespecified_bar

__all__ = [
    "RunSummary",
    "summarise_run",
    "summarise_all",
    "distribution_moved",
    "comparison_markdown",
    "CROSS_RUN_INCOMPARABLE",
]

Design = dict[str, Any]

CROSS_RUN_INCOMPARABLE = {
    "target_contacts": (
        "surface-area artifact: a long helix lying in a groove accumulates "
        "contacts by being long. Within one run the correlations run the "
        "other way (r(rg_ratio, contacts) = -0.46)."
    ),
}


@dataclass
class RunSummary:
    """Summary statistics for one run."""

    run: str
    n_designs: int
    n_backbones: int
    n_meeting_bar: int
    best: dict[str, float] = field(default_factory=dict)
    median: dict[str, float] = field(default_factory=dict)
    confounded_with: tuple[str, ...] = ()

    @property
    def pass_rate(self) -> float:
        """Use all generated designs as the denominator."""
        return self.n_meeting_bar / self.n_designs if self.n_designs else 0.0


def _floats(designs: Iterable[Design], key: str) -> list[float]:
    return [float(d[key]) for d in designs if d.get(key) is not None]


def summarise_run(
    run: str,
    designs: Sequence[Design],
    bar: Mapping[str, Any] | None = None,
    confounded_with: tuple[str, ...] = (),
) -> RunSummary:
    """Summarise a run, minimising i_pae and RMSD and maximising i_ptm and pLDDT."""
    lower_better = ("i_pae", "rmsd")
    higher_better = ("i_ptm", "plddt")

    best: dict[str, float] = {}
    median: dict[str, float] = {}
    for key in (*lower_better, *higher_better):
        values = _floats(designs, key)
        if not values:
            continue
        best[key] = min(values) if key in lower_better else max(values)
        median[key] = statistics.median(values)

    # Public results include composition metrics but omit sequences.
    entropies = [
        shannon_entropy_bits(str(d["sequence"]))
        if d.get("sequence")
        else float(d["entropy_bits"])
        for d in designs
        if d.get("sequence") or d.get("entropy_bits") is not None
    ]
    if entropies:
        median["entropy_bits"] = statistics.median(entropies)
        best["entropy_bits"] = max(entropies)
    top2 = [
        top_n_fraction(str(d["sequence"]), 2)
        if d.get("sequence")
        else float(d["top2_fraction"])
        for d in designs
        if d.get("sequence") or d.get("top2_fraction") is not None
    ]
    if top2:
        median["top2_fraction"] = statistics.median(top2)

    n_meeting = 0
    for design in designs:
        try:
            n_meeting += bool(meets_prespecified_bar(design, bar))
        except KeyError:
            continue

    return RunSummary(
        run=run,
        n_designs=len(designs),
        n_backbones=len({str(d.get("backbone", d.get("backbone_id", "?"))) for d in designs}),
        n_meeting_bar=n_meeting,
        best=best,
        median=median,
        confounded_with=confounded_with,
    )


def summarise_all(
    designs: Sequence[Design],
    bar: Mapping[str, Any] | None = None,
    confounds: Mapping[str, tuple[str, ...]] | None = None,
) -> list[RunSummary]:
    """One summary per run, in first-appearance order."""
    order: list[str] = []
    grouped: dict[str, list[Design]] = {}
    for design in designs:
        run = str(design.get("run", "?"))
        if run not in grouped:
            grouped[run] = []
            order.append(run)
        grouped[run].append(design)
    return [
        summarise_run(run, grouped[run], bar, (confounds or {}).get(run, ()))
        for run in order
    ]


def distribution_moved(
    summaries: Sequence[RunSummary], metric: str = "i_pae", min_shift: float = 1.0
) -> bool:
    """Compare the first and last run medians against the tolerance."""
    if len(summaries) < 2:
        return False
    first = summaries[0].median.get(metric)
    last = summaries[-1].median.get(metric)
    if first is None or last is None:
        return False
    return abs(last - first) >= min_shift


def comparison_markdown(summaries: Sequence[RunSummary]) -> str:
    """Render the cross-run comparison as a markdown table."""
    if not summaries:
        return "_No runs to compare._"

    rows: list[tuple[str, list[str]]] = [
        ("designs", [str(s.n_designs) for s in summaries]),
        ("backbones", [str(s.n_backbones) for s in summaries]),
        ("best i_pae (A)", [_fmt(s.best.get("i_pae")) for s in summaries]),
        ("median i_pae (A)", [_fmt(s.median.get("i_pae")) for s in summaries]),
        ("best i_ptm", [_fmt(s.best.get("i_ptm"), 3) for s in summaries]),
        ("median i_ptm", [_fmt(s.median.get("i_ptm"), 3) for s in summaries]),
        ("best pLDDT", [_fmt(s.best.get("plddt"), 3) for s in summaries]),
        ("best RMSD (A)", [_fmt(s.best.get("rmsd")) for s in summaries]),
        ("median entropy (bits)", [_fmt(s.median.get("entropy_bits")) for s in summaries]),
        ("**met the bar**", [f"**{s.n_meeting_bar}**" for s in summaries]),
    ]

    header = "| | " + " | ".join(s.run for s in summaries) + " |"
    divider = "|---|" + "---|" * len(summaries)
    lines = [header, divider]
    lines += [f"| {label} | " + " | ".join(values) + " |" for label, values in rows]

    moved = distribution_moved(summaries, "i_pae")
    lines += [
        "",
        f"Median interface PAE {'moved' if moved else 'did not move'} across "
        "these runs. A change in the best value alone is one design, not a "
        "shifted population.",
    ]
    confounded = [s for s in summaries if s.confounded_with]
    for s in confounded:
        lines.append(
            f"Run `{s.run}` changed {len(s.confounded_with)} variables together "
            f"({', '.join(s.confounded_with)}), so a negative result there "
            "cannot attribute the cause. Logged before running, not after."
        )
    for metric, reason in CROSS_RUN_INCOMPARABLE.items():
        lines.append(f"`{metric}` is not compared across runs: {reason}")
    return "\n".join(lines)


def _fmt(value: float | None, places: int = 2) -> str:
    return "-" if value is None else f"{value:.{places}f}"
