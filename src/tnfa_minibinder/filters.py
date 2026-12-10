"""Apply filters in stage order and track how many designs pass each one."""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from .degeneracy import shannon_entropy_bits

__all__ = [
    "Design",
    "Filter",
    "FunnelRow",
    "FilterStack",
    "build_default_stack",
    "build_geometry_stack",
    "meets_prespecified_bar",
    "PRESPECIFIED_BAR",
    "STAGES",
]

Design = dict[str, Any]


def _length(design: Design) -> int:
    """Binder length, from the sequence or the committed column."""
    seq = design.get("sequence")
    if seq is not None:
        return len(str(seq))
    length = design.get("binder_len")
    if length is None:
        raise KeyError(
            f"design {design.get('id', '<unnamed>')!r} carries neither a "
            "sequence nor binder_len"
        )
    return int(length)


def _entropy(design: Design) -> float:
    """Composition entropy, from the sequence or the committed column."""
    seq = design.get("sequence")
    if seq is not None:
        return shannon_entropy_bits(str(seq))
    bits = design.get("entropy_bits")
    if bits is None:
        raise KeyError(
            f"design {design.get('id', '<unnamed>')!r} carries neither a "
            "sequence nor entropy_bits"
        )
    return float(bits)


STAGES: tuple[tuple[str, str], ...] = (
    ("generate", "backbone generation (RFdiffusion, Complex_base_ckpt)"),
    ("geometry_filter", "backbone geometry gates (free; runs before sequence design)"),
    ("sequence", "sequence design (ProteinMPNN)"),
    ("seq_filter", "sequence-level filters (free)"),
    ("fold", "complex prediction (AF2-multimer, initial_guess)"),
    ("struct_filter", "the pre-specified bar"),
    ("ortholog", "mouse co-fold against 2TNF (ranking factor, not a gate)"),
    ("selection", "pre-specified ranking over the unfiltered pool"),
)

# Keep these thresholds in sync with configs/pipeline.yaml.
PRESPECIFIED_BAR = {
    "i_pae_max": 10.0,
    "plddt_min": 0.80,
    "i_ptm_min": 0.50,
    "rmsd_max": 2.0,
}


@dataclass(frozen=True)
class Filter:
    """A predicate and the metric keys it requires. The rationale appears in the funnel."""

    name: str
    stage: str
    rationale: str
    requires: tuple[str, ...]
    predicate: Callable[[Design, Mapping[str, Any]], bool]

    def __call__(self, design: Design, cfg: Mapping[str, Any]) -> bool:
        missing = [k for k in self.requires if design.get(k) is None]
        if missing:
            raise KeyError(
                f"filter {self.name!r}: required fields unavailable for "
                f"{design.get('id', '<unnamed>')!r}: {', '.join(missing)}"
            )
        return self.predicate(design, cfg)


@dataclass
class FunnelRow:
    """One line of the funnel table."""

    stage: str
    filter_name: str
    entered: int
    survived: int
    rationale: str = ""

    @property
    def removed(self) -> int:
        return self.entered - self.survived

    @property
    def pass_rate(self) -> float | None:
        return None if self.entered == 0 else self.survived / self.entered


class FilterStack:
    """Track which filters have run and how many designs passed each one."""

    def __init__(self, filters: Sequence[Filter], config: Mapping[str, Any]) -> None:
        self.filters = list(filters)
        self.config = config
        self.funnel: list[FunnelRow] = []
        self.rejections: dict[str, list[str]] = {}
        self._executed: set[str] = set()

    def reset(self) -> None:
        """Clear filter progress and funnel counts."""
        self.funnel.clear()
        self.rejections.clear()
        self._executed.clear()

    def apply(self, designs: Iterable[Design], upto_stage: str | None = None) -> list[Design]:
        """Run pending filters through upto_stage. An empty result is valid."""
        survivors = list(designs)
        for filt in self.filters:
            if filt.name in self._executed:
                continue
            if upto_stage is not None and _stage_index(filt.stage) > _stage_index(upto_stage):
                break
            entered = len(survivors)
            kept: list[Design] = []
            for design in survivors:
                if filt(design, self.config):
                    kept.append(design)
                else:
                    self.rejections.setdefault(
                        str(design.get("id", "<unnamed>")), []
                    ).append(filt.name)
            survivors = kept
            self._executed.add(filt.name)
            self.funnel.append(
                FunnelRow(filt.stage, filt.name, entered, len(survivors), filt.rationale)
            )
        return survivors

    def record_stage_loss(
        self, stage: str, name: str, entered: int, survived: int, rationale: str = ""
    ) -> None:
        """Record designs lost during a compute stage."""
        _stage_index(stage)
        self.funnel.append(FunnelRow(stage, name, entered, survived, rationale))

    @property
    def pending(self) -> list[str]:
        """Filters not yet executed in this run."""
        return [f.name for f in self.filters if f.name not in self._executed]

    def funnel_markdown(self) -> str:
        """Render the funnel as a markdown table."""
        lines = [
            "| Stage | Filter | In | Out | Removed | Pass rate |",
            "| --- | --- | --- | --- | --- | --- |",
        ]
        for row in self.funnel:
            rate = "n/a" if row.pass_rate is None else f"{100 * row.pass_rate:.0f}%"
            lines.append(
                f"| {row.stage} | {row.filter_name} | {row.entered} | "
                f"{row.survived} | {row.removed} | {rate} |"
            )
        return "\n".join(lines)


def _stage_index(stage: str) -> int:
    for i, (name, _) in enumerate(STAGES):
        if name == stage:
            return i
    raise ValueError(f"unknown stage {stage!r}")


def meets_prespecified_bar(design: Design, bar: Mapping[str, Any] | None = None) -> bool:
    """Whether one design meets all four thresholds."""
    b = dict(bar or PRESPECIFIED_BAR)
    required = ("i_pae", "plddt", "i_ptm", "rmsd")
    missing = [k for k in required if design.get(k) is None]
    if missing:
        raise KeyError(f"cannot evaluate the bar, missing: {', '.join(missing)}")
    return (
        design["i_pae"] <= b["i_pae_max"]
        and design["plddt"] >= b["plddt_min"]
        and design["i_ptm"] >= b["i_ptm_min"]
        and design["rmsd"] <= b["rmsd_max"]
    )


def build_geometry_stack(config: Mapping[str, Any]) -> FilterStack:
    """Build the optional backbone filters added after the original runs."""
    g = config["filters"]["geometry"]
    filters = [
        Filter(
            name="not_single_helix",
            stage="geometry_filter",
            rationale=(
                "A single straight helix is the generator failing to produce "
                "a fold. 10 of 10 unguided backbones were one -- 58/58 "
                "residues helical, end-to-end ratio 0.95, Rg within 0.5 A of "
                "a rigid rod, zero chain breaks. Rejecting them before "
                "sequence design costs nothing."
            ),
            requires=("end_to_end_ratio", "n_segments"),
            predicate=lambda d, c: not (
                d["n_segments"] <= 1
                and d["end_to_end_ratio"] >= g["single_helix_end_to_end_min"]
            ),
        ),
        Filter(
            name="compactness",
            stage="geometry_filter",
            rationale=(
                "Rg over the 2.2*N^0.38 globular expectation. The dose "
                "finding sits here: w=1.5/scale=1 reached 1.07 against "
                "1.22 for w=3/scale=2, so more potential was not better."
            ),
            requires=("rg_ratio",),
            predicate=lambda d, c: d["rg_ratio"] <= g["rg_ratio_max"],
        ),
        Filter(
            name="compactness_floor",
            stage="geometry_filter",
            rationale=(
                "A floor against the opposite extreme. Over-driven geometry "
                "produced backbones the verifier could not rebuild at all "
                "(RMSD 30-65 A), and compact-but-undesignable is worse than "
                "extended-but-designable. Note what this gate does not do: "
                "that failure was caught at the fold stage by RMSD, not "
                "here, because those backbones were not unusually compact "
                "(rg ratio 1.22). Undesignability has no cheap geometric "
                "proxy; this is a guard, not a detector."
            ),
            requires=("rg_ratio",),
            predicate=lambda d, c: d["rg_ratio"] >= g["rg_ratio_min"],
        ),
        Filter(
            name="target_contacts_floor",
            stage="geometry_filter",
            rationale=(
                "Contacts within 10 A of the target. Compare only within a "
                "run: an extended helix lying in a groove accumulates "
                "contacts by being long, which is the surface-area confound "
                "that nearly carried a false conclusion about the epitope."
            ),
            requires=("target_contacts",),
            predicate=lambda d, c: d["target_contacts"] >= g["target_contacts_min"],
        ),
    ]
    return FilterStack(filters, config)


def build_default_stack(
    config: Mapping[str, Any], skip: Sequence[str] = ()
) -> FilterStack:
    """Build sequence and structure filters. Skipped filters have no funnel row."""
    f = config["filters"]
    seq = f["sequence"]
    bar = f["prespecified_bar"]

    filters: list[Filter] = [
        Filter(
            name="length_range",
            stage="seq_filter",
            rationale=(
                "Submission rule is 10-250 aa per chain and the minibinder "
                "category is 40-100. The narrower internal window raises the "
                "floor off 40 because a flat epitope needs interface area, "
                "and holds the ceiling below 100 for compute cost. It also "
                "avoids 73-76 aa, where another generator was reported to "
                "collapse into ubiquitin-like folds -- not the generator "
                "used here, but no reason to sit on a known bad range."
            ),
            requires=(),
            predicate=lambda d, c: (
                seq["length_min"] <= _length(d) <= seq["length_max"]
            ),
        ),
        Filter(
            name="no_cysteine",
            stage="seq_filter",
            rationale=(
                "Free cysteine invites disulfide scrambling in a "
                "single-domain binder. The target's own two cysteines form "
                "one disulfide and neither is in either receptor group, so "
                "the designs never needed to avoid them -- this is about the "
                "binder. ProteinMPNN excluded C by default, which is the "
                "behaviour wanted here either way. This is the one "
                "sequence filter that cannot be evaluated from the committed "
                "results, which carry a digest rather than the sequences."
            ),
            requires=("sequence",),
            predicate=lambda d, c: "C" not in d["sequence"],
        ),
        Filter(
            name="sequence_entropy_floor",
            stage="seq_filter",
            rationale=(
                "Shannon entropy over the composition, against ~4.1 bits for "
                "natural globular proteins. The three runs had medians of "
                "2.41-2.76 bits, so 154 of 160 designs (96%) fail this gate "
                "(only 6 clear 3.2 bits) -- it is set where the campaign said "
                "it should be, not where the campaign landed. Alanine fraction "
                "was the original metric and measured one tail of a two-tailed "
                "problem."
            ),
            requires=(),
            predicate=lambda d, c: (
                _entropy(d) >= seq["entropy_min_bits"]
            ),
        ),
        Filter(
            name="interface_pae_gate",
            stage="struct_filter",
            rationale=(
                "Interface PAE from AF2 initial-guess. The only one of the "
                "four thresholds no design cleared: the best was 15.99 A "
                "against this 10.0 A gate, and the median never moved across "
                "the dose change (27.40 -> 27.04). The gap is not a tuning "
                "distance."
            ),
            requires=("i_pae",),
            predicate=lambda d, c: d["i_pae"] <= bar["i_pae_max"],
        ),
        Filter(
            name="plddt_gate",
            stage="struct_filter",
            rationale=(
                "Mean pLDDT. Two designs cleared this gate (0.8018 and "
                "0.8014), both with interface PAE near 28 A -- which is why "
                "the bar is four thresholds joined by AND and not a score. "
                "The best-ranked design missed it by 0.007 (0.793), exactly "
                "the margin a relaxed threshold would have absorbed."
            ),
            requires=("plddt",),
            predicate=lambda d, c: d["plddt"] >= bar["plddt_min"],
        ),
        Filter(
            name="iptm_gate",
            stage="struct_filter",
            rationale=(
                "Interface pTM. One design cleared it across all 160 "
                "(0.520 on run-3 design_24), which was also the campaign's "
                "best interface PAE at 15.99 A."
            ),
            requires=("i_ptm",),
            predicate=lambda d, c: d["i_ptm"] >= bar["i_ptm_min"],
        ),
        Filter(
            name="rmsd_gate",
            stage="struct_filter",
            rationale=(
                "Self-consistency: how closely the verifier rebuilds the "
                "diffused pose. Separate from interface confidence, and "
                "neither alone was sufficient -- one design cleared this gate "
                "at 1.60 A with a weak interface (i_pae 19.15), while the "
                "campaign's best interface (i_pae 15.99) had RMSD 7.70. Three "
                "of the four thresholds were cleared individually; no design "
                "cleared two at once."
            ),
            requires=("rmsd",),
            predicate=lambda d, c: d["rmsd"] <= bar["rmsd_max"],
        ),
    ]
    if f.get("ortholog", {}).get("gate_on_mouse"):
        filters.append(
            Filter(
                name="mouse_pae_retention",
                stage="ortholog",
                rationale=(
                    "Mouse interface PAE held relative to human. Off by "
                    "default: enabling it gates on a signal the benchmarks "
                    "say is weak."
                ),
                requires=("i_pae", "i_pae_mouse"),
                predicate=lambda d, c: (
                    d["i_pae"] > 0
                    and (d["i_pae_mouse"] / d["i_pae"])
                    <= f["ortholog"]["mouse_pae_ratio_max"]
                ),
            )
        )
    skipped = set(skip)
    unknown = skipped - {f.name for f in filters}
    if unknown:
        raise ValueError(f"skip names no filter in this stack: {sorted(unknown)}")
    return FilterStack([f for f in filters if f.name not in skipped], config)
