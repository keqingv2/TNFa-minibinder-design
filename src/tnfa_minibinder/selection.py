"""Rank and deduplicate designs across runs."""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from .filters import meets_prespecified_bar

__all__ = [
    "SelectionSlot",
    "rank_key",
    "select",
    "select_diversity_capped",
    "compare_variants",
    "dedupe_key",
]

Design = dict[str, Any]


@dataclass
class SelectionSlot:
    """Selected design with rank and rationale."""

    design: Design
    rank: int
    meets_bar: bool
    rationale: str = ""

    @property
    def backbone_id(self) -> str:
        return str(self.design.get("backbone_id", "?"))


def rank_key(design: Design) -> tuple[float, float, float]:
    """Sort by ascending i_pae, descending i_ptm, then ascending RMSD."""
    missing = [k for k in ("i_pae", "i_ptm", "rmsd") if design.get(k) is None]
    if missing:
        raise KeyError(
            f"cannot rank {design.get('id', '<unnamed>')!r}, missing: "
            f"{', '.join(missing)}"
        )
    return (float(design["i_pae"]), -float(design["i_ptm"]), float(design["rmsd"]))


def dedupe_key(design: Design) -> str:
    """Use the sequence when available, otherwise its stored hash."""
    seq = design.get("sequence") or design.get("seq")
    if seq:
        return str(seq)
    digest = design.get("seq_sha256")
    if digest:
        return str(digest)
    raise KeyError(
        f"design {design.get('id', '<unnamed>')!r} carries neither a sequence "
        "nor a seq_sha256; deduplication cannot be reproduced without one"
    )


def _slots(ordered: Sequence[Design], bar: Mapping[str, Any] | None) -> list[SelectionSlot]:
    out: list[SelectionSlot] = []
    for i, design in enumerate(ordered, start=1):
        meets = meets_prespecified_bar(design, bar)
        out.append(
            SelectionSlot(
                design=design,
                rank=i,
                meets_bar=meets,
                rationale=(
                    f"rank {i} under the pre-specified rule "
                    f"(i_pae asc, i_ptm desc, rmsd asc)"
                    + ("" if meets else "; does not meet the pre-specified bar")
                ),
            )
        )
    return out


def select(
    designs: Sequence[Design],
    config: Mapping[str, Any],
) -> list[SelectionSlot]:
    """Rank and deduplicate the full pool, including designs below the quality thresholds."""
    scfg = config["selection"]
    limit = scfg["n_submissions"]
    bar = config["filters"]["prespecified_bar"]

    seen: set[str] = set()
    ordered: list[Design] = []
    for design in sorted(designs, key=rank_key):
        key = dedupe_key(design)
        if key in seen:
            continue
        seen.add(key)
        ordered.append(design)
        if len(ordered) >= limit:
            break
    return _slots(ordered, bar)


def select_diversity_capped(
    designs: Sequence[Design],
    config: Mapping[str, Any],
    max_per_backbone: int | None = None,
) -> list[SelectionSlot]:
    """Limit the number of selected sequences per backbone."""
    scfg = config["selection"]
    limit = scfg["n_submissions"]
    cap = max_per_backbone or scfg["diversity_cap_per_backbone"]
    bar = config["filters"]["prespecified_bar"]

    seen: set[str] = set()
    per_backbone: dict[str, int] = {}
    ordered: list[Design] = []
    for design in sorted(designs, key=rank_key):
        key = dedupe_key(design)
        if key in seen:
            continue
        backbone = str(design.get("backbone_id", "?"))
        if per_backbone.get(backbone, 0) >= cap:
            continue
        seen.add(key)
        per_backbone[backbone] = per_backbone.get(backbone, 0) + 1
        ordered.append(design)
        if len(ordered) >= limit:
            break
    return _slots(ordered, bar)


def compare_variants(
    designs: Sequence[Design], config: Mapping[str, Any]
) -> dict[str, Any]:
    """Compare backbone counts, top designs and membership with and without the cap."""
    plain = select(designs, config)
    capped = select_diversity_capped(designs, config)

    def summarise(slots: Sequence[SelectionSlot]) -> dict[str, Any]:
        return {
            "n_selected": len(slots),
            "n_backbones": len({s.backbone_id for s in slots}),
            "top_id": slots[0].design.get("id") if slots else None,
            "top_i_pae": slots[0].design.get("i_pae") if slots else None,
            "n_meeting_bar": sum(1 for s in slots if s.meets_bar),
        }

    plain_keys = [dedupe_key(s.design) for s in plain]
    capped_keys = [dedupe_key(s.design) for s in capped]
    return {
        "prespecified": summarise(plain),
        "diversity_capped": summarise(capped),
        "top_design_unchanged": bool(plain and capped)
        and plain[0].design.get("id") == capped[0].design.get("id"),
        "n_rows_shared": len(set(plain_keys) & set(capped_keys)),
    }


def run_composition(slots: Sequence[SelectionSlot]) -> dict[str, int]:
    """How many selected designs came from each run."""
    out: dict[str, int] = {}
    for slot in slots:
        run = str(slot.design.get("run", "?"))
        out[run] = out.get(run, 0) + 1
    return out
