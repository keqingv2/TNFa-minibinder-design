"""Write design tables, shortlists and filter reports."""

from __future__ import annotations

import csv
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .filters import FilterStack
from .selection import SelectionSlot

__all__ = [
    "COLUMNS",
    "Column",
    "HEADER",
    "write_shortlist",
    "write_funnel",
    "write_designs",
    "schema_markdown",
]


@dataclass(frozen=True)
class Column:
    key: str
    description: str
    produced_by: str


COLUMNS: tuple[Column, ...] = (
    Column("id", "Design identifier, stable across stages", "generate"),
    Column("run", "Which run produced it: run1, run2 or run3", "generate"),
    Column("backbone_id", "Run-qualified backbone identifier", "generate"),
    Column("generator", "Backbone generator and checkpoint", "generate"),
    Column("end_to_end_ratio", "Extension over an ideal rod; rod ~0.95", "generate"),
    Column("rg_ratio", "Rg over the 2.2*N^0.38 globular expectation", "generate"),
    Column("n_segments", "Helical segments; 1 is the single-helix failure", "generate"),
    Column("helix_fraction", "Reported only, never a decision variable", "generate"),
    Column("target_contacts", "Contacts within 10 A; compare within a run only", "generate"),
    Column("seq_sha256", "Sequence digest; sequences are not redistributed", "sequence"),
    Column("binder_len", "Residue count", "sequence"),
    Column("entropy_bits", "Shannon entropy; natural globular ~4.1 bits", "sequence"),
    Column("top2_fraction", "Fraction taken by the two commonest residues", "sequence"),
    Column("frac_ala", "Alanine fraction; superseded degeneracy metric", "sequence"),
    Column("mpnn_score", "Sequence designer score, as reported", "sequence"),
    Column("plddt", "Mean pLDDT from the verifier", "fold"),
    Column("i_ptm", "Interface pTM, human complex", "fold"),
    Column("i_pae", "Mean interface PAE, human complex", "fold"),
    Column("rmsd", "Verifier rebuild against the diffused pose", "fold"),
    Column("meets_prespecified_bar", "All four thresholds met", "struct_filter"),
    Column("i_pae_mouse", "Interface PAE, mouse complex; ranking factor", "ortholog"),
    Column("rank", "Rank under the pre-specified selection rule", "selection"),
    Column("rationale", "Why this design is in the submission set", "selection"),
)

HEADER = [c.key for c in COLUMNS]


def _row(design: dict[str, Any]) -> dict[str, Any]:
    """Project a design onto the schema, leaving unmeasured fields empty."""
    out = {}
    for col in COLUMNS:
        value = design.get(col.key, "")
        out[col.key] = "" if value is None else value
    return out


def write_designs(designs: Iterable[dict[str, Any]], path: str | Path) -> Path:
    """Write the full design table for an intermediate stage."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=HEADER, extrasaction="ignore")
        writer.writeheader()
        for design in designs:
            writer.writerow(_row(design))
    return path


def write_shortlist(
    slots: Sequence[SelectionSlot], path: str | Path, limit: int | None = None
) -> Path:
    """Write ranked designs and their metrics to CSV."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    chosen = list(slots)[:limit] if limit else list(slots)
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=HEADER, extrasaction="ignore")
        writer.writeheader()
        for slot in chosen:
            row = _row(slot.design)
            row["rank"] = slot.rank
            row["rationale"] = slot.rationale
            row["meets_prespecified_bar"] = slot.meets_bar
            writer.writerow(row)
    return path


def write_funnel(
    stack: FilterStack,
    path: str | Path,
    header: str = "",
    geometry_stack: FilterStack | None = None,
    extra_sections: Sequence[tuple[str, str]] = (),
) -> Path:
    """Report backbone and sequence counts separately because the denominators differ."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    if header:
        lines += [header, ""]

    if geometry_stack is not None and geometry_stack.funnel:
        lines += [
            "## Backbone gates",
            "",
            "Counted over backbones. These gates did not exist in the "
            "campaign as run: every backbone went to sequence design and "
            "verification, including ten that were single straight helices.",
            "",
            geometry_stack.funnel_markdown(),
            "",
            "## Sequence and structure filters",
            "",
        ]
    lines.append(stack.funnel_markdown())

    for title, body in extra_sections:
        lines += ["", f"## {title}", "", body]

    lines += ["", "## Why each filter exists", ""]
    seen: set[str] = set()
    for source in (geometry_stack, stack):
        if source is None:
            continue
        for row in source.funnel:
            if row.filter_name in seen:
                continue
            seen.add(row.filter_name)
            lines.append(f"- **{row.filter_name}** ({row.stage}): {row.rationale}")
    path.write_text("\n".join(lines) + "\n")
    return path


def schema_markdown() -> str:
    """Render the column schema, for the README."""
    lines = ["| Column | Filled by | Meaning |", "| --- | --- | --- |"]
    for col in COLUMNS:
        lines.append(f"| `{col.key}` | {col.produced_by} | {col.description} |")
    return "\n".join(lines)
