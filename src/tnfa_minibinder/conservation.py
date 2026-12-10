"""Compare human and mouse TNF-alpha using mature PDB numbering."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from .constants import (
    MOUSE_ALIGNED_POSITIONS,
    MOUSE_DELETION,
    MOUSE_IDENTICAL_POSITIONS,
    MOUSE_IDENTITY,
)

__all__ = [
    "OrthologPosition",
    "OrthologTable",
    "read_fasta",
    "load_ortholog_table",
    "whole_chain_identity",
]

DELETED = "-"
UNRECORDED = "?"


@dataclass(frozen=True)
class OrthologPosition:
    """A human residue and its mouse counterpart. Missing comparisons have identical=None."""

    resnum: int
    human: str
    mouse: str
    identical: bool | None

    @property
    def deleted_in_mouse(self) -> bool:
        return self.mouse == DELETED

    @property
    def recorded(self) -> bool:
        return self.mouse != UNRECORDED


class OrthologTable:
    """Per-position human/mouse comparison with range queries."""

    def __init__(self, positions: list[OrthologPosition]) -> None:
        self._by_resnum = {p.resnum: p for p in positions}
        self.positions = positions

    def __len__(self) -> int:
        return len(self.positions)

    def get(self, resnum: int) -> OrthologPosition | None:
        return self._by_resnum.get(resnum)

    def is_conserved(self, resnum: int) -> bool:
        """Return False for both missing and divergent positions. Use get() to distinguish them."""
        pos = self._by_resnum.get(resnum)
        return bool(pos and pos.identical)

    def region(self, start: int, end: int) -> list[OrthologPosition]:
        """Inclusive slice in mature numbering, over recorded positions."""
        return [p for p in self.positions if start <= p.resnum <= end]

    def divergent(self, start: int, end: int) -> list[OrthologPosition]:
        """Positions in the range known to differ. Unrecorded ones excluded."""
        return [p for p in self.region(start, end) if p.identical is False]

    def unrecorded(self, start: int, end: int) -> list[OrthologPosition]:
        return [p for p in self.region(start, end) if not p.recorded]

    def identity(self, start: int, end: int) -> float:
        """Calculate identity over recorded positions in the requested range."""
        recorded = [p for p in self.region(start, end) if p.recorded]
        if not recorded:
            return 0.0
        return sum(bool(p.identical) for p in recorded) / len(recorded)


def read_fasta(path: str | Path) -> str:
    """Return the sequence of the first record, uppercased, gaps stripped."""
    seq_lines: list[str] = []
    seen_header = False
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if seen_header:
                break
            seen_header = True
            continue
        seq_lines.append(line)
    return "".join(seq_lines).upper().replace("-", "")


def load_ortholog_table(path: str | Path) -> OrthologTable:
    """Read the human/mouse columns of ``data/analysis/residue_table.tsv``."""
    positions: list[OrthologPosition] = []
    for line in Path(path).read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split("\t")
        resnum, aa, mouse = int(fields[0]), fields[1], fields[2]
        if mouse == UNRECORDED:
            identical: bool | None = None
        elif mouse == DELETED:
            identical = False
        else:
            identical = aa == mouse
        positions.append(
            OrthologPosition(resnum=resnum, human=aa, mouse=mouse, identical=identical)
        )
    return OrthologTable(positions)


def whole_chain_identity() -> tuple[int, int, float]:
    """Return identical count, aligned count and identity from the structural alignment."""
    assert MOUSE_DELETION == 73
    return MOUSE_IDENTICAL_POSITIONS, MOUSE_ALIGNED_POSITIONS, MOUSE_IDENTITY
