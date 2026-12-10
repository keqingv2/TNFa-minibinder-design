"""Read PDB coordinates and check chain and residue identities."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

__all__ = [
    "Atom",
    "ChainCensus",
    "Census",
    "read_pdb",
    "census",
    "find_binder_chain",
    "chain_sequence",
    "verifier_sequence",
    "THREE_TO_ONE",
]

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


@dataclass(frozen=True)
class Atom:
    """One parsed ATOM record."""

    serial: int
    name: str
    resname: str
    chain: str
    resnum: int
    coord: tuple[float, float, float]
    altloc: str = " "


@dataclass
class ChainCensus:
    """Residue and atom counts for one chain."""

    chain: str
    n_ca_lines: int = 0
    residue_numbers: set[int] = field(default_factory=set)
    n_duplicate_ca: int = 0
    identity_conflicts: dict[int, set[str]] = field(default_factory=dict)

    @property
    def n_residues(self) -> int:
        return len(self.residue_numbers)

    @property
    def residue_range(self) -> tuple[int, int] | None:
        if not self.residue_numbers:
            return None
        return min(self.residue_numbers), max(self.residue_numbers)

    @property
    def has_overlaid_copies(self) -> bool:
        """Flag duplicate CA records at the same residue number."""
        return self.n_ca_lines > self.n_residues


@dataclass
class Census:
    """A full structural inventory of one file."""

    path: str
    chains: dict[str, ChainCensus] = field(default_factory=dict)

    @property
    def chain_ids(self) -> list[str]:
        return sorted(self.chains)

    @property
    def n_residues(self) -> int:
        return sum(c.n_residues for c in self.chains.values())

    def problems(self) -> list[str]:
        """List issues found in the structure."""
        found: list[str] = []
        for chain in self.chains.values():
            if chain.has_overlaid_copies:
                found.append(
                    f"chain {chain.chain}: {chain.n_ca_lines} CA lines for "
                    f"{chain.n_residues} residues -- overlaid copies or "
                    "alternate conformations"
                )
            if chain.n_duplicate_ca:
                found.append(
                    f"chain {chain.chain}: {chain.n_duplicate_ca} duplicated "
                    "CA coordinates"
                )
            for resnum, names in sorted(chain.identity_conflicts.items()):
                found.append(
                    f"chain {chain.chain}: residue {resnum} carries "
                    f"{sorted(names)} -- copies from different deposits"
                )
        return found

    def expect(
        self,
        chains: tuple[str, ...],
        residue_range: tuple[int, int],
        residues_per_chain: int | None = None,
    ) -> list[str]:
        """Return all differences from the expected chain inventory."""
        found = self.problems()
        unexpected = set(self.chain_ids) - set(chains)
        if unexpected:
            found.append(f"unexpected chains present: {sorted(unexpected)}")
        for want in chains:
            chain = self.chains.get(want)
            if chain is None:
                found.append(f"expected chain {want} is absent")
                continue
            if chain.residue_range != residue_range:
                found.append(
                    f"chain {want}: residue range {chain.residue_range}, "
                    f"expected {residue_range}"
                )
            if residues_per_chain is not None and chain.n_residues != residues_per_chain:
                found.append(
                    f"chain {want}: {chain.n_residues} residues, "
                    f"expected {residues_per_chain}"
                )
        return found


def read_pdb(path: str | Path, ca_only: bool = False) -> list[Atom]:
    """Parse ATOM records. Hetero atoms, waters and ligands are skipped."""
    atoms: list[Atom] = []
    for line in Path(path).read_text().splitlines():
        if not line.startswith("ATOM"):
            continue
        name = line[12:16].strip()
        if ca_only and name != "CA":
            continue
        resname = line[17:20].strip()
        if resname not in THREE_TO_ONE:
            continue
        try:
            atoms.append(
                Atom(
                    serial=int(line[6:11]),
                    name=name,
                    resname=resname,
                    chain=line[21].strip() or "_",
                    resnum=int(line[22:26]),
                    coord=(float(line[30:38]), float(line[38:46]), float(line[46:54])),
                    altloc=line[16],
                )
            )
        except ValueError:
            continue
    return atoms


def census(path: str | Path) -> Census:
    """Inventory a structure file: chains, ranges, duplicates, conflicts."""
    atoms = read_pdb(path, ca_only=True)
    result = Census(path=str(path))
    seen_coords: dict[str, Counter[tuple[float, float, float]]] = defaultdict(Counter)
    identities: dict[str, dict[int, set[str]]] = defaultdict(lambda: defaultdict(set))

    for atom in atoms:
        chain = result.chains.setdefault(atom.chain, ChainCensus(chain=atom.chain))
        chain.n_ca_lines += 1
        chain.residue_numbers.add(atom.resnum)
        seen_coords[atom.chain][atom.coord] += 1
        identities[atom.chain][atom.resnum].add(atom.resname)

    for chain_id, counter in seen_coords.items():
        result.chains[chain_id].n_duplicate_ca = sum(
            count - 1 for count in counter.values() if count > 1
        )
    for chain_id, per_residue in identities.items():
        result.chains[chain_id].identity_conflicts = {
            resnum: names for resnum, names in per_residue.items() if len(names) > 1
        }
    return result


def find_binder_chain(
    path: str | Path, length_range: tuple[int, int], target_chains: tuple[str, ...] = ()
) -> str:
    """Find a unique binder by residue count. Ambiguous or missing matches raise ValueError."""
    inventory = census(path)
    lo, hi = length_range
    candidates = [
        chain_id
        for chain_id, chain in inventory.chains.items()
        if lo <= chain.n_residues <= hi and chain_id not in target_chains
    ]
    if len(candidates) == 1:
        return candidates[0]

    sizes = {c: inventory.chains[c].n_residues for c in inventory.chain_ids}
    if not candidates:
        raise ValueError(
            f"{path}: no chain has {lo}-{hi} residues (found {sizes}). The "
            "generator did not produce a binder in the requested window."
        )
    raise ValueError(
        f"{path}: {len(candidates)} chains fall in {lo}-{hi} residues "
        f"({candidates}, sizes {sizes}). Residue count cannot discriminate "
        "the binder here; narrow the window or pass target_chains."
    )


def chain_sequence(path: str | Path, chain: str) -> tuple[str, list[int]]:
    """Return the sequence and deposited residue numbers, preserving numbering gaps."""
    atoms = [a for a in read_pdb(path, ca_only=True) if a.chain == chain]
    by_resnum = {a.resnum: a.resname for a in atoms}
    numbers = sorted(by_resnum)
    return "".join(THREE_TO_ONE[by_resnum[n]] for n in numbers), numbers


def verifier_sequence(
    path: str | Path, chain: str, substitution: tuple[int, str]
) -> str:
    """Apply a (residue number, one-letter code) substitution to the deposited sequence.

    Raise ValueError if the residue is missing or already has the requested identity.
    """
    sequence, numbers = chain_sequence(path, chain)
    resnum, want = substitution
    if resnum not in numbers:
        raise ValueError(
            f"{path} chain {chain}: residue {resnum} is not modelled "
            f"(range {numbers[0] if numbers else '?'}-"
            f"{numbers[-1] if numbers else '?'}); the documented "
            "substitution cannot be applied"
        )
    index = numbers.index(resnum)
    if sequence[index] == want:
        raise ValueError(
            f"{path} chain {chain}: residue {resnum} is already {want!r}. "
            "This correction is specific to the deposited coordinates; a "
            "file that already carries it is a different input."
        )
    return sequence[:index] + want + sequence[index + 1 :]
