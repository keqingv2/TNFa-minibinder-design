#!/usr/bin/env python3
"""Fetch the structures and write the cropped target.

Needs network. Everything the analysis depends on is already committed under
``data/``, so this script is for rebuilding the design target, not for
reproducing the epitope analysis -- ``01_select_epitope.py`` needs neither
network nor GPU.

    python scripts/00_fetch_inputs.py [--outdir results/target]

The censused output is the authority on its own residue range. That is not
fussiness: three sources once disagreed about this target's range, and the
only one that could be checked cleanly was a file fetched and censused in
one place. A structure that arrives without a census is how an entire
working PyMOL session once reached the pipeline labelled as a two-chain
crop -- overlaid copies of the same chain, antibody chains from the Fab
complexes, extra protomers as D/E/F.
"""

from __future__ import annotations

import argparse
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from tnfa_minibinder.constants import (  # noqa: E402
    MODELLED_RANGE,
    PDB_EPITOPE,
    PDB_FAB_ADALIMUMAB,
    PDB_FAB_INFLIXIMAB,
    PDB_MOUSE,
    PDB_TARGET,
    RESIDUES_PER_CHAIN,
    TARGET_CHAINS,
)
from tnfa_minibinder.structure import THREE_TO_ONE, census  # noqa: E402

RCSB = "https://files.rcsb.org/download/{pdb}.pdb"

STRUCTURES = {
    PDB_TARGET: "design target; cropped to the two groove protomers",
    PDB_EPITOPE: "defines the epitope (TNF-TNFR2)",
    PDB_MOUSE: "conservation check",
    PDB_FAB_ADALIMUMAB: "superseded epitope proxy",
    PDB_FAB_INFLIXIMAB: "superseded epitope proxy",
}


def fetch(pdb: str, outdir: Path) -> Path:
    dest = outdir / f"{pdb.lower()}.pdb"
    if dest.exists():
        print(f"  {dest.name} already present")
        return dest
    url = RCSB.format(pdb=pdb)
    print(f"  fetching {pdb} -> {dest.name}")
    with urllib.request.urlopen(url, timeout=120) as response:  # noqa: S310
        dest.write_bytes(response.read())
    return dest


def crop(src: Path, chains: tuple[str, ...], dest: Path) -> Path:
    """Keep protein ATOM records for the requested chains."""
    kept: list[str] = []
    for line in src.read_text().splitlines():
        if not line.startswith("ATOM"):
            continue
        if line[21] not in chains:
            continue
        if line[17:20].strip() not in THREE_TO_ONE:
            continue
        kept.append(line)
    dest.write_text("\n".join(kept) + "\nEND\n")
    return dest


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--outdir", type=Path, default=ROOT / "results" / "target")
    args = ap.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    print("Fetching structures")
    paths = {}
    for pdb, role in STRUCTURES.items():
        print(f"  {pdb}: {role}")
        paths[pdb] = fetch(pdb, args.outdir)

    print(f"\nCropping {PDB_TARGET} to chains {'+'.join(TARGET_CHAINS)}")
    target = crop(
        paths[PDB_TARGET], TARGET_CHAINS, args.outdir / f"{PDB_TARGET.lower()}_crop.pdb"
    )
    mouse = crop(
        paths[PDB_MOUSE], TARGET_CHAINS, args.outdir / f"{PDB_MOUSE.lower()}_crop.pdb"
    )

    status = 0
    for label, path, expect_per_chain in (
        ("target", target, RESIDUES_PER_CHAIN),
        ("mouse", mouse, None),
    ):
        print(f"\nCensus: {label} ({path.name})")
        inventory = census(path)
        for chain_id in inventory.chain_ids:
            chain = inventory.chains[chain_id]
            print(
                f"  chain {chain_id}: {chain.n_residues} residues, "
                f"range {chain.residue_range}, {chain.n_ca_lines} CA lines"
            )
        problems = inventory.expect(
            chains=TARGET_CHAINS,
            residue_range=MODELLED_RANGE,
            residues_per_chain=expect_per_chain,
        )
        if problems:
            print("  PROBLEMS:")
            for problem in problems:
                print(f"    - {problem}")
            # Mouse TNF lacks residue 73.
            if label == "target":
                status = 1
        else:
            print("  clean")

    print(f"\nWrote {target} and {mouse}")
    return status


if __name__ == "__main__":
    raise SystemExit(main())
