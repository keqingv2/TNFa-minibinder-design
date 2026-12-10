"""Pipeline stages for structure preparation, generation and scoring."""

from __future__ import annotations

import logging
import shutil
import subprocess
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

from .constants import (
    CROP_ATOMS,
    CROP_RESIDUES,
    MODELLED_RANGE,
    PDB_MOUSE,
    PDB_TARGET,
    RESIDUES_PER_CHAIN,
    TARGET_CHAINS,
    VERIFIER_SUBSTITUTION,
)
from .structure import census, find_binder_chain, verifier_sequence
from .topology import describe

log = logging.getLogger(__name__)

Design = dict[str, Any]

__all__ = [
    "StageError",
    "build_contig",
    "build_potentials",
    "prepare_target",
    "build_mouse_target",
    "generate_backbones",
    "measure_geometry",
    "design_sequences",
    "predict_complexes",
    "check_ortholog",
]


class StageError(RuntimeError):
    """A pipeline stage could not run."""


def _require(executable: str, hint: str) -> str:
    path = shutil.which(executable)
    if path is None:
        raise StageError(
            f"{executable!r} not on PATH. {hint} "
            "Run `python -m tnfa_minibinder.toolchain --check` for the full list."
        )
    return path


def _run(cmd: Sequence[str], cwd: Path | None = None) -> str:
    log.info("exec: %s", " ".join(str(c) for c in cmd))
    proc = subprocess.run(
        [str(c) for c in cmd], cwd=cwd, capture_output=True, text=True
    )
    if proc.returncode != 0:
        raise StageError(
            f"command failed ({proc.returncode}): {' '.join(str(c) for c in cmd)}\n"
            f"stderr:\n{proc.stderr[-4000:]}"
        )
    return proc.stdout


def build_contig(config: Mapping[str, Any]) -> str:
    """Join target chains with /0 breaks and append the binder length range."""
    target = config["target"]
    gen = config["generation"]
    lo, hi = target["modelled_range"]
    length_lo, length_hi = gen["binder_length_aa"]
    segments = [f"{chain}{lo}-{hi}/0" for chain in target["chains_used"]]
    return f"[{' '.join(segments)} {length_lo}-{length_hi}]"


def build_potentials(config: Mapping[str, Any], run: str) -> list[str]:
    """Format guiding potentials for one run.

    Raise StageError if binder_ROG omits min_dist. The default floor of
    15 Å exceeds the expected radius of gyration for this length range.
    """
    runs = config["generation"]["runs"]
    if run not in runs:
        raise StageError(f"unknown run {run!r}; config declares {sorted(runs)}")
    spec = runs[run].get("guiding_potentials") or []
    out: list[str] = []
    for entry in spec:
        if isinstance(entry, str):
            if "binder_ROG" in entry and "min_dist" not in entry:
                raise StageError(
                    f"run {run!r}: binder_ROG without min_dist ({entry!r}). The "
                    "implementation clamps at the 15 A default, above the "
                    "10.4-11.9 A a compact binder of this length needs, so the "
                    "potential stops before it does anything useful."
                )
            out.append(entry)
            continue
        kind = entry["type"]
        parts = [f"type:{kind}", f"weight:{entry['weight']}"]
        if kind == "binder_ROG":
            if "min_dist" not in entry:
                raise StageError(
                    f"run {run!r}: binder_ROG declared without min_dist. See "
                    "build_potentials.__doc__."
                )
            parts.append(f"min_dist:{entry['min_dist']}")
        out.append(",".join(parts))
    return out


def prepare_target(config: Mapping[str, Any], workdir: Path) -> Path:
    """Fetch and crop the target, then check the deposited chain ranges."""
    workdir.mkdir(parents=True, exist_ok=True)
    target_cfg = config["target"]
    out = workdir / f"{target_cfg['structure'].lower()}_crop.pdb"
    if not out.exists():
        raise StageError(
            f"{out} not found. Run `python scripts/00_fetch_inputs.py` to fetch "
            f"{target_cfg['structure']} and write the "
            f"{'+'.join(target_cfg['chains_used'])} crop. The pipeline does not "
            "fetch silently: a structure that arrives without a census is how a "
            "whole working session once reached the generator as a 'crop'."
        )

    inventory = census(out)
    problems = inventory.expect(
        chains=tuple(target_cfg["chains_used"]),
        residue_range=tuple(target_cfg["modelled_range"]),
        residues_per_chain=target_cfg.get("residues_per_chain"),
    )
    if problems:
        raise StageError(
            f"census of {out} disagrees with the config:\n  "
            + "\n  ".join(problems)
        )
    log.info(
        "target %s: chains %s, %d residues (expected %d)",
        out.name, inventory.chain_ids, inventory.n_residues, CROP_RESIDUES,
    )
    return out


def build_mouse_target(config: Mapping[str, Any], workdir: Path) -> Path:
    """Write the mouse target, preserving the gap at residue 73."""
    workdir.mkdir(parents=True, exist_ok=True)
    out = workdir / f"{PDB_MOUSE.lower()}_crop.pdb"
    if not out.exists():
        raise StageError(
            f"{out} not found. Run `python scripts/00_fetch_inputs.py` to fetch "
            f"{PDB_MOUSE} and write the matching crop."
        )
    return out


def generate_backbones(
    config: Mapping[str, Any], target: Path, run: str, workdir: Path
) -> list[Path]:
    """Run the generator for one configured run."""
    _require(
        "python",
        "RFdiffusion runs from its own checkout and needs an isolated "
        "environment: DGL, which SE3Transformer depends on, has no build for "
        "the newest Python releases.",
    )
    gen = config["generation"]
    runs = gen["runs"]
    if run not in runs:
        raise StageError(f"unknown run {run!r}; config declares {sorted(runs)}")

    workdir.mkdir(parents=True, exist_ok=True)
    contig = build_contig(config)
    potentials = build_potentials(config, run)
    spec = runs[run]
    log.info(
        "run %s: contig %s, %d backbones, potentials %s",
        run, contig, spec["backbones"], potentials or "none",
    )
    raise StageError(
        "Backbone generation is not wired to a local generator in this "
        f"repository. The campaign ran it in a notebook; the as-run settings "
        f"for {run!r} are contig {contig!r}, hotspots "
        f"{','.join(config['hotspots']['residues'])}, "
        f"{spec['backbones']} backbones, potentials {potentials or 'none'}, "
        f"noise_scale_ca/frame {gen['noise_scale_ca']}/{gen['noise_scale_frame']}, "
        f"deterministic {gen['deterministic']}. Point this stage at an "
        "RFdiffusion checkout to run it here."
    )


def measure_geometry(
    config: Mapping[str, Any], backbones: Sequence[Path]
) -> list[Design]:
    """Attach backbone geometry to each generated structure."""
    length_range = tuple(config["generation"]["binder_length_aa"])
    out: list[Design] = []
    for path in backbones:
        binder_chain = find_binder_chain(
            path, length_range, target_chains=tuple(config["target"]["chains_used"])
        )
        from .structure import read_pdb

        coords = [a.coord for a in read_pdb(path, ca_only=True) if a.chain == binder_chain]
        geometry = describe(coords)
        out.append(
            {
                "id": path.stem,
                "pdb": path.name,
                "binder_chain": binder_chain,
                "binder_len": geometry.n_residues,
                "end_to_end_ratio": round(geometry.end_to_end_ratio, 3),
                "rg_ratio": round(geometry.rg_ratio, 3),
                "n_segments": geometry.n_segments,
                "helix_fraction": round(geometry.helix_fraction, 3),
                "n_chain_breaks": geometry.n_chain_breaks,
            }
        )
    return out


def design_sequences(
    config: Mapping[str, Any], backbones: Sequence[Path], run: str, workdir: Path
) -> list[Design]:
    """Identify the binder by length because the generator reassigns chain IDs."""
    workdir.mkdir(parents=True, exist_ok=True)
    sd = config["sequence_design"]
    temperature = config["generation"]["runs"][run]["mpnn_temperature"]
    length_range = tuple(config["generation"]["binder_length_aa"])
    for path in backbones:
        find_binder_chain(
            path, length_range, target_chains=tuple(config["target"]["chains_used"])
        )
    raise StageError(
        "Sequence design is not wired to a local checkout in this "
        f"repository. As-run settings for {run!r}: engine {sd['engine']!r}, "
        f"temperature {temperature}, {sd['seqs_per_backbone']} sequences per "
        f"backbone, omit_aa {sd['omit_aa']!r}. Point this stage at a "
        "ProteinMPNN checkout to run it here."
    )


def predict_complexes(
    config: Mapping[str, Any], designs: Sequence[Design], target: Path, workdir: Path
) -> list[Design]:
    """Co-fold each design against the target and attach the metrics."""
    workdir.mkdir(parents=True, exist_ok=True)
    ver = config["verification"]
    sequence = verifier_sequence(
        target, config["target"]["chains_used"][0], VERIFIER_SUBSTITUTION
    )
    log.info(
        "verifier target: %d residues, position %d corrected to %s",
        len(sequence), *VERIFIER_SUBSTITUTION,
    )
    raise StageError(
        "Complex prediction is not wired to a local checkout in this "
        f"repository. As-run settings: {ver['bulk_filter']}. The campaign ran "
        "it in a notebook at ~48 s/sequence on a T4. Point this stage at a "
        "dl_binder_design checkout to run it here."
    )


def check_ortholog(
    config: Mapping[str, Any], designs: Sequence[Design], mouse: Path, workdir: Path
) -> list[Design]:
    """Co-fold against the mouse target and attach the metrics."""
    workdir.mkdir(parents=True, exist_ok=True)
    raise StageError(
        "Mouse co-folding is not wired to a local checkout in this "
        f"repository. As-run approach: {config['verification']['mouse_check']}."
    )


def expected_crop_summary() -> str:
    """Return the expected crop counts for dry runs."""
    lo, hi = MODELLED_RANGE
    return (
        f"{PDB_TARGET} chains {'+'.join(TARGET_CHAINS)}: {CROP_ATOMS} atoms, "
        f"{CROP_RESIDUES} residues, {'/'.join(f'{c}{lo}-{hi}' for c in TARGET_CHAINS)} "
        f"({RESIDUES_PER_CHAIN} per chain)"
    )
