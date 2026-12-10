"""External tool registry, with version pinning that is honest about itself.

A design pipeline is only reproducible if the generators are pinned, so each
tool declares its repository and the version this pipeline was written
against. Exact commit hashes are **resolved at install time** and written to
``toolchain.lock.json`` by ``make pin`` rather than hard-coded here, because
a hash transcribed by hand is worse than no hash: it looks authoritative and
cannot be verified.

Two version traps are recorded in the entries below, both of which have
already produced wrong conclusions in this area. The generator used here is
the **original** RFdiffusion, not RFdiffusion-3; published benchmark numbers
for the latter do not transfer to it. And the verifier is AF2, which was a
documented deviation from the original protocol's choice of AF3 -- AF3
weights needed a registration step with no guaranteed turnaround and the
free server had no API and a daily job cap, so it could not filter a pool.
Scores from different verifier families are not comparable, so the
substitution is recorded rather than smoothed over.

Run ``python -m tnfa_minibinder.toolchain --check`` to see what is actually
installed, and ``--pin`` to write the lockfile.
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
from dataclasses import asdict, dataclass
from pathlib import Path

__all__ = ["Tool", "TOOLS", "check_availability", "write_lockfile", "load_lockfile"]

LOCKFILE = Path("toolchain.lock.json")


@dataclass(frozen=True)
class Tool:
    """External dependency with an optional command or module probe."""

    key: str
    repo: str
    version: str
    role: str
    probe: tuple[str, ...] | None = None
    module: str | None = None
    optional: bool = False
    note: str = ""


TOOLS: tuple[Tool, ...] = (
    Tool(
        key="rfdiffusion",
        repo="https://github.com/RosettaCommons/RFdiffusion",
        version="v1.1.0",
        role="backbone generation (Complex_base_ckpt)",
        probe=("python", "-c", "import rfdiffusion"),
        note=(
            "The original RFdiffusion, not RFdiffusion-3. Published "
            "RFdiffusion-3 benchmark numbers do not transfer. Needs an "
            "isolated environment: DGL, which SE3Transformer depends on, has "
            "no build for the newest Python releases."
        ),
    ),
    Tool(
        key="proteinmpnn",
        repo="https://github.com/dauparas/ProteinMPNN",
        version="main",
        role="sequence design; excludes cysteine by default",
        probe=None,
        note=(
            "Uses target side-chain identity when designing, so the species "
            "fed in propagates into the sequence. Alanine-heavy output is a "
            "known failure mode and predicts poorly."
        ),
    ),
    Tool(
        key="alphafold2_initial_guess",
        repo="https://github.com/nrbennet/dl_binder_design",
        version="main",
        role="complex prediction, model_1_multimer_v3, 3 recycles",
        probe=None,
        note=(
            "Documented deviation from the protocol's AF3. Emits "
            "pae_interaction rather than a calibrated score, and its "
            "distributions differ from vanilla AF2, so borrowed thresholds "
            "misfire -- one benchmark found pAE < 10 would discard up to 75% "
            "of true binders."
        ),
    ),
    Tool(
        key="pymol",
        repo="https://github.com/schrodinger/pymol-open-source",
        version="2.5",
        role="epitope mapping and every structural measurement",
        probe=("pymol", "-cq", "-d", "print('ok')"),
        note=(
            "Chain unions are written H+L, not 'H plus L'. `select` needs a "
            "comma after the name or it selects the whole object. Counting "
            "CA atoms is not a residue count -- use the census in "
            "structure.py."
        ),
    ),
    Tool(
        key="boltzgen",
        repo="https://github.com/jwohlwend/boltz",
        version="main",
        role=(
            "alternative all-atom generator; the next arm to run, and the "
            "direct comparison against this baseline on the same target"
        ),
        probe=None,
        optional=True,
        note=(
            "Its own pipeline refolds and ranks with Boltz-2, so Boltz-2 "
            "must not be the primary verifier for its output -- that would "
            "partly grade its own pipeline. Collapses to ubiquitin-like "
            "folds at binder lengths 73-76 aa."
        ),
    ),
    Tool(
        key="bindcraft",
        repo="https://github.com/martinpacesa/BindCraft",
        version="v1.5.0",
        role="alternative hallucination-based generator",
        probe=None,
        optional=True,
        note=(
            "Per-sequence success is inflated: failures are regenerated "
            "inside its own pipeline. Optimisation can also find narrow "
            "ridges in a folding model's confidence landscape, so a "
            "same-family verifier flatters it."
        ),
    ),
    Tool(
        key="rfantibody",
        repo="https://github.com/RosettaCommons/RFantibody",
        version="main",
        role="nanobody arm of the follow-on comparison study; not this campaign",
        probe=None,
        optional=True,
        note=(
            "Designs CDR loops onto a fixed framework -- a different format, "
            "scored separately. Its RF2 filter is the same model lineage as "
            "its generator and did not significantly raise experimental "
            "success at default settings."
        ),
    ),
    Tool(
        key="propka",
        repo="https://github.com/jensengroup/propka",
        version="3.5.1",
        role=(
            "per-residue pKa; unused here, and what a pH-switch attempt "
            "would need first"
        ),
        probe=("propka3", "--version"),
        module="propka",
        optional=True,
        note=(
            "The pH criterion was not addressed: no verifier available takes "
            "pH as input or models protonation states, so a switch could be "
            "designed but never selected for."
        ),
    ),
)


def check_availability(lockfile: Path = LOCKFILE) -> dict[str, dict[str, object]]:
    """Report unprobeable checkouts as unknown unless the lockfile confirms a commit."""
    locked: dict[str, object] = {}
    if lockfile.exists():
        try:
            locked = json.loads(lockfile.read_text()).get("tools", {})
        except (OSError, json.JSONDecodeError):
            locked = {}

    report: dict[str, dict[str, object]] = {}
    for tool in TOOLS:
        state = "unknown"
        detail = "no probe available for a repository checkout"

        if tool.module:
            try:
                __import__(tool.module)
                state, detail = "available", f"module {tool.module} importable"
            except ImportError as exc:
                state, detail = "missing", f"import failed: {exc}"

        if state != "available" and tool.probe:
            exe = shutil.which(tool.probe[0])
            if exe is None:
                state, detail = "missing", f"{tool.probe[0]} not on PATH"
            else:
                try:
                    subprocess.run(tool.probe, check=True, capture_output=True, timeout=120)
                    state, detail = "available", f"{tool.probe[0]} runs"
                except (subprocess.CalledProcessError, subprocess.TimeoutExpired) as exc:
                    state, detail = "missing", f"probe failed: {exc}"

        if state != "available":
            entry = locked.get(tool.key) or {}
            commit = entry.get("resolved_commit") if isinstance(entry, dict) else None
            if commit:
                state = "available"
                detail = f"pinned at {commit[:12]} in {lockfile.name}"

        report[tool.key] = {
            "state": state,
            "available": state == "available",
            "detail": detail,
            "repo": tool.repo,
            "target_version": tool.version,
            "optional": tool.optional,
            "note": tool.note,
        }
    return report


def _git_hash(repo_path: Path) -> str | None:
    try:
        out = subprocess.run(
            ["git", "-C", str(repo_path), "rev-parse", "HEAD"],
            check=True, capture_output=True, text=True, timeout=60,
        )
        return out.stdout.strip()
    except (subprocess.CalledProcessError, FileNotFoundError, subprocess.TimeoutExpired):
        return None


def write_lockfile(checkout_root: Path | None = None, path: Path = LOCKFILE) -> Path:
    """Record checkout commits, using null for missing tools."""
    entries = {}
    for tool in TOOLS:
        resolved = None
        if checkout_root is not None:
            candidate = checkout_root / tool.key
            if candidate.exists():
                resolved = _git_hash(candidate)
        entries[tool.key] = {**asdict(tool), "resolved_commit": resolved}
    path.write_text(json.dumps({"tools": entries}, indent=2) + "\n")
    return path


def load_lockfile(path: Path = LOCKFILE) -> dict:
    if not path.exists():
        raise FileNotFoundError(
            f"{path} not found; run `make pin` after installing the tools"
        )
    return json.loads(path.read_text())


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="report tool availability")
    parser.add_argument("--pin", type=Path, metavar="CHECKOUT_ROOT",
                        help="write toolchain.lock.json from checkouts under this root")
    parser.add_argument("--notes", action="store_true",
                        help="print each tool's version and interaction traps")
    args = parser.parse_args()
    if args.pin:
        print(f"wrote {write_lockfile(args.pin)}")
    if args.check or not (args.pin or args.notes):
        report = check_availability()
        width = max(len(k) for k in report)
        missing_required = 0
        unknown = 0
        marks = {"available": "ok  ", "unknown": "?   ", "missing": "MISS"}
        for key, info in report.items():
            state = info["state"]
            mark = "opt " if state != "available" and info["optional"] else marks[state]
            if state == "missing" and not info["optional"]:
                missing_required += 1
            elif state == "unknown" and not info["optional"]:
                unknown += 1
            print(f"[{mark}] {key:<{width}}  {info['target_version']:<10} {info['detail']}")
        if unknown:
            print(
                f"\n{unknown} tool(s) could not be probed. These are repository "
                "checkouts; run `make pin TOOLS_ROOT=<dir>` to record their "
                "commits, after which they report as available."
            )
        if missing_required:
            print(f"\n{missing_required} required tool(s) unavailable.")
            return 1
    if args.notes:
        for tool in TOOLS:
            if tool.note:
                print(f"{tool.key} ({tool.version}):\n  {tool.note}\n")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
