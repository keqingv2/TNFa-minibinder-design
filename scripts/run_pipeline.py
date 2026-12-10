#!/usr/bin/env python3
"""Single entry point: target in, ranked designs out.

    python scripts/run_pipeline.py --config configs/pipeline.yaml --dry-run

Stages run in the order declared in ``filters.STAGES``. Each one writes its
design table to ``results/stages/`` so a run can be resumed, inspected, or
stopped partway with ``--to``.

The filter stack is interleaved with the compute stages rather than applied
at the end, because the point of the ordering is to stop paying the verifier
for designs a free geometry or sequence check already rejects. The campaign
itself ran the verifier on 100% of designs, including ten backbones that
were visibly single straight helices.

Two behaviours here are deliberate and easy to mistake for bugs.

**Selection does not consume the filter stack's survivors.** It ranks the
unfiltered pool. Zero designs met the pre-specified bar and the submission
was still produced -- ranked, with every row flagged. Ranking survivors
instead would turn an honest gate into an empty deliverable.

**A planned run can refuse to start.** ``--check-power`` compares the
configured budget against the smallest pass rate worth detecting and stops
if the run could not detect it. That is the campaign's central finding
turned into a precondition: a pass rate reported without the n it could have
detected is not a result.

Nothing here invents a metric. If a stage cannot run, the pipeline stops
with the reason; it does not fill in a default and carry on.
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from tnfa_minibinder import power, stages  # noqa: E402
from tnfa_minibinder.filters import (  # noqa: E402
    build_default_stack,
    build_geometry_stack,
)
from tnfa_minibinder.report import (  # noqa: E402
    write_designs,
    write_funnel,
    write_shortlist,
)
from tnfa_minibinder.runs import comparison_markdown, summarise_all  # noqa: E402
from tnfa_minibinder.selection import compare_variants, run_composition, select  # noqa: E402

log = logging.getLogger("pipeline")

ORDER = [
    "generate",
    "geometry_filter",
    "sequence",
    "seq_filter",
    "fold",
    "struct_filter",
    "ortholog",
    "selection",
]


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--config", type=Path, default=Path("configs/pipeline.yaml"))
    ap.add_argument("--workdir", type=Path, default=Path("results"))
    ap.add_argument("--runs", nargs="*", default=None,
                    help="runs to execute; default is every run in the config")
    ap.add_argument("--to", choices=ORDER, default="selection",
                    help="stop after this stage")
    ap.add_argument("--dry-run", action="store_true",
                    help="report the plan and tool availability, run nothing")
    ap.add_argument("--check-power", action="store_true",
                    help="refuse to start a run that could not detect the "
                         "pass rate it is looking for")
    ap.add_argument("-v", "--verbose", action="store_true")
    args = ap.parse_args()

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(levelname)-7s %(name)s: %(message)s",
    )
    config = yaml.safe_load(args.config.read_text())
    run_names = args.runs or list(config["generation"]["runs"])

    if args.dry_run:
        return _dry_run(config, run_names, args.to)
    if args.check_power and not _power_ok(config, run_names):
        return 2

    stage_dir = args.workdir / "stages"
    stage_dir.mkdir(parents=True, exist_ok=True)

    geometry_stack = build_geometry_stack(config)
    stack = build_default_stack(config)

    target = stages.prepare_target(config, args.workdir / "target")
    log.info("target prepared: %s", target)

    designs: list[dict] = []
    for run in run_names:
        log.info("run %s: %s", run, config["generation"]["runs"][run].get("purpose", ""))
        backbones = stages.generate_backbones(
            config, target, run, args.workdir / "backbones" / run
        )
        geometry = stages.measure_geometry(config, backbones)
        write_designs(geometry, stage_dir / f"00_{run}_backbones.csv")
        if _stop(args.to, "generate"):
            continue

        kept = geometry_stack.apply(geometry, upto_stage="geometry_filter")
        log.info("run %s: %d/%d backbones survive the geometry gates",
                 run, len(kept), len(geometry))
        if _stop(args.to, "geometry_filter"):
            continue

        surviving = [Path(d["pdb"]) for d in kept]
        run_designs = stages.design_sequences(
            config, surviving, run, args.workdir / "sequences" / run
        )
        for d in run_designs:
            d["run"] = run
            d["generator"] = config["generation"]["generator"]
        designs.extend(run_designs)

    write_designs(designs, stage_dir / "01_sequences.csv")
    log.info("designed %d sequences", len(designs))
    if _stop(args.to, "sequence"):
        return _finish(stack, geometry_stack, designs, config, args)

    designs = stack.apply(designs, upto_stage="seq_filter")
    write_designs(designs, stage_dir / "02_seq_filtered.csv")
    log.info("%d survive sequence filters", len(designs))
    if _stop(args.to, "seq_filter"):
        return _finish(stack, geometry_stack, designs, config, args)

    designs = _compute(stack, "fold", "af2_initial_guess", designs,
                       lambda d: stages.predict_complexes(
                           config, d, target, args.workdir / "af2"),
                       "designs with no verifier score row are dropped here")
    write_designs(designs, stage_dir / "03_folded.csv")
    if _stop(args.to, "fold"):
        return _finish(stack, geometry_stack, designs, config, args)

    # Rank the full pool, including designs that failed the thresholds.
    passing = stack.apply(designs, upto_stage="struct_filter")
    write_designs(passing, stage_dir / "04_met_the_bar.csv")
    log.info("%d of %d designs meet the pre-specified bar", len(passing), len(designs))
    if not passing:
        log.warning(
            "no design meets the pre-specified bar. The bar is not relaxed: "
            "the submission is the top %d under the pre-specified ranking, "
            "every row flagged meets_prespecified_bar = False.",
            config["selection"]["n_submissions"],
        )
    if _stop(args.to, "struct_filter"):
        return _finish(stack, geometry_stack, designs, config, args)

    mouse = stages.build_mouse_target(config, args.workdir / "target")
    designs = _compute(stack, "ortholog", "af2_mouse", designs,
                       lambda d: stages.check_ortholog(
                           config, d, mouse, args.workdir / "mouse"),
                       "designs with no mouse score row are dropped here")
    if _stop(args.to, "ortholog"):
        return _finish(stack, geometry_stack, designs, config, args)

    return _finish(stack, geometry_stack, designs, config, args)


def _compute(stack, stage, name, designs, fn, rationale):
    """Run a compute stage and record any attrition it causes."""
    entered = len(designs)
    out = fn(designs)
    if len(out) != entered:
        stack.record_stage_loss(stage, name, entered, len(out), rationale)
    return out


def _stop(requested: str, current: str) -> bool:
    return ORDER.index(current) >= ORDER.index(requested)


def _power_ok(config, run_names) -> bool:
    """Check whether the planned run meets the configured detection power."""
    runs = config["generation"]["runs"]
    n_designs = sum(runs[r]["sequences"] for r in run_names)
    n_backbones = sum(runs[r]["backbones"] for r in run_names)
    rate = config["power"]["smallest_detectable_rate"]
    report = power.assess(n_designs, n_backbones, 0, rate)
    needed = power.designs_for_detection(rate)
    if report.is_informative:
        return True
    log.error(
        "this run cannot detect a %.2f%% pass rate: %d designs gives a %.0f%% "
        "chance of zero passes even if the pipeline works. ~%d designs are "
        "needed for a 95%% chance of one pass. Either raise the budget, lower "
        "the rate worth detecting, or state in advance that the finding will "
        "be a bound (<= %.1f%% on %d backbones) and not a verdict on the method.",
        100 * rate, n_designs,
        100 * power.probability_of_zero(rate, n_designs), needed,
        100 * report.honest_bound, n_backbones,
    )
    return False


def _finish(stack, geometry_stack, designs, config, args) -> int:
    """Select, report, and write the funnel."""
    sections: list[tuple[str, str]] = []
    try:
        slots = select(designs, config)
    except KeyError as exc:
        log.info("selection skipped: %s", exc)
        slots = []

    if slots:
        write_shortlist(
            slots, config["reporting"]["shortlist_path"],
            limit=config["reporting"]["shortlist_size"],
        )
        n_meeting = sum(1 for s in slots if s.meets_bar)
        stack.record_stage_loss(
            "selection", "prespecified_ranking", len(designs), len(slots),
            "Ranked over the unfiltered pool by (i_pae asc, i_ptm desc, rmsd "
            "asc), duplicates dropped. Not a quality filter: "
            f"{n_meeting} of {len(slots)} selected designs meet the bar.",
        )
        log.info("selected %d designs (%d meet the bar)", len(slots), n_meeting)
        sections.append((
            "Selection", 
            f"- composition by run: {run_composition(slots)}\n"
            f"- distinct backbones: {len({s.backbone_id for s in slots})}\n"
            f"- meeting the pre-specified bar: {n_meeting} of {len(slots)}\n"
            f"- diversity-cap comparison: {compare_variants(designs, config)}",
        ))

    summaries = summarise_all(
        designs,
        config["filters"]["prespecified_bar"],
        confounds={
            run: tuple(spec.get("confounded_variables", ()))
            for run, spec in config["generation"]["runs"].items()
        },
    )
    if summaries:
        sections.append(("Runs", comparison_markdown(summaries)))

    path = write_funnel(
        stack, args.workdir / "funnel.md",
        header="# Funnel\n\nCounts for the most recent run.",
        geometry_stack=geometry_stack,
        extra_sections=sections,
    )
    log.info("funnel written to %s", path)
    if stack.pending:
        log.info("filters not reached this run: %s", ", ".join(stack.pending))
    return 0


def _dry_run(config, run_names, upto) -> int:
    from tnfa_minibinder.toolchain import check_availability

    runs = config["generation"]["runs"]
    n_designs = sum(runs[r]["sequences"] for r in run_names)
    n_backbones = sum(runs[r]["backbones"] for r in run_names)

    print("Plan")
    print(f"  target        : {stages.expected_crop_summary()}")
    print(f"  hotspots      : {','.join(config['hotspots']['residues'])}")
    print(f"  contig        : {stages.build_contig(config)}")
    print(f"  runs          : {', '.join(run_names)}")
    print(f"  backbones     : {n_backbones}")
    print(f"  sequences     : {n_designs}")
    print(f"  stop after    : {upto}")
    print(f"  submissions   : {config['selection']['n_submissions']}")
    for run in run_names:
        potentials = stages.build_potentials(config, run)
        print(f"    {run}: {runs[run]['backbones']} backbones, "
              f"T={runs[run]['mpnn_temperature']}, "
              f"potentials {potentials or 'none'}")

    print("\nThe bar (fixed before the first run, never relaxed)")
    for key, value in config["filters"]["prespecified_bar"].items():
        print(f"  {key:<12} {value}")

    print("\nPower")
    rate = config["power"]["smallest_detectable_rate"]
    report = power.assess(n_designs, n_backbones, 0, rate)
    print(f"  rate worth detecting      : {100 * rate:.2f}%")
    print(f"  P(zero | that rate)       : "
          f"{100 * power.probability_of_zero(rate, n_designs):.0f}%")
    print(f"  designs for 95% detection : ~{power.designs_for_detection(rate):,}")
    print(f"  bound if this run returns zero: <= "
          f"{100 * report.honest_bound:.1f}% (on {n_backbones} backbones)")
    print(f"  informative null          : {report.is_informative}")
    if not report.is_informative:
        print("  => a null from this run bounds the rate and says little about")
        print("     the setup. Say so in advance, or raise the budget.")
    if not config["power"].get("positive_control_run"):
        print("  => no positive control has been run. Until one has, a null on")
        print("     this target cannot be separated from a broken pipeline.")

    print("\nTools")
    report_tools = check_availability()
    width = max(len(k) for k in report_tools)
    marks = {"available": "ok  ", "unknown": "?   ", "missing": "MISS"}
    missing = unknown = 0
    for key, info in report_tools.items():
        state = info["state"]
        mark = "opt " if state != "available" and info["optional"] else marks[state]
        if state == "missing" and not info["optional"]:
            missing += 1
        elif state == "unknown" and not info["optional"]:
            unknown += 1
        print(f"  [{mark}] {key:<{width}} {info['detail']}")
    if unknown:
        print(f"\n  {unknown} tool(s) are repository checkouts and cannot be "
              "probed; `make pin` records their commits.")
    if missing:
        print(f"\n  {missing} required tool(s) missing; the run would stop at the "
              "first stage that needs one.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
