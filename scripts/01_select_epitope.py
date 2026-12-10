#!/usr/bin/env python3
"""Hotspot selection, and the two reversals that produced it.

Runs before any GPU time, and needs neither network nor GPU: everything it
reads is committed under ``data/``. Reproduces, from those inputs:

  * human/mouse conservation over the candidate residues
  * how much of each antibody footprint is divergent or buried
  * the demonstration that the antibody-derived set is absent from the
    receptor footprint entirely
  * the demonstration that the combined set is geometrically impossible
  * the ranked candidate sets, with the constraint each one fails
  * what 0 of 160 actually bounds

    python scripts/01_select_epitope.py [--min-exposure 60] [--max-span 25]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from tnfa_minibinder import power  # noqa: E402
from tnfa_minibinder.conservation import (  # noqa: E402
    load_ortholog_table,
    read_fasta,
    whole_chain_identity,
)
from tnfa_minibinder.constants import (  # noqa: E402
    BACKBONES_GENERATED,
    DESIGNS_GENERATED,
    DESIGNS_MEETING_BAR,
    FAB_NATIVE_CONTACTS,
    FAB_SHARED_CONTACTS,
    HOTSPOTS,
    RECEPTOR_SITE_STRETCH,
    TNFR2_GROUP_32,
    TNFR2_GROUP_86,
)
from tnfa_minibinder.epitope import (  # noqa: E402
    CONSTRAINTS,
    find_hotspot_sets,
    load_distances,
    load_residues,
)

# Residue numbers repeat across protomers.
CHAINS = {
    33: "A", 67: "A", 110: "A", 112: "B",
    85: "C", 86: "C", 87: "C", 88: "C", 89: "C", 92: "C", 79: "C",
    141: "A", 143: "C", 144: "C", 145: "C", 146: "C",
}


def rule(title: str) -> None:
    print()
    print("=" * 68)
    print(title)
    print("=" * 68)


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--min-exposure", type=float, default=60.0)
    ap.add_argument("--max-span", type=float, default=25.0,
                    help="reach heuristic for one 55-85 aa binder")
    args = ap.parse_args()

    data = ROOT / "data"
    orthologs = load_ortholog_table(data / "analysis/residue_table.tsv")
    residues = load_residues(data / "analysis/residue_table.tsv", orthologs)
    distances = load_distances(data / "analysis/hotspot_distances.tsv")
    by_resnum = {r.resnum: r for r in residues}

    rule("1. Conservation")
    identical, aligned, fraction = whole_chain_identity()
    print(f"  whole chain (structural)  : {identical}/{aligned} = {100 * fraction:.1f}%")
    print("  challenge page states     : ~79% for the soluble domains")
    print("  => the agreement is what validates the alignment.")
    divergent = orthologs.divergent(1, 157)
    print(f"\n  divergent among candidates: {len(divergent)}")
    print("    " + " ".join(f"{p.resnum}{p.human}>{p.mouse}" for p in divergent))
    unrecorded = orthologs.unrecorded(1, 157)
    print(f"  mouse residue unrecorded  : "
          f"{' '.join(str(p.resnum) for p in unrecorded)}")
    print("    (not the same as divergent, and not filtered as if it were)")

    rule("2. The antibody footprints, which were used first and superseded")
    for pdb, contacts in FAB_NATIVE_CONTACTS.items():
        div = [r for r in contacts if orthologs.get(r) and orthologs.is_conserved(r) is False]
        in_32 = [r for r in contacts if r in TNFR2_GROUP_32]
        in_86 = [r for r in contacts if r in TNFR2_GROUP_86]
        print(f"  {pdb}: {len(contacts)} native contacts, "
              f"{len(in_32)} in the 32-group, {len(in_86)} in the 86-group, "
              f"{len(div)} divergent in mouse")
    print(f"  shared by both           : {list(FAB_SHARED_CONTACTS)}")
    stretch_contacts = [
        r for r in RECEPTOR_SITE_STRETCH
        for contacts in FAB_NATIVE_CONTACTS.values() if r in contacts
    ]
    print(f"\n  receptor stretch {RECEPTOR_SITE_STRETCH[0]}-{RECEPTOR_SITE_STRETCH[-1]} "
          f"contacted by either Fab: {stretch_contacts or 'none'}")
    print("  => no residue of the receptor stretch is within 8 A of either Fab.")
    print("     Blocking a receptor does not require covering its contacts.")

    rule("3. Exposure, which excluded two otherwise-plausible residues")
    for resnum in (84, 141, 86, 87, 88, 33):
        res = by_resnum.get(resnum)
        if res is None:
            continue
        measured = "/".join("-" if e is None else f"{e:g}" for e in res.exposure)
        verdict = "exposed" if res.exposed(args.min_exposure) else "TOO BURIED"
        print(f"  {res.aa}{resnum}: {measured:>12}  min {res.min_exposure}  {verdict}")

    rule("4. Candidate sets, and the constraint each one fails")
    for constraint in CONSTRAINTS:
        print(f"  {constraint.name}:")
        print(f"    {constraint.rationale}")
    print()
    table = data / "analysis/epitope_candidates.tsv"
    for line in table.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        print("  " + line)

    rule("5. The same search, run over the committed residues")
    ranked = find_hotspot_sets(
        residues, distances, CHAINS,
        set_size=4, min_exposure=args.min_exposure, max_span_a=args.max_span,
    )
    passing = [(hs, fails) for hs, fails in ranked if not fails]
    print(f"  sets of 4 enumerated : {len(ranked)}")
    print(f"  sets passing all five: {len(passing)}")
    for hs, _ in passing:
        span = "-" if hs.max_span_a is None else f"{hs.max_span_a:.1f} A"
        print(f"    {','.join(hs.labels)}  span {span}")
    chosen = {h for h in HOTSPOTS}
    if any(set(hs.labels) == chosen for hs, _ in passing):
        print(f"  => the campaign's set {','.join(HOTSPOTS)} is among them.")
    print("\n  Nearest misses, with what they fail:")
    for hs, fails in [r for r in ranked if r[1]][:6]:
        span = "unmeasured" if hs.max_span_a is None else f"{hs.max_span_a:.1f} A"
        print(f"    {','.join(hs.labels):<24} span {span:<12} fails: {', '.join(fails)}")

    rule("6. What 0 of 160 bounds")
    report = power.assess(
        n_designs=DESIGNS_GENERATED,
        n_backbones=BACKBONES_GENERATED,
        n_passing=DESIGNS_MEETING_BAR,
    )
    print(f"  designs / backbones      : {report.n_designs} / {report.n_backbones}")
    print(f"  bound on sequences (n={report.n_designs}) : "
          f"{100 * report.bound_on_sequences:.1f}%")
    print(f"  bound on backbones (n={report.n_backbones})  : "
          f"{100 * report.bound_on_backbones:.1f}%  <- the honest one")
    print("\n  P(zero passes) if the true rate were:")
    for rate in (0.001, 0.005, 0.01, 0.02):
        p = power.probability_of_zero(rate, report.n_designs)
        print(f"    {100 * rate:>4.1f}%  ->  {100 * p:>4.0f}%")
    print("\n  Designs needed for a 95% chance of one pass:")
    for rate in (0.01, 0.005, 0.001):
        print(f"    {100 * rate:>4.1f}%  ->  ~{power.designs_for_detection(rate):,}")
    print(f"\n  informative null: {report.is_informative}")
    print("  => a correctly configured pipeline with a 0.1% hit rate would have")
    print("     returned zero 85% of the time. The null is almost uninformative")
    print("     about whether the setup was right.")

    rule("7. Target sequence")
    human = read_fasta(data / "targets/tnfa_human_1tnf.fasta")
    print(f"  reference length: {len(human)} residues")
    print("  note: this is the reference sequence, not the coordinate identities.")
    print("  They differ at exactly one position, and a naive full-string check")
    print("  against the coordinates hard-fails there. The verifier sequence is")
    print("  derived from the coordinates, then corrected.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
