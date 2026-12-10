# A de novo TNF-α minibinder

Design method for Challenge 2, TNF-α, in the Anthropic × Adaptyv protein design competition: design a minibinder against the receptor-binding groove of human TNF-α.

Pipeline: RFdiffusion → ProteinMPNN → AF2-multimer (as validator, human TNF-α) → mouse co-fold against 2TNF (ranking factor)

0 of 160 designs met the pre-specified quality bar (`i_pae ≤ 10.0 Å`, `pLDDT ≥ 0.80`, `i_ptm ≥ 0.50`, `RMSD ≤ 2.0 Å`), and the thresholds weren't relaxed. The 20 selected designs are the top-ranked.

Sequences are kept private for competition results.

## Hypothesis

A minibinder targeting four conserved, solvent-exposed TNFR2 contacts spanning the A/C protomer junction (`A33`, `C86`, `C87`, `C88`) should engage the receptor-binding groove, and keeping all four hotspots conserved in mouse gives a baseline for human–mouse cross-reactivity without a second design arm.

My first priority was to establish whether I could design a minibinder against the TNF-α receptor-binding groove. The challenge also rewarded pH-selective binding and mouse cross-reactivity, both of which introduced additional constraints. For compute, I was limited to a  16 GB GPU, which limited the number of designs I could generate and evaluate. Therefore I focused on one epitope, cut the chains, and incorporated human–mouse conservation into the initial hotspot selection. I set pH selectivity aside to focus on establishing binding, due to the limitations of compute and the prediction tools.

Reasoning can be found in [docs/DESIGN_RATIONALE.md](docs/DESIGN_RATIONALE.md).

## Approach

- I took the epitope from the TNF–TNFR2 complex (PDB `3ALQ`) rather than the therapeutic antibody complexes (`3WD5`, `4G3Y`). I checked the antibody complexes first as a proxy and dropped them after measuring that no residue in the 84–89 receptor stretch comes within 8 Å of either Fab
- I filtered hotspots on four criteria: inside the TNFR2 footprint, identical in mouse (`2TNF`), solvent-exposed, and reachable by one 55–85 aa minibinder. Only `A33`, `C86`, `C87`, `C88` met all four
- I cropped the target (`1TNF`) to chains A and C whihc formed the groove (`A33–C87` is 13.5 Å; `A33–B87` is 45.2 Å, so chain B isn't part of this site)
- I ran three runs: an unguided baseline (`run1`, 10 backbones / 40 designs), then `binder_ROG` + `binder_ncontacts` guiding potentials at two strengths, after the unguided run gave single straight α-helices in 10 of 10 backbones — `run2` at ROG `weight 3` / `guide_scale 2` (10 / 40), `run3` at `weight 1.5` / `guide_scale 1` (20 / 80), both with quadratic guide decay. `binder_ROG`pulls the binder's radius of gyration down; `binder_ncontacts` rewards contacts inside the binder
- The selection rule was set in advance: pool all 160 designs, rank by `(i_pae asc, i_ptm desc, rmsd asc)`, drop duplicate sequences, and take the top 20 without post-hoc filtering
- Pipeline: RFdiffusion, ProteinMPNN, AF2-multimer, mouse co-fold against 2TNF

## Candidate evaluation

- Guiding potentials improved backbone shape without improving the interface. Median end-to-end ratio dropped from 0.95 to 0.25, Rg ratio from 1.49 to 1.07, and helical segments went from 1 to 3. Median `i_pae` did not follow: 26.86 Å unguided (`run1`), 27.40 Å at the high dose (`run2`), 27.04 Å at the low dose (`run3`). The best `i_pae` improved from 18.49 to 15.99 Å
- Only the lower potential dose improved designability. Median `RMSD` against the diffused pose was 23.89 Å unguided (`run1`), 24.12 Å at `w=3` / `guide_scale=2` (`run2`) and 16.47 Å at `w=1.5` / `guide_scale=1` (`run3`); the share of designs AF2 rebuilt worse than 30 Å went 38% → 30% → 10%. So `run2` is indistinguishable from the unguided baseline on this metric, and nothing in the campaign was reliably rebuildable — even `run3`'s median sits 8× above the 2.0 Å bar
- The sample size was too small and had no positive control. Zero passes across 40 backbones only bounds the true pass rate below ~7.5%, and a working pipeline with a 0.1% hit rate still returns zero 85% of the time at n = 160. Without a positive control, I can't separate a hard target from a miscalibrated threshold or setup issue. `make power` checks this up front for future runs

## Limitations

- pH-selective binding wasn't attempted. The structure predictors I used take no pH input and don't model protonation states, so a switch could be designed but not ranked for. I could use PROPKA, but my `i_pae` was untrustworthy. Additionally, the hotspots are mostly on the 86-group side, which lacks the positive patch a charge-repulsion switch needs to repel the binder's histidines (pKa ~6.5) once they protonate
- Mouse cross-reactivity was only enforced at hotspot selection, which was four residues (`A33, C86, C87, C88`). Since the binder touches a whole patch, four conserved residues isn't reliable enough to state that the interface is cross-reactive
- The chosen patch is flat (68–97% relative SASA)

More limitations and the full reasoning behind every decision are in [docs/DESIGN_RATIONALE.md](docs/DESIGN_RATIONALE.md).

## Locations

- `src/tnfa_minibinder/`: pipeline and analysis code
- `configs/pipeline.yaml`: all thresholds and reasons
- `data/targets/`, `data/analysis/`: committed inputs (target sequence, per-residue measurement table, hotspot distances, candidate sets, and the 160 pooled design metrics with sequence hashes)
- `scripts/`: entry points (`make epitope` reproduces the target analysis)
- `results/funnel.md`, `results/shortlist.csv`: run funnel, power bounds, and the hash-only top-20 shortlist
- `docs/DESIGN_RATIONALE.md`: target analysis, epitope selection, campaign results, and what changes next

## Setup

```bash
make install   # package + analysis layer + dev tools
make test      # run the test suite
make epitope   # reproduces the target analysis from committed data
make dry       # run plan, power check, and tool availability
```

`make epitope` and `make test` need no GPU or network. `make fetch` and `make structural` need network; `make run` needs a GPU and the tool checkouts from `make tools`.
