# Design rationale

## Initial thoughts

To me, the challenge comes down to three things, two of which are ranked criteria:

1. Passing the pH gate. This is the first-ranked criterion: the binder has to bind at pH 7.4 and show no detectable binding at pH 6.0
2. Mouse cross-reactivity. This is the second-ranked criterion. The only cheap proxy I have is whether the residues I target are identical in mouse, so I made that a hard filter on hotspot choice
3. The binder engages the receptor-binding groove, and the groove is a shallow surface shared by two protomers, not a pocket, which makes binding harder as there is less room for error due to reduced residue-residue contact

I'm also quite compute limited, which limits the amount of runs I'm able to do

## 1. Target analysis

### 1.1 Structures used

- 1TNF: human TNF-α homotrimer, apo, 2.6 Å. The design target
- 3ALQ: TNF–TNFR2 complex, 3.0 Å. Defines the epitope, since the complex shows the receptor contact residues
- 2TNF: mouse TNF-α homotrimer, 1.4 Å. Used for the human–mouse conservation check for cross-reactivity
- 3WD5 and 4G3Y: TNF-α with the adalimumab and infliximab Fabs, which I later drop as an epitope source and switched to 3ALQ

I designed against 1TNF instead of the TNF chains from the 3ALQ complex since:

- It has better resolution (2.6 Å vs 3.0 Å)
- It is apo, so the groove isn't shaped around any partner, whereas the groove in 3ALQ is already moulded to TNFR2
- The backbones barely differ. They superimpose at 0.653 Å over chain A, so resolution made the call

I cropped 1TNF to chains A and C only, 304 modelled residues (6–157 per chain, since residues 1–5 are unmodelled in the deposit). A and C are the two protomers that form one groove, and chain B is too far away to be part of it (§4). This was done for limited compute purposes

I use mature (PDB) numbering throughout. UniProt P01375 numbering is the PDB number + 76, so Val1 is UniProt 77 and Leu157 is UniProt 233. I checked this residue by residue against the RCSB sequence viewer and both Fab complexes.

### 1.2 Architecture and binding surfaces

TNF-α is a homotrimer,  three identical subunits (protomers) arranged with three-fold (C3) symmetry. The receptor sites are at the base, and each one spans two neighbouring subunits instead of sitting on a single one. In 3ALQ, each of the three TNFR2 copies contacts two protomers at once:

- "32-group" (one protomer): P20, Q21, E23, R31, R32, A33, P113, Y115, D143, F144, A145, E146, Q149
- "86-group" (its neighbour): S71, H73, L75, T77, V85, S86, Y87, Q88, T89, (90), V91, N92, I97, (128)

Because of the symmetry there are three identical grooves, and a binder that occupies a receptor site has to address the junction between two protomers, not a single face. The other surfaces on the protein are the trimer interfaces (buried, so not targetable) and the adalimumab/infliximab epitopes, which sit on the rims of the groove instead of its core ([§5](#5-rejections)).

### 1.3 Surface character

The chosen epitope is a shallow, highly solvent-exposed surface, not a pocket. Relative SASA (the share of a residue's surface that a water probe can reach) in the free trimer is 68%, 76%, 92% and 97% for the four hotspots. For comparison, A84 is 3–16% and Y141 is ~13%, which is what partly buried residues look like.

Nothing in this patch is recessed. In a pocket, one side chain can touch the target on several sides at once, but on a flat face each residue only makes a little contact, so the grip has to come from many small contacts spread over a large area. That is why I raised the minimum binder length off 40 aa ([§4](#4-constraints)), and it likely contributed to the 0/160 pass rate alongside the sampling issue in [§10](#10-what-changes-next).

Surface chemistry on the two sides of the groove:

- 32-group: mixed and charged. R31 and R32 sit against E23, D143 and E146, plus the aromatics Y115 and F144
- 86-group: small and polar (S71, S86, T77, T89, Q88, N92), with a few hydrophobics (L75, V85, V91, I97) and one aromatic, Y87, which is the main hydrophobic anchor

### 1.4 Structure-quality issues in the design target

Concerns:

- Position 143 is LEU in 1TNF where UniProt P01375, 3WD5, 4G3Y and mouse 2TNF all have ASP. The cause is unknown and the entry dates from 1989. I kept 1TNF as-is since 143 is on the opposite face from my hotspots
- Validation flags cluster in 137–157. There are clashes and angle outliers near R138, D140, E146, Q149 and F152. All of them are on or near the 32-group side, which is another reason I leaned toward the 86-group
- Residues 1–5 are unmodelled, so contigs have to use `6-157`. Naming residues 1–5 would point the design at coordinates that don't exist

[`structure.verifier_sequence`](../src/tnfa_minibinder/structure.py) handles the 143 mismatch by deriving the verifier sequence directly from the coordinates and then applying `143 -> ASP`, instead of pasting a reference string.

## 2. Epitope and hotspot selection

### 2.1 The four residues

A hotspot is a target residue I tell RFdiffusion the binder should contact. I required all four of these to hold at once:

- Inside the TNFR2 footprint in 3ALQ, so the binder sits where the receptor sits
- Identical in mouse, since cross-reactivity is a ranked criterion
- Solvent-exposed in the free trimer, since a binder can't reach a buried residue. The chosen set is 68–97% exposed
- Mutually reachable by one 55–85 aa binder. I used ~25 Å as the reach, which is an estimate and not a measured limit. The margin is comfortable in both directions, so the conclusion holds even if the true limit is 20 Å or 35 Å

Only one compact set passes all four, `A33`, `C86`, `C87` and `C88` (implemented in [`epitope.py`](../src/tnfa_minibinder/epitope.py)), which are the residues I passed to RFdiffusion as hotspots.

| Residue | TNFR2 contact | Mouse | Exposure | Notes |
|---|---|---|---|---|
| A33 (chain A) | yes (3ALQ) | identical | 97% | only residue on any neighbouring protomer within 8 Å of C85–88 (0 within 5 Å; 0 on chain B) |
| S86 (chain C) | yes (3ALQ) | identical | 76% | in the 84–89 receptor-binding stretch (2E7A) |
| Y87 (chain C) | yes (3ALQ) | identical | 92% | same 84–89 stretch; only large aromatic in the 86-group |
| Q88 (chain C) | yes (3ALQ) | identical | 68% | same 84–89 stretch |

The distances are `C86–C87` 3.8 Å, `C87–C88` 3.7 Å and `C86–C88` 5.1 Å, which makes a tight patch, and `A33–C87` 13.5 Å, which bridges across to chain A.

Chemically, alanine (`A33`) is a weak anchor, since it has no functional group to stack or hydrogen-bond with. I included it only because it is the one residue within 8 Å on the neighbouring protomer, so without it the hotspot set doesn't span the junction.

(Caveat on 2E7A: the 84–89 stretch is confirmed at the interface in a TNFR1-selective antagonist mutant, whereas 3ALQ is TNFR2. Those positions are known interface residues, not proven energetic hotspots.)

### 2.2 Residues excluded

- T89: Thr in human but Glu in mouse (neutral to negative), right next to Q88
- A84: buried, 3–16% relative SASA
- D140: Asp in human but Lys in mouse, a charge reversal. It also sits in both antibody footprints
- H73: mouse has a deletion at 73 plus substitutions at 71–72
- Y141: only ~13% exposed even though both antibodies contact it
- E146: a viable fallback on the 32-group side. I only dropped it because I built on the 86-group side

D143, F144, A145 and E146 are all conserved TNFR2 contacts on the 32-group side, so that side of the groove is the natural fallback if the 86-group hotspots don't work.

### 2.3 Mouse conservation

I superimposed mouse `2TNF` onto `1TNF`, which gave 119/148 = 80.4% identity over structurally aligned positions (0.802 Å CA RMSD). That matches the ~79% figure on the challenge page, which is the sanity check that the alignment is right. All four hotspots are identical, and [`conservation.py`](../src/tnfa_minibinder/conservation.py) tracks the per-residue mapping explicitly.

Concerns:

- Four conserved hotspots don't guarantee a conserved surrounding surface. The binder will touch a whole patch, and about 1 position in 5 differs between human and mouse, so some neighbouring residues probably differ
- The two structures superpose with roughly a quarter of atoms rejected as outliers, and the differences tend to cluster in flexible loops, which is where epitopes often sit
- I only scored conservation at the four hotspots. Scoring every residue within ~8–10 Å of them would be the check that closes this gap

## 3. Why a pH switch was not attempted

The challenge's first-ranked criterion is pH-selective binding (bind at pH 7.4, no detectable binding at pH 6.0), and I left it out of scope for three reasons:

1. Structure predictors don't take pH as an input and can't score them as a result. AF2, AF3, Boltz-2 and Chai-1 take no pH input and don't model protonation states, so a switch could be designed but never selected for. Biasing ProteinMPNN toward histidine doesn't fix that, since it doesn't control the pKa a histidine ends up with at the interface or whether protonating it actually breaks binding. PROPKA can estimate pKa values, but my best `i_pae` was 15.99 Å, so it would be working from an interface structure I don't trust
2. Mostly the wrong side of the groove for a histidine switch. Histidine is the only residue that titrates between the two pH values, with an intrinsic pKa of about 6.4. In a charge-repulsion switch, 2–3 histidines near pKa 6.5 sit on the binder's interface. At pH 7.4 they are mostly neutral and binding goes ahead, and at pH 6.0 they pick up a proton and are pushed away by a positive patch on the target. That needs the positive patch. The 32-group has one, with two adjacent arginines (`R31`, `R32`) near acidic residues (`E23`, `D143`, `E146`) that raise a nearby histidine's pKa. The 86-group is small and polar with no concentrated positive patch, and its only native histidine, `H73`, is deleted in mouse. Three of my four hotspots are on the 86-group
3. Since none of the designs met the pass bar (didn't bind), incorporating a pH switch was useless

To attempt pH selectivity next time, I would target the 32-group side and add pKa prediction (PROPKA, wired as an optional tool in [`toolchain.py`](../src/tnfa_minibinder/toolchain.py)) plus protonated-state rescoring or constant-pH MD on the shortlist.

## 4. Constraints

- Binder length, 55–85 aa. This is inside the 40–100 minibinder category. I raised the floor off 40 since a flat epitope needs interface area, and kept clear of the 73–76 aa window where BoltzGen was reported to collapse into ubiquitin-like folds
- Target crop, chains A and C (304 residues). `A33–C87` is 13.5 Å but `A33–B87` is 45.2 Å, so chain B isn't part of this groove. This was done due to limited compute
- Hotspots, 4 residues. The standard range is 3–6, and more over-constrains RFdiffusion
- Contig `[A6-157/0 C6-157/0 55-85]`. `/0` marks chain breaks and `6-157` matches the modelled residues. I build it in [`stages.build_contig`](../src/tnfa_minibinder/stages.py) instead of storing it as a string, since a bare `"100"` contig silently designs a free-standing monomer and ignores the target
- Format, single chain with no linkers. I rejected a two-armed design ([§5](#5-rejections))
- Scaffold class, unconditional. There was no secondary-structure conditioning or scaffold library, which is why the unguided backbones came out as single straight helices
- Cysteines, none in the output. ProteinMPNN excluded C by default, which matches a disulfide-free minibinder
- Excluded hotspots, T89, A84, D140, H73, Y141 and D143. See [§2.2](#22-residues-excluded)

## 5. Rejections

- Antibody-derived epitope (`3WD5`, `4G3Y`). I mapped adalimumab and infliximab first as a proxy for the receptor site, then dropped them once `3ALQ` showed that no residue of the 84–89 core comes within 8 Å of either Fab. They sit on opposite rims of the groove
- Antibody-agreement hotspot set (`Q67`, `E110`, `K112`). These are conserved and well-spaced, but none of the three is in the TNFR2 footprint. Neither antibody footprint overlapped sufficiently with the receptor site 
- Combined set spanning both regions. The antibody-supported residues and the 84–89 patch are 30–55 Å apart, which is too wide for a 55–85 aa binder
- Two hotspot sets as an A/B test. With a 20-design submission cap and a low expected hit rate, two arms of 10 give no real comparison and halve the chance of landing a hit
- Two-armed binder (one arm per species). The brief asks whether the same sequence binds mouse, and two domains plus a linker doubles the design problem

## 6. Pipeline as run

RFdiffusion (`Complex_base_ckpt`) → ProteinMPNN → AF2-multimer (`model_1_multimer_v3`, 3 recycles, `initial_guess` from the diffused pose).

RFdiffusion draws the backbone, ProteinMPNN writes a sequence for it, and AF2 then predicts the complex as an independent check on whether the sequence folds into that backbone and binds the target. The contig was `[A6-157/0 C6-157/0 55-85]`. The exact as-run settings are in [`../configs/pipeline.yaml`](../configs/pipeline.yaml).

| | run 1 | run 2 | run 3 |
|---|---|---|---|
| backbones | 10 (0–9) | 10 (10–19) | 20 (20–39) |
| sequences | 40 | 40 | 80 |
| guiding potentials | none | `binder_ROG` w=3 min_dist=10 + `binder_ncontacts` w=1 | `binder_ROG` w=1.5 min_dist=10 + `binder_ncontacts` w=1 |
| guide_scale / decay | — | 2 / quadratic | 1 / quadratic |
| MPNN temperature | 0.1 | 0.1 | 0.2 |

A guiding potential adds an extra push at each denoising step. `binder_ROG` pulls the binder's radius of gyration down so it compacts, and `binder_ncontacts` rewards contacts inside the binder so it packs. I added them after the unguided run gave single straight α-helices in 10 of 10 backbones.

Pre-specified pass bar (fixed before run 1): `i_pae ≤ 10.0 Å AND pLDDT ≥ 0.80 AND i_ptm ≥ 0.50 AND RMSD ≤ 2.0 Å`.

One implementation detail mattered:

- `binder_ROG` `min_dist`. The default is 15 Å, which sits above the expected radius of gyration of a 55–85 aa binder (10.4–11.9 Å), so the penalty clamps there and only pulls down extreme rods. I set `min_dist=10`, and [`stages.build_potentials`](../src/tnfa_minibinder/stages.py) now requires it explicitly

## 7. Results and the three-run comparison

0 of 160 designs met the pre-specified bar, and I did not relax the thresholds. The full funnel and power bounds are in [`../results/funnel.md`](../results/funnel.md).

### 7.1 Interface metrics

| | run 1 | run 2 | run 3 |
|---|---|---|---|
| n sequences | 40 | 40 | 80 |
| best i_pae (Å) | 18.49 | 24.79 | 15.99 |
| median i_pae (Å) | 26.86 | 27.40 | 27.04 |
| best i_ptm | 0.401 | 0.165 | 0.520 |
| median i_ptm | 0.120 | 0.111 | 0.118 |
| best pLDDT | 0.792 | 0.801 | 0.802 |
| best RMSD (Å) | 1.60 | 3.46 | 3.85 |
| designs meeting all four criteria | 0 | 0 | 0 |

Only 1 of 80 `run3` designs beat `run1`'s best. The median didn't move, so I treat 15.99 as a single outlier and not as a shifted distribution ([`runs.distribution_moved`](../src/tnfa_minibinder/runs.py)).

### 7.2 Backbone geometry (medians)

| Metric | run 1 | run 2 | run 3 | run-3 target |
|---|---|---|---|---|
| end-to-end ratio | 0.95 | 0.34 | 0.25 | — |
| helical segments | 1 | 3.0 | 3.0 | — |
| Rg ratio (obs / 2.2·N^0.38) | 1.49 | 1.22 | 1.07 | — |
| target contacts < 10 Å | ~63–187 | 31.0 | 51.5 | ≥ 45 (met) |

The end-to-end ratio is the first-to-last CA distance divided by the length of a perfectly straight helix of the same size, so ~0.95 is a rod and ~0.25 is folded back into a bundle. The Rg ratio is the observed radius of gyration over what a compact globular protein of that length would have, so 1.0 is compact.

In `run1`, every backbone came out as a single straight α-helix (58/58 residues helical, end-to-end 88.3 Å vs 93 Å for an ideal rod, Rg 26.3 Å vs 26.8 Å for a rigid rod, with no chain breaks). The guiding potentials turned these into 3-segment bundles in both `run2` and `run3`.

### 7.3 Sequence degeneracy

| Metric | run 1 | run 2 | run 3 | Target |
|---|---|---|---|---|
| Shannon entropy (bits) | 2.41 | 2.43 | 2.76 | ≥ 3.20 (not met) |
| top-2 residue fraction | 0.633 | 0.637 | 0.559 | — |

Natural globular proteins sit around ~4.1 bits, so all three runs stayed degenerate. Shannon entropy here is computed over the amino-acid composition, so a sequence that leans on two or three residue types scores low.

### 7.4 Best single design

`design_24` seq 2 (`run3`, 77 aa): `pLDDT` 0.793, `i_ptm` 0.520, `i_pae` 15.99 Å, `RMSD` 7.70 Å.

`i_pae` is the only one of the four thresholds that no design cleared. The best across all 160 was 15.99 Å against a 10.0 Å bar. The other three were each cleared at least once (`pLDDT` twice at 0.8018 and 0.8014, `i_ptm` once at 0.520, `RMSD` once at 1.60 Å), but never by the same design, which is what joining them with AND is for. `design_24`'s own `pLDDT` missed 0.80 by 0.007, and its `RMSD` missed by a lot. Meanwhile `run1` `design_2` cleared the `RMSD` gate at 1.60 Å with a weaker interface (`i_pae` 19.15 Å), so self-consistency and interface confidence moved independently here.

### 7.5 Interpretation

1. Guiding potentials worked on geometry. Single helices turned into 3-helix bundles across the board (end-to-end ratio 0.95 → 0.25)
2. They didn't move the interface. Median `i_pae` was 26.86 Å unguided, 27.40 Å at the high dose (`run2`) and 27.04 Å at the low dose (`run3`), so the interface got no better than where it started
3. Only the lower potential dose helped designability. Median `RMSD` (how far AF2's rebuilt complex sits from the diffused pose) was 23.89 Å unguided, 24.12 Å at `w=3` / `scale=2` (`run2`) and 16.47 Å at `w=1.5` / `scale=1` (`run3`). The share of designs AF2 rebuilt worse than 30 Å went 38% → 30% → 10%. So `run2` was no better than no potential at all, and even `run3`'s median sits about 8× above the 2.0 Å bar, which means nothing in the campaign was reliably rebuildable. `run3` also compacted the most (Rg ratio 1.07 vs 1.22) and made more target contacts (51.5 vs 31)
4. Sequence degeneracy wasn't down to backbone shape. Changing the shape from `run1` to `run2` with MPNN temperature held at 0.1 left entropy unchanged (2.41 → 2.43 bits). Entropy did rise in `run3`, to 2.76 bits (top-2 fraction 0.637 → 0.559), where temperature went from 0.1 to 0.2. But `run3` also lowered the potential dose, so temperature is the likely cause and not a demonstrated one
5. Cross-run contacts were a surface-area confound. Within `run2`, more compact bundles actually made *more* contacts (`r(Rg ratio, contacts) = −0.46`, `r(segments, contacts) = +0.47`, bundles median 42 vs 17 for 1–2 segments). The drop from `run1` (`63–187`) to `run2` (`31`) came from comparing a long helix lying across a groove against a compact bundle ([`runs.CROSS_RUN_INCOMPARABLE`](../src/tnfa_minibinder/runs.py)), so I don't compare contacts across runs
6. Interface quality never moved at the population level. 0 of 160 met the bar. ProtDBench also lists TNF-α as a hard target (RFdiffusion-3 got 0 passing backbones, BindCraft 1, BoltzGen 15 and PXDesign 57 under equal benchmark budgets), which suggests the generator matters much more here than hyperparameter tuning

## 8. Selection

The rule was fixed before I saw any results: pool all 160 designs, rank by `(i_pae asc, i_ptm desc, rmsd asc)`, drop duplicate sequences, and take the top 20, with no post-hoc filtering. It is implemented in [`selection.py`](../src/tnfa_minibinder/selection.py) and re-checked in CI.

The breakdown is 11 from `run3`, 6 from `run1` and 3 from `run2`, across 12 distinct backbones, with `i_pae` 15.99–25.58 Å, lengths 55–85 aa, no cysteines, and every row flagged `meets_prespecified_bar = False`.

- It ranks the unfiltered pool. The pass bar is an internal quality filter, not a requirement to submit. If I had ranked only the survivors I would have submitted nothing, and if I had relaxed the bar to manufacture passes, the pass rate would stop meaning anything
- It pools all three runs. `run1` takes 6 of the 20 slots (including ranks 2 and 3) and has the best backbone rebuild (`RMSD` 1.60 Å)
- No diversity cap. Capping at 2 sequences per backbone only moved 12 backbones to 13 with the same top design, so I kept the pre-specified rule

## 9. Scope and limitations

1. All metrics are computational predictions with no wet-lab data. Published benchmarks show weak binder-vs-decoy separation for these verifiers, so neither the bar nor the ranking is a binding probability
2. pH-selective binding wasn't attempted ([§3](#3-why-a-ph-switch-was-not-attempted))
3. Mouse cross-reactivity was only enforced at hotspot selection. Four identical residues don't guarantee a conserved surrounding surface ([§2.3](#23-mouse-conservation)), and the 2TNF co-fold is a ranking factor instead of a hard gate
4. TNFR2 vs TNFR1 is ambiguous. The epitope comes from a TNFR2 complex (`3ALQ`), and the 3ALQ authors note differences between the TNFR1 and TNFR2 binding interfaces
5. The epitope is flat (68–97% SASA), with no pocket to grip ([§1.3](#13-surface-character))

## 10. What changes next

### Why it was inconclusive

The unguided run gave single helices, `run2`'s high potential dose bought nothing over no potential, the sequences were degenerate, and 0/160 passed the interface bar. Additionaly, the two main limitations were the sample size and the lack of a positive control:

1. The sample was too small to interpret a null. With 0 passes in *n* trials, the rule of three puts the 95% upper bound on the true pass rate at about 3/n, which is 1.9% across 160 sequences and 7.5% across 40 backbones, and 7.5% is the better figure since 4 sequences from one backbone aren't independent draws. A working pipeline with a 0.1% hit rate would still return zero 85% of the time at n = 160, and a 95% chance of at least one pass needs ~300 designs at a 1% rate, ~600 at 0.5% or ~3,000 at 0.1% ([`power.py`](../src/tnfa_minibinder/power.py))
2. There was no positive control. I never ran this pipeline on a known-good target where RFdiffusion is documented to work. That leaves 0/160 compatible with a hard target, wrong hotspots, miscalibrated thresholds, a pipeline bug or just small n. I also steered `run2` and `run3` on backbone geometry without verifying that geometry was on the causal path to `i_pae`

### Changes for next time

- Run a positive control first and calibrate thresholds on it. Verify the exact pipeline on a target with known validated de novo binders, and set the verifier cutoffs from control binders vs decoys instead of borrowing generic ones like `i_pae < 10`
- Size the run before generating. Pick the smallest pass rate worth detecting (`power.smallest_detectable_rate` in `configs/pipeline.yaml`) and check the sample size up front with `run_pipeline.py --check-power`
- Stage the cheap filters before AF2. Filter out broken geometry ([`filters.build_geometry_stack`](../src/tnfa_minibinder/filters.py)) before sequence design and verification, while still reporting pass rates over the total designs generated
- Fix the topology at the generator instead of with heavy potentials. Use secondary-structure or block-adjacency conditioning, partial diffusion from a miniprotein scaffold library, or a stronger generator on hard targets (for example BoltzGen or PXDesign). If I still use guiding potentials, I'd keep them light (`w=1.5` / `scale=1`)
- Avoid deriving conclusions from a small sample set. At 10–20 backbones per condition, comparing medians is mostly noise. Run one larger batch at validated defaults, or change one variable at a time once properly powered
- With more compute, run larger runs, and along with these other changes, if a better `i_pae` is achieved, PROPKA can be ran for pH charge-repulsion switch
