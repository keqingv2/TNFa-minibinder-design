# TNF-α minibinder screening results

Across three runs, I generated 40 backbones and four sequences per backbone.
I scored all [160 designs](../data/analysis/designs_pooled.csv).
**None met all four pre-specified criteria.** Every design exceeded the 10 Å
cutoff for interface predicted aligned error (PAE).

## Results by run

| Metric | Run 1 | Run 2 | Run 3 |
| --- | ---: | ---: | ---: |
| Backbones | 10 | 10 | 20 |
| Sequences scored | 40 | 40 | 80 |
| Lowest interface PAE (Å) | 18.49 | 24.79 | 15.99 |
| Median interface PAE (Å) | 26.86 | 27.40 | 27.04 |
| Highest interface pTM | 0.401 | 0.165 | 0.520 |
| Median interface pTM | 0.120 | 0.111 | 0.118 |
| Highest pLDDT | 0.792 | 0.801 | 0.802 |
| Lowest RMSD (Å) | 1.60 | 3.46 | 3.85 |
| Median sequence entropy (bits) | 2.41 | 2.43 | 2.76 |

Run 3 had the lowest individual interface PAE, but the median stayed near
27 Å in all three runs. Both guidance strength and ProteinMPNN temperature
changed in run 3, so I couldn't isolate their effects.

## Filter pass rates

I evaluated each criterion independently across all 160 designs.

| Criterion | Designs passing | Pass rate |
| --- | ---: | ---: |
| Interface PAE ≤ 10 Å | 0 | 0% |
| pLDDT ≥ 0.80 | 2 | 1.25% |
| Interface pTM ≥ 0.50 | 1 | 0.63% |
| RMSD ≤ 2 Å | 1 | 0.63% |
| **All four** | **0** | **0%** |

**Retrospective checks.** A minimum sequence entropy of 3.2 bits would have
excluded 154 of 160 sequences. A single-helix filter would have excluded
all 10 backbones from run 1. I added both checks after the campaign.

## Selection

I ranked all 160 designs by lowest interface PAE, breaking ties by higher
interface pTM and then lower RMSD. All 160 sequence hashes were unique.

The [top 20 designs](shortlist.csv) came from 12 backbones. Run 1 contributed
6 designs, run 2 contributed 3, and run 3 contributed 11. Interface PAE
ranged from 15.99 to 25.58 Å. All 20 are flagged as failing the quality criteria.

## Statistical power and limitations

With zero passes, the rule of three gives an approximate 95% upper bound
of 1.9% per sequence if all 160 sequences are independent. The four sequences
from each backbone share a structure. Counting each backbone once gives an
upper bound of 7.5% on the chance that a backbone yields at least one passing
sequence, assuming 40 independent backbones.

I ran no positive control, so I couldn't determine how much the target,
pipeline setup or scoring thresholds contributed to the result. These scores
are computational predictions. Binding was never measured experimentally.

See the [design rationale](../docs/DESIGN_RATIONALE.md) for the run settings
and interpretation.
