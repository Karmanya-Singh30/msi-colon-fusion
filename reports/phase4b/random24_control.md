# Random-24 removal control for the rung-3 "strict is not proxy-free" ablation

Script: `scripts/run_random24_control.py` (seed 0, 200 draws, run in full). Per-set results: `random24_control.csv` (202 rows: full panel, MSI-prone-24 removed, 200 random draws, each with its removed genes).

## What was done
Same machinery as `scripts/run_genomics_fix.py`: folds `repeated_cv(pat, 5, 3, seed=0, site='tss')`, model `make(cols, "lr")` (median impute, standardise, LogisticRegressionCV, AUROC-scored, balanced), OOF scores averaged over the 3 repeats per patient, patient-level `auroc`. Feature sets are `r3_without(genes)`. 200 draws of 24 genes sampled without replacement from the 40-gene PANEL (`numpy.default_rng(0)`); each leaves 16 genes. The draws overlap the MSI-prone-24 set by 14.3 genes on average (the chance expectation is 14.4).

## Numbers
| set | patient-level OOF AUROC |
|---|---|
| full 40-gene panel (recomputed) | 0.9307 (matches 0.931) |
| MSI-prone-24 removed (recomputed) | 0.8438 (matches 0.844) |
| random-24 removed, mean (sd) | 0.9087 (0.0235) |
| random-24 removed, 2.5 / 50 / 97.5 percentile | 0.8613 / 0.9104 / 0.9503 |
| random-24 removed, min / max | 0.8351 / 0.9582 |

Fraction of random draws with AUROC <= 0.8438: 1/200 = 0.005 (a single draw, the minimum 0.8351). The observed value lies below the random 2.5th percentile (0.861). No CI was computed for the random draws; the 0.844 [0.775, 0.900] bootstrap interval in the ladder is for the single observed set.

## Interpretation
Removing 24 genes at random costs about 0.022 AUROC on average (0.931 to 0.909). Removing the MSI-prone 24 costs 0.087, about 3.7 sd below the random mean and at roughly the 0.5th percentile of the random distribution. So the drop is not explained by "any 24 genes removed"; it is specific to which genes were removed, which supports the claim that the strict rung-3 panel is carrying MSI/hypermutation-proxy signal in those genes.

Caveats: (1) the MSI-prone list was chosen post hoc, after seeing phase4 results (see `src/msi/genomics/analysis.py`), so this is a sensitivity analysis, not a pre-registered test. (2) The random-draw set is a loose null: a random 24 is a mixture that on average contains about 14 MSI-prone genes, so random draws also remove some proxy signal; the distribution is therefore not a "no-proxy" null, and the contrast understates the specificity if anything. (3) The empirical p of 0.005 rests on one extreme draw out of 200 (resolution 1/200); do not quote it more precisely. (4) Mean/percentiles describe sampling over gene sets with fixed folds, not CV-split uncertainty.
