# Phase 2/3 image branch: which number is which

All numbers are patient-level AUROC, 423 patients (63 MSI-H), ResNet-50 (timm a1_in1k) centre-crop features, fixed N=24 bags, 5x3 CV (TSS-stratified), 95% CI by bootstrap over patients. CIs do not capture fold-resampling variance.

## ABMIL has four numbers. They are NOT four results.
| Number | What it is | Where |
|---|---|---|
| 0.630 | first fixed config (40 epochs, wd 1e-3, features standardised) | image_baselines.csv (reports/phase3) |
| 0.706 | nested-tuned grid, designed AFTER seeing outer-fold results, so optimistic | reports/phase3_nested |
| **0.680 [0.600, 0.758]** | **declared primary config** (epochs 25, wd 1e-2, d_h 32, drop 0.5, lr 2e-4), CV seed 0; used in fusion (phase5) and explanations (phase6) | reports/phase5_fusion |
| 0.699 (sd 0.015, range 0.682-0.718) | same primary config, mean over 5 CV seeds; seed 0 there is 0.687, not 0.680, because the model-seed schedule differs | abmil_extras.json |

The primary config was fixed after the image-only ABMIL results were seen and before any fusion result (disclosed in PLAN.md section 1). Treat 0.68-0.70 as an optimistic-by-selection estimate, not as an independent one. No ABMIL ensemble was built.

## Comparators (same folds)
- Tile-mean logistic (secondary, not the pre-registered primary): 0.800 [0.734, 0.860]; 5-seed mean 0.793 (sd 0.008).
- Phikon tile-mean (secondary, exploratory): 0.886 (reports/phase3_encoders). Phikon was pre-trained on TCGA slides; no external check.
- Dummy: 0.500.

## Leave-site-out (whole tissue source sites held out)
ABMIL primary: 0.606 [0.525, 0.690], i.e. near chance at the lower bound. Tile-mean: 0.714 [0.640, 0.787]. Both are far below their random-fold scores: site shift is a real limitation.

## Short bags
24 patients have fewer than 24 tiles (23 MSS) and are padded by resampling. Excluding them (399 patients, 62 MSI-H, short_bag_sensitivity.json): ABMIL 0.680 -> 0.687, tile-mean 0.800 -> 0.808, strict genomics 0.931 -> 0.929, fusion 0.928 -> 0.927. No material change.

## Per-site tables
Sites with fewer than 3 positives are not scored: only 8 of 34 sites have an AUROC (`*_minpos3.csv`). The original `abmil_per_site.csv`/`tilemean_per_site.csv` score sites with one MSI-H patient and must not be quoted.

## Tile-level split rung (leakage)
Tile logistic: tile-level random split 0.901 [0.852, 0.946] vs patient-level split 0.718 [0.646, 0.786] (image_extras.json).
