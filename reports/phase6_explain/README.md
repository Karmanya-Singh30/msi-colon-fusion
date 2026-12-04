# Phase 6 explanations (EXPLORATORY), N=423, 63 MSI-H

> ABMIL caveat: the ABMIL config (epochs 25, wd 1e-2, d_h 32, drop 0.5) was fixed after the image-only ABMIL results were seen and before any fusion result, so 0.680 here is optimistic by selection. 5-seed mean 0.699 (sd 0.015); leave-site-out 0.606 [0.525, 0.690]. See reports/phase3/README.md and PLAN.md section 1.

Run: `PYTHONPATH=src python scripts/run_explanations.py`. Tests: `pytest tests/explain`.
Model: ABMIL (declared config, fixed post hoc, see caveat) (resnet50, N=24 tiles, epochs 25, wd 1e-2, d_h 32, drop 0.5, lr 2e-4), retrained per outer fold on the Phase 5 repeated_cv folds (5x3, seed 1000*repeat+fold). Every patient is explained only by models that never saw them. Reproduces the Phase 5 ABMIL OOF (patient AUROC 0.680, max |score diff| 8e-8). The image model is weak (AUROC 0.68), which limits every explanation below.

## Faithfulness verdict: FAIL (attention NOT shown faithful)
Criterion (fixed in PLAN.md): deleting the top-k attended tiles must drop patient-level AUROC more than deleting k random tiles (5 seeds), paired-bootstrap CI lower bound > 0 for k = 2, 4, 8. Result (`faithfulness.csv`, rand_minus_top = random-deletion AUROC minus top-k-deletion AUROC): k=2 -0.078 [-0.133, -0.029]; k=4 -0.046 [-0.104, 0.007]; k=8 +0.031 [-0.031, 0.090]. No k has lower bound > 0. Deleting the most-attended tiles RAISED AUROC (0.680 to 0.771 at k=2), i.e. the most-attended tiles are not what the model needs to rank patients. No explanatory claim is made from attention. IG (signed, most positive tiles) and the signed gradient pass the same test (lo > 0 at all k), which shows pro-MSI-logit tiles matter to this model, but that is a different attribution from attention and is not the pre-registered criterion. Absolute-value IG/gradient fail like attention.

## Model randomisation (Adebayo, `randomisation.csv`)
Mean per-bag Spearman, trained vs randomised, cascading from the top: attention 1.00 (out only; attention does not depend on the classifier head, so this is trivial), -0.09 (+w), 0.21 (+a,b), 0.30 (all layers). IG: 0.04, -0.01, -0.01, 0.05. Gradient: 0.21, 0.04, 0.06, -0.02. Attention decorrelates but keeps ~0.3 correlation even fully randomised, so some of its ranking is input-driven; the check is passed for IG/gradient and only partly for attention.

## Genomic explanation (rung-3 strict logistic, 40 mutation features)
`genomic_coefs_all423_DESCRIPTIVE.csv`: coefficients and SHAP (LinearExplainer) from a refit on all 423, for display only, not a performance estimate (selected C = 0.001, so coefficients are small). Top: RNF43, BMPR2, KMT2D, ZFHX3, POLD1 (+), APC (-). Caveat from PLAN: several are frameshift targets in MSI tumours. Feature removal (`genomic_feature_removal.csv`, top-5 by |coef| chosen inside each training fold): full 0.931 [0.884, 0.969]; drop top-5 0.947; drop random-5 0.941; drop-top5 minus full +0.016 [-0.022, 0.060]. Removing the top-5 does not reduce AUROC (no evidence the model depends on them; many correlated panel features). Top-5 stability in `genomic_top5_stability.csv`.

## Immune link (`immune_link.csv`, patient-level, ABMIL OOF vs log2 RSEM, 2000 stratified bootstraps, no multiplicity correction)
Partial Spearman after residualising on the MSI label: CD8A 0.128 [0.026, 0.224]; GZMB 0.058 [-0.037, 0.149]; CD274 0.186 [0.095, 0.278]; PDCD1 0.177 [0.085, 0.270]. Within MSI-H (n=63) rho is 0.38-0.50, within MSS 0.02-0.15. Weak, positive residual association for 3 of 4 genes; GZMB CI includes 0. Not evidence of mechanism.

## Galleries
`gallery_top_tiles.png` (8 highest and 4 lowest mean-attention tiles; patients chosen by rule, not by hand: TP = the 2 MSI-H with highest ABMIL OOF score, FN = the 2 MSI-H with lowest, TN = the 2 MSS with lowest) and `tile_map.png` (level-0 coordinates of tiles; grey = cached tile not in the 24-tile bag; sparse sample, not a full heatmap). Attention is very peaked in the 6 gallery patients (top tile 0.30-0.50; uniform = 0.042). Interpret only as "tiles the model attended to"; given the FAIL above these are not shown to be explanatory.
Patients below 24 tiles (24 of 423) are padded by resampling; duplicates are collapsed in the gallery.
