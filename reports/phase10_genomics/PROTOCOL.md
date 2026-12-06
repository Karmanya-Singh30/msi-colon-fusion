# Phase 10 genomics protocol (written before any analysis was run)

Question: does the strict genomics panel carry MSI signal beyond tumour mutation burden (TMB)? Report whatever comes out, including nulls.

What I had seen before writing this: the project's earlier results (rung 3 panel 0.931, TMB 0.964, fusion minus genomics -0.003, POLE case study) and the label-free marginal distribution of per-patient non-silent mutation counts (median 110, 75th percentile 151, 85th percentile 801). I had NOT looked at label counts inside any band below. Band edges were set from that marginal distribution and the usual ~10 mutations/Mb hypermutation convention, not tuned on labels.

## Data and conventions (all identical to the project)
- Cohort: 423 TCGA-CRC patients, 63 MSI-H (label = `image_label` of `patients.csv`), prevalence 0.149, always-MSS accuracy 360/423 = 0.851.
- CV: `msi.eval.splits.repeated_cv(pat, folds=5, repeats=3, seed=0, site="tss")`, the project's folds (same patients per fold as `reports/phase5_fusion`). Per-patient score = mean of the 3 out-of-fold repeat scores (project convention) for AUROC/AUPRC.
- TMB = `log1p` of the per-patient non-silent mutation-row count (`msi.genomics.data.tmb_log1p`). "Count" below = the raw count.
- Strict panel = rung 3 (40 `mut_GENE` indicators, no MMR genes, no BRAF), logistic regression with internal 5-fold `LogisticRegressionCV` (the project's `msi.genomics.models.make(..., "lr")`). Any tuning (C) happens inside the training fold only.
- Bootstrap: patients resampled with replacement, 2000 resamples, seed 0, percentile 95% CI (`msi.eval.bootstrap`). Differences use the same resample for both models (paired). Resamples with one class are skipped; the project's rule applies: no CI if a class has <10 patients.
- TMB, MMR-mechanism features, and the panel are all label-adjacent: TMB and mechanism features are consequences of the MMR defect that defines MSI-H. None is described as independent of the label.

## Analysis 1: TMB-only vs TMB + strict panel vs panel only
Models (refit on the project folds): `tmb` (one feature, LR), `panel` (rung 3), `tmb_panel` (rung 3 + TMB, TMB penalised like the genes), `tmb_panel_free` (same, but the standardised TMB column is multiplied by 10 after scaling so the L2 penalty on it is ~100x weaker; this is the "TMB forced in, genes penalised" variant). Metrics: AUROC, AUPRC (chance 0.149) with CIs. Paired differences (AUROC and AUPRC): `tmb_panel - tmb` (primary), `tmb_panel_free - tmb` (primary), `panel - tmb` (context). Decision rule, fixed now: the panel counts as adding information beyond TMB only if the 95% paired CI of a primary AUROC difference excludes 0 from above. Otherwise the statement is "no gain detected", with the CI upper bound as the largest plausible gain. No equivalence margin is claimed. Checks: the refit `panel` AUROC must match the project's 0.931 (phase5 `gen`) to within 0.005, else stop and report.

## Analysis 2: metrics table for the four primary models
Models: image-only (ABMIL, `abmil` in phase5 OOF), genomics (rung 3, `gen`), TMB (`tmb`), fusion (ABMIL + genomics, `fuse_abmil_gen`). Metrics: AUROC, AUPRC, accuracy, balanced accuracy, MCC, sensitivity, specificity, PPV, NPV, with patient-bootstrap CIs; always-MSS accuracy 0.851 shown beside accuracy.
Threshold rule: Youden J (maximise sensitivity + specificity - 1), chosen without the test fold:
- Models refit here (TMB, genomics, tmb_panel): threshold from inner 5-fold out-of-fold scores of the training fold (stratified, seed 0), final model refit on the full training fold, threshold applied to the test fold. This is the primary threshold for those models.
- Image and fusion (saved scores only; the nested image models are not refit for this table): threshold from the OOF scores of the other 4 folds of the same repeat (cross-fitted). This is NOT a nested inner CV: the other-fold scores come from models that trained on the test fold's patients. Labelled as such in the table. Fold-specific score scales are a known issue (project report).
- For genomics and TMB the cross-fitted rule is also computed as a consistency check.
Thresholded metrics are computed per repeat on the pooled predictions of each repeat (every patient predicted once per repeat), then averaged over the 3 repeats; bootstrap resamples patients and recomputes the repeat average.

## Analysis 3: TMB strata
Scheme A (absolute count, non-silent mutations): low `< 150`; ambiguous `150 <= count < 600`; high `>= 600`. Scheme B: quartiles of the count over all 423 patients. For each stratum report n, positives, and AUROC with CI for TMB and panel (OOF score from analysis 1) only where both classes have >= 10 patients; otherwise report counts and write "not estimable (too few)". A null with few positives is "not detectable", not "absent". One paired difference (panel - TMB AUROC) in strata where estimable. No other strata are added after seeing results.

## Analysis 4: hard cases
Sets (pre-declared): (a) MSS patients with a non-silent POLE or POLD1 mutation; (b) of those, POLE with a variant in the exonuclease domain (residues 268-471, `msi.genomics.analysis.EXO_DOMAIN`); (c) MSS patients with count >= 600 (hypermutated MSS), whatever the cause; (d) MSI-H patients with count < 150 (TMB-low MSI-H, for contrast). Report counts, and for each model (genomics, TMB, image, fusion) the median OOF score percentile rank (rank among all 423 patients' scores of that model), and the number of patients at or above that model's analysis-2 Youden threshold (i.e. called MSI-H). Descriptive only, no tests.

## Analysis 5: fusion subgroups on existing OOF scores
Subgroups: ambiguous band (scheme A, 150-599) and TMB-low MSI-H (scheme A low band, MSI-H only). Models: image, genomics, fusion (+ TMB for reference). Ambiguous band: AUROC with CI (if >= 10 per class), plus paired fusion - genomics and genomics - image differences if estimable. TMB-low MSI-H (positives only, AUROC undefined): sensitivity at the analysis-2 thresholds with exact (Clopper-Pearson) CI and median score rank percentile.

## Analysis 6: image vs image + TMB
Nested late fusion with the project's code (`msi.fusion.nested.run_outer_fold`, same folds, same ABMIL config, same stacker: standardise + L2 C=0.1 on logits of inner OOF scores). ABMIL is re-run once in this script (GPU nondeterminism means image-only scores can differ slightly from phase5; all comparisons use the scores from this run). Stackers: `abmil+tmb`, `abmil+gen` (reproduces the project fusion), `abmil+gen+tmb`; secondary tile-mean variants `tilemean+tmb`. Paired AUROC and AUPRC differences: `abmil+tmb - abmil` (primary), `abmil+gen+tmb - abmil+tmb`, `abmil+gen - abmil+tmb`.

## Analysis 7: MMR-mechanism features (separate line, label-adjacent)
From the mutation table only (`mutations_api.json`, non-silent rows; silent mutations are not in the table, so fractions are over non-silent coding variants): frameshift fraction, indel fraction (variantType DEL/INS), and the six SNV substitution-class fractions (pyrimidine-collapsed C>A, C>G, C>T, T>A, T>C, T>G). CpG context is not derivable from the table and is not computed. Models (LR, same folds): `mech` (fractions only), `mech_tmb` (+ TMB), `mech_tmb_panel` (+ TMB + panel). Compare with `tmb` using paired AUROC/AUPRC differences. Labelled everywhere as "label-adjacent, upper bound, not independent evidence".

## Seeds
Splits seed 0 (3 repeats), inner CV seed 0, bootstrap seed 0 with 2000 resamples, ABMIL seeds as in `run_fusion.py` (1000*repeat + fold). Multiplicity: 3 primary AUROC contrasts (analysis 1: 2, analysis 6: 1), reported unadjusted; everything else descriptive.

## Not done by design
No downloads, no MSI callers, no signature fitting (SBS/ID; needs trinucleotide context), no methylation/expression lines, no TMB-matched pairs (strata cover the same question with less power loss than 1:k matching on 63 positives, but matching was not run).
