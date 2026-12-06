# Phase 10 image-only protocol (written BEFORE any Phase 10 model run)

Date written: 2026-12-06. Cohort: TCGA CRC, 423 patients, 63 MSI-H (prevalence 0.149; always-MSS accuracy 0.851), Kather Zenodo tiles (median 49 cached tiles/patient, max 500). Image-only. Nothing in this folder is an external result; every number is TCGA patient-level CV.

## Facts established before writing this (no model run yet)
- `patients.csv` / Phikon manifest: the cache holds every tile in the Zenodo zips (51,918 tiles; cache count == `n_tiles` for all 423 patients).
- **Bag size is confounded with the label in official TRAIN** (Zenodo undersampled TRAIN MSS): median tiles MSS-train 42 (max 99, n=239), MSI-H-train 250 (n=42); official TEST is ~250 in both classes (MSS 250, n=121; MSI-H 250, n=21). PLAN.md fixed N=24 precisely to break this link. Pooling over all tiles brings it back, and std-pooling is the most exposed (sample std is biased low for small n, and is 0 for 1 tile). Therefore the all-tile result is only interpretable alongside the controls in section 5, and the README will say plainly if the controls show it is not an image effect.
- **H-optimus-0 (bioptimus/H-optimus-0) is gated** ("auto" gate; anonymous request returned HTTP 401 GatedRepoError, `token=False`). It needs an account login plus click-through. Per instructions: **NOT RUN, STOPPED, no mirror, no account, no token.** This was decided before any model run, so the candidate list below already reflects it.
- Phikon-v2 (owkin/phikon-v2): not gated, `model.safetensors` 1.21 GB (well under the 8 GB cap). Licence: "Owkin non-commercial licence" (LICENSE.pdf in the repo; model card says `license: other`). Pretraining set PANCAN-XL = TCGA (29,502 WSI) + CPTAC + GTEx (+ others), self-supervised, no labels. Phikon v1: Owkin non-commercial, iBOT on TCGA only (about 6k WSI). Both therefore saw TCGA slides in pretraining, so TCGA CV is not fully unseen.

## Harness (identical to project primary runs)
- `msi.eval.splits.repeated_cv(pat, 5, 3, 0, site="tss")` with `pat` = `patients.csv` (label = `image_label`); same 15 outer (repeat, fold) splits as `scripts/phase9_encoders_variance.py`. Patient-level; one row per patient.
- Out-of-fold scores averaged over the 3 repeats (`average_oof`) -> one score per patient -> AUROC (headline metric). Bootstrap CIs over patients (`boot_ci`, 2000 resamples, seed 0); paired differences via `paired_boot` on the same patients (5000 resamples).
- **Baseline ("24-tile primary" of this phase) = Phikon tile-mean, N=24 tiles, bag seed 0, StandardScaler + L2 LR with fixed C=0.1** (`tilemean_base`, `build_bag`). It must reproduce the stored 0.886 (`reports/phase9_encoders/variance_oof.npz`, key `phikon|tilemean|0`) before anything else is interpreted. Note: the primary contrast changes two things at once (all tiles AND inner-CV C vs fixed C=0.1); this is declared, not decomposed except through the capped control (section 5).
- ResNet-50 comparator (project's weak encoder): stored `resnet50|tilemean|0` (N=24, 0.800) and `resnet50|abmil|0` (declared ABMIL_CFG, N=24, bag seed 0, schedule 10*repeat+fold, 0.687; the report headline 0.680 uses another model-seed schedule). Used only as paired reference.
- No fine-tuning, no stain normalisation, 224 px centre crop at native resolution, CLS token, float16 caches (same as the existing caches). Folds, label, crop, bag seed never changed after seeing results.

## Pooling and classifier (fixed now)
- Patient feature = concat(mean over tiles, std over tiles), `ddof=0`, std = 0 when the patient has 1 tile (float32 from the float16 cache). Pipeline = StandardScaler + L2 logistic regression (lbfgs, max_iter 2000), scaler inside the pipeline (fit on training patients only).
- C chosen **inside the training patients of each outer fold only** from the fixed grid `10^{-5, -4.5, ..., 0}` (11 values) by 5-fold stratified inner CV (seed 0), criterion = inner-OOF AUROC (ties -> smaller C). The outer test fold is never touched.
- Thresholded metrics (balanced accuracy, MCC, accuracy): the threshold is chosen on the **inner-CV OOF scores of the training patients** of each outer fold (maximise balanced accuracy; ties -> larger threshold), applied to that outer test fold's scores, metrics computed on the 423 pooled test predictions of each repeat, then averaged over the 3 repeats. Never thresholded on repeat-averaged scores. Reported next to always-MSS accuracy 0.851 and prevalence 0.149 (AUPRC chance).

## Candidates (fixed up front; K = 4; ALL reported, not best-of)
| id | candidate | note |
|---|---|---|
| C1 | **PRE-DECLARED PRIMARY**: Phikon v1, mean+std over ALL cached tiles, LR, C inner CV | compared with the 24-tile baseline |
| C2 | Phikon-v2, mean+std over ALL tiles, LR, C inner CV | secondary; extracted in this phase |
| C3 | 2-encoder ensemble: mean of C1 and C2 predicted probabilities (and of their inner-OOF scores for thresholds) | substitution fixed before any run: the declared pair "Phikon-v2 + H-optimus-0" is impossible (gated), so the pair is Phikon v1 + Phikon-v2 |
| C4 | Nested ABMIL-vs-LR selection on Phikon v1, all tiles: per outer fold, inner CV (same 5 inner folds) compares LR (best C) with ABMIL (`ABMIL_CFG` unchanged, padding mask, tiles not subsampled); the higher inner-OOF AUROC procedure is applied to the outer test fold | "ABMIL only if it wins in nested CV": the reported C4 number is the outer AUROC of this selection procedure. Plain ABMIL (always) is also reported as a diagnostic |

Multiplicity: selecting the best of K=4 candidates on the same 423 patients is optimistic, so no candidate is "the winner" by construction. Paired differences of C1..C4 versus the 24-tile baseline are reported with Holm adjustment over the 4 (two-sided p = 2*min(p_le_0, 1-p_le_0) from the paired bootstrap, floored at 1/5000) and with Bonferroni-width (alpha/4) CIs. The 2 reference contrasts versus ResNet-50 (tile-mean and ABMIL) are reported unadjusted and labelled descriptive. The pre-declared primary comparison is the single C1 vs baseline contrast; the headline claim, if any, rests on it alone.

## Controls (outside K, reported for every candidate, decide interpretability)
1. **n_tiles-only control**: LR on log(n_tiles) alone, same folds, same inner-C rule. If its AUROC is high, all-tile gains cannot be credited to image content.
2. **Score vs tile count**: Spearman correlation of the repeat-averaged OOF score with n_tiles, within class (MSS and MSI-H separately), for each candidate and the baseline.
3. **Official-TEST-only AUROC**: AUROC of the (full-cohort-CV) OOF scores restricted to `image_split == test` patients (142, 21 MSI-H), where tile counts are balanced across classes, plus the TRAIN-only AUROC. Wide CI; the less-confounded check.
4. **Capped-bag control**: Phikon v1 mean+std over `min(n_tiles, 40)` random tiles per patient (no padding), bag seeds 0..4, same classifier and C rule; report all five seeds (mean, sd, range; no best-of). Cap removes the MSI-H-train 250-tile advantage; small MSS bags still differ and the n_tiles control is repeated on the capped bag size.
5. **ResNet-50 all-tile mean+std LR** (`resnet50_a1_in1k` cache): shows whether "more tiles" behaves differently for a weak encoder.

## Label sensitivity (repo files only; no new downloads)
- Sources in the repo: `image_label` (Kather Zenodo MSI-H vs NonMSIH, headline) vs `independent_msi_label` (cBioPortal MANTIS > 0.4, n=421 with a value) and MSIsensor (`msi_scores.csv`, >= 3.5 as in `u3_u4.json`).
- Consistent subset A: `image_label == independent_msi_label` (drops 11 discordant + 2 with no independent value; ~410 patients). Subset B: image_label, MANTIS>0.4 and MSIsensor>=3.5 all agree.
- **Scoring-only**: the existing full-cohort OOF scores are re-scored on A and B (models are NOT retrained on the subset). Also AUROC of the same scores against the independent label (n=421). Labelled sensitivity analysis; subsetting to agreeing labels removes label noise AND the hardest cases, so it is optimistic. The headline stays the full-cohort AUROC.

## Reporting and disclosure
- Table of all candidates + baseline + ResNet-50 + controls: AUROC [95% CI], AUPRC, balanced accuracy, MCC, accuracy, paired difference vs the 24-tile baseline and vs ResNet-50.
- Disclosed: Phikon and Phikon-v2 pretraining includes TCGA slides (no labels), Phikon licences non-commercial, single cohort (63 positives, CV noise about +/-0.03), no external validation in this phase, CPTAC not touched.
- ABMIL time cap: if the 90 ABMIL fits do not finish in ~90 minutes of compute, C4 is reported as not run and that is stated.
- Unit tests in `tests/image2/` for new library code (pooling incl. n=1, inner-CV C selection, inner-CV threshold selection, ensemble). `pytest tests/image2` is run and reported.
