# Audit: Phase 9 calibration, decision curves, conformal sets

Auditor: independent, did not build. Scope: `reports/phase9_calibration/*`, `scripts/phase9_calibration_run.py`, `src/msi/calibration/core.py`, `tests/calibration/test_core.py`, context in `report/report.md` and `reports/phase5_fusion/oof_long.csv`. Only this file was written. Audit scripts live in the session scratchpad, not in the repo.

## Verdict: PASS (conditional)

Code is correct and every headline number reproduces from an independent re-implementation. The patient-level split is clean. The conditions: (a) the cross-fitting caveat must be stated as an empirically *violated* exchangeability, not just "approximate" (finding 1); (b) the fusion under-coverage explanation in the README is wrong and must be replaced (finding 2); (c) the "no gain over random referral" paragraph uses an invalid CI argument and a weak comparator and must be reworded (finding 3).

## What I re-ran (facts)

- `pytest tests/calibration -q`: 7 passed.
- Leakage, assertion-style on the real data: for all 3 repeats x 5 folds, calibration patients (other 4 folds, same repeat) and test patients (fold k) are disjoint; each repeat has 423 unique patients, exactly one row each; 63 positives. Passed.
- Independent re-implementation of Platt (C=1e6 logistic on clipped logit) and isotonic recalibration with my own fold loop: maximum absolute difference to `recalibrate_oof` output is 0.0 for all 3 models x 2 methods, no NaN. So recalibration for the test fold uses only other-fold labels of the same repeat (isotonic too; the unit test only flips labels for Platt).
- Independent Mondrian conformal (own quantile code, own indexing): coverage, singleton, both, empty fractions match `conformal_summary.csv` to 4 decimals for all 3 scores (genomics 0.8954/0.9101, ABMIL 0.9019/0.9101, fusion 0.8676/0.9153; singleton 0.7447/0.2837/0.7652).
- Independent Brier, ECE (10 equal-width bins, count-weighted), patient bootstrap percentile CI (1000), net benefit: all match the README within bootstrap noise (my CIs use a different seed; differences in the 3rd decimal, e.g. genomics raw Brier CI [0.098, 0.120] vs README [0.098, 0.121]). Net benefit at 0.1/0.2/0.3 matches the README for Platt genomics (0.1195/0.1129/0.0952), Platt fusion (0.1190/0.1147/0.1057), Platt ABMIL (0.0594/0.0266/0.0142), raw genomics at 0.2 (-0.0313), treat-all at 0.2 (-0.0638).
- ECE binning and CI method: `_bins` uses `int(p*10)` clipped to 9 (equal-width, right edge in the last bin), ECE = sum(n_b |obs - mean pred|)/n. Correct. CI is percentile bootstrap of patients with the metric recomputed per resample, so it inherits the known upward bias of ECE; the point estimate can fall at or below the lower limit (ABMIL isotonic equal-count ECE 0.0293 vs CI [0.0313, 0.0774]; width-10 0.0161 vs [0.0153, 0.0585]). The README flags this.
- Mondrian code: score = P(wrong class) form, quantile `ceil((n+1)(1-alpha))`-th smallest, set rule `score <= q`, `inf` if n too small. No off-by-one, no class swap. Fusion has no tied scores among class-0 calibration scores (0 duplicates), so ties are not the cause.

## Findings

### 1. Cross-fit exchangeability is not just approximate, it is visibly violated (severity: medium-high for the conformal claims, low-medium for calibration)

Evidence (`reports/phase5_fusion/oof_long.csv`): fold index 0 behaves differently in every repeat, although patient membership of fold 0 differs across repeats (only ~19% of patients keep the same fold index between repeats). Median class-0 score by fold, genomics: fold 0 = 0.041/0.032/0.071 (repeats 0/1/2) versus 0.23 to 0.36 for folds 1-4. Fusion class-0 median: fold 0 = 0.006/0.007/0.042 versus 0.02 to 0.12 elsewhere. Fold 0 class-1 median is 0.998/0.958/0.859 for genomics. So the per-fold model (probably a different candidate chosen by the inner-CV selection in `src/msi/genomics/models.py`, but I did not verify this) produces a systematically differently scaled score. Calibration scores from fold 0 then pull the pooled class-0 quantile down, and the other folds are under-covered. Per-fold class-0 coverage for fusion: 0.563 (repeat 0, fold 3), 0.563 (repeat 2, fold 3), 0.80 to 0.99 elsewhere; `q` (class-0 threshold) is 0.100 to 0.150 across splits.

Consequences:
- (a) Recalibrated Brier/ECE: the recalibration map is fitted on a mixture of fold-specific score scales but applied to a test fold scored by one specific model. This mismatch is evaluated honestly (the test score is a true OOF score), so it more likely makes recalibrated metrics *pessimistic* than optimistic. The opposite, optimistic channel is also real but second-order: the models that produced the calibration scores saw some test-fold labels, and a 1-D monotone map fitted on ~340 patients (~50 positives) carries only a small imprint of that. I could not quantify it without refitting inner folds. Net: Brier/ECE figures are "approximately out-of-sample", direction of the bias uncertain, magnitude likely small compared with the CIs but not measured.
- (b) Conformal guarantee: the finite-sample marginal guarantee does not hold under this protocol, and the data show it (fusion MSS 0.868, per-fold range 0.56 to 0.99). Pooled coverage for genomics/ABMIL happens to land near 0.90; that is not evidence the guarantee holds. Control I ran: assigning *random* folds (ignoring the real folds) on the same OOF scores gives class-0 coverage 0.9016 (SD 0.004) for all three scores, so the procedure/code is valid when scores are exchangeable; the shortfall comes from fold-specific score drift in the saved scores.

Exact wording to use (replace the first Caveat bullet):
> Calibration and conformal scores are cross-fitted, not nested. Calibration and test patients are disjoint within a repeat, but each calibration score comes from a model trained on folds that include the test patients, and the per-fold models produce visibly different score scales (e.g. fold index 0 has a class-0 median of 0.03 to 0.07 for genomics versus 0.23 to 0.36 in other folds). The exchangeability that split-conformal coverage needs therefore does not hold, and the conformal sets carry no coverage guarantee here; the observed class-conditional coverage (fusion MSS 0.868, per-fold range 0.56 to 0.99) is a descriptive result. Recalibrated Brier and ECE are approximately out-of-sample; the direction and size of the remaining bias were not quantified. A valid test needs inner-fold refits of every base model, which was not done.

Also change the "Protocol" sentence "Uses the raw score (no recalibration needed for validity)" to add "(validity assumes exchangeability, which cross-fitting only approximates)".

### 2. The README's explanation of fusion MSS under-coverage is wrong (severity: medium)

README: "Likely cause: ... fusion scores are averaged over repeats only after the nested stacker." Sets are computed per (patient, repeat) on un-averaged scores, so repeat-averaging is irrelevant. Correct diagnosis (finding 1): fold-index score-scale heterogeneity; low class-0 scores in fold 0 lower the pooled class-0 quantile, and folds 1-4 are under-covered, with two splits (repeat 0 and 2, fold 3) at 0.563. No bug: random-fold control gives 0.9016.
Replacement wording:
> Fusion under-covers MSS (0.868, CI 0.842 to 0.892). This is not a coding error (an exchangeable random-fold control on the same scores gives 0.902). It follows from fold-specific score scales in the saved out-of-fold scores: the class-0 quantile pooled over folds is too low for some folds (coverage 0.56 in two splits) and too high for fold index 0. Genomics and ABMIL share the heterogeneity but happen to pool to about 0.90.

### 3. "No gain over random referral" is under-supported and the CI argument is invalid (severity: medium)

- The README says fusion's +0.026 "has a CI that covers it (singleton CI 0.82-0.95)". That compares a difference with the CI of a *level*; it says nothing about the difference. My paired bootstrap (200 patient resamples, 10 random draws each): genomics -0.011 [-0.034, 0.013]; fusion +0.024 [-0.019, 0.067]. The conclusion (no demonstrated gain) stands, but with this uncertainty it is "not detected", not "no gain".
- Comparator composition is not like for like. Singleton sets keep nearly all positives (genomics: 60 of 63 positives per repeat remain) and drop mainly negatives (about 91 of 360, since class-0 both-class fraction is 0.295 versus 0.016 for class 1). A random subset of the same size drops about 25% of positives. So the two arms differ in positives retained (about 60 vs 47), which changes the denominator of sensitivity. Random referral is also the weakest possible baseline. The natural baselines are "refer the patients closest to the operating threshold" (a score-band rule) and the report's own referral rules at the same referral fraction. The README itself says "tests saved at fixed sensitivity" was not computed; the right end-to-end metric (sensitivity/specificity of singleton calls plus referral burden at matched burden) was not computed either.
- Threshold for sens@90 is re-chosen on the subset using its labels (same convention as the report's Triage, so consistent, but optimistic for both arms equally).
Replacement wording:
> Referring non-singleton patients (23% to 25%) leaves sensitivity at 90% specificity on the singletons of 0.893 (genomics) and 0.895 (fusion), against 0.905 and 0.873 for all patients, and 0.903 and 0.869 for random subsets of the same size. Paired differences from random subsets are -0.011 [-0.034, 0.013] (genomics) and +0.024 [-0.019, 0.067] (fusion; paired bootstrap, not in the committed outputs). No gain over random referral was detected; with about 60 positives the analysis cannot exclude gains of a few points. Random referral is a weak comparator and the singleton arm retains more positives than a random subset does, so this is not a test of conformal referral against score-band referral.
(If kept, add the paired-bootstrap code to the script; right now these CIs are only reproducible from my scratchpad, so the committed README should quote the singleton-level CIs only as levels.)

### 4. "Calibrated" language for Platt genomics (severity: low-medium)

Platt genomics has ECE 0.084 [0.069, 0.109] and Platt fusion 0.082; these are not calibrated by any usual standard, and the README labels them "Platt-recalibrated" in the decision-curve text but "a calibrated score" in the final DCA sentence. Also "Platt is a poor fit ... (logit-linear misfit)" is a speculative mechanism; fold-scale heterogeneity (finding 1) is an equally good, untested explanation. Reword to: "Platt scaling left a residual ECE of about 0.08 for genomics and fusion; the cause (functional form versus fold heterogeneity) was not tested."

### 5. Decision-curve wording (severity: low-medium)

Claims present and fine: "EXPLORATORY; not a clinical claim", no costs, no CIs, 63 events, proxy genes. Problems:
- "Fusion and genomics are indistinguishable" is not supported without CIs on net benefit (0.115 vs 0.113 at 0.2 are point estimates). Use "similar point estimates; no uncertainty computed".
- "miscalibration destroys net benefit" is causal; say "raw genomics scores are over-confident, so at threshold 0.2 the raw score has negative net benefit (-0.031) while its net benefit is positive at higher thresholds (e.g. 0.34 to 0.5, per `decision_curve.csv`)".
- "a calibrated score ranks better than treat-all/none" misuses ranking: net benefit at a fixed threshold depends on calibration and classification at that threshold, not on rank. Use "has higher net benefit than treat-all and treat-none at these thresholds in this data set".
- Add context: universal MSI/MMR testing of CRC is standard in practice, so treat-all is the clinical default and a 0.1 to 0.3 threshold probability has no stated clinical rationale in this analysis. The sentence "No clinical utility is claimed" in the Caveats is good; keep it.
- Net benefit uses patient-level mean-of-3-repeat recalibrated scores, thresholds on the same data that defined the recalibration folds; no threshold was pre-specified. State "thresholds not pre-specified".

### 6. Test and reproducibility gaps (severity: low)

- `test_recalibration_uses_only_other_folds` covers Platt only; isotonic verified by me via independent re-implementation (zero diff).
- The conformal coverage unit test is an exchangeable simulation and would not detect the real-data heterogeneity in finding 1. Not an error in the code, but the README sentence "Calibration and test patients are disjoint ... provably do not enter" can stay as is for the disjointness part only; "provably" overstates for isotonic.
- The script has no assertion that the folds in `oof_long.csv` are the same across models, only the common index. They are (single `fold` column), so fine.
- The `sens_at_90` subset rule silently skips a repeat if fewer than 10 negatives or no positive; no skip occurred (3 repeats each, positives 60+, negatives ~270).

### 7. Line-by-line README claim check

Supported (reproduced): data description (423 x 3, 63 MSI-H, prevalence 0.149); protocol description matches code; every row of the calibration table; mean predicted 0.345 vs prevalence 0.149 for raw genomics; "ABMIL Brier barely improves 0.137 to 0.118"; net benefit figures; coverage and set-size table (verified coverage, singleton, both, empty; sens@90 singleton/random/all values read from summary.json and the singleton/all values consistent with my own run: genomics 0.893/0.905, fusion 0.895/0.873); per-fold class-1 minimum 0.615 (README: 0.62); "ABMIL sets are both-class for 72%"; "7 pass".
Not independently recomputed: set-implied singleton sens/spec (0.909/0.854, 0.912/0.822, 0.776/0.627); conformal bootstrap CIs (500 resamples) beyond the point values; the 8-bin equal-count reliability plot; the PNG figures.
Unsupported or needing rewording: items 1 to 5 above. Additionally "ABMIL hyperparameters were chosen after seeing image-only results (phase 5 caveat), so ABMIL numbers are optimistic" is consistent with the report but not testable here. "Bootstrap CIs exclude fold-resampling variance" is correct and should stay. The statement "consistent with the phase 5 null" for fusion vs genomics is fine for AUROC but the DCA/Brier comparison has no paired CI (fusion raw Brier 0.068 vs genomics Platt 0.067 are within noise; fusion raw is uncalibrated-but-OK only because the stacker is fitted on log-loss).

## What I could not check

- Whether fold index 0 is genuinely a different model/candidate in phase 5 (I did not re-read `fusion/nested.py` or `genomics/models.py` in depth, and did not rerun phase 5). The heterogeneity itself is observed in the saved scores.
- A strictly nested protocol (inner-fold refits of genomics, ABMIL and the stacker); so the size of the cross-fitting bias in Brier/ECE and coverage is unquantified.
- The attention/ABMIL training provenance of the saved scores, CPTAC external calibration, site-wise shift, alpha other than 0.10.
- The figures `reliability.png`, `conformal.png`, `decision_curve.png` (not opened); the per-fold CSV beyond the fusion rows and the values I regenerated.
- My bootstrap CIs use a different seed and fewer resamples for the paired difference (200); they are indicative.
