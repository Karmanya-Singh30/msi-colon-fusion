> **Audit corrections (read first).** See reports/audit_phase9_calibration.md. Where this README conflicts with the audit or with report/report.md, the report wording is correct (e.g. 31 patients with 2+ samples; fusion MSS under-coverage comes from fold-specific score scales; conformal sets carry no guarantee under cross-fitting; "no gain detected", not "no gain").

# Phase 9: calibration, decision curves, conformal sets (exploratory)

Run: `PYTHONPATH=src python scripts/phase9_calibration_run.py`. Tests: `pytest tests/calibration` (7 pass). Code: `src/msi/calibration/core.py`.
Input: `reports/phase5_fusion/oof_long.csv` (per repeat/fold OOF probabilities, 423 patients x 3 repeats, 63 MSI-H) and labels from `oof_scores_fusion.csv`. No model was refitted; nothing outside this phase was edited. Scores: strict genomics (rung 3 logistic, `gen`), image-only ABMIL (`abmil`), nested fusion (`fuse_abmil_gen`).

## Protocol
- Within one CV repeat every patient has exactly one OOF score. For test fold k, the **calibration set = the patients of the other 4 folds of the same repeat**. Calibration and test patients are disjoint (asserted in `test_no_patient_shared_between_calibration_and_test`; recalibration labels of the test fold provably do not enter, `test_recalibration_uses_only_other_folds`). 15 (repeat, fold) splits.
- Recalibration: Platt (logistic on logit score) and isotonic, fitted on the calibration set only, applied to the test fold; patient-level score = mean of the 3 repeats (same convention as phase 5).
- Calibration metrics on patient-level scores: Brier, ECE (10 equal-width bins; equal-count ECE also in the csv), 95% CIs by patient bootstrap (1000 resamples, percentile).
- Conformal: class-conditional (Mondrian) split conformal, alpha = 0.10, nonconformity = 1 - P(class), quantile = ceil((n_c+1)(1-alpha))-th smallest calibration score of class c. Uses the raw score (no recalibration needed for validity). Sets are evaluated per (patient, repeat), pooled over the 3 repeats; bootstrap CIs resample patients (500 resamples).
- Sens at 90% specificity within the singleton subset: per repeat, the subset of patients with a singleton set, `sens_at_90` of the raw score with the threshold chosen on that subset (same convention as the report's Triage), averaged over repeats. Comparator: random subsets of the same size (100 draws).

## Calibration (patient-level, n=423; prevalence 0.149)
| Model | Variant | Brier [95% CI] | ECE [95% CI] |
|---|---|---|---|
| Genomics | raw | 0.108 [0.098, 0.121] | 0.237 [0.220, 0.259] |
| Genomics | Platt | 0.067 [0.051, 0.084] | 0.084 [0.069, 0.109] |
| Genomics | isotonic | 0.045 [0.031, 0.062] | 0.027 [0.019, 0.050] |
| ABMIL | raw | 0.137 [0.113, 0.162] | 0.115 [0.091, 0.152] |
| ABMIL | Platt / isotonic | 0.118 [0.096, 0.139] (both) | 0.020 / 0.016 |
| Fusion | raw | 0.068 [0.052, 0.084] | 0.083 [0.066, 0.109] |
| Fusion | Platt | 0.066 [0.050, 0.083] | 0.082 [0.064, 0.106] |
| Fusion | isotonic | 0.049 [0.033, 0.066] | 0.023 [0.018, 0.048] |

Reading: raw strict genomics is badly over-confident for MSI-H (mean predicted 0.345 vs prevalence 0.149), so its raw ECE is large although its ranking is good (AUROC 0.93). The fusion stacker output is already closer to calibrated. ABMIL Brier barely improves after recalibration (0.137 to 0.118) because its discrimination is weak; recalibration fixes bias, not ranking. Platt is a poor fit for genomics and fusion (logit-linear misfit), isotonic does much better (it has more freedom; tied to 63 positives, so its steps are noisy). Bootstrap ECE is upward-biased, so point estimates sit near the lower CI end; compare ECE across variants only coarsely. Figure: `reliability.png`.

## Decision curves (EXPLORATORY; not a clinical claim)
`decision_curve.csv`, `decision_curve.png`. Net benefit at threshold probability 0.1 / 0.2 / 0.3: treat-all 0.054 / -0.064 / -0.216; treat-none 0; Platt-recalibrated genomics 0.120 / 0.113 / 0.095; fusion 0.119 / 0.115 / 0.106; ABMIL 0.059 / 0.027 / 0.014; raw genomics 0.054 / -0.031 / -0.025 (miscalibration destroys net benefit). Fusion and genomics are indistinguishable, consistent with the phase 5 null. No CIs, no costs or utilities, no external cohort, TCGA retrospective, 63 events, and "strict" genomics still carries proxy genes. This shows only that a calibrated score ranks better than treat-all/none inside this data set.

## Conformal sets, 90% target (`conformal_summary.csv`, `conformal_per_fold.csv`, `conformal.png`)
| Score | Coverage MSS [CI] | Coverage MSI-H [CI] | Singleton | Both-class | Empty | Sens@90%spec, singleton subset [CI] | Random same-size subset | All patients |
|---|---|---|---|---|---|---|---|---|
| Genomics | 0.895 [0.870, 0.921] | 0.910 [0.845, 0.964] | 0.745 | 0.254 | 0.002 | 0.893 [0.827, 0.959] | 0.903 | 0.905 |
| ABMIL | 0.902 [0.877, 0.925] | 0.910 [0.837, 0.964] | 0.284 | 0.716 | 0.000 | 0.328 [0.167, 0.561] | 0.335 | 0.307 |
| Fusion | 0.868 [0.842, 0.892] | 0.915 [0.850, 0.966] | 0.765 | 0.233 | 0.002 | 0.895 [0.818, 0.951] | 0.869 | 0.873 |

Set-implied accuracy inside singletons (genomics): sensitivity 0.909, specificity 0.854; fusion 0.912 / 0.822; ABMIL 0.776 / 0.627.

- Genomics and ABMIL reach nominal coverage per class within CIs. **Fusion under-covers MSS (0.868, CI upper bound 0.892 < 0.90).** Likely cause: the calibration scores come from other-fold models (see caveats), and fusion scores are averaged over repeats only after the nested stacker; I did not diagnose it further.
- Per outer test fold there are only 12-13 MSI-H patients; per-fold class-1 coverage ranges down to 0.62 (genomics, fusion) with SD 0.12-0.13 across the 15 splits. Class-1 coverage is guaranteed only on average; any single fold or repeat is very noisy. The class-1 coverage CIs span about 0.84-0.97.
- ABMIL sets are both-class for 72% of patients: the conformal procedure honestly says the image score is mostly uninformative.
- Comparison with the report's Triage: referring non-singleton patients (25% genomics, 23% fusion) leaves sens@90 on the singletons at 0.893 (genomics; random subset 0.903, all 0.905) and 0.895 (fusion; random 0.869, all 0.873). Fusion's +0.026 over a random subset has a CI that covers it (singleton CI 0.82-0.95); genomics shows no gain. This agrees with the earlier null: confidence-based routing gives no demonstrable improvement over random referral. The difference to Triage: here the referral rule is a coverage-guaranteed set size, not repeat variance or attention entropy, and scores are per repeat rather than averaged. "Tests saved at fixed sensitivity" is still not computed.

## Caveats and what was NOT checked
- **Cross-fitting, not strict inner folds.** The saved OOF scores come from models trained on the other folds, so a calibration patient's score was produced by a model that saw some test-fold patients (and the test patient's score by a model that saw the calibration patients). Patients are disjoint, but exchangeability between calibration and test scores is approximate; the conformal guarantee is therefore approximate (cross-conformal style). A strictly nested protocol needs refitting every base model in inner folds (inner OOF for ABMIL/fusion was not saved); not done.
- Calibration set per split is about 340 patients with about 50 MSI-H; the finite-sample quantile is coarse for the MSI-H class.
- Recalibration used the same OOF scores that define ECE evaluation (different folds, same repeat); repeats are correlated, so the 3 repeats do not add independent information.
- ABMIL hyperparameters were chosen after seeing image-only results (phase 5 caveat), so ABMIL numbers are optimistic. Genomics is "strict" but proxy-bearing.
- Not checked: leave-site-out calibration, site-wise coverage/shift, adaptive (APS-type) scores, alpha other than 0.10, CIs on net benefit, external cohort (CPTAC) calibration. Bootstrap CIs exclude fold-resampling variance.
- No clinical utility is claimed. TCGA retrospective, 63 positives.
