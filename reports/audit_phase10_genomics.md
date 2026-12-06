# Audit: Phase 10 agent F (genomics beyond TMB)

**Verdict: PASS conditional.** Numbers reproduce, the protocol predates all results, and the claims are mostly scoped correctly. Four wording or disclosure fixes are needed (findings 1 to 4). None changes a conclusion.

Tests: `pytest tests/analysis2 -q` gives 9 passed (5 sklearn FutureWarnings only).

## Checks against the brief

| # | Check | Result |
|---|---|---|
| 1 | Protocol before results | PASS. `PROTOCOL.md` mtime 14:54:33. Earliest results: `core.py` 14:55:06, `refit_scores_long.csv` 14:56:48. README lists the inner-CV seed deviation (protocol "seed 0"; `refit.py` line 39 uses `1000*repeat+fold`, then `+11` at line 87). One deviation is missing (finding 2). Mtimes are file-system evidence, not a git commit; PROTOCOL.md is untracked. |
| 2 | OOF and no leakage | PASS. I recomputed from `refit_scores_long.csv` (mean of 3 repeats): TMB 0.9616 / AUPRC 0.7075; panel 0.9307 / 0.7436; TMB+panel 0.9500 / 0.7777; free 0.9617 / 0.8291; mech 0.9703 / 0.8901. From `fusion_tmb_oof_scores.csv`: ABMIL 0.6799, fusion 0.9280. Paired CSV: -0.0116 [-0.048, 0.012]. A2 CSV (`a2_nested_image_fusion.csv` for image/fusion): genomics accuracy 0.937, balanced accuracy 0.913, MCC 0.772; image accuracy 0.7344 against always-MSS 0.8511 (recomputed 360/423). Code review: `inner_threshold` fits only on the training fold (`X.loc[tr]`); split is `repeated_cv(seed=0, site="tss")`. Not independently re-run: bootstrap CIs, nested image/fusion thresholds (GPU). |
| 3 | 8 hypermutated MSS | PASS. From `load_mutations()`, MSS with count >= 600 are exactly 8: AA-3510, AA-3984, AA-A010, AG-A002, AZ-4315, CA-6717, CA-6718, EI-6917. All 8 carry a POLE/POLD1 non-silent variant (e.g. V411L x3, P286R, A426V, R150*/S459F, L1044P). 7 have a POLE variant in 268-471; CA-6717 (L1235I, R1371*) does not, matching "7 exo". `a4_hard_case_patients.csv`: genomics, TMB and fusion all "called" for the 8. Caveat: the fusion call uses the old cross-fitted threshold (README already says so, in Caveats only). The highest-count patient, AG-A002 (count 11414), is MSS, as claimed. |
| 4 | AUPRC gain post hoc | PASS. Short answer item 2 and the A1 note say post hoc, n = 8, "would not quote ... as evidence". The primary decision rule is AUROC, and it is stated as not met. |
| 5 | Empty strata | PASS. A3 and A5 say "not estimable" and "not detectable, not absent". Minor overreach: see finding 5. |
| 6 | A7 label-adjacent | PASS. The label appears in the protocol, the A7 heading and the short answer. |
| 7 | No fusion/panel value beyond TMB | PASS with a gap on 0.962 vs 0.964 (finding 1). |
| 8 | DC-6154 | PASS. It is flagged as "may be a label or biology outlier; not investigated", and it is listed under Not checked. No exclusion or re-labelling in scripts or tables (it is still in `a4_hard_case_patients.csv` as set d). |

## Findings

1. **0.962 vs 0.964 is not explained (required fix).** The protocol, earlier audits and `audit_phase7.md` cite TMB alone as 0.964. Phase 10 reports 0.962 (0.9616, a refit LR with the project folds). The README never mentions the difference. I could not determine the cause: it is probably a different model or fold implementation in the earlier calculation, but I did not verify that. Wording fix, add under A1: "Earlier project reports quote TMB alone as 0.964; this phase refits TMB under the same folds with a one-feature LR and gets 0.962 [0.930, 0.985]. The 0.002 difference is within resolution; 0.962 is used here because all paired contrasts use the same refit." If the cause is known, state it instead.
2. **Undisclosed deviation (required fix).** The protocol said image and fusion thresholds are cross-fitted from the other folds. The final A2 table uses nested inner-CV thresholds instead (re-run, `phase10_genomics_nested_thresholds.py`). It is explained in the A2 text, but the "Deviations from PROTOCOL.md" section omits it. Add: "A2 image and fusion thresholds: protocol cross-fitted; replaced by a nested re-run because cross-fitted scores come from models that saw the test patients. Cross-fitted values kept in `a2_thresholds_all_variants.csv`. A4/A5 'called' counts for image and fusion still use the cross-fitted thresholds." Also add the 2-of-3 repeat majority rule for "called", which the protocol did not specify.
3. **Inconsistent image balanced accuracy (fix).** The A2 table gives 0.619, and the CSV `a2_nested_image_fusion.csv` has 0.6192. The prose says "balanced accuracy 0.627", which is the old cross-fitted value (`a2_metrics_table.csv` 0.6274). Change to 0.619. The prose also says genomics "beats the baseline by 8.6 points"; this is fine (0.937 - 0.851).
4. **Overstated causal sentence in A5 (fix).** "The exact reason fusion adds nothing (A6) is that TMB nearly separates the classes and only about 4 MSI-H and 8 MSS are in the region..." is an interpretation, not a tested result. Replace with: "A plausible reason fusion adds nothing detectable is that TMB nearly separates the classes; only about 4 MSI-H and 8 MSS lie where the genomics model is uncertain. This was not tested."
5. **Mild overreach (wording).** Short answer item 3 "The panel behaves as a hypermutation proxy" and A4 "direct demonstration that they are hypermutation detectors, not MSI detectors" rest on 8 patients and a threshold chosen for MSI. Suggest "is consistent with ... ; n = 8, descriptive". Item 1's "largest AUROC gain consistent with the data is about +0.02" is the CI upper bound for the paired contrast (0.012 and 0.017 for the two primaries; +0.02 is the A1 context contrast panel vs TMB+panel upper 0.048). Suggest "about +0.01 to +0.02".
6. **Multiplicity (minor).** The protocol allows 3 unadjusted primary AUROC contrasts. README A1 lists AUPRC lower bounds 0.000 and 0.035. The first is 0.0004 in the CSV, so "at or above zero" is correct but borderline. The README discloses this honestly. No change needed.
7. **Seed deviation consequence untested** (README says so). Acceptable, since the thresholds only affect A2 and the cross-fit check shows a few hundredths in MCC.

## What I could not check
- Bootstrap CIs, the nested image/fusion re-run (GPU, ~15 min), and ABMIL reproducibility were not re-run. I trusted the saved scores and CSVs and checked them for internal consistency only.
- Whether the earlier 0.964 came from a different model (finding 1).
- No git history for the protocol (untracked); timing rests on file mtimes, which are editable.
- Scripts are untested except through `core.py` (9 tests); the A4 percentile ranks and Clopper-Pearson interval were not recomputed.
- Truth of the TCGA-DC-6154 label (not investigated by design).
