# Phase 10: does the genomics score carry MSI signal beyond TMB?

Everything here is patient-level on the project cohort (423 TCGA-CRC patients, 63 MSI-H, prevalence 0.149), the project's folds (5 x 3, site-stratified, seed 0), patient-bootstrap 95% CIs (2000 resamples, seed 0, paired where stated). Declared rules: `PROTOCOL.md` (written before any result was produced; deviations are listed at the end). TMB, mechanism features and the panel are label-adjacent: none is independent of the label.

## Short answer
1. **No AUROC gain over TMB detected under the pre-declared rule.** Panel alone is 0.931, TMB alone 0.962. TMB + panel minus TMB: -0.012 [-0.048, 0.012] (TMB penalised like the genes) and +0.000 [-0.020, 0.017] (TMB lightly penalised). The largest AUROC gain consistent with the data is about +0.02. That is "no gain detected", not "no gain exists" (63 positives).
2. AUPRC does favour TMB + panel (+0.07 to +0.12). Post hoc, this gain sits almost entirely in how 8 hypermutated (POLE/POLD1-mutant) MSS patients are ranked at the top; elsewhere the panel is slightly worse than TMB alone. Removing the POLE and POLD1 indicators cuts about a quarter of the gain, so it is partly POLE/POLD1 flagging the alternative cause of hypermutation and partly reordering by other genes. n = 8, post hoc, fragile; not evidence that driver genes carry MSI information (see A1 note).
3. The panel behaves as a hypermutation proxy: at the Youden threshold it calls all 8 hypermutated MSS patients MSI-H.
4. Image adds nothing to TMB (+0.280 [0.203, 0.358] over image alone, but -0.001 [-0.006, 0.002] against TMB alone).
5. Only features that read out the mutation *mechanism* (indel and frameshift fractions) beat TMB on AUPRC, and they are label-adjacent (A7).

## Analysis 1: TMB vs TMB + panel vs panel (out-of-fold, mean of 3 repeats)
| Model | AUROC [95% CI] | AUPRC [95% CI] (chance 0.149) |
|---|---|---|
| TMB only (log1p count, LR) | 0.962 [0.930, 0.985] | 0.708 [0.593, 0.844] |
| Panel only (rung 3) | 0.931 [0.884, 0.969] | 0.744 [0.621, 0.861] |
| TMB + panel (TMB penalised like genes) | 0.950 [0.905, 0.984] | 0.778 [0.657, 0.897] |
| TMB + panel (TMB x10 after scaling, ~100x weaker penalty) | 0.962 [0.931, 0.986] | 0.829 [0.713, 0.934] |

| Paired difference (A - B) | AUROC | AUPRC |
|---|---|---|
| TMB+panel - TMB (primary) | -0.012 [-0.048, 0.012] | +0.070 [0.000, 0.136] |
| TMB+panel(free TMB) - TMB (primary) | +0.000 [-0.020, 0.017] | +0.122 [0.035, 0.199] |
| Panel - TMB (context) | -0.031 [-0.077, 0.007] | +0.036 [-0.045, 0.109] |
| TMB+panel - panel (context) | +0.019 [-0.005, 0.048] | +0.034 [-0.011, 0.082] |

Decision rule from the protocol (AUROC CI must exclude 0 from above): not met for either primary contrast. Refit panel reproduces the project's phase 5 genomics score (0.9307 vs 0.931; guard in the script). `reports/phase10_genomics/a1_*.csv`.

AUPRC note (post hoc, `posthoc_auprc_diag.csv`, `posthoc_pole_ablation.csv`): TMB-only AUPRC is 0.708 with the 8 hypermutated MSS (count >= 600) and 0.973 without them; one MSS patient has the highest TMB of all 423 and sits above every MSI-H. Without those 8 patients the free-TMB TMB+panel model is *lower* than TMB (0.949 vs 0.973), so away from them the panel adds nothing. Their median percentile rank is 0.992 under TMB alone, 0.968 under TMB + panel and 0.948 under the free-TMB variant: the panel moves them down a little but they stay in the top 6%, above most MSI-H. A plausible carrier is the POLE and POLD1 indicators (all 8 carry a non-silent POLE/POLD1 variant; the display-only full-data coefficient on `mut_POLE` is -0.52). Refitting the free-TMB model without them gives AUPRC 0.797 (from 0.829), AUROC 0.964, hypermutated-MSS median rank 0.967. So the gain is partly POLE/POLD1 flagging the alternative cause of hypermutation (a mechanism-adjacent finding, not evidence about MSI driver genes) and partly reordering by other genes (0.797 vs 0.708 TMB). It rests on 8 patients, was found post hoc, and of the four primary tests (2 contrasts x 2 metrics, unadjusted) only the two AUPRC lower bounds are at or above zero (0.000 and 0.035). I would not quote the AUPRC gain as evidence of signal beyond TMB.

## Analysis 2: primary models, thresholded metrics
Always-MSS accuracy = 360/423 = **0.851**. AUPRC chance = 0.149. Thresholds: Youden J, always chosen inside the training fold. TMB and genomics: inner 5-fold OOF scores of the training fold. Image and fusion: `phase10_genomics_nested_thresholds.py` re-runs the project's nested fusion (same folds and seeds) and keeps the inner OOF scores that `run_outer_fold` discards; the fusion cut-off is Youden on the stacker's output for those inner scores, the image cut-off on the inner ABMIL scores. The re-run reproduces AUROC 0.680 and 0.928 exactly. (A cross-fitted variant that used other folds' scores was also computed, `a2_thresholds_all_variants.csv`; it is not used in the table because those scores come from models that saw the test patients.) Thresholded metrics are computed per repeat then averaged; CIs over patients.

| Model | AUROC | AUPRC | Accuracy | Bal. acc. | MCC | Sensitivity | Specificity | PPV | NPV |
|---|---|---|---|---|---|---|---|---|---|
| Image-only (ABMIL) | 0.680 [0.600, 0.758] | 0.352 [0.248, 0.475] | 0.734 [0.700, 0.769] | 0.619 [0.565, 0.675] | 0.196 [0.106, 0.287] | 0.455 [0.353, 0.559] | 0.783 [0.748, 0.817] | 0.269 [0.196, 0.350] | 0.892 [0.858, 0.922] |
| Genomics (rung 3 panel) | 0.931 [0.884, 0.969] | 0.744 [0.621, 0.861] | 0.937 [0.914, 0.958] | 0.913 [0.877, 0.946] | 0.772 [0.697, 0.844] | 0.878 [0.811, 0.940] | 0.947 [0.925, 0.967] | 0.744 [0.647, 0.836] | 0.978 [0.964, 0.990] |
| TMB only | 0.962 [0.930, 0.985] | 0.708 [0.593, 0.844] | 0.972 [0.953, 0.986] | 0.957 [0.919, 0.984] | 0.892 [0.822, 0.945] | 0.937 [0.865, 0.986] | 0.978 [0.960, 0.992] | 0.881 [0.795, 0.951] | 0.989 [0.975, 0.997] |
| Fusion (ABMIL + panel) | 0.928 [0.875, 0.971] | 0.759 [0.639, 0.870] | 0.935 [0.913, 0.955] | 0.896 [0.854, 0.935] | 0.756 [0.678, 0.831] | 0.841 [0.760, 0.917] | 0.951 [0.931, 0.970] | 0.750 [0.658, 0.838] | 0.972 [0.955, 0.986] |

Why raw accuracy misleads at this prevalence: a model that never predicts MSI-H scores 0.851 accuracy with sensitivity 0, balanced accuracy 0.5 and MCC 0 (unit-tested). Image-only accuracy is 0.734, *below* that baseline, while its balanced accuracy 0.619 and MCC 0.196 show weak but real signal. Genomics at 0.937 beats the baseline by 8.6 points (fusion 0.935 likewise), but the informative quantities are sensitivity 0.878 and PPV 0.744 (about one in four positive calls is MSS). Any "accuracy above 93%" statement needs the 0.851 sentence beside it. Cross-fit check for the refit models (`a2_thresholds_all_variants.csv`): TMB identical, panel MCC 0.744 (vs 0.772), so the threshold method moves MCC by a few hundredths. TMB + panel (inner-CV threshold): MCC 0.837, balanced accuracy 0.939, below TMB alone.

## Analysis 3: TMB strata (pre-declared)
Scheme A (non-silent mutation count): low < 150, ambiguous 150 to 599, high >= 600. AUROC is reported only with >= 10 per class.

| Stratum | n | MSI-H | MSS | Panel / TMB AUROC |
|---|---|---|---|---|
| A low (12 to 149) | 314 | 2 | 312 | not estimable (2 positives) |
| A ambiguous (150 to 530) | 42 | 2 | 40 | not estimable (2 positives) |
| A high (661 to 11414) | 67 | 59 | 8 | not estimable (8 negatives) |
| B Q1 (12 to 84) | 108 | 0 | 108 | not estimable |
| B Q2 (85 to 110) | 108 | 1 | 107 | not estimable |
| B Q3 (111 to 151) | 102 | 1 | 101 | not estimable |
| B Q4 (152 to 11414) | 105 | 61 | 44 | TMB 0.811 [0.692, 0.922], panel 0.797 [0.690, 0.895]; panel - TMB -0.014 [-0.081, 0.049] |

The count distribution is nearly bimodal: every declared stratum except the top quartile has at most 2 positives or at most 8 negatives, so a within-TMB test of the panel has essentially no power outside the top quartile. **The null in strata A and Q1-Q3 means "not detectable", not "absent".** The one estimable stratum (Q4, 61 positives, 44 MSS, mostly hypermutated cases) shows the panel no better than TMB (point estimate slightly worse, CI [-0.08, +0.05]).

## Analysis 4: hard cases (counts, descriptive)
`a4_hard_cases.csv`, patient list `a4_hard_case_patients.csv`. "Called" = above the analysis-2 threshold in at least 2 of 3 repeats; percentile rank is among all 423 OOF scores of that model.

| Set | n | Genomics: median pct / called MSI-H | TMB | Image | Fusion |
|---|---|---|---|---|---|
| MSS with non-silent POLE or POLD1 | 15 | 0.87 / 9 | 0.98 / 8 | 0.71 / 7 | 0.92 / 9 |
| of which POLE exonuclease domain (268-471) | 7 | 0.97 / 7 | 0.99 / 7 | 0.73 / 3 | 0.97 / 7 |
| MSS hypermutated, count >= 600 (any cause) | 8 | 0.97 / 8 | 0.99 / 8 | 0.75 / 4 | 0.97 / 8 |
| MSI-H with count < 150 (TMB-low) | 2 | 0.64 / 0 | 0.42 / 0 | 0.31 / 0 | 0.51 / 0 |
| Reference: other MSS (n = 345) | 345 | 0.41 / 10 | 0.42 / 0 | 0.47 / 92 | 0.42 / 6 |
| Reference: all MSI-H | 63 | 0.91 / 56 | 0.91 / 59 | 0.73 / 35 | 0.91 / 53 |

Genomics, TMB and fusion call 8 of 8 hypermutated (POLE/POLD1-mutant) MSS as MSI-H: this is the direct demonstration that they are hypermutation detectors, not MSI detectors. The image model calls 4 of 8, which is not evidence of a correction (its false-positive rate in ordinary MSS is 92 of 345 = 27%). All 8 hypermutated MSS carry a non-silent POLE or POLD1 variant, and all 7 POLE exonuclease-domain MSS are among them. The other 7 POLE/POLD1 MSS have ordinary counts (86 to 167); genomics calls 1 of those 7 MSI-H (9 called of 15, minus 8).

## Analysis 5: fusion in subgroups
- **Ambiguous band (150 to 599): n = 42, 2 MSI-H.** Not estimable; image vs genomics vs fusion AUROC not computed (protocol requires >= 10 per class). I did not widen the band after seeing this.
- **TMB-low MSI-H (count < 150): n = 2.** None is called MSI-H by any model (image 0/2, genomics 0/2, TMB 0/2, fusion 0/2; Clopper-Pearson 95% upper limit 0.84). Mean per-repeat sensitivity: genomics 0.17, others 0.00. With n = 2, nothing can be said about whether fusion rescues TMB-low MSI-H.
- Post hoc, descriptive only (`posthoc_tails.csv`): all four MSI-H with count < 600 sit at fusion percentile ranks of 0.22, 0.79, 0.87, 0.92 (one at 0.22, TCGA-DC-6154, with 94 mutations and an indel fraction of 0.011, which is MSS-like and may be a label or biology outlier; not investigated). Image percentile ranks for the same four: 0.03, 0.60, 0.73, 0.67.

So the pre-declared fusion subgroup question cannot be answered with these data. A plausible reason fusion adds nothing detectable (A6) is that TMB nearly separates the classes; only about 4 MSI-H and 8 MSS lie where the genomics model is uncertain. This was not tested.

## Analysis 6: image-only vs image + TMB (nested late fusion, project code and folds; ABMIL re-run, reproduces phase 5: 0.680, AUPRC 0.352)
| Model | AUROC [CI] | AUPRC [CI] |
|---|---|---|
| ABMIL | 0.680 [0.600, 0.758] | 0.352 [0.248, 0.475] |
| ABMIL + TMB | 0.960 [0.926, 0.985] | 0.708 [0.593, 0.844] |
| ABMIL + panel (project fusion) | 0.928 [0.875, 0.971] | 0.759 [0.639, 0.870] |
| ABMIL + panel + TMB | 0.965 [0.933, 0.987] | 0.723 [0.608, 0.862] |
| Tile-mean + TMB | 0.960 [0.921, 0.986] | 0.709 [0.597, 0.845] |
| Tile-mean alone | 0.800 [0.734, 0.860] | 0.454 [0.347, 0.591] |

| Paired difference | AUROC | AUPRC |
|---|---|---|
| ABMIL + TMB - ABMIL (primary) | +0.280 [0.203, 0.358] | +0.356 [0.211, 0.514] |
| ABMIL + TMB - TMB alone | -0.001 [-0.006, 0.002] | +0.000 [-0.004, 0.003] |
| ABMIL + panel - ABMIL + TMB | -0.032 [-0.081, 0.004] | +0.051 [-0.031, 0.118] |
| ABMIL + panel + TMB - ABMIL + TMB | +0.004 [0.0005, 0.010] | +0.015 [0.000, 0.046] |
| Tile-mean + TMB - tile-mean | +0.160 [0.103, 0.220] | +0.255 [0.103, 0.417] |
| ABMIL + panel - panel alone (project key contrast, reproduced) | -0.003 [-0.023, 0.016] | +0.016 [-0.020, 0.051] |

Reading: adding TMB turns a weak image model into a TMB-equivalent one; the image contributes nothing detectable on top (stack coefficient on ABMIL logit 0.19 against 1.51 on TMB, positive but tiny). The `panel + TMB` over `TMB` stack gain of +0.004 has a CI that barely excludes zero; it is a secondary, unadjusted contrast, and the size (0.004) is not a result I would build on. The image + TMB number says nothing about independent image signal, because TMB is largely a downstream consequence of the label.

## Analysis 7: MMR-mechanism features (label-adjacent, upper bound, not independent evidence)
Features from the mutation table only: frameshift fraction, indel fraction, six pyrimidine-collapsed SNV classes (fractions). CpG context, signatures, microsatellite-specific indel calls are **not** derivable here.

| Model | AUROC [CI] | AUPRC [CI] |
|---|---|---|
| TMB | 0.962 [0.930, 0.985] | 0.708 [0.593, 0.844] |
| Mechanism fractions only (no count) | 0.970 [0.935, 0.994] | 0.890 [0.789, 0.978] |
| Mechanism + TMB | 0.973 [0.941, 0.998] | 0.942 [0.878, 0.989] |
| Mechanism + TMB + panel | 0.980 [0.943, 0.999] | 0.936 [0.852, 0.995] |

Paired vs TMB: mechanism-only AUROC +0.009 [-0.031, 0.044], AUPRC +0.183 [0.014, 0.329]; mechanism + TMB AUROC +0.012 [-0.018, 0.040], AUPRC +0.235 [0.087, 0.353]; adding the panel to mechanism + TMB: AUROC +0.007 [-0.016, 0.035], AUPRC -0.006 [-0.086, 0.057]. Single features: frameshift fraction alone AUROC 0.970, indel fraction 0.964 (median 0.19 in MSI-H vs 0.04 in MSS).

This is the only line where a non-count feature beats TMB, and the reason is mechanistic: the 8 hypermutated MSS have indel fractions of 0.002 to 0.006 (SNV-dominated, POLE-like) against a median 0.19 in MSI-H, so mechanism features rank them at the bottom (median percentile 0.23). Indel/frameshift burden is the MMR defect read out in the sequence, i.e. close to the label definition (the TCGA MSI label itself comes from microsatellite-instability assays on the same biology). Read this as an upper bound for "genomic MMR-deficiency signature detection", not as independent evidence and not as a gain for the driver-gene panel (the panel adds nothing here).

## Caveats
- 63 positives. CIs cover patient resampling only, not fold or bag variance. Differences below about 0.03 AUROC are not resolvable.
- TMB is the cBioPortal count of non-silent mutation rows (no per-Mb normalisation; silent variants are not in the table). The counts are exome-based TCGA calls; they would not transfer to targeted panels (the Phase 9 MSK check already notes this).
- Strata edges (150, 600) were declared from the label-free count distribution; they ended up with almost no positives outside the high band. A different edge choice would not fix this, because the classes are nearly separated by count.
- All A2 thresholds are inner-CV on the training fold (image and fusion via the nested re-run). The A4/A5 "called" counts use the earlier cross-fitted image/fusion thresholds from `a2_thresholds_all_variants.csv` (not re-derived with the nested ones); genomics and TMB use inner-CV.
- "Called MSI-H" in A4/A5 uses a 2-of-3 repeat majority.
- The hard-case sets are tiny (7 to 15) and descriptive. POLE/POLD1 include any non-silent variant for the 15-patient set; only the 7-patient POLE set uses the exonuclease-domain rule, which is the project's rule and was not re-derived.
- The reported AUPRC increases for TMB+panel and for mechanism features are sensitive to the ordering of 8 MSS and 2 low-count MSI-H patients; post hoc diagnostics are labelled.
- Four MSI-H patients with count < 600 and eight MSS with count >= 600 drive most of the residual error of every genomics model.

## Deviations from PROTOCOL.md
- The protocol said inner-CV seed 0; the code uses seed `1000*repeat + fold + 11` per outer fold (different inner splits for each outer fold; no analytical consequence expected, not tested).
- Post hoc, not in the protocol and labelled so: `posthoc_pole_ablation.csv`, `phase10_genomics_posthoc_pole.py`, `posthoc_tails.csv`, `posthoc_auprc_diag.csv`, the DC-6154 remark, the scripts `phase10_genomics_posthoc.py`. The ambiguous-band comparison and the TMB-low MSI-H sensitivity were run exactly as declared and returned counts only.
- Protocol said "also computed" cross-fit check for TMB/genomics: done, in `a2_thresholds_all_variants.csv`.
- A3 paired difference was reported only where estimable (one stratum).

## Not checked
- A4/A5 image and fusion "called" counts were not recomputed with the nested thresholds (A2 table was).
- No TMB-matched pairs, no mutational signature fitting (SBS/ID), no CpG, no MLH1 methylation, no MSI callers, no calibration or decision curve in this phase, no repeat of the external MSK check.
- Whether the 4 MSI-H with count < 600 are true low-TMB MSI-H or label errors (TCGA-DC-6154 has a MSS-like mutation profile).
- Seed variance of ABMIL, fold variance of the CIs, and the sensitivity of the fusion result to the ABMIL configuration (as in the main report).
- Scripts are not unit-tested (library `msi.analysis2.core` is: 9 tests); the pipeline was verified by guards (TMB counts match the project table, fold assignments match phase 5, refit panel reproduces 0.931, re-run ABMIL reproduces 0.680).

## Commands
Run from the repo root with the `.venv` Python and `PYTHONPATH=src`:
```
python scripts/phase10_genomics_refit.py          # TMB, panel, TMB+panel, mechanism models; ~2 min
python scripts/phase10_genomics_fusion_tmb.py     # nested fusion with TMB (GPU), ~30 min on a loaded machine
python scripts/phase10_genomics_analyse.py        # A1 to A5, A7 tables (bootstrap heavy, several minutes)
python scripts/phase10_genomics_fusion_tables.py  # A6 tables
python scripts/phase10_genomics_nested_thresholds.py  # nested image/fusion cut-offs (GPU, ~15 min)
python scripts/phase10_genomics_nested_table.py   # A2 image/fusion rows
python scripts/phase10_genomics_posthoc.py        # post hoc listings
python scripts/phase10_genomics_posthoc_pole.py   # POLE/POLD1 ablation (post hoc)
python -m pytest tests/analysis2 -q               # 9 passed
```
Library: `src/msi/analysis2/core.py`. Outputs: `reports/phase10_genomics/*.csv`.

Added after audit (reports/audit_phase10_genomics.md, PASS conditional):
- Earlier project reports quote TMB alone as 0.964; this phase refits TMB under the same folds with a one-feature logistic regression and gets 0.962 [0.930, 0.985]. The cause of the 0.002 difference was not determined (probably a different model or fold implementation in the earlier calculation; not verified).
- A2 image and fusion thresholds: the protocol said cross-fitted; they were replaced by a nested inner-CV re-run because cross-fitted scores come from models that saw the test patients. Cross-fitted values are kept in `a2_thresholds_all_variants.csv`. The "called" counts in A4/A5 for image and fusion still use cross-fitted thresholds, and "called" uses a 2-of-3 repeat majority rule.
- The hypermutation-proxy reading of A4 rests on 8 patients and is descriptive. The largest AUROC gain consistent with the data is about +0.01 to +0.02.
