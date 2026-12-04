# Phase 3 audit fixes (genomics) - reports/phase4b

Produced by `scripts/run_genomics_fix.py` (helpers: `src/msi/genomics/analysis.py`, tests: `tests/genomics/test_analysis.py`).
Same folds as Phase 4: `repeated_cv(pat, 5, 3, 0, site='tss')`, 423 patients, 63 MSI-H. All selection in-fold. `reports/phase4/*` untouched.
Reproduction check: every shared model re-fits to the Phase 4 AUROC with max abs difference 0.0.
Everything below except item 1's primary row is post hoc (lists chosen after seeing Phase 4 and the audit). Treat as sensitivity analysis.

## 1. Rung 6 (forbidden control) vs rung 3 and vs primary_strict (`rung6_vs_rung3.csv`)
Family of m = 6 comparisons (paired bootstrap, 2000 resamples, AUROC difference). Unadjusted 95% CI, plus Bonferroni-width CI (alpha 0.05/6, a conservative stand-in for Holm intervals) and Holm-adjusted one-sided p.

| A - B | diff | 95% CI unadjusted | CI at 0.05/6 | Holm p | lower bound > 0 (unadj / adj) |
|---|---|---|---|---|---|
| r6_lr - r3_lr (plan condition, logistic) | +0.042 | [0.007, 0.086] | [-0.002, 0.106] | 0.039 | yes / no |
| r6_enet - r3_enet (informational) | +0.016 | [-0.027, 0.060] | [-0.042, 0.074] | 0.482 | no / no |
| r6_hgb - r3_hgb (informational) | +0.018 | [-0.014, 0.045] | [-0.027, 0.054] | 0.482 | no / no |
| r6_lr - primary_strict | +0.028 | [-0.003, 0.072] | [-0.009, 0.094] | 0.305 | no / no |
| r6_enet - primary_strict | +0.017 | [-0.027, 0.067] | [-0.046, 0.087] | 0.482 | no / no |
| r6_hgb - primary_strict | +0.023 | [-0.021, 0.073] | [-0.039, 0.093] | 0.158 raw, 0.482 Holm | no / no |

Reading. The plan's pass condition ("rung 6 > rung 3, paired lower bound > 0") was defined for the primary logistic family. It passes there on the unadjusted interval only (lower bound 0.007), and does not survive correction for the 6 comparisons (adjusted lower bound -0.002; Holm p 0.039 is the only adjusted p below 0.05 and rests on one comparison). The elastic-net and boosting rows are informational: they are different model families that were not the pre-specified comparison, so a miss there does not formally fail the condition, but it means the "forbidden features add signal" check is not robust across families. Against `primary_strict` (the model actually used as strict) no comparison passes. The practical reading is that the strict genomics models are already close to the forbidden control, so the strict panel/expression features carry much of the MMR/hypermutation signal (see 2).
The 12 uncorrected comparisons in `reports/phase4/comparisons.csv` are a separate, larger family; this table does not re-adjust them.

## 2. Proxy sensitivity (`proxy_sensitivity.csv`, feature lists `features_*.txt`)
24 MSI-prone panel genes (`msi_prone_genes.txt`): repeat-tract frameshift targets (ACVR2A, TGFBR2, RNF43, B2M, JAK1, CASP8, ELF3, AXIN2, ZFHX3, BMPR2, TCF7L2, SOX9, AMER1, SMAD2, SMAD3, ERBB3, CDK8, BCL9), very large genes hit by passengers in hypermutated tumours (ARID1A, ATM, KMT2C, KMT2D) and the proofreading polymerases POLE, POLD1. Provenance is from memory, not re-checked (ERBB3, CDK8, BCL9 are the weakest). 16 canonical genes remain.

| variant | AUROC [95% CI] | baseline | paired diff vs baseline [95% CI] |
|---|---|---|---|
| (a) rung 3 LR minus 24 MSI-prone genes | 0.844 [0.775, 0.900] | r3_lr 0.931 [0.884, 0.969] | -0.087 [-0.160, -0.021] |
| (a) same, boosting | 0.754 [0.675, 0.824] | r3_hgb 0.950 | -0.196 [-0.269, -0.127] |
| (b) rung 4 strict-consistent, variance top-500 | 0.946 [0.890, 0.989] | r4_lr 0.946 [0.890, 0.989] | 0.000 [0.000, 0.000] |
| (b) rung 4 strict-consistent, ANOVA-F top-200 | 0.968 [0.918, 0.999] | r4f_lr 0.968 [0.918, 0.999] | 0.000 [-0.0004, 0.0005] |
| (c) rung 3 LR minus mut_POLE, mut_POLD1 | 0.943 [0.898, 0.978] | r3_lr 0.931 | +0.012 [-0.005, 0.033] |
| (c) same, boosting | 0.949 | r3_hgb 0.950 | -0.001 [-0.002, 0.001] |

(a) Do the original numbers shrink? Yes, for rung 3: about 9 AUROC points (LR) and 20 (boosting). The "strict" mutation panel's score is substantially carried by MSI-prone genes, which are consequences of MSI/hypermutation rather than independent drivers. Rung 3 is therefore not a proxy-free number.
(b) No, for rung 4. Dropping MSH3, MLH3, PMS1, MBD4, EXO1, EPM2AIP1 (plus MMR genes and BRAF, which were already dropped; 20,505 -> 20,499 genes) leaves AUROC unchanged to the third decimal. EPM2AIP1 (shares the MLH1 promoter, co-silenced by MLH1 methylation) is a clear proxy by biology and the audit found it ranked 1st by ANOVA F, but the transcriptome is redundant, so another gene substitutes. This shows the exclusion list is not load-bearing; it does NOT show rung 4 is proxy-free. Rung 4 is an MSI transcriptome classifier. The strict-consistent version is the one to cite as "rung 4"; both are reported.
(c) Removing POLE/POLD1 does not hurt (+0.012, CI includes 0), so the rung 3 result does not depend on them.

Residual proxies disclosed (found in the second audit's own run; the builder did not re-run these):
- "Canonical" 16-gene panel still contains PTEN, PIK3R1, NF1 and FBXW7, which are also frequent frameshift/passenger targets in MSI-H tumours. Dropping PTEN, PIK3R1 and NF1 as well gave AUROC 0.809 [0.741, 0.873] (auditor's run, `reports/audit_phase3_r2.md`; NOT re-verified by the builder). The 16-gene panel is therefore not proxy-free.
- Rung 4 (expression) still contains genes such as RNF43, LY6G6D, AXIN2, LRRFIP2, MSH4, immune-response genes, sex-linked genes and goblet/right-colon marker genes. In the auditor's run, removing the sex-linked and marker genes leaves rung 4 at 0.946-0.949, so those are not load-bearing; the MSI-associated genes (RNF43, LY6G6D, AXIN2, LRRFIP2, MSH4, immune) were not ablated.
- Rung 4 original vs strict-consistent: the two have identical AUROC (r4_lr 0.946 = r4sc_lr 0.946, `proxy_sensitivity.csv`). The ladder figure uses the original rung 4 (4b is plotted alongside it). Cite the strict-consistent list (`features_rung4_strict_consistent.txt`) as "consistent with the plan exclusions". Neither is proxy-free.
- Known guard defect: the ID2 name-guard false positive remains.

## 3. POLE case study (descriptive; `pole_case.csv`, `summary.json`)
Rule: a patient is "in domain" if any non-silent POLE variant has residue 268-471 (proteinPosStart, else first integer in the protein change; 0 unparsed). 28 POLE-mutant patients in the cohort (the mutation table also contains patients outside the 423).
- In domain: 9 patients (2 MSI-H, 7 MSS). Out of domain: 19 (14 MSI-H, 5 MSS).
- MSS in-domain: median log1p TMB 8.54 vs 4.79 for MSS out-of-domain and 4.62 for the 348 MSS without POLE variants. Mean r3 score: 0.81 in-domain MSS, 0.45 out-of-domain MSS, 0.28 other MSS.
- Circularity: mut_POLE is a rung-3 feature. Re-scored without POLE/POLD1 the in-domain MSS mean is 0.85 (0.81 with), so the high score is not explained by the POLE feature itself; it follows the hypermutation/other-gene signal. These are the same patients with high TMB, so this is a hypermutation phenotype case, not evidence of a model that recognises POLE biology. n = 7 MSS in-domain; no inference.

## 4. Implicit-TMB wording (`implicit_tmb.csv`)
TMB (total mutation count) is a consequence of MSI/MMR deficiency, i.e. of the label, not an independent confounder. Adjusting the score for TMB therefore removes part of the true signal along with any TMB artefact. The residualised AUROC is a lower bound on the signal; it is NOT proof that the score is "mostly hypermutation", and linear residualisation (on log1p TMB) is not guaranteed to be conservative either, so these numbers are bounds, not an attribution.
Numbers (OOF score vs log1p TMB; Spearman over all patients / MSS only; AUROC raw -> residualised on TMB with 95% CI):
r3_lr 0.435 / 0.146; 0.931 -> 0.623 [0.519, 0.718]. r4_lr 0.512 / 0.262; 0.946 -> 0.814 [0.735, 0.885]. r4f_lr 0.516 / 0.250; 0.968 -> 0.887 [0.820, 0.946]. primary_strict 0.447 / 0.154; 0.945 -> 0.716 [0.637, 0.791]. r3 without MSI-prone genes 0.370 / 0.132; 0.844 -> 0.452. TMB alone: AUROC 0.964.
Conclusion to state: scores correlate moderately with TMB overall (0.37-0.52) and weakly within MSS (0.13-0.26); residualising leaves AUROC well above chance for rung 4 (0.81-0.89) and near chance for the 16-gene panel (0.45), but these are bounds, not an attribution (see above).

## 5. Per-site table (`per_site_auroc.csv`)
Columns n, n_pos, low_pos (n_pos < 3). AUROC is blank for flagged sites (and sites with n < 10) and they are excluded from every summary. 34 sites, 26 flagged, 8 summarised (`summary.json: per_site_summary`): r3_lr mean 0.942 (median 0.989, min 0.821); r4_lr mean 0.935; r6_lr mean 0.992; primary_strict mean 0.960; r3 minus MSI-prone genes 0.875. These are descriptive means over 8 sites with small positive counts; no per-site CI.

## Not verified
Panel and MSI-prone gene provenance (from memory); no independent cohort; single fold seed (0) for the split; intervals for rung 6 vs rung 3 conditional on one 3-repeat CV; Bonferroni-width intervals are conservative relative to Holm; AUPRC/sens90 CIs for new variants not computed.
