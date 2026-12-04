# Independent audit round 2: Phase 3 (genomics + leakage ladder)

Auditor: fresh context, 2026-12-05. Read audit_phase2_3.md (Phase 3 part), PLAN.md (Genomic branch, Phase 3 checklist), reports/phase4b/README.md, run_genomics_fix.py, analysis.py, models.py, panel.py, data.py, make_ladder_figure.py. No source/test edited, nothing committed. Scratch scripts in the session scratchpad. Interpreter `.venv\Scripts\python.exe`, `PYTHONPATH=src`.

## Overall: Phase 3 gate FAIL (narrow; doc/figure fixes only, no model rework)

The numbers reproduce exactly and the substantive audit-1 fixes were done honestly in `phase4b/README.md`. The gate still fails because (a) `.planning/STATUS.md` still states the unsupported "mostly hypermutation signal" and the bare +0.007 pass with no caveat, (b) the ladder figure/table cite the original rung 4 and unqualified "strict" labels, contradicting the README's own instruction, and (c) proxy disclosure is incomplete (see item 2).

## Re-runs from scratch (same folds: `repeated_cv(pat,5,3,0,site='tss')`, 423 patients, 63 MSI-H)

| model | my AUROC [95% CI] | ladder.csv |
|---|---|---|
| r3_lr | 0.9307 [0.884, 0.969] | 0.9307, identical |
| r4_lr (var top-500) | 0.9461 [0.890, 0.989] | 0.9461, identical |
| r6_lr | 0.9729 [0.942, 0.992] | 0.9729, identical |
| r6 - r3 (LR) | +0.0422 [0.0070, 0.0859], p(<=0)=0.0065 | matches rung6_vs_rung3.csv |

Extra (mine, not in the repo): 13-gene panel = r3 minus the 24 MSI-prone genes minus PTEN, PIK3R1, NF1: 0.809 [0.741, 0.873], paired diff vs r3 -0.122 [-0.191, -0.052]. Rung 4 (strict-consistent) minus sex-linked genes (XIST, Y genes; 18 removed): 0.9457; also minus LY6G6D, RNF43, AXIN2, LRRFIP2, MSH4, TGFBR2, ACVR2A: 0.9487. XIST alone AUROC 0.43. So sex genes and the named marker genes are not load-bearing for rung 4.

## Checklist verdicts

| # | Item | Verdict | Evidence |
|---|---|---|---|
| 1 | Feature lists per rung to file + test | PASS (caveat) | Files exist for r3-6 and the three ablations; forbidden guard asserted in the script. Caveat unchanged: files are written by the same script that runs the models. Test still asserts `MSH3_expr in F[4]` (see item 9). |
| 2 | Proxies the guard cannot see (disclosed under "strict" wording) | PARTIAL | README concedes rung 3 is "not a proxy-free number" (-0.087 LR / -0.196 HGB without 24 MSI-prone genes; I reproduce 0.844 from the CSV) and rung 4 is "an MSI transcriptome classifier"; EPM2AIP1 and MSH3/MLH3/PMS1/MBD4/EXO1 disclosed. Not disclosed: (i) the 16 "canonical" genes still carry MSI proxies. PTEN and PIK3R1 are repeat-tract frameshift targets, NF1 and FBXW7 are hit by passengers in hypermutated tumours; dropping PTEN/PIK3R1/NF1 as well gives 0.809, so even 0.844 is not a floor. (ii) rung 4 top-F genes: MLH1 is excluded, but EPM2AIP1 (#2), RNF43 (#3), LY6G6D (#6), AXIN2 (#11), MSH4 (#17) remain in the strict-consistent list (only EPM2AIP1 was dropped); LRRFIP2 (MLH1 neighbour) also stays; immune genes (GZMA, CXCL13, IDO1, CD274, GNLY, KIR2DL4) are consequences of MSI; top-variance genes include sex-linked and goblet/right-colon genes (XIST, RPS4Y1, REG4, MUC2, CLCA1), which are demographic/site proxies for MSI-H. I tested sex and marker genes: not load-bearing. The point is disclosure, not effect size. The figure and table, PLAN and STATUS still say "strict" with no qualifier. |
| 3 | Selection/scaling inside folds (code) | PASS | `models.py`: `ColumnTransformer` -> median imputer -> `SelectKBest` (variance or ANOVA F) -> `StandardScaler` -> `LogisticRegressionCV` (inner `_cv`) are all in one `Pipeline`, cloned and fit on `X.loc[tr]` per fold (`run_genomics_fix.py:55-57`). `InnerSelect` uses `cross_val_predict` on training rows only. HGB early stopping is internal to the training fold. No selection, scaling or imputation outside folds in `analysis.py` (helpers only operate on post-hoc lists; those lists are label-informed and are disclosed as post hoc). `max_abs_auroc_diff_vs_phase4 = 0.0` confirmed by my re-run. |
| 4 | Rung 6 vs rung 3, lower bound > 0 | PASS (literal), fragile, honestly written | LR lower bound 0.007 > 0 meets the plan wording. README states: passes on the unadjusted interval only; Bonferroni-width bound -0.002; Holm p 0.039 is the sole adjusted p < 0.05; enet/hgb and all `primary_strict` comparisons do not pass (checked against CSV, including Holm values). It does not oversell and calls the other families "informational". The 6-comparison family was defined after the audit; README says so. |
| 5 | Implicit-TMB reported, wording | PARTIAL | README sec. 4 is correct in spirit: TMB is a consequence of the label, adjustment is conservative, "cannot support 'mostly hypermutation signal'". Numbers match `implicit_tmb.csv`. Remaining: `.planning/STATUS.md:35` still says "TMB-residualised strict AUROC falls to 0.62-0.81 (mostly hypermutation signal)", the exact claim audit 1 asked to remove, and gives r6 vs r3 +0.042 [+0.007, +0.086] with no multiplicity caveat. STATUS never references phase4b. Also README's phrase "upper bound on the amount of adjustment" is confusing, and linear residualisation on log1p TMB is not guaranteed conservative (non-linear TMB dependence survives); say "lower bound under linear adjustment, not an attribution". |
| 6 | POLE domain-filter claim | PASS | I recomputed from `mutations_api.json` (non-silent, residue = `proteinPosStart`, else first integer; 0 unparsed; 268-471): 28 mutant patients in the 423; in-domain 9 (2 MSI-H, 7 MSS), out-of-domain 19 (14 MSI-H, 5 MSS). Matches README/summary.json. The 7 in-domain MSS are V411L (x3), P286R, A456P, S459F, P436R, A426V. Two in-domain MSI-H are truncating frameshifts (K325fs, E396fs) counted as "in domain" by residue, a minor wording point. README says descriptive, hypermutation phenotype, n=7, no inference, circularity handled (0.81 vs 0.85 without POLE/POLD1). |
| 7 | Same folds as image models | PASS | Re-run reproduces phase4 AUROCs bit-for-bit via the same `repeated_cv` call. |
| 8 | Guard false positives (ID2) | PASS (minor) | `leakage.py:16` lists ID2 as an MMR signature token, so `ID2_expr` is flagged; README mentions it only in the final "Not verified" line, not in a findings section. Harmless (ID2 is a real gene, rank 19294 by F). |
| 9 | Rung-4 consistency (audit-1 fix 5) | PARTIAL | README: "the strict-consistent version is the one to cite as rung 4; both are reported". But `ladder.png`, `ladder_table.csv`, `rung_features`, PLAN and the test `MSH3_expr in F[4]` all still use the original rung 4. AUROCs are identical (0.946/0.968), so this is a labelling contradiction, not a numeric one. |
| 10 | Per-site min-positives rule | PASS | `site_table(min_pos=3, min_n=10)`: 34 sites, 26 flagged, 8 summarised. I checked `per_site_auroc.csv` for r3_lr: every site with n_pos>=3 has an AUROC and none with n_pos<3 does (F4 with exactly 3 positives is kept; audit 1 suggested 4 as an example). Means are labelled descriptive; no per-site CI. Old `reports/phase4/per_site_auroc.csv` and `pole_case.csv` (no filter) still exist and could be cited by mistake. |
| 11 | Ladder figure with every rung's CI | PASS (checklist), caveats | Viewed `ladder.png`. 7 rows (rungs 1-6 + primary strict), each with CI; values match `ladder_table.csv`, which matches `phase4/ladder.csv` (rungs 3-6, primary) and `phase3/image_extras.json` (rungs 1-2: 0.901 [0.852, 0.946], 0.718 [0.646, 0.786]). Caveats: no TMB-alone reference (0.964), no proxy-ablated points (0.844, 0.809), no "strict is proxy-bearing" annotation, title "how much of the score is leakage or proxy" overclaims for rungs 3-6, rungs 1-2 are single-seed tile-logistic (not the 0.80 tile-mean or ABMIL), different modality from rungs 3-6. |
| 12 | README claims vs numbers | PASS | Spot-checked all table cells in sections 1, 2 and 4, per-site counts, POLE counts: all agree with the CSVs/JSON. |

## Ranked required fixes (all small)

1. `.planning/STATUS.md:35`: delete "mostly hypermutation signal"; add the multiplicity caveat for r6 vs r3 (+0.007 unadjusted only) and a pointer to `reports/phase4b/README.md`.
2. Figure/table: add TMB-alone (0.964) line and the 16-gene (0.844) and strict-consistent rung 4 points; relabel rungs 3/4 "no name-level label features; proxies remain"; retitle; state that rungs 1-2 are single-seed tile logistic and not comparable to the 0.80/ABMIL models.
3. Resolve rung 4: either make `rung_features(4)` strict-consistent (and fix the `MSH3_expr in F[4]` test and PLAN) or change the README sentence to "both reported, original used in the ladder".
4. README sec. 2: disclose the residual proxies listed in item 2 (PTEN/PIK3R1/NF1/FBXW7 in the 16 genes with the 0.809 result; RNF43/LY6G6D/AXIN2/LRRFIP2/MSH4, immune, sex/goblet genes in rung 4), noting sex and marker genes are not load-bearing.
5. Reword the TMB bound as in item 5; move ID2 to a visible line; mark `reports/phase4/per_site_auroc.csv` and `pole_case.csv` as superseded.

## Not checked

Did not mutation-test the selection tests. Did not re-run the full 15-model ladder (HGB/enet) or the POLE case-study means; only LR rungs 3/4/6, two ablations of my own, and the POLE counts. Panel and MSI-prone gene provenance is unverifiable (from memory). Gene-level proxy biology is my own knowledge, not checked against literature in this session.
