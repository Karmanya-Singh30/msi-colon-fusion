# Audit: Phase 7 deliverables (report/report.md, report/refs.md, report/numbers_index.csv, README.md)

Auditor: fresh context, 2026-12-05, git HEAD ef01c10 (working tree clean at start). Only this file was written. Nothing edited or committed. GPU jobs not run. Scratch scripts lived in the session scratchpad.

## Verdict: PASS (conditional on doc fixes F1-F5)

Every number I checked matches its results file. The caveats the brief asks about (null fusion, attention FAIL, proxy-bearing "strict", no external validation, post hoc ABMIL config, CPTAC not done) are present and not contradicted in the abstract, results or limitations. There is one factual overclaim (F1), one script in the Quickstart that will fail as written (F2), and three statements that went stale after commit ef01c10 or contradict the report (F3-F5). No code change is needed for the verdict.

## Test run (real output)

`.venv\Scripts\python.exe -m pytest tests -q` -> `179 passed, 55 warnings in 54.56s`. The warnings are sklearn FutureWarnings and one rare-site UserWarning. No failures. The report says "I did not re-run the test suite for this draft"; that is honest, and 179 passed is now on record.

## (1) Number verification

Method:
- Read the headline numbers by hand against the CSV/JSON files. These covered the abstract, every table in Results, the Explanations and Triage text, and the README headline table.
- Machine check: all 355 numeric rows of `numbers_index.csv` were looked up in their `source_file` (rounded to the stated decimals).
- Strict key-level check: all 61 rows of `phase5_fusion/models.csv` and `comparisons.csv` were resolved by model and column. 61 of 61 match, 0 bad.
- Counting the stated CIs, I compared well over 40 point values plus every CI in the report, so the sample is more than the 40 requested.

Matched (point and both CI ends unless noted):
- **Fusion table:** AUROC, AUPRC and sens@90 for all 7 models, from `models.csv`.
- **Paired differences:** all 5 rows, from `comparisons.csv`.
- **Stack weights:** 1.325 and 0.240, positive in 15 of 15 folds, from `stack_coef_summary.csv`.
- **Image:**
  - Dummy 0.500, ABMIL first config 0.630 [0.547, 0.709], nested 0.706 [0.629, 0.778], declared 0.680 [0.600, 0.758].
  - Tile-mean 0.800, resize 0.803, Phikon 0.886 and the Phikon gain +0.086 [0.038, 0.135].
  - ABMIL minus tile-mean -0.120 [-0.185, -0.057] and nested -0.094 [-0.153, -0.035].
  - 5-seed ABMIL mean 0.699, sd 0.015, range 0.682 to 0.718, seed 0 = 0.687.
  - Tile-mean 5-seed mean 0.793, sd 0.008.
  - Leave-site-out 0.606 [0.525, 0.690] and 0.714 [0.640, 0.787].
  - Short bags (24 padded, 399 kept, 62 positives): 0.687, 0.808, 0.929, 0.927.
- **Ladder:** rungs 1 to 6, primary strict, 3b = 0.844 [0.775, 0.900], and the boosting 0.950 to 0.754.
- **Rung 6 vs rung 3:** logistic +0.042 [0.007, 0.086], Bonferroni [-0.002, 0.106], Holm p 0.039, enet +0.016, boosting +0.018, vs primary strict +0.028 [-0.003, 0.072].
- **Proxy checks:** -0.087 [-0.160, -0.021], no-POLE +0.012 [-0.005, 0.033], rung 4 ablation unchanged at 0.946.
- **TMB and POLE:**
  - TMB 0.964, Spearman 0.435 / 0.146 and 0.512 / 0.262, residualised 0.623 [0.519, 0.718] and 0.814 [0.735, 0.885].
  - The POLE case counts (28 patients; 9 in domain, 2 MSI-H and 7 MSS) and means 0.81, 0.85, 0.45 were recomputed from `pole_case.csv` and reproduce.
- **Per-site:** the 8 sites with at least 3 positives; ABMIL range 0.494 to 0.846; genomics mean 0.942, min 0.821.
- **Explanations:**
  - Faithfulness k = 2, 4, 8 for attention and signed IG, plus ABMIL 0.680 to 0.771 after top-2 deletion.
  - Randomisation: attention 0.296 at full randomisation, IG 0.045, gradient 0.21 at level 1.
  - Immune link: all 4 genes with CIs.
  - Feature removal: +0.016 [-0.022, 0.060].
- **Triage:** all cells at 0, 0.2 and 0.5 referral, including remaining n (MSI-H) of 423 (63), 338 (46) and 211 (27).
- **Data and labels:** 423 patients, 63 MSI-H, 281 (42) and 142 (21), 40.9 and 232.8 mean tiles, bag-size correlations 0.470, 0.728, 0.038, 0.042, kappa 0.901, recall 0.968, precision 0.870, test precision 0.800, MSIsensor kappa 0.933, and 11 disagreements.

Findings (no numeric mismatch found):
- **N1 (data-source nit).** `data_u3_u4.md` says 36 patients have any POLE mutation. The report says 28 carry POLE variants. The 28 reproduce under the non-silent rule in `phase4b`, so the report is right, but the 28-vs-36 gap is not explained. Add "non-silent" to the sentence.
- **N2 (index is not machine-checkable).** `source_key` is free text (for example `gen auroc (point)`, `Extra (mine, not in the repo)`), not a column/row address, so the traceability claim holds only by manual lookup. It also contains junk rows that should be deleted:
  - row `4.0`: "task brief";
  - row `5`: "audit_phase4_5 file name identifier ... (not yet existing)";
  - row `95`: "confidence level";
  - row `50`: "ResNet-50 name";
  - row `12`: "characters in barcode".
  - Four rows (`2.15.0`, `0.29.2`, `2.14.1`, rung labels `3b`/`4b`) are non-numeric. The torch-pin rows are stale (see F5).
- **N3 (unverified numbers cited).** The index cites 0.809 [0.741, 0.873] from `audit_phase3_r2.md` ("mine, not in the repo"), and the report labels it "an auditor's own run, which I have not reproduced". That is honest.

## (2) Claim strength vs evidence

Held up:
- Fusion null is stated as null, with "absence of evidence for a gain" wording.
- The +0.248 primary result is called uninformative.
- Attention FAIL appears in the abstract, results, limitations and README.
- Signed IG/gradient passes are not substituted, and "near tautological" is stated.
- "Strict" is carried as "(no direct label-defining features; still proxy-bearing)" in the abstract, ladder, README and limitations.
- No external validation and TCGA-only appear in the abstract, limitations and README.
- ABMIL config is disclosed as post hoc, with the 0.630 / 0.706 / 0.680 / 0.699 sequence and "optimistic by selection".
- Phikon TCGA pre-training caveat is present.
- Multiplicity gaps are listed, and per-site, triage and immune results are hedged.

Overclaims and gaps (ranked):
- **C1 (factual error, fix).** The report states "TMB alone has an AUROC of 0.964, higher than any strict model." The results file `phase4b/ladder_all.csv` has `r4f_lr` = 0.968 [0.918, 0.999], and `phase4b/README.md` line 31 calls it "rung 4 strict-consistent, ANOVA-F top-200". That model is a strict-labelled variant that beats TMB alone. The statement holds only for the models in the report's ladder table. It also hides that a post hoc rung 4 variant exceeds TMB alone and approaches the forbidden control (0.973). Reword to "higher than every strict model in the ladder table; the post hoc ANOVA-F rung 4 variant scores 0.968 and is not tabulated here", or add the row.
- **C2 (inference without a control).** "Strict is not proxy-free" rests on removing 24 of the 40 panel genes (0.931 to 0.844). Removing any 24 of 40 informative driver indicators lowers AUROC. No random-24 removal control exists (`proxy_sensitivity.csv` has none; the only random control is `drop_random5` for 5 features). The gene list is from memory, as disclosed. The report presents this as proxy evidence in the abstract ("so the strict numbers still carry hypermutation and MSI proxy signal"). The direction is plausible and TMB correlation supports it, but the specific ablation is a weaker test than the text implies. Fix: add one sentence saying no random-24 control was run (doc-only), or run one (small CPU code, strongest option).
- **C3 (abstract wording).** "does not generalise across tissue source sites" is stronger than the evidence. Leave-site-out is 0.606 [0.525, 0.690] vs 0.680 [0.600, 0.758]; the CIs overlap, there is no paired test, and the folds differ (5-fold single repeat vs 5x3). A weaker version is supported: "point estimates fall and the lower bound approaches chance". The body text ("near chance at the lower bound") is fine; only the abstract needs softening.
- **C4 (minor).** The abstract's tile-level 0.901 vs 0.718 is single-seed with no paired CI. The figure caption says so; the abstract does not.
- **C5 (minor).** "Pre-registered" is used for PLAN.md. The plan's own disclosure admits the ABMIL config, k values and some rules were fixed later. The report mostly qualifies this. I did not check commit timestamps of PLAN.md against results.

## (3) README quickstart

All 14 listed script names exist under `scripts/`. `extract_features.py` accepts `--encoder {resnet50,phikon}` and `--crop {center,resize}`. `run_image_baseline.py` has `--nested`. `pytest` works as written because `pytest.ini` sets `pythonpath = src`. The "run_* scripts need PYTHONPATH=src" statement is correct for most scripts (verified: the `run_*` scripts have no `sys.path` insert; `msi` is not installed in `.venv`, `import msi` raises ModuleNotFoundError).
- **Q1 (bug, will fail).** `python scripts/run_phase2_doc_fixes.py` is listed WITHOUT `PYTHONPATH=src`. The script imports `msi.eval.*`, has no `sys.path` insert, and `msi` is not installed, so it raises ModuleNotFoundError. I did not execute it (it overwrites `reports/phase3/short_bag_sensitivity.json`); this is from code and an `import msi` check. Fix: prefix `PYTHONPATH=src`.
- **Q2.** `README` says `requirements.lock.txt` pins `torch==2.15.0` / `torchvision==0.29.2`. Commit ef01c10 (after the Phase 7 commit) changed the lockfile to `torch==2.14.1+cu126` / `torchvision==0.29.1+cu126`. The README CUDA note and the report's Reproducibility section ("pins a torch version that differs") are now stale, and the index rows 2.15.0 / 0.29.2 are wrong.
- **Q3.** `report/figures/ladder.png` and `reports/figures/ladder.png` are untracked (`.gitignore` has `*.png`; `git ls-files` lists only `ladder_table.csv`). The report embeds `figures/ladder.png`, so the figure is missing on a fresh clone. The quickstart regenerates it via `make_ladder_figure.py`, which needs only matplotlib/pandas. Same for the phase6 gallery PNGs cited. Fix: `git add -f` the final figures, or note it.
- `bash scripts/download_tables.sh` exists, is correctly described as written after the fact and not re-run.

## (4) refs.md flagging

Honest. The header says all bibliographic details are from memory and unchecked. Kather and IDaRS values are explicitly "unverified". Phikon licence "terms not read" matches the report. The report text also calls the 0.77 and 0.90 values unchecked. I recognise the entries (Kather Nat Med 2019, Ilse ICML 2018, Filiot medRxiv, Sundararajan ICML 2017, Adebayo NeurIPS 2018, Macenko ISBI 2009) and found no wrong venue, but I did not verify them against publishers either. Gaps (doc-only, minor):
- SHAP is used in the genomics explanation with no reference.
- MANTIS and MSIsensor are used with no reference (the report does flag the 0.4 threshold as unverified).
- The Zenodo 3832231 dataset creators are not credited by name.
- IDaRS is cited by its acronym only (the Bilal et al. paper title is not given).

## (5) CPTAC

Not claimed anywhere. The report mentions CPTAC only to say it was not done (abstract, Limitations: "CPTAC external validation was not done"). The README states it in bold in the first paragraph. PASS.

## (6) Audits stated vs `reports/audit_*.md`

Accurate:
- Phase 1 r2: "50 of 70 valid mutants killed" matches (72 generated, 2 invalid, 50 killed, 20 survived).
- Guard false positive (~290 hyphenated symbols; ID2) matches `data_u3_u4.md` and `audit_phase3_r2.md`.
- Numbers repeated from audits (0.809; tile-mean 0.793 mean; short-bag) are consistent.

Inaccurate or stale:
- **A1 (README contradicts report).** README Limitations ends: "the audit of the fusion and explanation phases was still pending when this was written." `reports/audit_phase4_5.md` exists (Phase 4 PASS conditional, Phase 5 PASS), and the report itself says it passed. Delete the clause.
- **A2 (stale after ef01c10).** The report says "two of its three suggested regression tests were added (a mutant that fits the scaler on train plus test logits is not covered by a test)." `tests/fusion/test_nested.py` now has `test_stacker_scaler_uses_inner_logits_only`, so all three are in. I did not re-run the audit's mutant M5 against it, so "now covered" is unverified; state "three added; mutant not re-run".
- **A3 (imprecise).** "The audit of the fusion and explanation phases passed conditionally": Phase 4 (fusion) was PASS conditional on F1; Phase 5 (explanations) was an unconditional PASS with nits. Say so.
- **A4 (omission).** The report never states the audit outcomes for Phases 2/3. The record is: Phase 2 FAIL (r1), FAIL (r2), PASS (r3); Phase 3 FAIL (r1), FAIL (r2), PASS (r3); Phase 1 r2 PASS conditional. A reader of "Limitations" sees only the Phase 1 and 4/5 audits and no failed gates. Add one line giving the audit rounds and the fact that the earlier gates failed on reporting, not numbers.
- The report says "its doc fixes are applied". I checked F1 (fusion README results paragraph present: +0.248, null, stack weights), F5 (k/all-k wording present) and F6 (immune link). I did not check F3 or F4 line by line.

## Ranked fixes

Doc-only (all five needed for an unconditional PASS):
1. **F1** Correct the "TMB higher than any strict model" sentence (C1): `r4f_lr` = 0.968 in `phase4b/ladder_all.csv`.
2. **F2** README Quickstart: prefix `PYTHONPATH=src` on `run_phase2_doc_fixes.py` (Q1).
3. **F3** README Limitations: delete "audit ... still pending" (A1). Report: change "two of three" to three tests added and the scaler mutant not re-run (A2); distinguish Phase 4 conditional vs Phase 5 PASS (A3); add one line on Phase 2/3 audit rounds including the earlier FAILs (A4).
4. **F4** Update torch pin text in README CUDA note and report Reproducibility to the current lockfile (2.14.1+cu126, 0.29.1+cu126). Fix or drop the stale numbers_index rows (Q2). Remove junk rows (N2).
5. **F5** Soften abstract "does not generalise" (C3). Add "single seed" in the abstract for 0.901 vs 0.718 (C4). Add "no random-24 removal control" next to the 24-gene result (C2). State "non-silent" for the 28 POLE patients (N1).

Doc/repo hygiene (should do):
6. Track the final figures (`git add -f report/figures/ladder.png`) or state they are regenerated by `make_ladder_figure.py` (Q3). Add SHAP/MANTIS/MSIsensor refs.
7. Make the index machine-checkable (file, column, row key columns) so the "every number traces" claim does not rest on free text (N2).

Code (optional):
8. Run a random-24-of-40 gene removal control, repeated over a few draws, on the same folds. It is CPU only and would turn C2 from an argued point into a measured one.

## Not checked
- I did not verify the Zenodo, cBioPortal or Hugging Face facts, the publisher details in `refs.md`, the Kather/IDaRS AUROC values, or the MSI-prone gene list (from memory, per the report).
- I did not re-run any GPU or full pipeline script, and did not run `run_phase2_doc_fixes.py`.
- I recomputed numbers from the committed result files, not from raw data or features, so I cannot say the files reproduce from scratch. The prior audits did reproduce several (bit-identical OOFs and bootstrap CIs).
- I did not check the commit timestamps behind "pre-registered", or `tile_map.png` and the gallery images.

## Resolution (orchestrator, 2026-12-05)
Fixes 1-4 applied in report.md/README.md (TMB sentence with the r4f_lr 0.968 variant, PYTHONPATH on run_phase2_doc_fixes, audit statements, torch pins, junk index rows removed, figures force-added past the *.png ignore). Fix 5: abstract softened, single-seed noted, POLE count clarified; random-24 control run separately (see reports/phase4b/random24_control.md when present). Index remains free-text keyed (not machine-checkable); noted as a limitation.
