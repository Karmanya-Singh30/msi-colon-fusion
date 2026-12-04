# Phase 1 independent audit (eval harness)

Scope: `src/msi/eval/*.py`, `tests/eval/*.py` at HEAD 5c7ca4c (eval code identical to 9cfad7e). No source edited, nothing committed.
`python -m pytest tests/eval -q` -> **89 passed** (36 s). All adversarial scripts and mutation runs were done in the scratchpad (`.../scratchpad/a.py, b.py, c.py, mut.py`, mutants in a copy under `scratchpad/mut`).

## Verdict per PLAN section 3 Phase 1 checklist (harness-related items)

| Item | Verdict | Evidence |
|---|---|---|
| No patient in two folds (automated) | **PARTIAL** | Works for clean 12-char upper-case ids. `repeated_cv` and `assert_no_patient_overlap` only truncate to 12 chars; no strip/upper/separator normalisation. `repeated_cv` accepts `" TCGA-AA-0001"`, `"TCGA_AA_0001"` and `"﻿TCGA-AA-0001"` alongside `"TCGA-AA-0001"` as distinct patients, and the same real patient lands on opposite sides in 6 of 15 folds; `assert_no_patient_overlap` then passes the table (c.py). It also passes a hand-built table where `TCGA-AA-0001` is train and `tcga-aa-0001` is test in the same fold. `assert_no_tile_leakage` returns None for `tcga-aa-0001` vs `TCGA-AA-0001` and for a leading-space variant (a.py). Caught correctly: case variants inside `repeated_cv` (explicit ValueError), trailing whitespace and `-01A-01` suffixes (both collapse to the same 12 chars, then duplicate guard raises), exact duplicates. Leakage.py:21-33 and splits.py:13-17. |
| Metrics unit-tested on synthetic data with known AUROC | **PASS (with caveats)** | auroc/auprc/sens_at_spec correct on ties (all-tied -> 0.5 / sens 0.0; straddling-tie threshold -> 0.0; exact 5% FPR boundary -> 1.0). NaN/inf raise. Mutations of sens max/min, `<=`, tolerance, `drop_intermediate` all killed. Caveats below (M1-M3). |
| Bootstrap CIs over patients; paired bootstrap | **PASS** | 21-positive simulation: `boot_ci` coverage 0.94 (nominal 0.95, 200 reps); paired null false-positive rate 0.025 (200 reps); <10 positives in a class raises; one-class resamples are skipped and a >10% skip raises; seed deterministic. Test gap: CI level mutant survives (T2). |
| Dummy and prevalence baselines run end to end | **PARTIAL** | Runs, and tilemean on noise gives 0.52, with signal 0.92. But dummy AUROC is **systematically below 0.5**: mean 0.472 (min 0.466, max 0.481) over 20 seeds on a 255-patient/63-positive synthetic cohort (a.py). Cause: the constant score is the *training* prevalence, which is lower in folds whose test set holds more positives, so the pooled score is anti-correlated with the label (baselines.py:30, metrics.py:33). The test only asserts `abs(a0-0.5)<0.05`, so it passes. Not an upward leak, but the "chance" baseline is not chance and its CI [0.40,0.56] is built on that bias. |
| Tile-mean avoids using test rows in fitting/scaling | **PASS in code, FAIL in tests** | `make_pipeline(StandardScaler(), LogisticRegression).fit(X[tr], y[tr])` (baselines.py:31-32) is correct: scaler inside the pipeline, fit on train rows only. But mutants `.fit(X, y)` (fit on all rows) and `.fit(X[te], y[te])` and "drop scaler" all **survive** with 89 passed. The test suite would not catch the leak it exists to prevent (T1). |
| Tiles per patient by class and split, zero-tile flagged | **PARTIAL** | `tile_count_report` exists and has one test. Tiles whose patient is not in `patients` are silently dropped (no orphan count), so a tile-table/patient-table mismatch is invisible. No fixed-N choice or real report in the repo (`reports/` holds only `data_u3_u4.md`); `tile_count_report` and `bag_size_check` are not called by any script. Item is not delivered as an output, only as a function. |
| Leakage assertions / forbidden-feature guard | **PARTIAL** | See section (e): 123 adversarial names, 24 leak through the guard (some arguable). |
| Manifest with hashes, label agreement, U1-U4 | **NOT AUDITED / not in eval scope**; `reports/data_u3_u4.md` exists, no manifest file or tile-count/N report found in `git ls-files`. Flag to orchestrator. |

## (a) Patient leakage attacks
- 12-char vs longer barcodes: `TCGA-AA-0001-01A-01` plus `TCGA-AA-0001` -> ValueError (good). Mixed-length ids from two modalities are therefore only safe if both are truncated before joining; `leave_site_out`, `inner_oof_split`, `run_baseline` all truncate.
- Case: `repeated_cv` raises (good), but the guard `assert_no_patient_overlap` and `assert_no_tile_leakage` do not normalise case, and the mutation removing the case guard in `repeated_cv` **survives** (no test).
- Whitespace/BOM/underscore: see table row 1. Fix: one `normalise_id()` (strip, upper, replace `_`->`-`, drop BOM, then [:12], validate regex `^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$`) applied in every entry point; fail loudly on no match.
- `inner_oof_split` and `leave_site_out` have no duplicate-id check after truncation (inner: `pd.concat([tr, tr.head(3).lower()])` gives 252 duplicated ids and the same patient in both inner train and test). `repeated_cv` has the check.
- Across repeats each patient is tested once per repeat (guard works). Mutant "tested-once check off" survives (redundant with the per-fold check; low risk).

## (b) Metric correctness (M = finding)
- M1 `auroc` on a single class returns **nan with a warning** instead of raising (`auroc([1,1,1],...) -> nan`); `auprc` with all-negative labels returns **0.0** silently; `sens_at_spec` one-class raises an unhelpful numpy "zero-size array" error. A downstream `np.nanmean` could hide an empty fold.
- M2 `sens_at_spec` has no validation of `spec`: `spec=-1` returns 1.0; `spec=1.5` raises an obscure numpy error.
- M3 Label coding is not enforced: labels `{1,2}` give AUROC 1.0 (2 treated positive) and string labels work; `{0,2}` in sens raises a pos_label error. Fine for 0/1 data, but no explicit 0/1 check in metrics.
- Bootstrap guard `y.sum() < 10` assumes 0/1 labels (`{0,2}` raises a misleading "fewer than 10" error). Bool labels, lists and non-default pandas indexes work. With 21 test positives the sens@95 CI is `[0.00, 0.62]` around 0.24 (a.py): valid but nearly uninformative; with the 63-positive pooled score it is acceptable. `p_le_0` is one-sided only; do not report it as a two-sided p-value.
- `paired_boot` cannot verify that `s1`/`s2` are in the same patient order; callers must pass aligned arrays (no id-keyed API).

## (c) groups.py (9cfad7e)
- `leave_site_out`: no site appears in both roles (0 across 5 folds), order-invariant, deterministic, case-insensitive site merging (`AA`/`aa`). Single-class test or train fold raises (good, tested). Weaknesses: (1) raises rather than degrading, with 1 site holding all positives or many small sites the real cohort may simply fail at folds=5, with no documented fallback (PLAN needs this result, "Required result, not optional"); (2) fold sizes unbalanced: 1 site of 100 + 4 sites of 5 gives test fold sizes 100/5/5/5/5; (3) NaN labels are not validated (returned a 400-row split); (4) `tss_of("TCGA-A-00001")` returns `"A-"` (no format check beyond prefix and length); (5) 8 AA-style sites are used in the tests, real TSS list not exercised.
- `inner_oof_split`: disjoint train/test per fold and each patient tested once (checked). **No input validation**: no uniqueness check, no NaN or 0/1 check, no min-positive check. With 3 positives and 5 folds two inner test folds contain **zero positives** (`[1,1,1,0,0]`) and with 1 or 0 positives it returns a split silently; a stacker fitted on that would fail or produce nan scores later. Not stratified by site (differs from outer). Mutation "seed ignored" **survives** (no test that seed changes the split or that it is reproducible).
- `per_group_auroc`: NaN for small/one-class groups (tested, good).

## (d) baselines.py
See table. Additional: `kind` not validated: `kind="tilemeen"` silently runs tilemean on X (printed 0.523, baselines.py:29-31 `else` branch) or, with X=None, raises only for exact "tilemean". Site-stratified vs not: mutation `site=None` survives. Patients and X alignment is by row position after `reset_index` (documented, unchecked). X with NaN raises (good).

## (e) forbidden_features coverage (b.py, 123 adversarial names, ascii-printed)
Leak through (not flagged), with my judgement:
- Clear misses vs PLAN ladder rung 3 exclusions: `MLH1PromoterMeth` (glued digit-camel, MLH1 promoter methylation), `dMMR`, `MMR_status`, `mismatch_repair_deficiency`, `mismatch repair`, `IHC_MMR` (MMR phenotype labels; PLAN lists MMR genes, these are the label itself), `silent_mutation_count`, `number_of_mutations`, `n_snv`, `n_somatic_variants`, `mut_rate` (total-mutation-count family; the bare-count rule is exact-match only, so anything with a prefix evades it), `InDel_rate` (PLAN: "indel counts"), `BRAFmut`, `V600E`, `c.1799T>A`.
- Unicode evasion: full-width `MLH1` (`ＭＬＨ１`), `MLH１`, zero-width-space `M​LH1` all pass.
- Arguable (beyond PLAN text, report as warnings): `SBS6/SBS15/SBS44/ID2` (mutational signatures of MMR deficiency), `neoantigen_load`, `neoantigens`.
- False positives (over-blocking, harmless but noisy): `num_mutated_genes`, `hypermutator`.
- Correctly handled: TMBIM1, PMS2P1, MLH1-AS1, MSH3, POLE, KRAS/TP53, prefix-glued `mutMLH1`/`hMLH1`, camelCase TMB, `MSI-H`, MANTIS, MSIsensor, opaque ids (Entrez, Ensembl, cg probes, returned as unmappable). Documented limit: opaque ids must be mapped to symbols first; `scripts/build_patient_table.py:96-97` does run the guard on the slim mutation gene list and patient columns.
- The guard is a deny-list; it cannot prove absence. PLAN also requires "feature lists per rung written to a file" (Phase 3), not yet applicable.

## (f) Weak tests: mutation results (44 mutants in a scratch copy; 30 killed, 14 survived)
Survivors that matter (all tests still `89 passed`):
- T1 (critical) `baselines.py`: fit on all rows, fit on test rows, no scaler, dummy prevalence computed from ALL labels, site stratification dropped. The baseline runner's anti-leakage property is untested.
- T2 `bootstrap.py`: `boot_ci` percentile levels changed to 90% CI; one-class-resample skip removed. CI width and the skip rule are untested.
- T3 `splits.py`: **same split in every repeat** (`SeedSequence([seed, 0])`), i.e. the 3 repeats collapse into one; site/label fallback removed; case-duplicate guard removed.
- T4 `leakage.py`: "each patient tested exactly once per repeat" check removed.
- T5 `groups.py`: `inner_oof_split` seed ignored.
- T6 `metrics.py`: prevalence_scores replaced by constant 0.5 (test cannot tell prevalence from constant).
Killed: sens/ties/tolerance, paired bootstrap pairing and p direction, 12-char truncation, shuffle, label stratification, overlap per fold, forbidden gene/token sets, LSO group logic, single-class guard, TSS slice, inner train-contains-test.

## Overall: **FAIL** (gate not met; fixable in about half a day)

Ranked required fixes
1. Add tests for `run_baseline` leakage (fit/scale on train rows only, e.g. a test where test-row features are shifted by 100 and train-only scaling must change the result, plus a spy on `fit` row count) and kill T1 mutants.
2. Add a single `normalise_patient_id()` (strip, upper, `_`->`-`, BOM, regex validate, [:12]) and apply it in `repeated_cv`, `leave_site_out`, `inner_oof_split`, `run_baseline`, `assert_no_patient_overlap`, `assert_no_tile_leakage`, `tile_count_report`; test with space/underscore/BOM/case variants.
3. Test that repeats differ and are seed-reproducible (T3 same-split-per-repeat mutant), that `inner_oof_split` seed matters, and that each patient is tested once per repeat.
4. Give `inner_oof_split` the same validation as `repeated_cv` (unique ids, 0/1 label, >= folds positives per class, optional site stratification); make `leave_site_out` validate NaN labels and tss format.
5. Fix the dummy baseline so it is true chance (constant score across all folds, e.g. global training-pooled prevalence applied identically, or just 0.5 per patient) and tighten the test to `abs(a-0.5) < 0.01` on a 63-positive cohort; validate `kind`.
6. Extend `forbidden_features`: `MMR`/`dMMR`/`mismatch repair`, `IHC`, `*_count`/`n_`/`num_`/`number_of` combined with mutation/snv/variant/indel, `mut_rate`, `InDel_rate`, `BRAFmut`, `V600E`, glued digit-camel (`MLH1Promoter...`), and NFKC-normalise + strip zero-width chars before matching. Add all 24 cases from `scratchpad/b.py` as regression tests.
7. Make `auroc`/`auprc` raise on one-class input; validate `spec` in (0,1) and labels in {0,1} in metrics.
8. Add CI-level test (`boot_ci` with alpha=0.1 narrower than 0.05) and one-class-skip test.
9. Produce and commit the actual Phase 1 outputs the checklist asks for: tiles-per-patient report, zero-tile list, chosen fixed N, patients per class, split files, manifest with hashes (none found in the repo; `tile_count_report`/`bag_size_check` are never called by a script). `leave_site_out` must be run on the real cohort and the fold-count/fallback decision documented before Phase 2 audit.

Not checked: real data (not read), U1-U4 correctness, download hashes, `scripts/*` behaviour beyond grep, performance/memory, GPU gate.
