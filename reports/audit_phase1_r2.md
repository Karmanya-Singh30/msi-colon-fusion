# Phase 1 independent audit, round 2 (fresh auditor)

Target: git HEAD 46326f2 (eval code and scripts identical to 135da5f; HEAD only adds the manifest commit; working tree clean). No source or test edited, nothing committed. Scripts and mutants lived in the session scratchpad and the system temp directory.
`python -m pytest tests/eval -q` gives **139 passed** (42 s). Real-data correctness of the cBioPortal tables and the GPU gate were not audited.

## Overall Phase 1 gate: **PASS (conditional)**

All 9 required fixes from audit 1 are fixed in behaviour. I found no blocker. The remaining problems are warnings, and the two most important (W1, W2) must be closed before Phase 2 or 3 consumes the cohort. Every verdict below comes from re-running attacks, not from reading the new tests.

| # | Audit-1 fix | Verdict | Evidence |
|---|---|---|---|
| 1 | Baseline leakage tests | PASS | Mutants `.fit(X, y)`, `.fit(X[te], y[te])`, no scaler, fit-on-train-prevalence-for-dummy and a test-row-for-train swap were all KILLED. |
| 2 | One id normaliser everywhere | PASS in behaviour, PARTIAL in test coverage | See "Id attacks" below. |
| 3 | Repeats differ, seed matters, tested once | PASS | Mutants "same split every repeat", "seed 0 only", `[0, r]` and `inner_oof_split` seed ignored were all KILLED. The shipped CSV has 3 different repeats (fold-0 test sets differ). |
| 4 | `inner_oof_split` and `leave_site_out` validation | PASS | 3 positives with 5 folds raises, and duplicate ids and NaN labels raise. Not done: inner site stratification (optional) and a format check on the TSS. |
| 5 | Dummy baseline | PASS | AUROC is exactly 0.5 for 5 seeds on 255 patients / 63 positives. The score is a single constant, so the CI is the degenerate [0.5, 0.5]. `kind="tilemeen"` and `"Dummy"` raise. Tilemean on noise gives 0.47. With signal it gives 0.97. |
| 6 | forbidden_features | PARTIAL | 21 of 24 old leaks are fixed. See below. |
| 7 | Metrics validation | PASS | One-class `auroc` and `auprc` raise, `spec=1.5` raises, and labels other than 0/1 raise. |
| 8 | CI-level and one-class-skip tests | PASS | Mutants that change the CI level to 90% and that remove the one-class skip were both KILLED. |
| 9 | Phase 1 outputs | PASS with warnings | See "Outputs" below. |

## (1) Id-variant attacks
I appended 10 variant copies of real ids to a 120-patient cohort. For each variant I ran `repeated_cv`, `leave_site_out`, `inner_oof_split` and `run_baseline(tilemean)`. I also ran `assert_no_patient_overlap` on a hand-built table with the patient in train as the clean id and in test as the variant, and `assert_no_tile_leakage` on the same pair.
- Variants tried: leading and trailing space, underscore, BOM, lower case, full-width, zero-width space, NBSP, tab and a `-01A-01D` suffix.
- Every entry point **rejects or flags every one of these**. In audit 1, 6 of 15 folds were split wrongly. That no longer happens.
- Not normalised: en-dash instead of hyphen, `.` instead of `-`, and a Cyrillic homoglyph (`A` swapped for U+0410). `repeated_cv`, `inner_oof_split`, `run_baseline` and `assert_no_tile_leakage` accept these as separate patients. `leave_site_out` and `assert_no_patient_overlap` raise on them.
- `repeated_cv` has no TCGA format check. `None` becomes the patient `"NONE"` and `"X0"` is accepted. Two `None`s do raise as duplicates.
- Audit 1 recommended a regex on the id. It was not implemented. WARNING.

## (2) Mutation testing
72 mutants across ids, splits, groups, baselines, bootstrap, leakage and metrics. Two did not match the source text (a harness problem), so 70 were valid. **50 killed, 20 survived** (71%).

Survivors that matter, all with 139 tests still passing:
- `ids.py`: removing NFKC survived. Full-width ids are untested. The attack above shows the real code handles them.
- `groups.py`: `leave_site_out` and `inner_oof_split` using `astype(str)` instead of `normalise_series` survived. The unique-id check in `leave_site_out` was removed and survived. The single-class train-fold check was weakened and survived.
- `baselines.py`: `run_baseline` without id normalisation survived. `seed` replaced by 0 survived. `site=None` survived. `reset_index` removed survived.
- `leakage.py`: `assert_no_patient_overlap` without `normalise_series` survived. Removing the check for patients outside the expected cohort survived.
- `splits.py`: removing the "different repeat counts" check survived. The site-stratum fallback threshold survived.
- `bootstrap.py`: dropping the negative-class `<10` guard, dropping the `0.9*n_boot` guard and resampling `len(y)-1` patients all survived.
- `metrics.py`: `spec <= 2` survived, so the upper bound on `spec` is untested.
- About 3 survivors are equivalent or harmless: the first duplicate check is duplicated by the second, `C=1` vs `C=0.1`, and `BRAFV600E` is also covered by `V600E`.

The headline anti-leakage properties (train-only fit, repeats differ, tested once, case guard, CI level, one-class skip, paired-bootstrap pairing) are now killed. What remains is test debt around normalisation in the downstream entry points.

## (3) forbidden_features
- Audit-1 24 names: **3 still leak**: `n_somatic_variants`, `c.1799T>A` and `neoantigens`. The last is arguable.
- My 95 new adversarial names: **39 leak**. Plausible real leakage proxies among them: `mut_per_Mb`, `mutations_per_megabase`, `muts_per_mb`, `mutational_load`, `tumour_mutational_burden` (British spelling), `TMBhigh`, `snv_rate`, `tot_mut`, `total_variants`, `variants_total`, `variant_burden`, `mutation_density`, `nonsyn_count`, `somatic_count`, `num_somatic`, `frameshift_mutations`, `n_frameshift`, `MMRd`, `MSH-2`, `M-L-H-1`, `signature_6`, `SBS_6`, `SBS-15`, `ID_2`, `COSMIC_signature_6`, `IHC_loss`, `EPCAM_deletion`, `POLE_exonuclease`, `POLD1_mut`, `mutator_phenotype`, and the MSI-adjacent `MSS`, `mSINGS`, `MSIpred`, `lynch_syndrome`, `CIMP*`. Some of these are beyond the PLAN text. A Cyrillic-H `MLH1` also leaks.
- False positives: `NMUT1`, `HYPERMUT1` and `MANTISX` are flagged because the phrase test is a substring match on the squashed name.
- Real gene symbols from `D:\Data\msi-colon\tables\cbioportal` (`data_mrna_seq_v2_rsem.txt` and `data_cna.txt`, 26,690 unique symbols): **8 flagged**.
  - MLH1, MSH2, MSH6, PMS2 and BRAF are correctly flagged.
  - `ID2` and `ID2-AS1` are **false positives**. The names are meant to catch signature ID2, but these are real genes.
  - `CG030` is a **false positive** from the opaque-id regex `CG\d+`.
  - Not flagged, as intended: `IGHV1-2`, `KRTAP10-1`, `TMBIM1`, `PMS2P1`, `MLH1-AS1`, MSH3, POLE.
  - 13 rsem rows have no Hugo symbol and are only caught as opaque.
- It is still a deny-list. Rung-3 gene lists must be built from an allow-list or checked against the real column names.

## (4) Outputs in reports/phase1
- Recomputed tile counts from the zip member names: 423 patients, 51,918 tiles. Every `n_tiles` in `tile_counts.csv` matches. There are no zero-tile patients, no label-conflicted or split-conflicted patients, and no duplicate member names. Zip-derived labels and splits agree with `image_label` and `image_split`.
- Summary table and the 7-candidate retention table match my recomputation. The rule "largest N with at least 90% of train non-MSIH kept" gives N=24 (0.921). N=32 gives 0.874, so 24 is correct.
- Below N=24: 24 patients (19 train non-MSIH, 4 test non-MSIH, 1 train MSIH).
- Manifest: all 6 output hashes and the `patients.csv` hash match. I recomputed the SHA256 of both zips and both match. `manifest.json` records `git_head` 135da5f, not 46326f2, but `src` and `scripts` did not change in between.
- Rerunning `scripts/make_phase1_outputs.py` into a scratch directory reproduces all 6 outputs byte for byte.
- Both split files pass `assert_no_patient_overlap(expected_patients=<423 patients from the zips>)`. Repeated CV has 15 folds with sizes 84 or 85 and 12 or 13 positives. Leave-site-out has 5 folds, no TSS in both roles within a fold, and each test fold has both classes (positives 15, 13, 10, 7, 18).

Warnings on the below-N policy (resample with replacement up to 24):
- **W1: the policy is only documented, not implemented.** No code anywhere resamples, and `n_unique_tiles` is not a column (the doc claims it is "recorded"; `n_tiles` stands in). The promised sensitivity run excluding patients with fewer than N tiles does not exist. `bag_size_check` after subsampling to `min(n, N)` is tautological, as the README partly admits.
- **W2: bias from duplicates.** Raw bag size is a very strong label and split shortcut (corr 0.47 with label, 0.73 with split), and the cap at N does remove it. What is left is the number of unique tiles and the duplicate-tile signature. P(below 24 | non-MSIH) is 0.064 vs 0.016 for MSIH, and within the train split it is 7.9% vs 2.4%. The correlation of duplication with label is -0.074. The correlation of min(n,24) with label is 0.038. The effect is small: 20 train patients, and 4 test negatives carry duplicates. It is still a real shortcut for any model that sees tile-feature variance or attention entropy (a bag of 24 copies of 1 tile has zero variance, and a mean pool of it equals the single tile). For tile-mean baselines it does nothing. For MIL, it could slightly inflate test AUROC through the 4 test negatives. The fix is to record the number of unique tiles per bag, mask duplicates in attention models, and report the primary endpoint with and without those 24 patients.
- `run_baseline` stratifies by a column named `site`. The script's cohort column is `tss`, so a real-cohort baseline call would silently drop site stratification unless the caller renames it.

## Ranked required fixes (none block the Phase 1 gate; do before Phase 2/3 use)
1. Implement and test the resample-to-N bag builder with a recorded `n_unique_tiles`, and plan the sensitivity run excluding patients with fewer than N tiles (W1, W2).
2. Add tests that kill the surviving mutants: normalisation inside `leave_site_out`, `inner_oof_split`, `run_baseline` and `assert_no_patient_overlap`, NFKC and full-width ids, the outside-cohort check, `seed` in `run_baseline`, and the bootstrap guards.
3. Add a TCGA id format check (`^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$` after normalisation) and map the en-dash, homoglyph and `.` variants or reject them.
4. Close the forbidden-name gaps above (mutational load/burden spellings, per-Mb forms, variant-count forms, `MMRd`, hyphenated gene names, signature names). Stop flagging real genes `ID2`, `ID2-AS1` and `CG030`, or document that they are dropped on purpose.
5. Make `run_baseline` accept the cohort's `tss` column, or rename it in the script.

Not checked: the stability of the effect of duplicates on a real model (no features were available), U1 to U4 correctness, performance, anything in Phase 2 or later.
