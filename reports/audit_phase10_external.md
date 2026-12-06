# Audit: Phase 10 agent G (CPTAC-COAD external re-check)

**Verdict: PASS conditional.** The numbers, labels, cohort, leakage controls and multiplicity handling check out. Conditions are three wording fixes (F1, F2, F3). No number needs to change.

## Findings

1. **PASS (protocol before scoring; M1 applied once).** `PROTOCOL.md` (mtime 14:57) predates `scores.csv` (15:23). It names M1 as the only model for the claim rule, fixes the thresholds (0.5 and TCGA-OOF Youden), the bootstrap (2000, seed 0) and the claim rule. `phase10_external_run.py` scores once with no loop over alternatives. M1 reproduces `reports/phase6_external/scores.csv`: max abs diff 6.47e-08 (I recomputed this independently), labels identical for all 62 patients.
2. **PASS (M3-M5 trained on TCGA only; no CPTAC choice).** In `phase10_external_run.py` the `fn(tr, te, seed)` calls and `tilemean_base(...)(tr, te, 0)` fit on `tr` = the 423 TCGA patients with `yt` (TCGA labels). CPTAC labels `yc` are used only for metrics. `ABMIL_CFG` is the pre-existing TCGA config and is reused unchanged for Phikon. Youden thresholds come from `oof_scores_fusion.csv` (TCGA). The slide rule is Phase 6's `pick_slides` (prefer tumour-tagged, else untyped, never normal, smallest-series tie-break), and the manifest has 62 rows. `exclusions.csv` is header-only and consistent with the README and PROTOCOL: no technical exclusions, 62 patients, 14 MSI-H (12 tumour-tagged, 2 untyped), matching `audit_cohort_status.csv` (62 kept, 43 only_normal_slides, 5 no_label).
3. **PASS (no leakage).** CPTAC IDs (`01CO...`) and TCGA IDs (`TCGA-xx-xxxx`) are disjoint. Training IDs come from `patients.csv` and test IDs are prefixed `CPTAC-`.
4. **PASS (recomputed).** AUROC matches to 3 decimals for all models. My bootstrap CIs (4000 resamples, independent seed) are M1 0.515 [0.333, 0.700] (reported [0.332, 0.702]) and M5 0.784 [0.622, 0.915] (reported [0.628, 0.918]). M3 and M4 agree within 0.01. The 99% Bonferroni CIs match `auroc_99ci_bonferroni5.txt` (M1 0.264-0.748, M5 0.558-0.941, versus reported 0.265-0.753 and 0.579-0.946). The small differences are Monte Carlo noise from different seeds and resample counts. The M5 99% lower bound is at most about 0.58 either way, so the "only M5 stays above 0.5" statement holds.
5. **PASS (ceiling and labels).** `labels_mutation_phenotype.csv` has 105 labelled patients (24 MSI-H, 81 MSS). All 62 scored labels match it. It also matches Phase 6 labels for those 62 (the 105-patient Phase 6 comparison is the audit script's own claim, which I could not re-run offline). Cohort accounting 110 / 5 / 43 / 62 reconciles internally. cBioPortal `SPECIMEN_PRESERVATION` = "Frozen Tissue" is 104 values total and 56 among the 62 scored patients, which matches the README. The IDC side of the 43 normal-only count rests on `audit_dicom_specimen.csv` and `audit_cohort_status.csv`. I did not re-query IDC.
6. **PASS (multiplicity, validation language).** The README states 5 looks, gives 99% Bonferroni CIs, says M3-M5 were not pre-registered as claims, and says "nothing is claimed as generalisation". Frozen vs FFPE is stated as "unconfirmed" and "probably frozen". The claim that DICOM has no fixative or embedding code is supported by the audit CSV (62 rows).
7. **Tests.** `pytest tests/external2 -q` gives 4 passed.

## Wording fixes (conditions)

- **F1 (README does not say M3-M5 were chosen after M1 failed; requirement 7).** The PROTOCOL was written before scoring, but after the Phase 6 M1 result (0.515) was public. The README never says M3-M5 were designed in response. Add to the first paragraph, after "Secondary Phikon and ResNet-resize models score higher...": "M3-M5 were specified after the Phase 6 failure of M1 was known, as a search for an encoder that transfers; they are exploratory, not confirmatory, and their results are not validation."
- **F2 (unhedged frozen-section phrase in the headline).** "the frozen-section shift" in the first paragraph reads as established. Change to "the probable (unconfirmed) frozen-section shift".
- **F3 (soften Phikon caveat).** "Phikon was pre-trained on TCGA slides" implies an advantage on the TCGA side but is not itself checked in this repo. Change to "Phikon was reportedly pre-trained on TCGA slides (not verified here; it cannot contain CPTAC labels)". Also, "5 looks" counts M1/M2, which are Phase 6 repeats. Add "(3 of the 5 are new)" so the multiplicity burden is stated accurately.

## Minor observations (no action required)

- The README says the "primary" is "applied once". Strictly it is a second application of the Phase 6 recipe to the same data, reproduced to 6.5e-8, so the README's "not an independent replication" sentence already covers this. Keep it.
- The M5 point estimate (0.784) lies in the same band as TCGA performance, which makes the exploratory result tempting. The README correctly refuses to promote it.

## Could not check

- IDC series metadata (43 normal-only count, 68 patients without cBioPortal record) and DICOM tags, without network or new downloads.
- That Phase 6 `MSI_STATUS` labels equal `MUTATION_PHENOTYPE` for all 105 patients. I verified only the 62 scored patients.
- Phikon pre-training data provenance, and TCIA SVS versus IDC DICOM pixel equivalence.
- Re-execution of `phase10_external_run.py` and feature extraction (needs the GPU and the local feature caches); I verified outputs, not the full re-run.
- Slide montage content (the image was not visually reviewed).
