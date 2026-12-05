> **Audit corrections (read first).** See reports/audit_phase9_extgenomics.md. Where this README conflicts with the audit or with report/report.md, the report wording is correct (e.g. 31 patients with 2+ samples; fusion MSS under-coverage comes from fold-specific score scales; conformal sets carry no guarantee under cross-fitting; "no gain detected", not "no gain").

# Phase 9: external validation of the frozen rung 3 genomics panel

Cohort: cBioPortal `crc_msk_2017` (Yaeger et al., Cancer Cell 2018; MSK-IMPACT 341/410/468-gene panels; metastatic-enriched CRC). Details and terms: `cohort_note.md`.

## Method
- Model: the repo's rung 3 strict logistic (`msi.genomics.models.make(cols, "lr")`, 40 `mut_GENE` any-non-silent indicators from `msi.genomics.panel.PANEL`, median impute, standardise, `LogisticRegressionCV` L2, class-balanced), fit once on all 423 TCGA patients (63 MSI-H). Selected C = 0.001, the lowest value in the repo's grid (heavy shrinkage). Applied once to the external cohort; no external data used for any choice.
- Cohort handling: one sample per patient (prefer a sample with MSI_STATUS, then lowest ID). TCGA overlap removed by normalised patient ID: 0 of 1099 patients dropped (IDs are `P-xxxxxxx`). Mutations: all non-silent rows of the chosen sample (same `SILENT_LIKE` filter as TCGA; TERT promoter `5'Flank` rows therefore drop out).
- Labels: primary `MSI_STATUS` (MSI vs MSS, Inconclusive/missing dropped): 778 patients, 101 MSI-H (13.0%). Sensitivity `MSI_SCORE >= 10`: 1091 patients, 93 MSI-H (8.5%). The two agree in 98.2% of patients with both.
- Metrics: AUROC and AUPRC with 95% patient-bootstrap percentile CIs (`msi.eval.bootstrap.boot_ci`, 2000 resamples, seed 0). AUPRC chance level = prevalence.
- Gene coverage (`panel_coverage.csv`): ACVR2A, BMPR2, BCL9 are on no MSK-IMPACT panel used here; ELF3 on 0.8% of samples; TCF7L2, ZFHX3, POLD1 absent on IMPACT341 (205 patients, 19%). Variants: A = all 40 genes, unsequenced genes counted as unmutated (the frozen model unchanged); B = TCGA refit on the 33 genes present on every panel used (absent genes excluded). "No MSI-prone" = the repo's 24-gene list removed, TCGA refit on the 16 canonical genes (all on every panel, so A and B coincide).

## Results (external, n and MSI-H as shown)
| Variant | Label | n (MSI-H) | AUROC [95% CI] | AUPRC [95% CI] |
|---|---|---|---|---|
| A, 40 genes, zero-fill | MSI_STATUS | 778 (101), prev 0.130 | 0.964 [0.938, 0.984] | 0.807 [0.715, 0.903] |
| A, 40 genes, zero-fill | score >= 10 | 1091 (93), prev 0.085 | 0.979 [0.967, 0.989] | 0.738 [0.643, 0.851] |
| B, 33 genes, absent excluded | MSI_STATUS | 778 (101) | 0.963 [0.937, 0.983] | 0.794 [0.701, 0.897] |
| B, 33 genes, absent excluded | score >= 10 | 1091 (93) | 0.979 [0.967, 0.989] | 0.731 [0.638, 0.847] |
| Without 24 MSI-prone (16 genes) | MSI_STATUS | 778 (101) | 0.897 [0.863, 0.929] | 0.616 [0.517, 0.725] |
| Without 24 MSI-prone (16 genes) | score >= 10 | 1091 (93) | 0.904 [0.870, 0.936] | 0.494 [0.407, 0.611] |

Reference, TCGA out-of-fold (not directly comparable, different evaluation): rung 3 0.931 [0.884, 0.969], without MSI-prone 0.844 [0.775, 0.900]; TCGA prevalence 0.149.

Reading: the panel transfers; external AUROC is not lower than the TCGA cross-validated figure. Zero-fill versus exclusion of absent genes changes nothing material (0.964 vs 0.963). Removing the MSI-prone genes costs about 0.07 AUROC and 0.19 AUPRC externally, so the "strict is not proxy-free" finding from TCGA reproduces; 16 canonical genes still reach about 0.90 here (higher than the TCGA 0.844, different cohort and label, so I would not read this as a more favourable result for the canonical genes).

Descriptive subgroups (`subgroups.csv`, variant A, status label, wide CIs): right-sided 0.966 (64 of 244 MSI-H), left-sided 0.938 (36 of 527), primary samples 0.976 (85 of 462), metastasis samples 0.887 [0.762, 0.993] (16 of 316), IMPACT410 0.967, IMPACT341 0.934 (10 MSI-H). Mutation frequencies of the 40 genes in both cohorts are in `panel_coverage.csv`.

## Caveats
- Targeted panel versus exome: no exome TMB, and hypermutation shows only as many hits across 340 to 470 genes. Panel genes ACVR2A, BMPR2, BCL9 (and for some patients ELF3, TCF7L2, ZFHX3, POLD1) are not sequenced; variant B shows this is immaterial here.
- Label: MSI_STATUS is an undocumented clinical attribute that tracks an NGS MSIsensor-type score near 10; TCGA's label comes from a different pipeline. Status is recorded for only 807 of 1126 samples and those are enriched for MSI-H (13% vs 8.5% by score), so prevalence and AUPRC depend on which label is used. AUPRC is not comparable across cohorts with different prevalence.
- Case mix: metastatic-enriched (47% of samples are metastases), mostly left-sided (about 70%), against mostly primary TCGA colon and rectum; MSI-H prevalence differs (8.5 to 13% vs 14.9%). Side and sample type are not adjusted for.
- Small n for MSI-H in subgroups; subgroup CIs are descriptive. Bootstrap is over patients only (the frozen model is a single TCGA fit, so TCGA training variance is not in the CIs).
- Process disclosure: the first run of the script returned AUROC 0.50 because of a bug (the SUMMARY API projection lacks gene symbols, so no gene matched). I saw that result, found the cause, refetched with `projection=DETAILED` and reran. Nothing about the model, genes, labels or variants was changed in response to external performance.
- The frozen penalty C = 0.001 sits at the grid edge (TCGA CV choice, not revisited).

## NOT checked
- TCGA overlap beyond ID matching (no sample-level or germline-fingerprint check).
- The MSK MSI_STATUS derivation (read from the portal attribute and its empirical relation to MSI_SCORE only); the MSIsensor >= 10 convention is from memory.
- Study-specific licence beyond the cBioPortal ODbL statement; the paper's data statement.
- One-sample-per-patient choice sensitivity (28 patients had 2+ samples); other cohorts; calibration; the rung 4 expression model (no RNA in this cohort).

## Files
`scripts/phase9_extgenomics_run.py` (run), `src/msi/external/extgen.py`, `tests/external/test_extgen.py` (6 tests; `pytest tests/external`: 16 passed incl. CPTAC). Outputs here: `metrics.csv`, `scores.csv` (per-patient scores and labels), `subgroups.csv`, `panel_coverage.csv`, `meta.json`, `run_log.txt`, `cohort_note.md`. Raw API tables (about 15 MB): `D:/Data/msi-colon/external_crc_msk/`.
