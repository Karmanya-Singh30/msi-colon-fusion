# Phase 10: CPTAC-COAD external re-check (image-only, EXPLORATORY)

**Result: no detectable transfer for the primary model.** M1 (ABMIL, ResNet-50, the Phase 6 primary) gives AUROC 0.515 [0.332, 0.702] on 62 patients (14 MSI-H, 48 MSS); the CI contains 0.5, so nothing is claimed as generalisation. Secondary Phikon and ResNet-resize models score higher (0.68 to 0.78) with CIs above 0.5, but see the caveats: they are new fits, 5 looks, the frozen-section shift, and Phikon was reportedly pre-trained on TCGA slides (not verified here).

## What changed vs Phase 6, honestly
- **Labels: no change.** Live cBioPortal `MUTATION_PHENOTYPE` equals the Phase 6 `MSI_STATUS` call for all 105 labelled patients (0 disagreements; 24 MSI-H, 81 MSS; one sample per patient). The "corrected label source" fixes nothing.
- **Patients: no gain, 62 is the ceiling.** 110 cBioPortal patients, 5 unlabelled, 105 labelled; 43 of those have only slides tagged `HE normal_tissue` (adjacent normal), 62 have a tumour-tagged (43) or untyped (19) slide. R2's 105 counts patients with any slide (inference: the MDPI paper's 221 SVS include normal slides). No download done; adding normal slides would cost 6.34 GB (smallest slide each), above the cap, and would not test tumour morphology. IDC also has 68 patients with no cBioPortal record. See `audit_cohort_status.csv`, `audit_labels_cohort.json`.
- New here: Phikon and ResNet-resize variants, balanced accuracy / MCC, calibration shift, subgroup split, DICOM evidence, exact reproduction of Phase 6.

## Results (62 patients, prevalence 0.226, AUPRC of a random scorer 0.226; 95% patient bootstrap, 2000)
| Model | AUROC [CI] | AUPRC [CI] | Bal. acc / MCC at 0.5 | Bal. acc / MCC at TCGA-OOF Youden | Mean score MSI-H minus MSS |
|---|---|---|---|---|---|
| **M1 ABMIL ResNet-50 (primary)** | 0.515 [0.332, 0.702] | 0.260 [0.140, 0.489] | 0.534 / 0.078 | 0.484 / -0.028 (thr 0.068) | +0.022 |
| M2 tile-mean ResNet-50 | 0.451 [0.277, 0.625] | 0.237 [0.122, 0.449] | 0.490 / -0.069 (1 of 62 predicted positive; degenerate) | 0.430 / -0.125 (thr 0.109) | -0.014 |
| M3 tile-mean ResNet-50 resize (new fit) | 0.698 [0.518, 0.867] | 0.419 [0.231, 0.726] | 0.671 / 0.310 | n/a | +0.219 |
| M4 tile-mean Phikon (new fit) | 0.685 [0.510, 0.841] | 0.493 [0.267, 0.721] | 0.576 / 0.215 | 0.699 / 0.335 (thr 0.077) | +0.182 |
| M5 ABMIL Phikon (new fit) | 0.784 [0.628, 0.918] | 0.631 [0.383, 0.833] | 0.637 / 0.325 | n/a | +0.260 |
CIs for thresholded metrics, per-threshold sensitivity/specificity and subgroup values are in `metrics.json`; scores in `scores.csv`. Youden thresholds come from TCGA out-of-fold scores only (available for M1, M2, M4).

Calibration shift (mean predicted probability minus prevalence 0.226): M1 +0.006 (TCGA OOF: mean 0.163 vs prevalence 0.149), M2 -0.139, M3 +0.073, M4 -0.060, M5 +0.005. These are descriptive; ABMIL uses `pos_weight`, so its probabilities are not prevalence-calibrated even in TCGA. M1's mean is on target but its MSI-H/MSS gap is +0.022 against +0.20 on TCGA OOF: scores are well-centred and uninformative.

Consistency with the 62-patient Phase 6 result: **identical.** Same slides, same tiles; the recipe replayed on the Phase 6 features reproduces `reports/phase6_external/scores.csv` with max abs difference 6.5e-8 (M1) and 5.5e-9 (M2), Spearman 1.0. Recomputed ResNet-50 features of the 24 bag tiles match the Phase 6 cache to max relative error 0.0011 (fp16), confirming tile identity. So this is not an independent replication; it is the same data re-scored plus new encoders.

Multiplicity: 5 models. At 99% (Bonferroni for 5) the AUROC CIs are M1 [0.265, 0.753], M3 [0.464, 0.917], M4 [0.430, 0.885], M5 [0.579, 0.946] (`auroc_99ci_bonferroni5.txt`); only M5 stays above 0.5. M3-M5 were not pre-registered as claims; the protocol designates only M1 for the claim rule.

Subgroups (descriptive, point estimates only): tumour-tagged slides (43, 12 MSI-H) M1 0.468, M5 0.766; untyped `HE` (19, 2 MSI-H) too few positives to read.

## Slide type (STEP 1)
The 62 DICOM headers (`audit_dicom_specimen.csv`): SpecimenPreparationSequence (0040,0610) lists only staining (hematoxylin, water-soluble eosin) for all 62; **no fixative or embedding code in any slide**. Frozen vs FFPE is **unconfirmed**. Indirect: cBioPortal `SPECIMEN_PRESERVATION` = "Frozen Tissue" for 104 of 110 samples (the rest have no value; 56 of the 62 here), and the CPTAC paper text describes OCT embedding (Phase 6 note). Tumour-tagged slides carry "tissue_type: tumor_tissue" and anatomic modifier "Neoplasm, Primary"; the 19 untyped slides carry neither, so their tumour content is unverified (they also have a different specimen-ID style). Treat as probably frozen.

## Cohort QC
`slide_montage.jpg` inspected before scoring: all 62 slides have tissue, at least 139 accepted tiles, no technical exclusion (`exclusions.csv` is header-only). Scanner stripe artefacts are visible on a few slides; not excluded (no score-dependent or morphology-based exclusions).

## Disk and commands
Downloaded in Phase 10: **0 bytes**. On disk 9.182 GB (decimal; cap 10 GB incl. the 62 slides), new features 14.8 MB (`D:/Data/msi-colon/features/cptac2`). No trained TCGA model or Phase 6 file was modified (models refit in memory; Phase 6 outputs only read).
```
.venv/Scripts/python.exe -I scripts/phase10_external_audit.py      # labels, accounting, cap, DICOM tags (network: cBioPortal only)
.venv/Scripts/python.exe -I scripts/phase10_external_montage.py    # inspect before scoring
.venv/Scripts/python.exe -I scripts/phase10_external_features.py   # 24 bag tiles: resize + Phikon (HF offline), centre check
.venv/Scripts/python.exe -I scripts/phase10_external_run.py        # scoring, once
.venv/Scripts/python.exe -m pytest tests/external2
```
Code: `src/msi/external2/lib.py`; tests `tests/external2` (4 new, all external tests 20 pass).

## Caveats / not checked
- Probably frozen sections vs FFPE TCGA tiles; domain shift, not a clean biology test. Label is an exome MS-INDEL call, not TCGA's.
- 14 MSI-H: wide CIs; Phikon positives could be chance given 5 looks and post-hoc ranking, and Phikon was reportedly pre-trained on TCGA slides (not verified here) (does not leak CPTAC labels, but the secondary advantage over ResNet-50 may be encoder quality or stain robustness, not biology; not tested).
- M3-M5 are new all-423 fits (not "already trained"); seeds/recipe as declared, nothing tuned, but no earlier Phase 6 version exists to compare.
- Thresholds: 0.5 and TCGA-OOF Youden fixed in `PROTOCOL.md` before scoring; Youden unavailable for M3, M5.
- Untyped slides not verified as tumour; no pathologist review; single slide per patient; single bag seed (0); bag-seed variance on CPTAC not measured.
- Not checked: other CPTAC slides of the same patients; TCIA SVS vs IDC DICOM pixel equivalence; whether normal-tagged slides are truly normal (headers not read, nothing downloaded).

Added after audit (reports/audit_phase10_external.md, PASS conditional):
- M3-M5 were specified after the M1 failure was known. They are exploratory, not validation; 3 of the 5 looks are new fits. Only M1 was under the pre-declared claim rule.
- The frozen-section shift is probable but unconfirmed: DICOM fixative tags are empty and cBioPortal labels the samples "Frozen Tissue" (56 of the 62 here).
