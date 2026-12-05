# Phase 6: CPTAC-COAD external check (image-only, EXPLORATORY)

Result: **no detectable transfer.** TCGA-trained image models score near chance on CPTAC (62 patients, 14 MSI-H, 48 MSS). The ABMIL CI [0.33, 0.70] contains both 0.5 and the in-distribution TCGA value of 0.68, so this run cannot separate chance from weak transfer.

| Model (trained on all 423 TCGA patients, applied once, no tuning on CPTAC) | AUROC [95% bootstrap CI] | AUPRC [95% CI] |
|---|---|---|
| ABMIL, declared config, mean of 5 model seeds (primary) | 0.515 [0.332, 0.702] | 0.260 [0.140, 0.489] |
| Tile-mean logistic (secondary) | 0.451 [0.277, 0.625] | 0.237 [0.122, 0.449] |

Prevalence is 0.226 (AUPRC of a random scorer). Per-seed ABMIL AUROCs are 0.50 to 0.53 (`metrics.json`). Mean score MSI-H minus MSS on CPTAC: ABMIL +0.022, tile-mean -0.014; on TCGA out-of-fold the same gaps are +0.20 and +0.23 (`shift.json`). Mean absolute feature z-shift CPTAC vs TCGA is 0.283, against a maximum of 0.180 for any single TCGA site vs the rest, so CPTAC is a larger shift than any TCGA site.

## What was done
- Cohort: IDC collection `cptac_coad`, one slide per labelled patient with a non-normal-tagged slide (62 of 105 labelled patients; the rest have only adjacent-normal slides). Labels: cBioPortal `coad_cptac_2019` MSI status (exome microsatellite-indel call, not the TCGA call).
- Tiling: 1024 px windows at 0.25 um/px downsampled to 512 px (0.5 um/px), tissue filter and blur filter set from TCGA only (see caveat on the derivation), standard Macenko against a fixed TCGA reference tile, up to 400 tiles per slide (seeded), then the same N = 24 bag, ResNet-50 (timm `resnet50.a1_in1k`, centre 224 crop) features as TCGA.
- Montage inspected before any score: all 62 slides have tissue and at least 139 accepted tiles; none excluded (`exclusions.csv` is header-only). Tumour vs normal was not judged visually.
- Models: ABMIL with `ABMIL_CFG` (5 seeds) and tile-mean logistic, refit on all 423 TCGA patients. Scripts: `scripts/build_cptac_manifest.py`, `cptac_download.py`, `cptac_extract.py`, `cptac_montage.py`, `run_cptac_external.py`, `derive_tile_thresholds.py`; code in `src/msi/external/`; tests in `tests/external/`.

## Caveats
- Only 14 MSI-H: CIs are wide (about +-0.18) and span 0.5, so "no transfer" means "no detectable transfer", not proof of zero signal.
- The slides are probably frozen sections (unconfirmed; DICOM metadata has no fixative field), unlike FFPE-like TCGA tiles. Frozen artefacts and stain differences alone could explain the failure. Macenko was applied, but the tiles were not JPEG round-tripped like the Zenodo tiles. This is a domain-shift result, not a clean test of the biology.
- The image model is weak even within TCGA (0.68) and does not hold across TCGA sites (0.606), so a failure to transfer is the expected outcome.
- Label definitions differ between cohorts.
- Tile thresholds vs TCGA (`threshold_derivation.md/.json`, seeded 2000-tile sample of TRAIN.zip, re-derived after the fact; thresholds and CPTAC results unchanged): the tissue-fraction 1st percentile is 0.487, consistent with the claimed ~0.48, so the 0.5 default sits just above it (about 1% of TCGA tiles fail). The blur 1st percentile is 45.8, **not** the claimed 137: 137 is near the 5th percentile (129), and the committed 100 lies between the 1st and 5th (the filter rejects 3.5% of TCGA tiles on blur alone). So the build-log "1st percentile 137" is not reproduced; the committed values are plausible TCGA-derived cut-offs, not exact 1st percentiles.
- Slide-overlay heatmaps, listed in PLAN as a Phase 6 deliverable, were not produced.
- The TCGA out-of-fold comparison in `shift.json` uses cross-validation fold models, not the final all-423 model.
- `manifest.csv` is reproduced exactly (62 rows, same UIDs, labels, sizes) by `scripts/build_cptac_manifest.py` from the offline idc-index (v0.13.5 installed, no network) and `samp.json`; the IDC-side PatientID-to-series membership is taken from that index. The 19 untyped `HE` slides were not checked as tumour.
- Tile thresholds were not checked against CPTAC acceptance rates beyond the montage. Phikon was not run.
- One external run on one frozen model; no tuning on CPTAC.
