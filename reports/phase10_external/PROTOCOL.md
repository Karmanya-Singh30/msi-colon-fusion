# Phase 10 external CPTAC-COAD re-check: PROTOCOL (written before any model was applied)

Status at writing: audit tables done (`scripts/phase10_external_audit.py`, no downloads, no scores). No Phase 10 model score exists yet.

## Labels
- Source: cBioPortal study `coad_cptac_2019`, PATIENT attribute `MUTATION_PHENOTYPE`, public API, fetched live (`labels_mutation_phenotype.csv`, raw JSON in `cbioportal_raw.json`).
- MSI-H = 1 ("MSI-H"), MSS = 0 ("MSS"). Any other value raises. Patients with no value are unlabelled and dropped.
- Join: IDC `PatientID` == cBioPortal `patientId` exactly (e.g. `01CO001`), no mapping table. One sample per patient in this study (no multi-sample patients).
- Finding from the audit, stated up front: the live `MUTATION_PHENOTYPE` call is identical to the `MSI_STATUS` sample call used in Phase 6 for all 105 labelled patients (0 disagreements, 24 MSI-H / 81 MSS). So the label source change alters no label.

## Cohort accounting (R2's 105 patients)
| Step | Patients |
|---|---|
| cBioPortal patients | 110 |
| no `MUTATION_PHENOTYPE` | 5 dropped |
| labelled | 105 (24 MSI-H, 81 MSS) |
| labelled but every IDC slide tagged `HE normal_tissue` | 43 dropped |
| labelled with >=1 slide not tagged normal (tumour-tagged or untyped `HE`) | **62 kept (14 MSI-H, 48 MSS)** |
IDC also has 68 patients with no cBioPortal record at all (178 in IDC). Inference, not verified: the 105 / 221-SVS figure in the MDPI paper cited in R2 counts patients with any slide, which would include adjacent-normal slides; scoring those would not test tumour MSI morphology.
Therefore 62 is the ceiling for a tumour-slide cohort and **no additional patients can be added**; this is a data fact, not a join error.

## Download cap (decimal GB)
On disk now: 9.182 GB (`du -sb`, 62 slides + markers). Cap 10 GB total, headroom 0.818 GB. The 43 normal-only patients would need 6.34 GB at one smallest slide each (13 fit in the headroom). Not downloaded: adjacent-normal slides do not answer the question, and the full set exceeds the cap. **Planned new downloads: none.**

## Slide selection (decided before any score, same rule as Phase 6, `msi.external.cptac.pick_slides`)
One slide per patient: prefer `HE tumor_tissue`, else untyped `HE`, never `normal_tissue`; ties broken by smallest series then UID. Manifest = `cptac_tables/manifest.csv` (62 rows, reproduced by `scripts/build_cptac_manifest.py`). Pre-declared descriptive subgroups: tumour-tagged (43 slides, 12 MSI-H; DICOM says `tissue_type: tumor_tissue`, anatomic modifier "Neoplasm, Primary") vs untyped `HE` (19 slides, 2 MSI-H; DICOM carries no tissue type, so tumour content is unverified). Subgroup AUROCs are descriptive only and will be too wide to interpret.

## Tiles and features
Identical to Phase 6 (`scripts/cptac_extract.py`, cache `features/cptac_resnet50_a1_in1k`, not touched): level-0 0.25 um/px 1024 px windows -> 512 px (0.5 um/px, LANCZOS), tissue mask and blur filter (>=0.5 tissue, Laplacian var >=100), Macenko to the fixed TCGA reference tile, max 400 tiles per slide, bag N = 24, bag seed 0 (`build_bag`), centre-224 ResNet-50 `resnet50.a1_in1k`. For the two extra encoders the same 24 selected tiles are re-read from the saved window coordinates, so tiles are identical: ResNet-50 on the 512 px tile resized to 224 (bicubic, as the TCGA `-resize` cache) and Phikon (`owkin/phikon`, CLS, centre 224, local HF cache only). The ResNet-50 centre features of the 24 tiles are recomputed and must match the Phase 6 cache (tolerance fp16) as a tile-identity check.
Tissue-mask montage (`slide_montage.jpg`) is inspected before scoring. Exclusions only for technical failure (no tissue, fewer than 24 accepted tiles, unreadable slide); no morphology-based exclusion and nothing may depend on a score.

## Models: applied once, no tuning
No trained TCGA model is saved anywhere (the Phase 6 script refits on all 423 patients in-process). "Frozen" therefore means: the identical declared recipe refit on all 423 TCGA patients with the same seeds, in memory, nothing saved or overwritten. Proof of equivalence: before the new encoders, this recipe is run on the existing Phase 6 CPTAC features and must reproduce `reports/phase6_external/scores.csv`; the max absolute difference is reported.
| ID | Model | Role |
|---|---|---|
| M1 | ABMIL (`ABMIL_CFG`), ResNet-50 centre, mean of 5 model seeds 0-4 | **PRIMARY (only one for the claim rule)** |
| M2 | Tile-mean logistic (scaler + LR C=0.1), ResNet-50 centre | secondary (Phase 6) |
| M3 | Tile-mean logistic, ResNet-50 resize | secondary (new fit on all 423 with the benchmark recipe) |
| M4 | Tile-mean logistic, Phikon | secondary (new fit on all 423) |
| M5 | ABMIL (`ABMIL_CFG`), Phikon, 5 seeds | secondary (new fit on all 423) |
M3-M5 were never fitted on all 423 before; they are new fits with the existing recipes, disclosed as such. No tuning of any hyperparameter, bag, threshold or model choice on CPTAC. 5 models = 5 looks; no multiplicity correction, only M1 carries a claim.

## Metrics
- Patient AUROC, AUPRC (random scorer = prevalence), 95% percentile bootstrap over patients (2000, seed 0; `msi.eval.bootstrap.boot_ci`).
- Balanced accuracy and MCC at two thresholds fixed now: (a) 0.5; (b) the Youden threshold of the TCGA out-of-fold scores (`reports/phase5_fusion/oof_scores_fusion.csv`; available for M1 `abmil`, M2 `tilemean`, M4 `phikon_tm`; not available for M3, M5). Tile-mean scores rarely reach 0.5, so MCC at 0.5 can be degenerate (0 when nothing is predicted positive); that is reported, not fixed. Bootstrap CIs for the thresholded metrics use the same patient resamples with the threshold held fixed.
- Prevalence, mean score MSI-H minus MSS, calibration shift (mean predicted probability minus prevalence, next to the TCGA OOF equivalent). ABMIL is trained with `pos_weight`, so its probabilities are not prevalence-calibrated even in TCGA; shift is descriptive.
- Comparison with Phase 6 (62 patients, same slides): AUROC diff and whether intervals overlap; scores correlation with the Phase 6 scores.

## Claim rule
Exploratory. "Generalises" may only be said if the M1 AUROC CI excludes 0.5, and then only with the caveat that slides are probably frozen sections (DICOM has no fixative/embedding tag; cBioPortal `SPECIMEN_PRESERVATION` = Frozen Tissue for the labelled samples with a value) versus FFPE TCGA tiles. Otherwise: no detectable transfer.
