# Audit: Phase 6 (CPTAC-COAD external, image-only)

Fresh-context audit. Nothing else edited, nothing committed. No GPU run. Scratch files (recompute scripts, mutant copies) are under the session scratchpad, not in the repo.

## Verdict: PASS (conditional on doc-only fixes D1-D4)

No leakage or tuning path found. Every number in README/metrics/shift reproduces from scores.csv and the cached features. The weak points are wording (headline "no transfer" is stronger than a CI that includes TCGA-level AUROC), one unverifiable provenance claim (tile-threshold calibration), and a test gap (label column of the slide manifest is untested).

## (1) No tuning or peeking on CPTAC: PASS, with a provenance gap
- Run script `scripts/run_cptac_external.py`: training set is `tc` = all 423 rows of `patients.csv` (asserted `len(tc) == 423`), labels `image_label`. ABMIL goes through `abmil_base` with `ABMIL_CFG` (epochs 25, wd 0.01, d_h 32, drop 0.5, lr 2e-4), seeds 0-4; tile-mean through `tilemean_base` (StandardScaler + LR C=0.1). `metrics.json["abmil_cfg"]` equals the declared `ABMIL_CFG`. CPTAC patients appear only in `te`. One scoring call per seed, results written once. No loop over configs, no threshold or model choice made from CPTAC output. Shift diagnostics are descriptive and write nothing back.
- Timestamps (filesystem mtimes; the whole phase is one commit, so git gives no ordering): last feature file 05:05:59, montage 05:06:07, `exclusions.csv` and `exclusions_note.txt` 05:06:18, `scores.csv` 05:07:27, metrics/shift 05:08:37, README 05:10:41. Exclusions precede scores by 69 s. The script also hard-asserts `exclusions.csv` exists before scoring. Weak evidence by nature (mtimes are editable), but consistent. The 11 s between montage and exclusions is a very short "inspection"; harmless because no scores existed and nothing was excluded.
- Tile thresholds (`tile_ok`: tissue >= 0.5, blur >= 100, sat 0.08) and Macenko reference: the Macenko reference is a deterministic TCGA tile (TCGA-3L-AA1B in TRAIN.zip, name logged in `extract.log`, cached at 04:13, before any CPTAC feature). The thresholds are claimed in the docstring and README to come from TCGA tiles (1st pct tissue 0.48, blur 137), but **no script, log or results file in the repo produces those numbers**. Plausible, not reproducible. See D2.
- Residual: slide selection used `SeriesDescription` tags, not any score. The thumbnail mask uses a per-image Otsu threshold (fixed algorithm, no CPTAC-tuned constant).

## (2) Pipeline parity with TCGA: PASS
- Encoder: `msi.features.extract.TimmResNet50`, same class as the TCGA cache. Same ImageNet mean/std, same `float()/255` then `torch.autocast("cuda", float16)` as `extract.py` lines 196-197. Centre 224 crop of the 512 px tile (offset 144), TCGA uses centre crop of native tile (`CROP = 224`). Features stored float16 both sides.
- Bag: `build_bag(..., N=24, BAG_SEED=0)` for both cohorts; all 62 CPTAC patients have `n_unique_tiles = 24`, minimum cached tiles 139 (README "at least 139" correct), `n_short_bags = 0`.
- Standardisation: in `abmil_base`, `mu`/`sd` are computed from `Xtr` (TCGA training bags) only and applied to `Xte`; tile-mean uses a Pipeline fitted on TCGA only. CPTAC statistics are never used for scaling. (The shift diagnostic does use TCGA mu/sd applied to CPTAC, which is the right direction.)
- Known non-parity, disclosed in README: pixel domain (frozen vs FFPE likely), Lanczos downsample from 0.25 um/px, no JPEG round trip, Macenko applied to CPTAC. Not checked by me: whether TCGA Zenodo tiles were themselves Macenko-normalised (feasibility note listed this as unchecked), and whether the TCGA tile-mean baseline uses bag-of-24 means (this run uses bag means on both sides, so it is self-consistent).

## (3) Labels and ids: PASS (independently recomputed)
- From `D:\Data\msi-colon\cptac_tables\samp.json`: MSI_STATUS has 105 patients, MSS 81, MSI-H 24 (one row per patient). `pat.json` MUTATION_PHENOTYPE gives the same 81/24 with zero disagreements.
- `manifest.csv`: 62 rows, 62 unique PatientIDs (one slide per patient), 43 "HE tumor_tissue" and 19 untyped "HE", none "normal". Its `label` column and `scores.csv` `label` both match `samp.json` for all 62 patients (0 mismatches); row order of `scores.csv` equals the manifest order. 14 MSI-H and 48 MSS, prevalence 0.2258. All 62 slide directories exist for the manifest's SeriesInstanceUID.
- IDs: IDC PatientID is the cBioPortal patientId (e.g. 01CO005); `scores.csv` ids are used as feature file names and the same strings key the labels. No label information is encoded in ids or slide file names (names are `<patient>.npz`, series UIDs are opaque). Not independently re-queried against IDC (offline): that the IDC series actually belongs to the stated PatientID rests on the manifest built from the IDC index.
- Caveat the README handles only partly: 19 of 62 slides are untyped "HE" and the README says tumour vs normal "was not judged visually". Mixed tissue would dilute signal, not leak.

## (4) Metrics recomputed: PASS (exact)
Own sklearn AUROC/AP plus patient bootstrap (2000 resamples, `default_rng(0)`, same one-class skip rule), from `scores.csv`:

| Score | AUROC (mine) | CI (mine) | metrics.json | AUPRC (mine) | CI (mine) | metrics.json |
|---|---|---|---|---|---|---|
| ABMIL seed-mean | 0.5149 | [0.3316, 0.7017] | identical | 0.2601 | [0.1399, 0.4887] | identical |
| tile-mean | 0.4509 | [0.2767, 0.6249] | identical | 0.2374 | [0.1217, 0.4493] | identical |
| ABMIL seeds 0-4 | 0.518, 0.506, 0.534, 0.503, 0.530 | match per-seed entries | identical | | | identical |

`abmil_mean` equals the mean of the five seed columns. Mann-Whitney on ABMIL seed-mean MSI-H vs MSS: p = 0.87.
Note the seed-mean CI is bootstrapped over patients on the averaged score, so it does not include model-seed variance beyond the reported per-seed range (0.50-0.53); fine.

shift.json recomputed: CPTAC means (MSI-H 0.2494, MSS 0.2270, gap +0.0224; tile-mean gap -0.0137), fraction >= 0.5 (0.161 / 0.016), medians all match. TCGA out-of-fold values match `reports/phase5_fusion/oof_scores_fusion.csv` (gaps +0.2006 and +0.2276, README "+0.20 and +0.23" correct). Feature shift: I recomputed CPTAC 0.2832, TCGA site max 0.1800 (CA), median 0.0897, over 17 sites with >= 10 patients; all match.
Caveat on the shift claim: mean abs z of a group mean shrinks with group size, so the CPTAC (n = 62) vs site (n = 10 to a few dozen) comparison is not size-matched. It errs conservatively here (random 62-patient TCGA subsets give 0.032, random 14-patient subsets 0.068, both far below 0.283), so the conclusion "larger than any TCGA site" holds. The OOF "TCGA same models" comparison uses CV-fold models, not the all-423 refit; README says "same models", slightly loose.

## (5) README honesty: PASS with wording fixes
Good: exploratory label in the title; "no tuning on CPTAC"; frozen-vs-FFPE caveat stated as probable and unconfirmed; label-definition difference stated; tile thresholds "not checked against CPTAC acceptance"; Phikon not run; no claim of validation success; downstream `report/report.md` (lines 159-168, 188, 206) and README.md use "no detectable transfer" and do not overclaim. All numeric values in the README match the files.
Issues:
- Headline says "**no transfer.** ... score at chance". The ABMIL CI [0.332, 0.702] includes the TCGA in-distribution AUROC (0.68) and the tile-mean CI upper bound is 0.625. The data cannot distinguish "chance" from "TCGA-level". The body caveat says this, the headline does not.
- "tile filter and blur filter calibrated on TCGA tiles only" is asserted without an artefact (see D2).
- Deliverable gap against PLAN.md Phase 6 ("CPTAC tiling, image-only external AUROC, heatmaps"): no heatmaps were produced and the README does not say so.
- "Same models" for the TCGA OOF comparison: fold models vs full refit.
- `scripts/cptac_download.py` docstring says the manifest is "written by scripts/run_cptac_external.py --manifest"; that option does not exist and no manifest-builder script is in the repo (manifest.csv was built interactively). `pick_slides` exists but no script calls it. Reproduction of the manifest from raw tables is therefore undocumented.
- `.planning/STATUS.md` lines 42 and 46 still say Phase 6 is open/undecided.

## (6) Tests: 6 passed
`.venv\Scripts\python.exe -m pytest tests\external -q` output: `......  [100%]  6 passed in 1.42s`.

Mutation testing, in a scratch copy of `src` and `tests` with `PYTHONPATH` pointing to the copy (verified the copy was imported):

| Mutant (src/msi/external/cptac.py) | Result |
|---|---|
| label map swapped `{"MSI-H": 0, "MSS": 1}` | KILLED by `test_load_labels` |
| unexpected-value check disabled | KILLED by `test_load_labels` |
| patient ids lowercased in `load_labels` | KILLED by `test_load_labels` |
| normal-slide filter removed | KILLED by `test_pick_slides_one_per_patient_never_normal` |
| tumour-tag preference flipped | KILLED (same test) |
| `head(1)` -> `head(2)` (two slides per patient) | KILLED (same test) |
| tie-break on size removed | KILLED (same test) |
| window grid off by one (`th // s + 1`) | KILLED by `test_candidate_windows_in_bounds_seeded` |
| `patient_seed` ignores the patient id | KILLED (same test) |
| label flipped after the slide merge in `pick_slides` (`label = 1 - label`) | **SURVIVED**: `pick_slides` test never asserts the label column |
| `tile_ok` tissue fraction 0.5 -> 0.2 | **SURVIVED** |
| `tile_ok` saturation threshold 0.08 -> 0.25 | **SURVIVED** |
| blur threshold 100 -> 0, and 100 -> 1e9 | **SURVIVED** both (only a blank tile is tested) |
| `tissue_mask` white cutoff removed (`mx < 1.1`) | **SURVIVED** |
| Macenko `beta` 0.15 -> 0 | **SURVIVED** |
| Macenko max-concentration percentile 99 -> 50 in `macenko_fit` | **SURVIVED** (the test is a loose "closer than raw" check) |
| `macenko_normalise` concentration rescale replaced by ones | **SURVIVED** |
| fallback flag `False` -> `True` on fit failure | **SURVIVED** |
| (my first id-merge mutant, upper-casing ids, was equivalent: ids are already upper case; discounted) | n/a |

Summary: label parsing, slide selection and window grid are well covered. The tile filter and Macenko are weakly covered (survivors above), and nothing tests that `manifest.csv` labels agree with `samp.json` or that `run_cptac_external.py` runs (it needs GPU and data, so untestable in CI as written). The data-level checks in section 3 are mine, not the repo's.

## Fixes, ranked

Doc-only (needed for unconditional PASS):
- D1. README headline: replace "no transfer ... score at chance" with "no detectable transfer; ABMIL CI [0.33, 0.70] also contains the TCGA-level AUROC of 0.68, so the run cannot separate chance from weak transfer."
- D2. State in README that the tile thresholds are claimed from TCGA (1st percentile tissue 0.48, blur 137) with no committed derivation, or commit the small calibration script/output. Better: do the latter (see C1).
- D3. Note that the PLAN "heatmaps" deliverable was not produced; fix the `cptac_download.py` docstring (no `--manifest` option; say how manifest.csv was built); say the TCGA OOF comparison uses CV fold models.
- D4. Update `.planning/STATUS.md` lines 42 and 46 (Phase 6 done, exploratory, no detectable transfer).

Code (optional, none changes the result):
- C1. Add `scripts/` (CPU only) step that recomputes the 1st-percentile tissue/blur on TCGA tiles and asserts `tile_ok` defaults are at or below them; commit its output.
- C2. Add a test that `pick_slides` preserves labels (assert the label column per patient), and a data-level check (in a script or marked test) that `manifest.csv` labels equal `load_labels(samp.json)` and ids are unique.
- C3. Strengthen `tile_ok` and Macenko tests: textured vs smooth tile around the blur threshold, low-saturation tile near the tissue cutoff, and a Macenko check that normalised maxC matches the reference within tolerance.
- C4. Add the manifest-builder (calls `pick_slides`) as a script so the cohort is reproducible from the saved tables and the IDC index.

Not checked: IDC-side confirmation of PatientID-to-series membership (offline), whether TCGA Zenodo tiles were Macenko-normalised, visual tumour/normal status of the 19 untyped slides, and any git-level ordering evidence (single commit).
