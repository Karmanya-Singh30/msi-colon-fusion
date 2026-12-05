# Phase 9 encoders: bag-sampling variance (Part 1) and FFPE feasibility (Part 2)

Part 2 result up front: **no labelled FFPE colorectal set is obtainable from public tables on IDC/TCIA; nothing was downloaded, no external run was done.** See `ffpe_feasibility.md`. All numbers below are TCGA only (423 patients, 63 MSI-H).

## Part 1 method
Script `scripts/phase9_encoders_variance.py`; outputs `variance_auroc.csv` (every run), `variance_summary.json`, `variance_oof.npz` (patient scores). Cached features only, no re-extraction (ResNet-50 `resnet50_a1_in1k`, Phikon `phikon`; same tile order, so a bag seed picks the same tiles for both encoders).
- Harness identical to the primary runs: `repeated_cv(5 folds x 3 repeats, seed 0, site=tss)`, OOF averaged over the 3 repeats, patient-level AUROC. CV splits and the ABMIL training-seed schedule (`10*repeat+fold`) are held fixed; **only the bag seed changes** (`build_bag`, N = 24), seeds 0 to 9. Seed 0 reproduces the primary exactly (tile-mean 0.800; ABMIL 0.687, the number the report already notes for the 5-CV-seed run; the headline 0.680 uses another model-seed schedule).
- Tile-mean = `tilemean_base` (standardise + L2 logistic, C=0.1). ABMIL = `ABMIL_CFG` via `abmil_base`, the declared config (25 epochs, wd 1e-2, hidden 32, dropout 0.5, lr 2e-4). No tuning of anything.
- Control for training noise: bag seed 0 with 5 ABMIL training-seed schedules (model-seed offsets 0, 100, 200, 300, 400), both encoders.
- Phikon minus ResNet-50: per-bag-seed paired differences; CI = bootstrap over the 10 seeds (10000 resamples). Also a patient-level paired bootstrap on bag-averaged scores.

## Part 1 results (AUROC over 10 bag seeds)
| Encoder | Method | mean | sd | range | bag seed 0 |
|---|---|---|---|---|---|
| ResNet-50 | tile-mean | 0.802 | 0.015 | 0.778 to 0.834 | 0.800 |
| ResNet-50 | ABMIL | 0.716 | 0.027 | 0.676 to 0.762 | 0.687 |
| Phikon | tile-mean | 0.894 | 0.009 | 0.875 to 0.904 | 0.886 |
| Phikon | ABMIL | 0.881 | 0.011 | 0.868 to 0.901 | 0.869 |

Phikon minus ResNet-50 (same bag seed): tile-mean +0.092 (sd 0.022, per-seed range +0.042 to +0.126, 10 of 10 positive, seed-bootstrap 95% [0.078, 0.105]); ABMIL +0.164 (sd 0.030, range +0.113 to +0.225, 10 of 10 positive, [0.147, 0.183]). The single-seed +0.086 in the report is inside this spread. The seed-bootstrap interval covers bag-seed variation only; it ignores patient sampling (the patient-level interval for the single-seed +0.086 is [0.038, 0.135]).
Patient-level paired bootstrap on scores averaged over the 10 bags: tile-mean +0.055 [0.016, 0.092], ABMIL +0.110 [0.059, 0.161]. The gap shrinks because averaging over bags lifts ResNet-50 more (bag-averaged AUROC ResNet-50 0.853 tile-mean, 0.783 ABMIL; Phikon 0.908, 0.893); that is a 240-tile ensemble, not a fixed N = 24 result.

Training-seed noise at a fixed bag is small: ResNet-50 ABMIL on bag 0 over 5 training schedules: mean 0.687, sd 0.006, range 0.679 to 0.696; Phikon ABMIL 0.866, sd 0.004. Bag draw sd (0.027 ResNet ABMIL, 0.011 Phikon) is 4 to 3 times larger, so bag sampling, not training seed, is the main variance source in the fixed-bag design.

## How much of 0.680 vs 0.743 is bag sampling
Fact: ResNet-50 ABMIL on 10 fresh bags averages 0.716 (sd 0.027, range 0.676 to 0.762). Bag seed 0 (0.687) is 0.029 below that mean (about 1.1 sd); the 0.743 seen by the other agent lies 0.027 above it (about 1 sd) and inside the observed range (seeds 3 and 8 gave 0.762 and 0.747). So the 0.063 gap (0.680 to 0.743) is arithmetically about -0.029 (fixed bag below the 10-bag mean) and +0.027 (0.743 above it), from two single points; both ends are consistent with one distribution of mean 0.716, and I would quote ABMIL as 0.72 +/- 0.03 over bags. I did not reproduce the 0.743 run, so its CV and model-seed set-up is unknown to me; that the whole gap is bag sampling is therefore consistent with, not proven by, these data. Tile-mean is less affected (sd 0.015; 0.800 sits at the mean 0.802), so the declared-primary ABMIL figure sits at the low end of the bag-draw range (consistent with, not proven to be, a low draw). The heatmap audit separately found the 0.743 comes from drawing a different bag in each repeat and averaging, i.e. test-time ensembling (about 0.75 with 8 seeds). The conclusion that ABMIL is worse than tile-mean on ResNet-50 features holds: mean difference -0.086 across bag seeds, ABMIL below tile-mean in 10 of 10 seeds. It does not hold for Phikon (ABMIL 0.881 vs tile-mean 0.894, -0.014).

## Caveats and what was NOT checked
- Variance over bag seeds only. CV split seed, patient resampling and training seed were not varied together; the report's 5-CV-seed ABMIL (mean 0.699) and these bag-seed numbers are different slices, not additive.
- Phikon was pre-trained on TCGA slides: the Phikon advantage is TCGA-internal and may reflect exposure; no external test was possible (Part 2). Phikon licence (Owkin, non-commercial, research only) unchanged. Single patient cohort, 63 positives.
- No multiplicity correction; the ten bag seeds are not independent of the fixed patients.
- Model seed offsets for the control are 5 schedules per encoder, not 10 (time). The 3.4x speed-up came from `torch.set_num_threads(1)` (CPU oversubscription with other jobs); the seed-0 results are identical to the earlier default-thread run (ABMIL 0.687), so numerics were not affected there, but other seeds were not run both ways.
- The 0.743 run itself was not rerun or inspected. Leave-site-out and the nested-tuned ABMIL were not rerun with other bags.
- No new library logic was added (script reuses `msi.*`), so no new unit tests; full existing suite: `pytest tests`: 210 passed (79.6 s). No file outside `scripts/phase9_encoders_*.py` and `reports/phase9_encoders/` was edited.


Audit (reports/audit_phase9_encoders.md): PASS conditional; wording corrected. The Phikon advantage is TCGA-internal (Phikon was pre-trained on TCGA slides) and is not evidence of generalisation, whatever the "10 of 10 positive" count. The seed-bootstrap interval is a spread over bag draws on the same patients; do not quote it as the uncertainty of the Phikon gain. Use the patient-level intervals (+0.055 [0.016, 0.092] tile-mean, +0.110 [0.059, 0.161] ABMIL).
