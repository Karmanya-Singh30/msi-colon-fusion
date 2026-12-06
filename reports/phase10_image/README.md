# Phase 10 image-only: more tiles, Phikon-v2, ensemble, nested ABMIL (TCGA CRC, 423 patients, 63 MSI-H)

**Result in one line: nothing beat the existing 24-tile Phikon primary (0.886). All-tile Phikon 0.885, Phikon-v2 0.877, ensemble 0.884, nested ABMIL 0.885 (identical to C1: LR won all 15 outer folds). Paired differences vs the 24-tile baseline are -0.001 to -0.009, CIs about +/-0.025 to +/-0.03. We did not raise the honest AUROC.** Protocol was written first: `PROTOCOL.md`. All numbers are TCGA patient-level CV, not external, and Phikon/Phikon-v2 were pretrained on TCGA slides (no labels), so none is fully unseen.

## Results (repeated 5x3 patient CV, `repeated_cv(pat,5,3,0,site="tss")`, scores averaged over 3 repeats; CI = patient bootstrap 2000; prevalence 0.149, always-MSS accuracy 0.851)
| Candidate (K=4 declared, all shown) | AUROC [95% CI] | AUPRC | Bal.acc | MCC | Acc | AUROC TEST-split only | diff vs 24-tile Phikon [95% CI; Bonf-4 CI]; Holm p | diff vs ResNet-50 tile-mean (0.800) [CI] | diff vs ResNet-50 ABMIL (0.687) [CI] |
|---|---|---|---|---|---|---|---|---|---|
| Baseline: Phikon, 24 tiles, tile-mean, C=0.1 (reproduced 0.886, matches stored OOF to 1e-6) | 0.886 [0.833, 0.928] | 0.672 | 0.785 | 0.440 | 0.779 | 0.892 | - | +0.086 [0.039, 0.137] | +0.199 [0.130, 0.270] |
| **C1 PRIMARY** Phikon v1, ALL tiles, mean+std, LR, C inner CV | 0.885 [0.830, 0.931] | 0.665 | 0.798 | 0.484 | 0.820 | 0.891 | -0.001 [-0.025, 0.023]; [-0.032, 0.031]; 1.0 | +0.085 [0.038, 0.135] | +0.198 [0.128, 0.269] |
| C2 Phikon-v2, ALL tiles, mean+std, LR | 0.877 [0.823, 0.923] | 0.673 | 0.801 | 0.485 | 0.817 | 0.888 | -0.009 [-0.039, 0.022]; [-0.048, 0.031]; 1.0 | +0.077 [0.029, 0.128] | +0.190 [0.122, 0.259] |
| C3 ensemble (mean prob of C1, C2) | 0.884 [0.830, 0.930] | 0.677 | 0.792 | 0.468 | 0.809 | 0.898 | -0.002 [-0.028, 0.025]; [-0.036, 0.033]; 1.0 | +0.084 [0.037, 0.135] | +0.197 [0.129, 0.266] |
| C4 nested ABMIL-vs-LR (Phikon, all tiles) | 0.885 [0.830, 0.931] | 0.665 | 0.798 | 0.484 | 0.820 | 0.891 | -0.001 [-0.025, 0.023]; [-0.032, 0.031]; 1.0 | +0.085 | +0.198 |
| diag: plain ABMIL, all tiles (not a candidate) | 0.875 [0.817, 0.924] | 0.689 | 0.785 | 0.461 | 0.809 | 0.886 | -0.011 [-0.034, 0.011] | +0.075 | +0.188 |
| ref: ResNet-50, 24 tiles, tile-mean (stored) | 0.800 [0.734, 0.860] | 0.454 | - | - | - | 0.786 | -0.086 [-0.137, -0.039] | | |
| ref: ResNet-50, 24 tiles, ABMIL, declared cfg (stored; report headline 0.680 uses another model-seed schedule) | 0.687 [0.611, 0.762] | 0.349 | - | - | - | 0.655 | -0.199 | | |

Thresholded metrics: threshold picked on inner-CV OOF of the training patients (max balanced accuracy), per outer fold, metrics per repeat then averaged. Accuracy is below always-MSS (0.851) for every candidate; the model is a ranker, not a calibrated classifier here. Holm over the 4 candidates (all p_adj = 1.0); no candidate differs from the baseline. C chosen by inner CV: C1 in {1e-3 ... 1.0} (varies by fold, mostly small), C2 in {1e-3, 3e-3, 1e-2}. Selecting the best of K candidates on the same patients is optimistic; the largest number (0.886) is the baseline anyway.

## Controls: the all-tile design is confounded by bag size (this is the main finding)
- Official TRAIN was undersampled by Zenodo: MSS-train median 42 tiles, MSI-H-train 250; TEST 250 in both classes.
- **log(n_tiles) alone gives AUROC 0.833 [0.788, 0.872]** in this CV (0.98 within TRAIN-split patients, 0.52 within TEST-split). So any all-tile gain could not have been credited to image content; the all-tile numbers are comparable to the 24-tile one only because Phikon's signal is real. With a 40-tile cap the n_tiles-only model falls to 0.574.
- Within-class Spearman(score, n_tiles) for C1: -0.035 (MSS), +0.030 (MSI-H): Phikon scores do not track bag size. For the ResNet-50 all-tile control, MSS rho = 0.286.
- Capped-bag control (Phikon, mean+std over min(n,40) random tiles, bag seeds 0..4, all reported): AUROC 0.881, 0.869, 0.877, 0.885, 0.886 (mean 0.880, sd 0.007). Same level as all tiles and 24 tiles: **no gain from more tiles was detected for Phikon at this n** (CI about +/-0.03 with 63 positives and one split seed, so a gain below about 0.03 cannot be excluded).
- TEST-split AUROC (balanced bag sizes, 142 pts, 21 MSI-H, wide CI) is 0.89 for baseline, C1, C2, C3 alike.
- ResNet-50 all-tile mean+std LR: AUROC 0.897 [0.852, 0.935] (TEST-split 0.887 vs 0.786 at 24 tiles). ResNet-50 all-tile reaches 0.897, but this is confounded by bag size (MSS rho 0.29) and is not evidence that more tiles help; in addition this run has the bag-size confound (MSS rho 0.29) and is a control outside K, not a candidate. It does not change the Phikon conclusion. I did not investigate further.

## Label sensitivity (scoring only, models not retrained; repo label files only; labelled sensitivity analysis, NOT the headline)
Sources: `image_label` (Zenodo) vs `independent_msi_label` (cBioPortal MANTIS > 0.4; 421 with a value) and MSIsensor >= 3.5. 13 patients dropped for subset A (11 discordant + 2 missing) -> n=410 (60 MSI-H); subset B (all three agree) n=405 (58 MSI-H). The subset removes label noise and also the hardest cases, so it is optimistic.
| | Full (headline) | A: image=MANTIS label | B: all 3 agree | vs MANTIS label (n=421) |
|---|---|---|---|---|
| Baseline 24 tiles | 0.886 | 0.904 [0.864, 0.942] | 0.909 [0.871, 0.944] | 0.862 [0.807, 0.912] |
| C1 | 0.885 | 0.904 [0.861, 0.942] | 0.903 [0.859, 0.942] | 0.864 [0.808, 0.913] |
| C2 | 0.877 | 0.895 [0.848, 0.935] | 0.893 [0.846, 0.935] | 0.860 [0.805, 0.909] |
| C3 | 0.884 | 0.903 [0.859, 0.940] | 0.901 [0.857, 0.942] | 0.865 [0.809, 0.913] |
| C4 | 0.885 | 0.904 [0.861, 0.942] | - | - |
| ResNet-50 24-tile tile-mean | 0.800 | 0.817 | 0.817 | 0.785 |

## Commands (repo root, `.venv/Scripts/python.exe`)
- Phikon-v2 download (public, `token=False`, 1.21 GB, safetensors): `snapshot_download("owkin/phikon-v2", token=False, local_dir="D:/Data/msi-colon/models/phikon-v2")`
- Features: `scripts/phase10_image_extract_v2.py` -> `D:/Data/msi-colon/features/phikon-v2` (423 patients, 51,918 tiles, 1024-d float16, 224 centre crop, CLS; about 16 min at 53 tiles/s on the RTX 4050).
- Run: `scripts/phase10_image_run.py` (`--no-abmil` skips C4); fold results cached in `folds_*.pkl`; outputs `results.json`, `table.csv`, `oof_scores.npz`; `results_noabmil.json` is the earlier partial run (identical numbers for the shared rows). Logs: `run_full.out`, `extract_v2.out`.
- Tests: `pytest tests/image2` -> 5 passed (pooling incl. n=1, inner-CV C selection, threshold selection, ensemble, masked-ABMIL padding invariance). Library: `src/msi/image2/{core,encoders,abmil_mask}.py`. No file outside `reports/phase10_image/`, `scripts/phase10_image_*.py`, `src/msi/image2/`, `tests/image2/` was edited.

## Models and licences
- Phikon v1 (owkin/phikon): Owkin non-commercial licence, iBOT on TCGA only.
- Phikon-v2 (owkin/phikon-v2): "Owkin non-commercial licence" (`LICENSE.pdf` in the repo, model card `license: other`); pretrained on PANCAN-XL = TCGA (29,502 WSI) + CPTAC + GTEx, self-supervised. I saved the card/LICENSE.pdf only on D: with the weights; I did not read the PDF text itself (only the model card line).
- **H-optimus-0: NOT RUN.** Gated ("auto" gate): anonymous request returned 401 GatedRepoError. No account, token, click-through or mirror used. Needs the user to accept the gate on their own HF account if wanted (4.5 GB `pytorch_model.bin`, a pickle: load with care).

## Deviations from PROTOCOL.md and what was not checked
- Control numbering in the code/tables (CTRL1 n_tiles, CTRL4 ResNet all-tile, CTRL5 capped n_tiles, `caps` = cap-40) differs from the protocol's list; the content is the same set. The capped-bag n_tiles control was added to the protocol's "repeated on capped size" sentence and is reported.
- ABMIL uses 5 inner folds, `ABMIL_CFG` unchanged, padded batches of 16 with a mask (not batch size 1); model seed 10*repeat+fold; ran in 7 min (time cap not hit). LR won all 15 outer folds, so C4 == C1.
- Thresholded metrics were not computed for the stored ResNet-50 references (no inner-OOF available).
- Not checked: other tile/crop choices, external validation (none; CPTAC untouched), UNI/CONCH/Virchow (gated), seed variance of the C selection and inner folds, multiple CV split seeds (one split seed; CV noise with 63 positives is about +/-0.03), why ResNet-50 benefits from all tiles (bag-size confound not separated), per-site (TSS) analysis, FFPE/frozen check.
- Phikon-v2 was run exactly as extracted once; no per-candidate tuning beyond the inner-CV C grid.

Added after audit (reports/audit_phase10_image.md, PASS conditional): inner CV folds are not grouped by site, so inner AUROC may be slightly optimistic; in C4 LR's inner AUROC is the best of 11 C values while ABMIL is a single fixed config, which favours LR (plain ABMIL, 0.875, is shown). Phikon 0.886 is an exploratory post hoc encoder comparison; the pre-registered primary stays ABMIL ResNet-50 0.680.
