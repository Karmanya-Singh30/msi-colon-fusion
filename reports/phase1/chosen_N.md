# Fixed per-patient tile count N (Phase 1, seed 0)

Source: `D:\Data\msi-colon\tables\patients.csv`, tile counts cross-checked against zip member names. 423 patients, zero-tile patients: none (asserted).

Tile counts per split and class (`tile_count_summary.csv`):

| image_split | image_label | n_patients | min | median | max | mean |
|---|---|---|---|---|---|---|
| test | 0 | 121 | 2 | 250.0 | 500 | 224.3 |
| test | 1 | 21 | 107 | 250.0 | 500 | 248.7 |
| train | 0 | 239 | 1 | 42.0 | 99 | 40.9 |
| train | 1 | 42 | 2 | 250.0 | 250 | 232.8 |

Patients with at least N real tiles, per candidate N (`kept = n_tiles >= N`):

| N | test_non_kept | test_MSIH_kept | train_non_kept | train_MSIH_kept | train_nonMSIH_retained_frac |
|---|---|---|---|---|---|
| 8 | 119/121 | 21/21 | 234/239 | 41/42 | 0.979 |
| 16 | 118/121 | 21/21 | 231/239 | 41/42 | 0.967 |
| 24 | 117/121 | 21/21 | 220/239 | 41/42 | 0.921 |
| 32 | 117/121 | 21/21 | 209/239 | 41/42 | 0.874 |
| 48 | 117/121 | 21/21 | 54/239 | 41/42 | 0.226 |
| 64 | 114/121 | 21/21 | 3/239 | 41/42 | 0.013 |
| 100 | 110/121 | 21/21 | 0/239 | 41/42 | 0.0 |

## Recommendation: N = 24
Rule (fixed before looking at results): the largest candidate N for which at least 90% of train non-MSIH patients have N real tiles.
Train non-MSIH is the binding group (mean 41 tiles, max 99) vs 233 mean for train MSIH, so N must sit inside the non-MSIH range; larger N would force heavy padding of exactly one class and recreate the bag-size shortcut. At N=24, 24 patients have fewer than N tiles: {('test', 0): 4, ('train', 0): 19, ('train', 1): 1} (split, label: count).

## Patients below N (options)
1. Drop them: rejected. They are almost all non-MSIH, so it removes cohort members based on a label-correlated quantity and silently changes the evaluation population.
2. Keep all their real tiles, variable bag size with masking: leaves bag size correlated with label for these patients.
3. Resample their tiles with replacement up to N (seeded), keep them in every training and evaluation fold: **recommended**. Bag size is then identical (N) for everyone, the `n_unique_tiles` of each is recorded (= `n_tiles` in `tile_counts.csv`), and a sensitivity analysis reruns the primary endpoint excluding patients with `n_tiles < N`. Limit: duplicated tiles carry no new information, so these patients' scores are noisier.
No patient is dropped from evaluation under any option used.

## bag_size_check (msi.eval.leakage)
Realised bag sizes after seeded subsampling without replacement to min(n_tiles, N), before any padding rule:
corr_label = 0.038, corr_split(test=1) = 0.042, passes = True.
For reference, raw unsubsampled tile counts: corr_label = 0.470, corr_split = 0.728, passes = False.
After the recommended resample-to-N rule every bag has size N, so the correlation is 0 by construction (not an independent finding).
