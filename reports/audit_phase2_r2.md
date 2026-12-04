# Phase 2 (image branch) audit, round 2

Auditor: fresh second auditor, 2026-12-05. Interpreter `.venv\Scripts\python.exe`, `PYTHONPATH=src`. No source, test or committed report edited; scratch scripts and outputs are in the session scratchpad (`rerun_extras.py`, `lso_check.py`, `tm5.py`, `fus.py`, `cmp.py`, `extras_rerun.json`). Nothing committed.

## Verdict: Phase 2 gate FAIL (narrow; numbers and code are clean, reporting is not)

The computations all reproduce and no test-fold peeking exists. Two checklist items are still not fully met because of reporting. First, the ABMIL numbers (0.63 / 0.680 / 0.699 / 0.706) are not explained together anywhere, and STATUS is stale. Second, the ABMIL per-site table has no minimum-positives rule. All fixes are prose or one-line.

## What I re-ran

| Check | Result |
|---|---|
| ABMIL extras, seeds 0 and 3 (copy of `run_abmil_extras.py`, only the seed loop changed) | seed 0 = 0.68699294532626 and seed 3 = 0.70656966490290, bit-identical to `abmil_extras.json`. |
| ABMIL leave-site-out (same run) | 0.6064 [0.5249, 0.6905], identical to the json. |
| Seeds 1, 2, 4 | Not re-run (about 100 s each). The json values for them are unverified, but the same code path reproduced 2 of 5 exactly. Mean and sd of the 5 values in the json recompute to 0.6989 / 0.0146. |
| Tile-mean 5 seeds (`run_baseline`, seed 0-4) | [0.8000, 0.7980, 0.7951, 0.7909, 0.7809], mean 0.7930, sd 0.0076. Matches `image_extras.json`. |
| Leave-site-out folds (`leave_site_out`) | For all 5 folds the train and test TSS sets are disjoint (overlap = empty set). Each of the 423 patients is tested exactly once. Test folds hold 8-18 MSI-H and 4-8 sites each. GroupKFold on the TSS code taken from the barcode. |
| Fusion ABMIL OOF re-derived from scratch (`abmil_base`, `repeated_cv` seed 0, 5x3, seed `1000*r+f`) | AUROC 0.67994, max abs diff vs `reports/phase5_fusion/oof_scores_fusion.csv` 2.9e-8. |
| Explanations repro (`reports/phase6_explain/abmil_oof_repro.csv` vs fusion `abmil` column) | 423 patients, max abs diff 7.7e-8, AUROC 0.67994 on both. Matches the README claim. I did not re-run `run_explanations.py` in full, because it writes into the reports tree. My independent re-derivation above plays the same role. |

## Code read: test-fold peeking

- `src/msi/models/abmil.py`: fixed epochs, no early stopping, no validation use. mu and sd are computed from `Xtr` tiles only (line 29) and then applied to `Xte`. `pos_weight` comes from `ytr`. Clean.
- `src/msi/fusion/bases.py` (`abmil_base`): same training loop. mu and sd come from `Xtr` only (line 26). The test bag is normalised with the train statistics. The attention entropy is computed on test bags only for triage and is not fed back into training. `tilemean_base` fits `StandardScaler` inside the pipeline on train rows. Clean.
- `scripts/run_image_baseline.py --nested`: the grid is scored on `inner_oof_split` of outer-train rows only (`tr_df = pat.iloc[tr]`), and `fit_predict(... X[te])` runs only after selection. No peeking. The grid was designed after seeing outer results (design-level adaptation). So 0.706 is optimistic and is disclosed in PLAN. (`if True:` at line 50 is dead code, harmless.)
- `scripts/run_abmil_extras.py`: no selection step. Each fold trains on train ids and predicts the test ids. Seed `1000*s+10*r+f` differs from fusion's `1000*r+f`, which is why seed 0 here (0.687) is not the fusion number (0.680). See finding F1.
- Residual, not peeking but relevant: the primary config (25 ep, wd 1e-2, d_h 32, drop 0.5) is one of the nested-grid corners. It was chosen after the image-only outer-fold results were seen. PLAN discloses this. The consequence is that every ABMIL AUROC of 0.68-0.70 is mildly optimistic relative to a truly pre-registered config. Only a held-out dataset would remove that, which this project does not have.

## Checklist

| # | Item | Verdict | Evidence |
|---|---|---|---|
| 1 | Tile-mean in 0.67-0.87 | PASS | 0.800 [0.734, 0.860], reproduced. The headline is split seed 0, the highest of 5 (0.781-0.800, mean 0.793). Say "mean 0.793" where hedging matters. |
| 2 | 5-seed variance | PASS on numbers, with a reporting caveat | Tile-mean sd 0.0076 (re-run). ABMIL 5 seeds mean 0.699, sd 0.0146, range 0.682-0.718 (2 of 5 re-run exactly). The seeds vary init, fold order and CV split. The bag draw stays fixed (N=24, seed 0). PLAN's "ensemble for uncertainty" is still not implemented and the PLAN line was not reworded. The 0.699 appears only in the json. No report or STATUS text cites it. |
| 3 | Bag-size correlation < 0.1 | PASS (vacuous, as in audit 1) | Every bag has length 24. The `n_unique` proxy is handled by the short-bag sensitivity (ABMIL 0.630 vs 0.637 excluding the 24 padded patients, and nested 0.706 vs 0.710; `reports/phase3/summary.json`). I did not recompute the `n_unique` correlations in this round. Audit 1 got 0.038 with label and 0.042 with split. The sensitivity run is present only for the fixed-40-epoch and nested ABMIL. It was NOT run for the declared primary config (0.680) or for tile-mean. |
| 4 | TSS-group performance and leave-TSS-group-out | PARTIAL | Leave-site-out now exists for both aggregators: tile-mean 0.714 [0.640, 0.787] vs 0.800 CV, and ABMIL 0.606 [0.525, 0.690] vs 0.680-0.699 CV. The ABMIL lower bound is 0.525, close to chance, and this is not narrated anywhere. The per-site tables are unchanged: `reports/phase3/abmil_per_site.csv` still scores sites with 1 MSI-H (AG 0.94, AY 0.22, DC 0.00) with no minimum-positives rule or flag. The genomics code has `min_pos=3` in `site_table`, but the image side did not adopt it, and `image_extras.json` still says "13 sites with AUROC". Audit 1 asked for this (fix 8). |
| 5 | Caches reproducible | PASS (numeric, not bitwise), carried from audit 1, not re-tested | Not repeated this round. |
| 6 | CIs | PASS with caveat | AUROC CIs everywhere. AUPRC and sens90 CIs exist in the fusion table, not in the image tables. The 5-seed values have sd only. |
| 7 | No test-fold info (code read) | PASS | See the code read above, incl. standardisation on train tiles only. |
| 8 | Pre-registration honesty and ABMIL multiplicity | PARTIAL, causes the FAIL | PLAN section 1 "Disclosure" is good and says what it needs to: the primary config was fixed after image-only results, before fusion, and the tile-mean swap was reverted. See F1-F3 for the gaps. |
| 9 | Tile-split inflation rung | PASS | `image_extras.json`: tile-level split 0.901 [0.852, 0.946] vs patient-level tile logistic 0.718 [0.646, 0.786]. Single seed. The comparator (0.718) is not the tile-mean 0.800, so the ladder row label "tile logistic" is correct, and `ladder_table.csv` labels it so. I did not rerun this script because it overwrites `reports/phase3/*`. Audit 1 reproduced it. |
| 10 | Encoder benchmark stays secondary | PASS | `reports/phase3_encoders/README.md` says "secondary comparisons only", NOT used to pick the primary, notes TCGA in pre-training, single seed, one aggregator, 2 uncorrected contrasts. PLAN says Phikon is "never the primary". The fusion variant with Phikon is labelled secondary in `run_fusion.py` (`fuse_phikon_gen`). No promotion found. |

## Findings on the multiplicity of ABMIL numbers (item 8)

There are four different ABMIL image-only AUROCs, and they are not reconciled in one place:

| Number | What it is | Where it appears |
|---|---|---|
| 0.630 [0.547, 0.709] | 40 ep, wd 1e-3, d_h 128, drop 0.25 (the first, pre-fix config) | `reports/phase3/image_baselines.csv`, PLAN disclosure ("0.63-0.69") |
| 0.706 [0.629, 0.778] | nested-tuned grid, 6 points chosen per fold | `reports/phase3_nested`, STATUS line 33 |
| 0.680 [0.600, 0.758] | declared primary config, repeated_cv seed 0, fold seed `1000*r+f` | `reports/phase5_fusion/models.csv`, PLAN disclosure, phase6 README |
| 0.699 (sd 0.015, 5 CV seeds, range 0.682-0.718) | same config, seed schedule `1000*s+10*r+f` | `reports/phase3/abmil_extras.json` only |

- **F1 (reporting).** 0.680 and 0.699 are the same config. The 5-seed run's seed 0 (0.687) is not the 0.680, because the seed schedule and the fold seeds differ. Nothing says so, so a reader sees 0.680 vs 0.687 for "seed 0" with no explanation. The honest statement is "0.680 is one draw from a distribution with mean 0.699 and sd 0.015".
- **F2 (stale STATUS).** `.planning/STATUS.md` was last edited before fusion. Its image-only headline is "ABMIL nested-tuned 0.706", and it does not mention that the primary used downstream is 0.680, nor the 5-seed or leave-site-out results. It still says "Pre-registered primary image aggregator stays ABMIL" with no pointer to the config disclosure.
- **F3 (no README in `reports/phase3` or `reports/phase3_nested`).** The two folders hold different ABMIL variants and there is no prose saying which is primary. The fusion README note ("differs from `reports/phase3`") does not give the numbers.
- **F4 (hedging of image-only claims).** Where the claims are made (STATUS, phase6 README), they are hedged well: "weak", "ABMIL < tile-mean is a reported negative result", "limits every explanation". I found no overclaim. However, none of the prose states that the 0.68-0.70 is from a config chosen after seeing outer-fold results (optimistic bias), apart from PLAN section 1. The phase6 README and fusion README should carry one line pointing to the PLAN disclosure.
- **F5 (aggregator line in PLAN).** "ABMIL ... 5 seeds; ensemble for uncertainty" is still in PLAN. The 5 seeds exist now. No ensemble was built. The line should say so.
- **F6 (leave-site-out of the primary is near chance).** ABMIL 0.606 [0.525, 0.690]. Any statement that the image branch "generalises across sites" would be unsupported. None was found, but the number should be stated next to the 0.68-0.70.

## Ranked required fixes (all reporting-level, no re-computation needed)

1. Write `reports/phase3/README.md` (and a one-line pointer in `phase3_nested`) with the 4-row table above. State that 0.680 and 0.699 are the same config under different seed schedules, that the primary used in Phases 4-6 is that config, that its mean over 5 CV seeds is 0.699 (sd 0.015), and that its leave-site-out AUROC is 0.606 [0.525, 0.690] vs tile-mean 0.714. Add "config chosen after seeing outer folds; AUROC is optimistic".
2. Update `.planning/STATUS.md` with the same facts. Replace the image-only headline so the primary (0.680) is not displaced by the nested 0.706.
3. Add a minimum-positives rule (3 or 4, as in `site_table`) to the image per-site tables and drop AG, AY, DC and other 1-positive sites from "13 sites with AUROC". Or flag them in the csv (add an `n_pos<3` column).
4. Reword PLAN "5 seeds; ensemble" to "5 CV seeds; no ensemble".
5. Run the short-bag sensitivity (exclude the 24 padded patients) for the declared primary ABMIL config and for tile-mean, or state that it exists only for the earlier configs.
6. Optional: add the 5-seed numbers to `reports/phase5_fusion/README.md` and the phase6 README header as a one-line caveat on the 0.680.

## Not checked

- ABMIL seeds 1, 2, 4 were not re-run.
- The bag-size `n_unique` correlations were not recomputed. Short-bag sensitivity is read from `summary.json`.
- Cache reproducibility from seed and the tile-split rung were not re-run this round.
- The full `run_explanations.py` was not executed. I verified its OOF output against my own re-derivation.
- Git timing of the config fix (that `ABMIL_CFG` was fixed before any fusion result) is taken from PLAN and commit order (0513407 is the fusion commit, after the image commits). I did not check intermediate timestamps.
