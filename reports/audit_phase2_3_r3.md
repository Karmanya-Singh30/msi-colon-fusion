# Audit round 3: Phase 2 (image) and Phase 3 (genomics + leakage ladder)

Auditor: fresh third auditor, 2026-12-05. Interpreter `.venv\Scripts\python.exe`, `PYTHONPATH=src`. Nothing edited except this file; nothing committed. Scratch computations were inline (no files written).

## Verdict
- **Phase 2 (image): PASS.** Every round-2 required fix is done or honestly disclosed. Two doc-only nits remain (below, N1, N2). Neither affects a number.
- **Phase 3 (genomics + ladder): PASS.** All five round-2 fixes done. Remaining items are cosmetic (N3-N5).
- No computation needs re-doing. All remaining items are doc-only.

## What I re-ran (all matched the committed files)
| Check | Result |
|---|---|
| Short-bag sensitivity from `reports/phase5_fusion/oof_scores_fusion.csv`, excluding the 24 `n_tiles<24` patients (399 kept, 62 MSI-H; 1 MSI-H excluded) | ABMIL 0.6799 -> 0.6868; tile-mean 0.8000 -> 0.8076; gen 0.9307 -> 0.9288; fusion 0.9280 -> 0.9267. Bit-identical to `short_bag_sensitivity.json` and to the numbers in `reports/phase3/README.md`. |
| ABMIL 5-seed numbers | mean 0.69887, sd 0.01459 (ddof=1), range 0.6822-0.7181 from `abmil_extras.json`. Matches README "0.699 (sd 0.015, range 0.682-0.718)" and "seed 0 there is 0.687". Leave-site-out 0.606 [0.525, 0.690] matches. Tile-mean LSO 0.714 and sd 0.008 are taken from the earlier-audited `image_extras.json`; not re-run. |
| Per-site min-positives files | `abmil_per_site_minpos3.csv` and `tilemean_per_site_minpos3.csv`: 34 sites, 26 flagged `low_pos`, 8 scored (A6, AA, AD, CK, CM, D5, F4, G4). Zero scored sites with `n_pos<3`; zero eligible sites (`n_pos>=3`, `n>=10`) left blank. Matches README "8 of 34". |
| Figure table vs source CSVs | `ladder_table.csv` rung 3 / 4 / 5 / 6 / primary strict equal `reports/phase4/ladder.csv` (0.9307, 0.9461, 0.9407, 0.9729, 0.9452, same CIs). Rung 3b equals `ladder_all.csv`/`proxy_sensitivity` `r3_noMSIprone_lr` (0.8438 [0.7747, 0.9005]). TMB alone 0.9639 equals `implicit_tmb.csv`. Rungs 1-2 (0.901, 0.718) equal `image_extras.json` figures quoted in the README. |
| TMB numbers in `phase4b/README.md` sec. 4 | Spearman ranges (0.37-0.52 overall) and residualised AUROCs (r3 0.623, r4 0.814, r4f 0.887, primary 0.716, no-MSI-prone 0.452) match `implicit_tmb.csv`. |
| Not re-run | Rung 3/4/6 model refits, POLE counts, ABMIL seeds (round 2 reproduced these bit-for-bit and no model code changed in the two fix commits; `git show --stat` shows only docs, CSV/JSON, figure script). |

## Round-2 Phase 2 required fixes
| # | Fix | Verdict | Evidence |
|---|---|---|---|
| 1 | `reports/phase3/README.md` with the 4-number ABMIL table; 0.680 vs 0.699 same config; primary = that config; LSO 0.606 vs tile-mean 0.714; "optimistic" | PASS | Table present with all four rows. States seed-schedule difference, "optimistic-by-selection", LSO with "near chance at the lower bound". No pointer file in `phase3_nested` (the round-2 ask was "one-line pointer"); README row for 0.706 names the folder, so this is cosmetic. |
| 2 | STATUS: primary 0.680 not displaced by 0.706 | PARTIAL, cosmetic | The 2026-12-05 block (line 40) states primary 0.680 / 0.699 sd 0.015 / LSO 0.606 and calls 0.706 optimistic. But line 33 still headlines "ABMIL nested-tuned 0.706" with no caveat in that bullet, and the file header still says "Updated: 2026-12-04". A reader of the whole file is not misled. See N2. |
| 3 | Minimum-positives rule on image per-site tables | PASS for the image tables; PARTIAL for fusion | `_minpos3.csv` files verified. README says not to quote the originals. The Phase 5 `reports/phase5_fusion/per_site_auroc.csv` was not in scope but still scores 13 sites per model, 5 of which have `n_pos<3`, and its README still says "13 evaluable TSS groups". See N1. |
| 4 | PLAN "5 seeds; ensemble" reworded | PASS | PLAN line 37: "5 seeds (no ensemble was built; uncertainty uses 3-repeat variance and attention entropy)". Residual: PLAN line 66 (Phase 5 task list) still says "ensemble variance plus attention entropy". Cosmetic; line 37 clarifies what was built. |
| 5 | Short-bag sensitivity for declared primary ABMIL and tile-mean | PASS | Re-run, matches. Done on fusion OOF (same folds as the declared primary). No material change (<0.01). |
| 6 | Caveat on 0.680 in phase5_fusion and phase6_explain READMEs (optional in round 2) | FAIL (doc-only, optional) | grep for optimistic / 0.699 / 0.606 / post hoc / disclos / phase3/README in both files: zero hits. Phase 5 only says "declared config ... differs from reports/phase3". Phase 6 says "pre-registered ABMIL" and "The image model is weak (AUROC 0.68)", with no note that the config was chosen after image-only results. Disclosure exists in PLAN, STATUS and `phase3/README.md`, and Phase 6 does hedge ("weak", FAIL verdict, "no explanatory claim"). See N1. |

## Round-2 Phase 3 required fixes
| # | Fix | Verdict | Evidence |
|---|---|---|---|
| 1 | STATUS line 35: remove "mostly hypermutation signal"; add multiplicity caveat; point to phase4b | PASS | Line 35 now: "+0.007 ... unadjusted only: fails after 6-comparison correction and for enet/hgb; see reports/phase4b" and "lower bound, not proof of 'mostly hypermutation'". The phrase survives only inside a negation. grep for "mostly hypermut" and "hypermutation signal" finds nothing else outside the audits. |
| 2 | Figure/table: TMB-alone, proxy-ablated point, strict-consistent rung 4, relabel, retitle, single-seed note | PASS | Viewed `ladder.png`. Title: "strict rungs still carry MSI/hypermutation proxies". Rows 3 and 4 labelled "no direct label-defining features; still proxy-bearing". Rows 3b (0.844), 4b (0.946), TMB alone (0.964, red diamond, "no CI"). Footnote: rungs 1-2 single-seed tile logistic, NOT comparable to tile-mean 0.800 or ABMIL; 3b, 4b, TMB post hoc. Not plotted: the auditor's 0.809 (disclosed in README text, not builder-verified). Rows 4 and 4b are identical by construction and the README says so. |
| 3 | Resolve rung 4 | PASS (option b) | README: "ladder figure uses the original rung 4 (4b plotted alongside it). Cite the strict-consistent list ... Neither is proxy-free." One sentence in sec. 2(b) ("the one to cite as rung 4") reads slightly against the bullet below it, but the bullet explains. `rung_features` and the `MSH3_expr in F[4]` test are unchanged. AUROCs identical, so the contradiction is labelling only. |
| 4 | Disclose residual proxies | PASS | README sec. 2 bullets: PTEN/PIK3R1/NF1/FBXW7 (0.809, explicitly flagged as auditor's run, not builder-verified); RNF43/LY6G6D/AXIN2/LRRFIP2/MSH4/immune/sex/goblet genes; sex and marker genes not load-bearing (0.946-0.949), MSI-associated genes not ablated. Honest about what is unverified. |
| 5 | TMB wording; ID2 visible; mark phase4 per-site and POLE files superseded | PASS | TMB: "lower bound ... NOT proof ... linear residualisation ... not guaranteed to be conservative ... bounds, not an attribution". ID2 is now a visible bullet ("Known guard defect"). `reports/phase4/SUPERSEDED.txt` names `per_site_auroc.csv`, `pole_case.csv`, `implicit_tmb.csv` and their replacements. The old files themselves are not renamed, only listed in the marker. |

## Hunt for new inconsistencies
- Numbers: every number I checked in `phase3/README.md`, `phase4b/README.md` sec. 4-5 and the figure table agrees with a results file. No stale number found.
- "0.706 as primary": nowhere. Appears only as "nested, optimistic" (README, PLAN disclosure) and in STATUS line 33 without the adjective (N2).
- "mostly hypermutation": gone (negated form only). "ensemble": only PLAN line 66 (N4).
- Unqualified "strict": STATUS line 35 says "strict rung 3 AUROC 0.931" without a qualifier in the same sentence; line 41 and PLAN lines 44-45 qualify it. phase5/6 READMEs say "declared strict primary" / "rung-3 strict logistic" and phase6 carries the "frameshift targets in MSI tumours" caveat. Cosmetic.
- Script comment `scripts/run_genomics_fix.py:127` still says "upper bound on adjustment" (contradicts README wording). Code comment only.
- README sec. 4 "near chance for the 16-gene panel (0.45)": the 0.45 is the panel minus 24 MSI-prone genes (16 genes remain), so the phrase is correct but terse. Fine.

## Remaining items (all doc-only)
- **N1 (Phase 2, optional but the caller asked):** add one line to `reports/phase5_fusion/README.md` and `reports/phase6_explain/README.md`: "ABMIL config fixed after image-only results (0.680 here; 5-seed mean 0.699, sd 0.015; leave-site-out 0.606 [0.525, 0.690]); optimistic by selection, see reports/phase3/README.md and PLAN section 1." Replace "pre-registered ABMIL" in phase 6 with "declared ABMIL (aggregator pre-registered, hyperparameters not)". Also in Phase 5 README either apply the n_pos<3 rule to `per_site_auroc.csv` or add "5 of the 13 sites have fewer than 3 positives; do not quote per-site values".
- **N2:** STATUS line 33: add "(optimistic, designed after outer-fold results; see line 40)". Update the "Updated:" header date.
- **N3:** `phase3_nested`: one-line pointer to `reports/phase3/README.md` (no README there).
- **N4:** PLAN line 66 "ensemble variance" -> "3-repeat variance".
- **N5:** Fix the "upper bound" comment at `scripts/run_genomics_fix.py:127`. Add "(post hoc)" and a qualifier to STATUS line 35 "strict rung 3".

## Not checked
- ABMIL seeds 1, 2, 4, rung model refits, POLE counts, tile-split rung, caches were not re-run this round (reproduced bit-identical in round 2; no code changed since).
- Gene-level proxy biology (provenance of the 24 MSI-prone genes, 0.809 result) is from earlier audits, not independently verified here.
- Did not run the test suite.
- ABMIL per-site scored AUROCs (8 sites, range 0.49-0.85, CM 0.494) are not narrated in the README. Not wrong, just not discussed; the LSO result carries that message.
