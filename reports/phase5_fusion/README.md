# Phase 5 fusion (nested late fusion), N=423, 63 MSI-H, 3 repeats x 5 folds, same folds as image/genomics models

> ABMIL caveat: the ABMIL config (epochs 25, wd 1e-2, d_h 32, drop 0.5) was fixed after the image-only ABMIL results were seen and before any fusion result, so 0.680 here is optimistic by selection. 5-seed mean 0.699 (sd 0.015); leave-site-out 0.606 [0.525, 0.690]. See reports/phase3/README.md and PLAN.md section 1.
> Per-site AUROCs in per_site_auroc.csv include sites with fewer than 3 positives (5 of the 13); treat them as anecdotal.

Run: `PYTHONPATH=src python scripts/run_fusion.py`. Tests: `pytest tests/fusion`.

Design: per outer fold, inner 3-fold OOF scores on outer-train patients only -> logistic stacker (StandardScaler + L2, C=0.1, inputs = logits of the two scores) -> base models refit on the full outer-train set -> outer test scored -> stacker applied. Fixed, untuned configs: ABMIL (resnet50, N=24, epochs 25, wd 1e-2, d_h 32, drop 0.5, lr 2e-4); strict genomics = rung 3 logistic panel (`make(F3,"lr")`, declared strict primary).
Note: ABMIL here uses this declared config, so it differs from `reports/phase3` (epochs 40, wd 1e-3).

Files: `models.csv` (AUROC/AUPRC/sens@90 with bootstrap CI), `comparisons.csv` (paired bootstrap, A minus B), `per_site_auroc.csv` (13 evaluable TSS groups, n>=10 and both classes), `stack_coefs.csv` / `stack_coef_summary.csv` (15 outer folds; coefficients in standardised-logit units), `triage_risk_coverage.csv`, `oof_scores_fusion.csv`, `oof_long.csv`.

Triage: fused abmil+gen score; uncertainty = variance of fused logit across the 3 repeats, mean ABMIL normalised attention entropy, or the sum of the two ranks; the most uncertain x% are referred, sens@90% spec is computed on the remainder. Random referral is the mean of 200 draws. The remainder keeps fewer MSI-H patients (see `pos_remaining`); sens@90 on 25-50 positives is noisy and has no CI here.

## Results (audit r1 fix F1, F3)
- Planned primary, fusion minus ABMIL image-only: +0.248 [0.172, 0.328] (`comparisons.csv`). This gain is entirely the genomic branch: genomics alone beats ABMIL by +0.251 [0.169, 0.333].
- Key comparison, fusion minus strict genomics alone: -0.003 [-0.023, 0.016]. **Null: the image adds nothing measurable beyond genomics.** The same holds for tile-mean (+0.007 [-0.021, 0.036]) and Phikon (+0.019 [-0.011, 0.054], exploratory) as the image branch.
- Stack weights (mean over 15 outer folds, standardised-logit units): ABMIL 0.24 (sd 0.07), genomics 1.33 (sd 0.13). The stacker leans on genomics.
- Proxy caveat: "strict" genomics still carries MSI-correlated proxy genes (0.844 without the 24 MSI-prone genes, see `reports/phase4b`), so the fused score is not a purely independent-of-label-biology result.
- Triage shows no clear gain over random referral: at most 1-2 AUROC/sens points at 10-20% referral, at or below random at 40-50%. Referral removes positives, so metrics on the remainder rise partly by construction. "Tests saved at fixed sensitivity" was NOT computed.
