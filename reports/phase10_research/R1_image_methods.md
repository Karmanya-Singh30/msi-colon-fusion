# R1: Raising honest image-only MSI-H AUROC on TCGA-CRC (student scale)

Research date: 2026-12-06. Web only; nothing downloaded.
Tags: [V] = verified on a page fetched this session; [M] = from memory, NOT re-verified (check before citing).

## Bottom line
- Your gap is mostly encoder + tile count, not the classifier. ResNet-50/ImageNet is the weak link. Phikon at 0.88 already sits in the range that frozen foundation features give on ~200-420 patient TCGA-CRC cohorts.
- Realistic honest target in patient-level CV on TCGA-CRC alone: 0.85-0.90 (maybe 0.90-0.93 with a stronger encoder + all tiles + MIL). 0.92-0.96 in the literature uses thousands of patients (Echle, Wagner, Saillard) and is not reachable at n=423 with 63 positives. Expect +/- 0.03-0.04 CV noise (63 positives).

## 1. Openly downloadable encoders (gating / licence)
| Encoder | Gating | Licence | MSI evidence |
|---|---|---|---|
| Phikon (owkin/phikon, ViT-B iBOT, TCGA-only pretrain) | none [M] | Owkin non-commercial [M] | You measured 0.88. Neidlinger benchmark: Phikon lowest-ranked of top group, avg AUROC 0.65 vs CONCH ~0.71 over all tasks [V] |
| Phikon-v2 (ViT-L DINOv2, PANCAN-XL = TCGA+CPTAC+GTEx) | none, direct download [V] | Owkin non-commercial [V] | Paper arXiv 2409.09173 claims better than v1 [V title only]. CAVEAT: pretraining used TCGA (and CPTAC) slides, so TCGA CV is not fully "unseen" (self-supervised, no labels, but disclose it) |
| H-optimus-0 (ViT-g, 1536-d) | click-through "share contact info" only, no approval wait [V] | Apache-2.0 [V] | Top-tier in several benchmarks (Bareja 2026 list it with Virchow2/UNI/UNI2/GigaPath) [V]; MSI-specific number not checked. 1.1B params: fp16 inference on a consumer GPU is feasible but slow; extract once, cache |
| CTransPath (Swin-T, Wang 2022) | none, weights via GitHub/Drive [M] | GPL-3 / non-commercial [M] | Strong at MSI in Wagner 2023 (their backbone) [M]; needs custom timm fork, a bit fiddly |
| UNI / UNI2-h (MahmoodLab) | gated, manual approval [M] | CC-BY-NC-ND 4.0 [M] | Virchow2/UNI best linear probes on CRC MSI-H: 0.861 / 0.855 AUROC, n=206 TCGA-CRC-DX [V] |
| CONCH, Virchow/Virchow2, Prov-GigaPath | gated (approval) [M] | NC / restricted [M] | CONCH best overall in Neidlinger [V]; Virchow2 0.861 [V] |
Practical: no-approval options are Phikon-v2, H-optimus-0, CTransPath. Approval-based UNI usually granted for academic email in days; worth requesting in parallel since it is free.

Key published comparators (same task, small TCGA-CRC):
- Nguyen et al., Computers 15(9):626, 2026, https://www.mdpi.com/2073-431x/15/9/626 [V]: 9 frozen encoders, TCGA-CRC-DX n=206 (82 MSI-H), mean-pooled embeddings + logistic regression. Virchow2 0.861, UNI 0.855, Phikon 0.822, CONCH 0.816; pathology encoders mean 0.827 vs conventional backbones (ResNet18/50, ViT-B, ConvNeXt) 0.773. Removing 15 label-discordant patients lifted Virchow2 to 0.926, UNI 0.928, Phikon 0.890. External CPTAC-COAD (105 pts, 24 MSI-H): UNI probe 0.859, CONCH attention-MIL 0.880.
  -> Note: conventional ~0.77 and Phikon ~0.82-0.89 matches your ResNet 0.68-0.72 / Phikon 0.88 pattern.
  -> Label quality matters as much as encoder: check your MSI label source (MANTIS vs MSIsensor vs clinical/MSI-PCR). Dropping discordant labels gave +0.07. Cheap and honest if you report both.
- Neidlinger et al., Nat Biomed Eng 2025 (PMC13279263), https://pmc.ncbi.nlm.nih.gov/articles/PMC13279263/ [V]: 19 foundation models, 13 cohorts. CONCH best overall, Virchow2 second; ensemble CONCH+Virchow2 beat single models in 55% of tasks; "data diversity outweighs data volume". ABMIL averaged only ~0.01 AUROC below their transformer aggregator across 31 tasks.

## 2. Tiles per patient and aggregation
- Facts [V]: Nguyen 2026 found no consistent gain from nonlinear classifiers or attention-MIL over mean-pool + logistic regression at n=206. Neidlinger: ABMIL vs transformer aggregator differ by ~0.01.
- Interpretation (mine, [uncertain]): at 63 positives the aggregator is not the bottleneck; variance of the tile sample is. 24 tiles/patient makes the patient embedding noisy, esp. for MSI where signal is heterogeneous (mucinous/poorly differentiated, TILs, only some regions).
- Ranked advice:
  1. More tiles (200-1000 tumour tiles/patient, or all tissue tiles at 20x/0.5 mpp), frozen features cached once. Expect largest single gain for the ResNet; smaller for Phikon. [uncertain size; Kather 2019/Echle/Wagner all used all/many tiles per slide, I did not find an ablation on tile count this session]
  2. Aggregate = mean-pool (+ std or max-pool concat), L2-regularised logistic regression, tuned C inside inner CV. Simple, stable at n=423.
  3. Optionally ABMIL (single attention layer, dropout, small hidden dim, ensemble 5 seeds). Expect 0 to +0.02. Do not use TransMIL at this size [M: overfits small cohorts].
  4. Tumour-tile selection (tumour classifier or top-attention tiles) helps when tiles are random over the slide; skip if you already restrict to tumour.
  5. Tile-level labels = patient labels (noisy), then average tile predictions: this is the Kather 2019 recipe; it is roughly equivalent to mean-pool but worse calibrated. Slide/patient-level pooled embedding is cleaner.
- Patient-level CV is correct: never split by tile or by slide (many patients have >1 DX slide).

## 3. FFPE vs frozen
- Kather 2019 Nat Med [M]: trained separately on TCGA FFPE (DX) slides and on frozen (snap-frozen, "TS/BS") slides; FFPE-trained tile model reached ~0.77 AUROC on TCGA-CRC-DX held out; frozen-trained was lower and generalised worse; cross-domain gave drops. Echle 2020 Gastroenterology / Wagner 2023 / Saillard 2023 / Bilal 2021 used FFPE diagnostic slides [M].
- Nguyen 2026 used TCGA-CRC-DX (FFPE diagnostic) slides [V title of cohort].
- Does it matter: yes. Freezing artefacts (ice crystals, thicker sections, different stain intensity) are a domain shift; mixing them adds a confound. Recommend: DX (FFPE) slides only for main result; if you currently include both, run the DX-only subset as a check and report both. If slide type correlates with MSI label (check; sites differ in prevalence), that is leakage-like confounding. [Correlation check is my suggestion, not from a source.]
- Also check site/batch leakage: TCGA tissue source site correlates with MSI rate. Consider site-stratified CV folds as a second, harsher estimate.

## 4. Internal -> external drop (honest expectations)
- Kather 2019 [M]: TCGA-CRC-DX internal ~0.77 (tile CV); external DACHS ~0.84 after training on larger sets. Echle 2020 [M]: ~0.92 internal (n~8k, MSIDETECT), 0.96 reported on the paper's main cohort, ~0.89-0.92 external after calibration. Wagner 2023 Cancer Cell [M]: ~0.96 internal, ~0.96 in best external-held-out setting but 0.85-0.90 in some. Bilal 2021 Lancet Digit Health [M]: 0.86-0.90 external. Park et al. systematic review, ijms-23-02462 (https://iris.unimore.it/retrieve/1460491e-bcf7-46e2-9d1e-9fc36cbecc43/ijms-23-02462%20%281%29.pdf) [seen in snippet]: reports drops on external cohorts (one model fell to 0.787).
- Small-cohort evidence [V]: Nguyen 2026 external CPTAC-COAD: probes 0.80-0.88; calibration/threshold did NOT transport (CONCH MIL spec 0.000 at TCGA-locked threshold, prevalence 0.229 vs mean predicted probability up to 0.796 for Phikon). So: discrimination mostly survives, calibration does not.
- Rule of thumb [uncertain, derived]: expect 0.03-0.08 AUROC loss when moving to an unseen centre with a model trained on <1000 patients. Never quote CV-on-TCGA as external performance. Phikon/Phikon-v2 pretrained on TCGA may inflate TCGA CV vs external; disclose.

## Ranked low-effort changes (expected gain on your 0.68-0.72 ResNet / 0.88 Phikon, uncertain)
| # | Change | Cost | Expected gain |
|---|---|---|---|
| 1 | Swap ResNet-50 for a foundation encoder (H-optimus-0 or Phikon-v2; add UNI if approved) | extract once, hours | ResNet -> +0.10-0.15 (Nguyen: 0.77 -> 0.82-0.86 at n=206; yours is already lower); from Phikon v1: +0.00-0.03 |
| 2 | Increase tiles/patient from 24 to >=200 (all tumour tiles), cache features | disk + hours | +0.02-0.05 for weaker encoders; +0.01-0.03 for Phikon [uncertain] |
| 3 | Audit/clean MSI labels (MANTIS vs MSIsensor vs MSI-PCR/IHC discordance); report both | no GPU | up to +0.05-0.07 on the clean subset [V Nguyen]; this is relabelling the benchmark, report as sensitivity analysis, not as the headline |
| 4 | FFPE DX-only restriction (if not already) | none | -0.02 to +0.04; mainly fixes confounding, not a gain |
| 5 | Mean+std/max pooled embedding, L2 logistic, C via inner CV, repeated stratified CV (5x5) | minutes | +0.00-0.02, big reduction in estimate variance |
| 6 | Ensemble encoders (e.g. Phikon-v2 + H-optimus-0 [+UNI/CTransPath]) averaging probabilities or concatenated features | cheap once cached | +0.01-0.02 [Neidlinger V: ensembles help in ~55% tasks] |
| 7 | ABMIL on cached features, 5-seed ensemble | small | 0 to +0.02, add only if mean-pool is beaten in nested CV |
| 8 | Stain normalisation / color augmentation | low | ~0; Bilal/PSAU preprint says foundation models work without it [snippet only] |
Not worth it at this scale: end-to-end fine-tuning, TransMIL, bigger CNNs.

## Honest-reporting checklist
- Report AUROC with CI from repeated patient-level CV (and bootstrap), AUPRC (prevalence 15%), n positives.
- Disclose encoder pretraining on TCGA (Phikon, Phikon-v2).
- Fixed folds across all methods; select C / aggregation inside the inner loop only.
- If any external check is added: CPTAC-COAD (CC-BY via TCIA, 105 pts, 24 MSI-H) is the standard free one [V Nguyen]; it needs slide download, which was out of scope here.

## Uncertainties / not checked
- All [M] items (Kather/Echle/Wagner/Saillard/Bilal numbers, Phikon v1 and CTransPath licences, UNI gating) are from memory; verify before citing.
- Did not find a direct ablation of tiles-per-patient on MSI in this session.
- Neidlinger per-model MSI-specific AUROC on CRC not extracted (the full text is cached at the tool-results path from this session if wanted).
- H-optimus-0 MSI-specific number not located.
