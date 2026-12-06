# MSI-H versus MSS colorectal cancer from H&E tiles and genomics: how much of the performance is signal, and how much is leakage?

DRAFT. Research code on public, de-identified data. Not for clinical use.

## Abstract

I asked whether histology tiles, tumour genomics, or both predict microsatellite-instability-high (MSI-H) versus microsatellite-stable (MSS) status in TCGA colorectal cancer, and how much of the apparent performance is leakage or proxy signal. The cohort is 423 patients with only 63 MSI-H, so every interval is wide.

Main findings. (1) Strict genomics (no direct label-defining features; still proxy-bearing) reaches an out-of-fold patient-level AUROC of 0.931 [0.884, 0.969]. (2) Late fusion of the image model with strict genomics is a null result against genomics alone: paired difference -0.003 [-0.023, 0.016]. (3) The image-only model is weak (0.680 [0.600, 0.758], optimistic by selection, from one pre-declared 24-tile bag; other bags give 0.65 to 0.74) and drops when whole tissue source sites are held out (0.606 [0.525, 0.690]); the intervals overlap and the fold designs differ, so this suggests site shift but is not a tested difference. (4) The attention explanations fail the faithfulness test; I make no explanatory claim from attention. (5) The leakage ladder shows large inflation: a tile-level random split scores 0.901 against 0.718 at patient level (single seed), and removing 24 MSI-prone genes from the "strict" mutation panel drops it from 0.931 to 0.844, so the strict numbers still carry hypermutation and MSI proxy signal. An exploratory external check on CPTAC-COAD (62 patients, 14 MSI-H, image-only, TCGA-trained models applied once without tuning) found no detectable transfer (ABMIL AUROC 0.515 [0.332, 0.702]); the slides are probably frozen sections, so this is a domain-shift result. Phase 9 exploratory checks add three cautions: the frozen genomics model scores 0.964 on an external cohort (MSK-IMPACT) but a raw mutation count alone scores 0.956, so it behaves as a hypermutation proxy; raw probabilities are miscalibrated (ECE 0.237 before recalibration) and conformal sets carry no coverage guarantee here; the image score depends on which 24 tiles are drawn (0.676 to 0.762 over 10 bags). Phase 10 follow-ups add that TMB alone scores 0.962 and the panel adds nothing detectable on top of it, that Phikon reaches about 0.89 in an exploratory comparison that stronger encoders and more tiles did not improve, and that the external CPTAC result remains null for the declared model.

## Background and question

MSI-H tumours (mismatch-repair deficient) are clinically relevant, and several published models predict MSI status from H&E slides. Two things inflate such results: leakage between training and test data (tiles from the same patient on both sides of a split, or site and stain artefacts that correlate with the label), and proxy features, i.e. downstream consequences of the label such as tumour mutation burden (TMB), mismatch-repair gene alterations, or a hypermutation signature in expression. This project uses a single cohort to measure both effects explicitly.

The pre-registered primary comparison (PLAN.md section 0) is image-only attention MIL against late fusion with strict genomics, on the identical cohort, with a paired bootstrap over patients. The plan anticipated that, with about 65 MSI-H patients, a fusion gain below about 0.05 AUROC would be undetectable. Secondary and exploratory analyses are labelled as such: the leakage ladder, an encoder benchmark, a POLE case study, an immune-gene link, uncertainty-aware triage and the explanation tests. The literature context values are 0.77 for Kather 2019 and 0.90 for IDaRS. Both are internal TCGA-CRC-DX figures on train/test splits that differ from this project's patient-level cross-validation, neither is external, and the Kather figure was confirmed only second-hand through the IDaRS paper (`reports/verification_refs_licences.md`), so they are context, not a benchmark.

## Data and labels

Images. Zenodo record 3832231: pre-extracted H&E tiles of 512 px at 0.5 um/px, Macenko-normalised, labelled MSI-H versus non-MSI-H (MSI-L is grouped with MSS). The official split has 281 training patients (42 MSI-H) and 142 test patients (21 MSI-H), 423 in total with 63 MSI-H and 360 MSS. The official training set was class-balanced by undersampling tiles and the test set was not. The 423 patients carry 51,918 tiles.

Genomics. cBioPortal study `coadread_tcga_pan_can_atlas_2018`: somatic mutations, mRNA (RSEM) and discrete copy number. All 423 image patients have all three modalities, so the overlap cohort equals the image cohort (U4). Mutations came from the cBioPortal API because the datahub file was missing on the server; the downloads were not re-run end to end from the script.

The plan's four data unknowns were resolved as follows (reports/data_u3_u4.md, reports/phase1).

| ID | Question | Result |
|---|---|---|
| U1 | Do tile filenames carry TCGA patient barcodes? | Yes, the 12-character TCGA barcode. |
| U2 | Are tile coordinates present? | Yes, in the filenames as `_(x,y).jpg`. |
| U3 | Does the image label agree with an independent TCGA annotation? | Cohen's kappa 0.901 against MANTIS > 0.4; MSI-H recall 0.968, precision 0.870. |
| U4 | Enough image and genomics overlap? | All 423 patients, 63 MSI-H, above the plan's threshold of 40. |

Three caveats on U3. The MANTIS threshold of 0.4 is the default MSI-H cutoff in the MANTIS literature (Kautto 2017, per `reports/verification_refs_licences.md`); the score has a floor near 0.35 and kappa is stable only for thresholds around 0.4 to 0.5. MSIsensor at a threshold of 10 gives a kappa of 0.933; that threshold is not sourced (the MSIsensor default is 3.5%), so I treat it only as a second check. And the agreement is not independent evidence: the image labels very likely derive from the same TCGA MSI calls, so it shows consistent label transcription, not independent biology. There were 11 disagreements, 9 of them image-non-MSI-H patients with MANTIS near the threshold. On the test split the precision was 0.800, below the plan's 0.85, on only 21 MSI-H patients.

Bag-size confound. Raw tile counts track the label (correlation 0.470 with label, 0.728 with split) because of the undersampling: training non-MSI-H patients have a mean of 40.9 tiles, training MSI-H patients 232.8. Every analysis therefore uses a fixed bag size, below.

## Methods

Splits. All official training and test patients are pooled. The primary evaluation is repeated patient-level cross-validation, 5 folds by 3 repeats, stratified by label and tissue source site (TSS). Out-of-fold scores are averaged over the 3 repeats to one score per patient, and 95% confidence intervals come from bootstrapping patients (2000 resamples; paired for comparisons). These intervals do not include fold-resampling variance. The official test split is not used as an independent test, since it is a subset of the pooled data. A second scheme holds out whole TSS groups (leave-site-out, 5 folds). The harness asserts that no patient is in two folds. All selection, scaling, imputation and stacking happen inside the training fold. All genomics models share one fold seed.

Fixed-size bags. Every patient is subsampled to the same N = 24 tiles (seeded) for every aggregator. N is the largest candidate for which at least 90% of training non-MSI-H patients have N real tiles, a rule fixed before any result. 24 patients have fewer than 24 tiles (23 MSS, 1 MSI-H) and are padded by resampling with replacement; none is dropped. After subsampling to min(n_tiles, 24), the correlation of bag size with label is 0.038 and with split 0.042; after padding every bag has size 24, so the correlation is zero by construction.

Encoders. The primary encoder is ResNet-50 (timm `resnet50.a1_in1k`, 2048-d), applied to the centre 224 px crop at native resolution, features cached as float16. Secondary comparisons, never used to choose the primary: the same ResNet-50 on the whole tile resized to 224, and `owkin/phikon` (ViT-B/16, 768-d).

Image aggregators. Tile-mean logistic regression (standardise, mean-pool, L2 logistic) is the Kather-style baseline. Gated attention MIL (ABMIL) on cached features is the pre-registered primary aggregator. The ABMIL hyperparameters were not pre-registered (see Limitations): the declared configuration is 25 epochs, weight decay 1e-2, hidden size 32, dropout 0.5, learning rate 2e-4, no early stopping.

Genomics ladder. Each rung is evaluated on identical folds, with each rung's feature list written to a file and checked against the exclusion list by an automated guard.

| Rung | Features |
|---|---|
| 1 | Image, tile-level random split (deliberately wrong) |
| 2 | Image, patient-level split (tile logistic) |
| 3 | Strict mutation panel: 40 curated driver-gene indicators; excludes MLH1, MSH2, MSH6, PMS2, TMB or any mutation count, MANTIS, MSIsensor, indel counts, MLH1 methylation, BRAF |
| 4 | Strict expression: top 500 genes selected inside each fold by variance, same exclusions |
| 5 | Rung 3 plus BRAF |
| 6 | Forbidden control: TMB and MMR genes added on purpose |

Models are L2 logistic regression first, then elastic net and gradient boosting as robustness checks. I call rungs 3 and 4 "strict (no direct label-defining features; still proxy-bearing)", because expression, copy number and mutations in passenger-prone genes can still proxy mismatch-repair deficiency. The "primary strict" model chooses between rungs 3 and 4 by inner cross-validation; the strict genomics model used in fusion is the rung 3 logistic panel, fixed before any fusion result.

Nested late fusion. In each outer fold, inner 3-fold out-of-fold scores are produced on outer-training patients only. A logistic stacker (standardise, L2 with C = 0.1) on the two logit inputs is fitted on those inner scores, base models are refitted on the whole outer-training set, and the stacker is applied to the outer test patients. Both the primary comparison (fusion against image-only ABMIL) and the more informative one (fusion against genomics alone) use the same 423 patients.

Explanation tests (exploratory). Faithfulness: delete the top-k attended tiles (k = 2, 4, 8) and compare the AUROC drop with deleting k random tiles (5 seeds). The criterion is a paired-bootstrap lower bound above zero for random-deletion AUROC minus top-k-deletion AUROC at each k. The principle was fixed in PLAN.md; the k values, the all-k rule and the 5-seed mean were set in the script committed with the results, so they are not strictly pre-registered. Integrated gradients (IG) and plain gradients get the same test; five attribution variants were tried without multiplicity correction. Model randomisation follows Adebayo et al.: layers are randomised cascading from the output, and the per-bag rank correlation with the trained explanation is reported. Genomic explanation uses coefficients and SHAP of a refit rung 3 model plus a feature-removal check on the top 5 features chosen inside each training fold. The immune link correlates the out-of-fold ABMIL score with CD8A, GZMB, CD274 and PDCD1 expression after residualising on the MSI label. Each patient's explanations come only from models that did not see that patient.

## Results

### Image-only

All numbers are patient-level out-of-fold AUROC with 95% bootstrap CI, 423 patients, 63 MSI-H.

| Model | AUROC [95% CI] | Status |
|---|---|---|
| Dummy (prevalence) | 0.500 | baseline |
| ABMIL, first fixed config (40 epochs, weight decay 1e-3) | 0.630 [0.547, 0.709] | first run |
| ABMIL, nested-tuned grid | 0.706 [0.629, 0.778] | optimistic: grid designed after seeing outer-fold results |
| ABMIL, declared primary config | 0.680 [0.600, 0.758] | primary; used in fusion and explanations; single pre-declared 24-tile bag, other bag seeds with the same models give 0.65-0.74 (mean 0.71), averaging different bags per repeat gives about 0.75; bag noise (sd about 0.02) is not in the interval |
| Tile-mean logistic, ResNet-50 | 0.800 [0.734, 0.860] | secondary |
| Tile-mean logistic, ResNet-50 resize | 0.803 [0.739, 0.863] | secondary ablation |
| Tile-mean logistic, Phikon | 0.886 [0.833, 0.928] | secondary, exploratory |

The ABMIL numbers are not independent results. Over 5 CV seeds the declared config gives a mean of 0.699 (sd 0.015, range 0.682 to 0.718); seed 0 of that run is 0.687 rather than 0.680 because the model-seed schedule differs. ABMIL is worse than the simple baseline: the paired ABMIL minus tile-mean difference is -0.120 [-0.185, -0.057] for the declared config and -0.094 [-0.153, -0.035] for the nested-tuned ABMIL. I report this as a negative result: with 63 positives, attention MIL overfits. The tile-mean figure of 0.800 is the best of 5 split seeds (mean 0.793, sd 0.008) and sits inside the plan's 0.67 to 0.87 window around the 0.77 literature value. Phikon improves on ResNet-50 by +0.086 [0.038, 0.135] (single seed, one aggregator, no multiplicity correction), but it was pre-trained on TCGA slides, so some of the gain may reflect exposure to this cohort and does not show generalisation. Bag sampling matters (Phase 9, exploratory): over 10 different 24-tile bags with the same splits and training schedule, ResNet-50 ABMIL averages 0.716 (sd 0.027, range 0.676 to 0.762) and tile-mean 0.802 (sd 0.015); Phikon gives 0.881 (sd 0.011) and 0.894 (sd 0.009). The Phikon minus ResNet-50 difference is +0.110 [0.059, 0.161] for ABMIL and +0.055 [0.016, 0.092] for tile-mean (patient-level paired bootstrap on bag-averaged scores), a TCGA-internal comparison given the pre-training exposure.

Site shift. With whole tissue source sites held out, ABMIL falls to 0.606 [0.525, 0.690], near chance at the lower bound, and tile-mean to 0.714 [0.640, 0.787]. Per-site AUROCs exist for only 8 of 34 sites once sites with fewer than 3 positives are excluded; ABMIL ranges from 0.494 to 0.846 across them. These are anecdotal.

Short bags. Excluding the 24 padded patients (399 patients, 62 MSI-H) changes ABMIL from 0.680 to 0.687 and tile-mean from 0.800 to 0.808; the change is immaterial.

### Genomics and the leakage ladder

![Leakage ladder](figures/ladder.png)

*Figure 1. AUROC with 95% CI for each rung. Rungs 1 and 2 are single-seed tile logistic and are not comparable with the tile-mean or ABMIL numbers. Rungs 3b, 4b and "TMB alone" are post hoc; TMB alone has no CI.*

| Rung | Model | AUROC [95% CI] |
|---|---|---|
| 1 Image, tile-level split | tile logistic | 0.901 [0.852, 0.946] |
| 2 Image, patient-level split | tile logistic | 0.718 [0.646, 0.786] |
| 3 Strict mutation panel | logistic | 0.931 [0.884, 0.969] |
| 3b Rung 3 without 24 MSI-prone genes (post hoc) | logistic | 0.844 [0.775, 0.900] |
| 4 Strict expression | logistic | 0.946 [0.890, 0.989] |
| 5 Panel plus BRAF | logistic | 0.941 [0.896, 0.975] |
| 6 Forbidden control (TMB, MMR genes) | logistic | 0.973 [0.942, 0.992] |
| Primary strict (inner choice of rung 3 or 4) | logistic | 0.945 [0.897, 0.982] |
| TMB alone | single feature | 0.964 (no CI) |

Reading the ladder.

Tile-level leakage is large. Splitting tiles at random instead of patients raises the same simple classifier from 0.718 to 0.901.

The forbidden control adds little. The plan's pass condition was that rung 6 beat rung 3 with a paired lower bound above zero. For the logistic family the difference is +0.042 [0.007, 0.086], which passes on the unadjusted interval only: it does not survive correction for the 6 comparisons in this family (Bonferroni-width interval [-0.002, 0.106]; Holm-adjusted p 0.039). Elastic net (+0.016 [-0.027, 0.060]) and boosting (+0.018 [-0.014, 0.045]) do not pass, and no rung 6 comparison against the primary strict model passes (logistic +0.028 [-0.003, 0.072]). The "strict" models thus already sit close to the forbidden control, carrying much of the MMR and hypermutation signal through other features. The family of 6 comparisons was defined after an audit; I treat the check as fragile.

Strict is not proxy-free. Removing 24 MSI-prone genes (repeat-tract frameshift targets, very large passenger-prone genes, and the proofreading polymerases POLE and POLD1; 16 canonical genes remain) changes rung 3 by -0.087 [-0.160, -0.021] with logistic regression, and with boosting from 0.950 to 0.754. The gene list's provenance is from memory and not re-checked. As a control, removing 24 randomly chosen genes from the same 40-gene panel (200 draws, same folds) gives a mean AUROC of 0.909 (2.5th to 97.5th percentile 0.861 to 0.950); 1 of 200 draws fell to or below 0.844, so the MSI-prone removal sits below the random distribution (`reports/phase4b/random24_control.md`). The MSI-prone list was chosen post hoc and random draws share on average 14 genes with it, so this is a loose null and the 1/200 should not be quoted more precisely. An auditor's own run, which I have not reproduced, also removed PTEN, PIK3R1 and NF1 and obtained 0.809 [0.741, 0.873], so 0.844 is not a floor. For rung 4, removing MSH3, MLH3, PMS1, MBD4, EXO1 and EPM2AIP1 leaves AUROC unchanged at 0.946: the exclusion list is not load-bearing because the transcriptome is redundant, which does not show rung 4 is proxy-free. Rung 4 is effectively an MSI transcriptome classifier and still contains MSI-associated genes such as RNF43, LY6G6D, AXIN2 and immune-response genes that were not ablated. Removing POLE and POLD1 from rung 3 does not hurt (+0.012 [-0.005, 0.033]).

Implicit TMB. TMB alone has an AUROC of 0.964, higher than the main strict models (rung 3 0.931, rung 4 0.946, primary strict 0.945); one post hoc strict variant, rung 4 with ANOVA-F top-200 features, reaches 0.968 [0.918, 0.999] (`reports/phase4b/ladder_all.csv`) and is not in the table above. The rung 3 score correlates with log TMB at a Spearman rho of 0.435 overall and 0.146 within MSS; for rung 4 the values are 0.512 and 0.262. Residualising the score on TMB lowers the AUROC to 0.623 [0.519, 0.718] for rung 3 and 0.814 [0.735, 0.885] for rung 4. Since TMB is itself a consequence of MSI status, residualising removes real signal as well as artefact, so these are lower bounds, not an attribution of "how much is hypermutation".

POLE case study (descriptive). 28 patients carry non-silent POLE variants (36 carry any POLE mutation, see `reports/data_u3_u4.md`). Nine have a non-silent variant in the exonuclease domain (residues 268 to 471): 2 MSI-H and 7 MSS. These 7 MSS patients are hypermutated and score high on rung 3 (mean 0.81, against 0.45 for MSS with POLE variants outside the domain and 0.28 for the 348 MSS without POLE variants), and the score stays high without the POLE feature (0.85). This shows the model tracks a hypermutation phenotype; with n = 7 there is no inference.

Per-site genomics (descriptive, no CIs). Over the 8 sites with at least 3 positives, the rung 3 AUROC has a mean of 0.942 and a minimum of 0.821.

### Fusion

| Model | AUROC [95% CI] | AUPRC | Sensitivity at 90% specificity |
|---|---|---|---|
| Image-only ABMIL | 0.680 [0.600, 0.758] | 0.352 | 0.349 |
| Strict genomics (rung 3 logistic) | 0.931 [0.884, 0.969] | 0.744 | 0.905 |
| Fusion, ABMIL plus genomics | 0.928 [0.875, 0.971] | 0.759 | 0.905 |
| Tile-mean (secondary) | 0.800 [0.734, 0.860] | 0.454 | 0.540 |
| Fusion, tile-mean plus genomics (secondary) | 0.938 [0.892, 0.974] | 0.773 | 0.889 |
| Phikon tile-mean (exploratory) | 0.886 [0.833, 0.928] | 0.672 | 0.683 |
| Fusion, Phikon plus genomics (exploratory) | 0.950 [0.909, 0.978] | 0.806 | 0.921 |

Paired differences (A minus B, 95% bootstrap CI):

| Comparison | Difference [95% CI] | Tier |
|---|---|---|
| Fusion minus image-only ABMIL | +0.248 [0.172, 0.328] | primary (pre-registered) |
| Fusion minus genomics alone | -0.003 [-0.023, 0.016] | key |
| Tile-mean fusion minus genomics alone | +0.007 [-0.021, 0.036] | secondary |
| Phikon fusion minus genomics alone | +0.019 [-0.011, 0.054] | exploratory |
| Phikon fusion minus Phikon alone | +0.064 [0.032, 0.100] | exploratory |

The pre-registered primary comparison is positive but says little: any model that adds genomics to a weak image model will beat the image model. The informative result is that fusion does not beat genomics alone; the interval excludes gains larger than about 0.016. The stacker shows where the weight goes: the genomics coefficient averages 1.325 across the 15 outer folds and the ABMIL coefficient 0.240 (standardised-logit units), positive in every fold. The image score thus receives a small positive weight yet adds nothing detectable. Fusion with tile-mean and with Phikon is also indistinguishable from genomics alone (intervals include zero); Phikon carries the TCGA pre-training caveat. With 63 positives and an AUROC already at 0.93, small gains are undetectable; this is an absence of evidence for a gain, not evidence that no gain exists. Excluding the short bags leaves the genomics and fusion numbers essentially unchanged (0.931 to 0.929 and 0.928 to 0.927).

### Explanations

The attention explanations fail the faithfulness criterion.

| k | Attention: random minus top-k deletion [95% CI] | IG (signed): random minus top-k deletion [95% CI] |
|---|---|---|
| 2 | -0.078 [-0.133, -0.029] | +0.025 [0.004, 0.050] |
| 4 | -0.046 [-0.103, 0.007] | +0.039 [0.012, 0.070] |
| 8 | +0.031 [-0.031, 0.090] | +0.074 [0.033, 0.121] |

Deleting the two most-attended tiles raised the patient-level AUROC from 0.680 to 0.771; the most-attended tiles are not the tiles the model needs to rank patients. No k has a lower bound above zero, so attention is not shown to be faithful and I make no explanatory claim from it. Signed IG and signed gradients do pass the test at all k, which shows that tiles pushing the MSI logit up matter to this model, but that is a different attribution from attention and not the pre-registered criterion; signed-IG deletion is also close to tautological, since deleting the most pro-MSI tiles must lower that logit. The absolute-value versions fail like attention. In the randomisation check, the attention ranking keeps a mean correlation of 0.296 with the trained ranking even when all layers are randomised, so part of it is input-driven (the first, output-layer step is trivially 1.0 because attention does not depend on the classifier head). The IG rankings decorrelate (0.045 at full randomisation); gradient rankings decorrelate less at the first level (mean 0.21). The tile galleries and the sparse tile coordinate map in `reports/phase6_explain` are shown only as "tiles the model attended to"; they are not slide-overlay heatmaps and are not shown to be explanatory. Gallery patients are chosen by rule (extreme scores) and are not representative. Phase 9 adds exploratory slide-coordinate overlays of signed IG for 9 extreme-score patients (`reports/phase9_heatmaps`). They are model views of which sampled tiles move this weak model's logit, not tumour localisation and not shown to be explanatory; the randomisation check on those exact maps is inconclusive at 27 bags (9 patients), with seed-to-seed spread larger than the correlations. Attribution is dominated by one or two tiles per patient.

Genomic explanation. The strongest rung 3 coefficients are RNF43, BMPR2, KMT2D, ZFHX3 and POLD1 (positive) and APC (negative), from a refit on all 423 patients for display only. Several are frameshift targets in MSI tumours. Removing the in-fold top 5 features does not reduce performance (0.931 to 0.947, difference +0.016 [-0.022, 0.060]), because the panel is redundant; this gives no evidence that the model depends on those genes.

Immune link (exploratory, no multiplicity correction). After residualising on the MSI label, the partial Spearman correlation of the ABMIL score with expression is 0.128 [0.026, 0.224] for CD8A, 0.186 [0.095, 0.278] for CD274 and 0.177 [0.085, 0.270] for PDCD1, and 0.058 [-0.037, 0.149] for GZMB, whose interval includes zero. Under a Bonferroni correction for four genes probably only CD274 and PDCD1 would survive. A weak positive residual association; it is not evidence of mechanism.

### External check on CPTAC-COAD (exploratory)

The TCGA-trained image models were applied once, with no tuning, to CPTAC-COAD slides from the Imaging Data Commons (one slide per patient; 62 patients with a non-normal slide, 14 MSI-H and 48 MSS; labels from the cBioPortal CPTAC MSI call, which is an exome microsatellite-indel call and not the TCGA call). Slides were tiled at 0.5 um/px, Macenko-normalised against a fixed TCGA reference, and passed through the same ResNet-50 features and N = 24 bags. Results are in `reports/phase6_external`.

| Model | AUROC [95% CI] | AUPRC [95% CI] |
|---|---|---|
| ABMIL, declared config, 5-seed mean | 0.515 [0.332, 0.702] | 0.260 [0.140, 0.489] |
| Tile-mean logistic | 0.451 [0.277, 0.625] | 0.237 [0.122, 0.449] |

Prevalence is 0.226. Mean score MSI-H minus MSS on CPTAC is +0.022 for ABMIL and -0.014 for tile-mean, against +0.20 and +0.23 out-of-fold on TCGA. There is no detectable transfer. With 14 MSI-H the intervals are wide and span 0.5: no detectable signal, not proof of none. The slides are probably frozen sections (unconfirmed: the DICOM metadata has no fixative field), and the mean absolute feature shift from TCGA (0.283) exceeds that of any single TCGA site (maximum 0.180); stain and frozen-section differences alone could explain the failure. It is consistent with the weak image model (0.680) and the site shift inside TCGA (0.606), but is not a clean test of the biology.

### External check of strict genomics on MSK-IMPACT (exploratory)

The rung 3 logistic panel was fitted once on all 423 TCGA patients and applied, without any tuning, to a public cBioPortal colorectal cohort sequenced on MSK-IMPACT targeted panels (`crc_msk_2017`; Yaeger et al. 2018; metastatic-enriched; no patient-ID overlap with TCGA; `reports/phase9_extgenomics`). Genes not on a patient's panel are zero-filled; excluding the 7 affected genes gives the same result (0.963). Two label definitions are reported: the cohort's `MSI_STATUS` (778 patients, 101 MSI-H, a subset enriched for MSI-H whose derivation is undocumented) and `MSI_SCORE` of at least 10 (1091 patients, 93 MSI-H; threshold from memory).

| Label | 40-gene AUROC [95% CI] | Without the 24 MSI-prone genes |
|---|---|---|
| MSI_STATUS (n = 778) | 0.964 [0.938, 0.984] | 0.897 [0.863, 0.929] |
| MSI_SCORE at least 10 (n = 1091) | 0.979 [0.967, 0.989] | 0.904 [0.870, 0.936] |

Removing the MSI-prone genes costs about 0.07 AUROC again, so "strict is not proxy-free" reproduces. More importantly, the score mostly reads out hypermutation: the raw non-silent mutation count over the whole panel reaches AUROC 0.956 on the same 778 patients, and the model score correlates with it at a Spearman rho of 0.39 overall and 0.21 within MSS. The panel therefore transfers as a hypermutation and MSI proxy, not as independent genomic evidence of MSI. The cohort differs from TCGA in sequencing (targeted panel, no exome TMB), metastatic enrichment (47% of samples), prevalence (13.0% on the status label) and label definition, so the numbers are not comparable with the TCGA cross-validation figures. Overlap with TCGA is excluded by ID and weakly by a variant-level check (at most 5 shared rare variants for any pair), not by a fingerprint check. 31 patients have several samples (one with discordant labels). An independent audit reproduced the numbers (`reports/audit_phase9_extgenomics.md`).

### Calibration and conformal prediction (exploratory)

On the saved out-of-fold scores (`reports/phase9_calibration`), raw strict genomics is over-confident (Brier 0.108, expected calibration error 0.237 [0.220, 0.259]). Isotonic recalibration, fitted on the other folds of the same repeat, brings these to 0.045 and 0.027 [0.019, 0.050]; Platt scaling leaves a residual error of about 0.08, for reasons not tested. Fusion is closer to calibrated before recalibration (Brier 0.068, ECE 0.083). Mondrian split conformal sets at a 90% target give observed coverage for MSS and MSI-H of 0.895 and 0.910 (genomics), 0.902 and 0.910 (ABMIL) and 0.868 and 0.915 (fusion). These sets carry no coverage guarantee here: calibration scores are cross-fitted rather than nested, the per-fold score scales differ visibly (fusion MSS coverage per split ranges from 0.56 to 0.99), and the lower fusion MSS coverage follows from that, not from a coding error. Recalibrated Brier and ECE are approximately out-of-sample, with a bias that was not quantified. Referring non-singleton patients (23% to 25% for genomics and fusion) leaves sensitivity at 90% specificity on the remainder at 0.893 (genomics) and 0.895 (fusion), against 0.903 and 0.869 for random subsets of the same size; the paired differences (-0.011 [-0.034, 0.013] and +0.024 [-0.019, 0.067]) include zero, so no gain over random referral was detected, which is not a test against score-band referral. A decision curve is in the folder as an exploratory figure only: no thresholds were pre-specified, universal MSI testing is the clinical default, and no clinical utility is claimed. An independent audit reproduced the numbers (`reports/audit_phase9_calibration.md`).

### Phase 10 follow-up checks (exploratory)

These checks answer weak points raised after the main study. They were declared in protocol files before running, all candidates are reported, and none changes a headline number.

Image encoders. With the pre-registered primary still ABMIL on ResNet-50 (0.680), the Phikon tile-mean result of 0.886 [0.833, 0.928] is an exploratory post hoc encoder comparison. Four pre-declared candidates did not beat it: Phikon on all cached tiles with mean and standard-deviation pooling and L2 logistic regression 0.885 [0.830, 0.931], Phikon-v2 0.877 [0.823, 0.923], their mean 0.884 [0.830, 0.930], and a nested ABMIL-versus-logistic choice 0.885 (logistic regression won all 15 outer folds). The paired differences from the 24-tile baseline all include zero (for example -0.001 [-0.025, 0.023]), and the Holm-adjusted p is 1.0. Uncertainty is about plus or minus 0.03 with 63 positives, so a gain below that is not excluded. Phikon and Phikon-v2 were reportedly pre-trained on TCGA slides, so this cross-validation is not fully unseen; both licences are non-commercial. H-optimus-0 was not run because it is gated. Bag size is a confound in the pre-tiled data: in the official training split MSS patients have a median of 42 tiles and MSI-H patients 250, and the log of the tile count alone scores 0.833 [0.788, 0.872] (0.98 within the training split, 0.52 within the test split). Phikon scores do not track tile count (within-class Spearman about 0.03), and on the test split, where bag sizes are balanced (142 patients, 21 MSI-H), it scores about 0.89. Scoring against labels from consistent sources raises the AUROC to about 0.90 (n = 405 to 410) and against the MANTIS label alone lowers it to 0.86 (n = 421); the headline is unchanged.

Genomics against TMB. Tumour mutation burden alone scores 0.962 [0.930, 0.985] out of fold (0.964 in the earlier ladder; the cause of the 0.002 difference was not determined), the strict panel 0.931, and TMB plus panel 0.950. TMB plus panel minus TMB is -0.012 [-0.048, 0.012], so no gain from the panel is detected and a gain much above 0.02 is ruled out. All 8 hypermutated MSS patients, each carrying a POLE or POLD1 variant, are called MSI-H by the genomics, TMB and fusion models (4 of 8 by the image model), which is consistent with a hypermutation proxy (n = 8, descriptive). Adding the image to TMB changes nothing (-0.001 [-0.006, 0.002]). The planned TMB-stratum and ambiguous-band subgroup analyses were not estimable (as few as 2 MSI-H patients), so no subgroup claim is made. Indel-fraction features score 0.970, but they are label-adjacent and are not independent evidence.

Metrics beyond AUROC. A model that always predicts MSS has accuracy 0.851, so accuracy misleads at this prevalence (AUPRC chance 0.149). With thresholds chosen inside cross-validation only: image-only (ABMIL) accuracy 0.734, balanced accuracy 0.619, MCC 0.196; genomics 0.937, 0.913, 0.772; TMB 0.972, 0.957, 0.892; fusion 0.935, 0.896, 0.756. Only TMB and genomics exceed 93 percent accuracy, which reflects that TMB nearly defines the label, not independent evidence. The Phikon image model reaches balanced accuracy about 0.80 and MCC 0.47 to 0.49 with accuracy 0.81 to 0.82, below the always-MSS baseline.

CPTAC-COAD again. Labels from the live cBioPortal field agree with the earlier labels for all 105 labelled patients. The cohort cannot be enlarged: of the 105, 43 have only normal-tissue slides, leaving the same 62 patients (14 MSI-H). The declared ABMIL model again gives 0.515 [0.332, 0.702]. Models fitted afterwards on TCGA only, once the first result was known, are exploratory: tile-mean on Phikon 0.685 [0.510, 0.841] and ABMIL on Phikon 0.784 [0.628, 0.918], where only the latter stays above 0.5 after correcting for five looks. The slides are probably frozen sections (unconfirmed), so this remains a domain-shift result and not a validation.

### Triage

I examined whether uncertainty could route cases to confirmatory testing. The fused score's variance across the 3 CV repeats, the mean ABMIL attention entropy, or the sum of the two ranks decides which fraction of patients is "referred"; sensitivity at 90% specificity is computed on the rest. No ensemble was built, so repeat variance is the only model-uncertainty proxy.

| Referred fraction | Remaining patients (MSI-H), repeat variance | Sens. at 90% spec., repeat variance | attention entropy | combined rank | random (mean of 200 draws) |
|---|---|---|---|---|---|
| 0 | 423 (63) | 0.905 | 0.905 | 0.905 | 0.905 |
| 0.2 | 338 (46) | 0.913 | 0.891 | 0.911 | 0.904 |
| 0.5 | 211 (27) | 0.852 | 0.923 | 0.840 | 0.897 |

None of the uncertainty rules shows a consistent gain over random referral. Referral removes positives, so metrics on the remainder rise partly by construction. The numbers have no CIs and rest on a few dozen remaining MSI-H patients. "Tests saved at fixed sensitivity" was not computed. I draw no triage conclusion.

## Limitations

These carry the findings of the independent audits (`reports/audit_*.md`). Audit history: Phase 1 failed round 1 and passed round 2 (conditionally). Phases 2 and 3 each failed rounds 1 and 2 on reporting, figure and wording issues and passed in round 3 after doc fixes. Phase 4 (fusion) passed conditionally and Phase 5 (explanations) passed; the doc fixes are applied and all three suggested fusion regression tests were added (I did not re-run the audit's mutants to confirm each is now killed). The Phase 7 audit (`reports/audit_phase7.md`) passed conditionally and its fixes are applied.

Sample size and uncertainty. There are 63 MSI-H patients (about 13 per fold). CIs capture patient resampling only, not fold-resampling variance. All genomics models share one fold seed. Differences of a few hundredths in AUROC are not detectable.

One development data source. All training and the main results are TCGA. The one external check (CPTAC-COAD, image-only, 62 patients) showed no detectable transfer, so nothing here shows the models work outside TCGA; genomics was checked once on an external targeted-panel cohort, where it behaves as a hypermutation proxy. Phikon was pre-trained on TCGA slides, so its gains may reflect exposure to this cohort. Site and stain shift is already a problem within TCGA (leave-site-out: 0.606 for ABMIL, 0.714 for tile-mean).

Post hoc ABMIL configuration. The plan fixed ABMIL as the primary aggregator but not its hyperparameters. I saw image-only results first (first config 0.630, nested-tuned grid 0.706), then fixed the declared config before any fusion result. A brief mislabelling of tile-mean as the primary in the status notes was reverted within 30 minutes. 0.680 and 0.699 are therefore optimistic by selection, and 0.706 because the grid was designed after seeing outer-fold results. I did not test how sensitive the fusion null is to the ABMIL configuration, beyond the tile-mean and Phikon fusions, which are also indistinguishable from genomics alone.

Labels. Agreement with an independent annotation (kappa 0.901) is not independent evidence; test-split precision was 0.800 on 21 MSI-H patients (see Data and labels).

Proxy contamination of "strict". The strict models are not proxy-free: the 24-gene ablation, the auditor's 0.809 run, the TMB analyses and the rung 6 result all point to hypermutation and MSI signal arriving through features not on the exclusion list. The 24-gene list is from memory (a random-24 removal costs only about 0.02 AUROC on average); the TMB-residualised AUROCs are bounds, not attributions; linear residualisation is not guaranteed to be conservative; and the rung 6 versus rung 3 check passes only on an unadjusted interval, only for the logistic family. The fusion result inherits this: the fused score is not independent of label biology.

Multiplicity and post hoc analyses. Everything in the ladder after rung 6 (3b, 4b, TMB alone, the proxy ablations) and the 6-comparison family were defined after seeing results. The encoder benchmark (two secondary contrasts) and the immune link (four genes) have no correction. Single-seed numbers (rungs 1 and 2, the Phikon gain) have no seed variance estimate.

Per-site results. Per-site AUROCs on few positives are anecdotal: only 8 of 34 sites have 3 or more positives, and the fusion per-site table (`reports/phase5_fusion/per_site_auroc.csv`, 13 sites, 5 with fewer than 3 positives) is not quoted.

Harness and guard. The evaluation harness audit found, and the authors fixed, patient-id normalisation holes, a dummy baseline biased below 0.5, and tests that did not catch fitting on test rows. In the second audit round, mutation testing killed 50 of 70 valid mutants; the survivors are listed in `reports/audit_phase1_r2.md`. The forbidden-feature guard still has a known false-positive defect: it flags about 290 legitimate hyphenated gene symbols, and the ID2 name false positive is kept visible. It does not hit the common driver genes used here. I did not re-run the test suite for this draft.

Reproducibility of caches. Features are reproduced numerically, not bitwise: re-extraction of 3 patients differed from the stored cache by at most 0.0078, due to float16 batch effects.

Explanations. Attention is not shown faithful. The galleries are not heatmaps; the Phase 9 slide-coordinate overlays cover only 9 extreme-score patients with up to 24 sampled tiles each and have no pathologist review. The image model is weak (0.680), which limits every image explanation. The panel gene provenance and the explanation GPU pipeline were not re-verified by the audit.

Phase 10 and later exploratory analyses. The Phikon image result (about 0.886) is a post hoc encoder comparison, not the pre-registered primary; the Phase 10 protocol files are untracked in git, so their ordering before the results rests on file timestamps; all Phase 10 audits were run by independent model sessions, not by human experts or a pathologist. The Zenodo tile set has a bag-size confound (the tile count alone scores 0.833), CPTAC slides are probably frozen sections (unconfirmed), no open labelled independent FFPE colorectal set was found, and the gated encoder H-optimus-0 was not run. Subgroup analyses by TMB band were not estimable with so few MSI-H patients in the ambiguous range, so no subgroup claim is made.

Clinical use. Nothing here supports a clinical claim: strict genomics (0.931) depends on proxies, and the image model is weak with no detectable transfer to CPTAC or across sites.

## Reproducibility

The environment is pinned in `requirements.lock.txt` (torch 2.14.1+cu126 and torchvision 0.29.1+cu126, the versions used for extraction; install the CUDA wheel matching your GPU). Data and feature caches live outside the repo (`D:\Data\msi-colon`); the Phase 1 manifest `reports/phase1/manifest.json` records sha256 hashes of the zips, the patient table and the split files. Every analysis is seeded; the split seed is 0 and ABMIL fold seeds are 1000 times the repeat plus the fold. Scripts are listed in README.md in run order. There is no single driver script that reproduces everything, and I have not re-run the full pipeline end to end for this draft. Recorded runtimes: Phikon extraction about 5 minutes and ResNet-50 resize extraction about 6 minutes on an RTX 4050; the encoder benchmark itself about 25 seconds. The numbers in this report each trace to a results file through `report/numbers_index.csv`.

## Attribution

Images: Kather, J. N., Zenodo record 3832231 (doi:10.5281/zenodo.3832231, 2020), licensed CC BY 4.0. Modifications here: centre 224 px crops and float16 feature caches. CPTAC-COAD slides (external check): Vasaikar et al. 2019 and the Imaging Data Commons (Fedorov et al. 2021), TCIA collection licence CC BY 3.0 per the verification note. Source tissue and genomics: The Cancer Genome Atlas, via the cBioPortal study `coadread_tcga_pan_can_atlas_2018` (datahub files and the public API). ResNet-50 weights: timm `resnet50.a1_in1k`, Apache-2.0. Phikon: `owkin/phikon`, under the Owkin non-commercial licence (use, sharing and derivative works for non-commercial research only, with attribution and ShareAlike; my reading of the text, not legal advice). It was used only for frozen feature extraction in this academic project, and Phikon features are not stored in the repository. Full references are in `report/refs.md`.

## Disclaimer

Research code on public, de-identified data; not validated for, and must not be used for, clinical decisions.
