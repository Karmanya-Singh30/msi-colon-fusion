# R3: Genomics-beyond-TMB, metrics, fusion (web research, Phase 10)

Verification key: [S] = page/abstract opened or seen in search results this session. [M] = from memory, no URL checked; verify before citing.
Facts about the project (AUROC 0.931 strict panel, 0.956 count, 0.964 TMB, 0.844 24-gene list, fusion -0.003) are taken from the brief, not re-checked.

## Bottom line
- The honest claim is "the strict panel is a hypermutation proxy; no evidence it carries MSI information beyond TMB." Test that directly (A1-A3) instead of arguing it.
- MSI-H is defined by MMR deficiency, which produces both high TMB and a specific indel/signature pattern. TMB is therefore partly mechanistically downstream of the label, not a nuisance. "Beyond TMB" means "beyond a count", and the question is whether any non-count feature separates MSI-H from TMB-matched non-MSI-H.
- In CRC the TMB-high non-MSI group is mostly POLE/POLD1-mutant tumours (MSS, ultramutated). That group is the natural hard negative set. It is tiny in TCGA (order of 5-10 patients; unverified count, compute it).

## Q1. Testing for signal beyond TMB

Ranked by cost and informativeness. "Leakage" = label-defining.

A1. Incremental value over TMB (cheapest, do first). [M: standard practice, Steyerberg]
  - Fit TMB-only (log TMB, maybe plus indel count) vs TMB + panel genes, nested CV with identical folds and seeds.
  - Report paired delta AUROC/AUPRC with a paired bootstrap CI (resample patients, same resample for both models), plus likelihood-ratio or DeLong test on out-of-fold predictions.
  - Expected honest result given 0.964 TMB vs 0.931 panel: delta <= 0. Say so.
  - Also include the reverse: panel residualised on TMB (regress each gene's mutation indicator on log TMB, or give the model log TMB as a forced covariate and penalise only genes).

A2. TMB-stratified or TMB-matched evaluation. [M: stratified analysis; no single canonical citation]
  - Strata: TMB quartiles, or TMB bands around the MSI-H/MSS overlap zone (roughly 10-30 mut/Mb equivalent; compute from your own counts). Report within-stratum AUROC of the panel score and of TMB.
  - Better: 1:k nearest-neighbour matching of each MSI-H to MSS on log TMB (caliper 0.2 SD), then AUROC of the panel on the matched set. TMB AUROC on matched set ~0.5 by construction, so any residual AUROC > 0.5 is "beyond TMB".
  - Warning: with 63 MSI-H and few MSS in the overlap zone, the matched n will be ~20-40 pairs. Report CI; expect it to be wide. A null here is "not detectable", not "absent".

A3. Features that are mechanistically MMR-specific, computable from open TCGA MAF (cheap to moderate).
  - Indel fraction / indel-to-SNV ratio; frameshift fraction; share of indels in homopolymers/repeats (>=5 bp); C>T at CpG fraction. All from the MC3 MAF or GDC MAF (open). Cheap. [M]
  - Mutational signatures via SigProfiler/deconstructSigs/MuSiCal on exome SNVs: SBS6, SBS15, SBS21, SBS26, SBS44 are listed together as MMR-deficiency signatures in COSMIC/Signal. [S] https://signal.mutationalsignatures.com/explore/consensusReferenceCancerSignature/65 ; Alexandrov et al. Nature 2020 [M]. Exome has few SNVs per MSS sample so signature fitting is noisy for MSS; fit with a fixed MMR signature set rather than de novo extraction.
  - ID signatures (ID1/ID2 slippage, ID7 and ID14 are MMRd-associated per COSMIC; ID7 membership unverified [M]). Needs indel calls with context; exome gives few indels, so ID fits are coarse.
  - LEAKAGE CAVEAT: SBS/ID MMR signatures and indel burden at microsatellites are readouts of the same defect that defines MSI. They are not leakage in the sense of using the label, but they are label-defining biology; a model using them shows "genomic MMR-deficiency signature detection", which is legitimate but must not be sold as "driver mutations predict MSI". Report separately.
  - Zhao et al. eLife 2014: MMR deficiency gives a distinct mutation signature in WGS/WES. [S] https://elifesciences.org/articles/02725.pdf

A4. MSI callers on exome data (MSIsensor, MANTIS, MSIsensor-pro). [S for existence]
  - They measure microsatellite length changes from BAMs. Controlled-access BAMs in GDC are needed for TCGA (not open). Do not run: it is effectively the label (label-defining leakage). TCGA MSI labels themselves came from PCR/MSIsensor/MANTIS-type calls, so using these as features = circular.
  - MANTIS: https://ohiostate.elsevierpure.com/en/publications/performance-evaluation-for-rapid-detection-of-pan-cancer-microsatellite/ [S]; MSIsensor-pro: https://mouseion.jax.org/stfb2020/167/ [S].
  - Gene-level hits in MMR genes (MLH1, MSH2, MSH6, PMS2, plus MSH3/MLH3): leakage-adjacent. They are causal for MSI via somatic/germline mutation, but MLH1 loss is mainly epigenetic. Exclude from the "strict" panel (already) and report an "MMR genes only" model as a separate labelled line.
  - Target genes with coding microsatellites (e.g. ACVR2A, RNF43, BRAF V600E vs, TGFBR2, JAK1, B2M, etc.) are well known MSI-H hotspots. They are downstream of MSI, so a positive result is expected. They are "post hoc MSI-prone" in the same way as the 24-gene list, which is why it dropped; treat as expected enrichment, not independent evidence. Mutation-signal here is again largely tied to TMB (frameshift at repeats).

A5. Non-mutation modalities (open TCGA via GDC/UCSC Xena/cBioPortal).
  - MLH1 promoter methylation (HM450 probes) / CIMP-high status: causal for sporadic MSI-H; strongly predictive. Cheap from Xena. LEAKAGE: close to label-defining (same mechanism); do not call it independent. Note BRAF V600E correlates with CIMP/sporadic MSI-H (known; [M]).
  - MLH1 mRNA expression (low), immune/cytotoxic signature (CD8, IFNG, GZMA/PRF1), and CIMP genes: MSI-H tumours are immune-hot. An expression model is independent of TMB in measurement but still consequence-of-MSI, and partly confounded by immune infiltration that H&E can also see (relevant to fusion double counting).
  - Qiu et al. 2022 Front Oncol: H&E-only AUC 0.809; H&E + DNA methylation AUC 0.952 (multimodal). [S] https://pmc.ncbi.nlm.nih.gov/articles/PMC9295995/ (abstract summary only; cohort size and validation scheme unchecked).
  - Lin et al. 2020 on MSI and the microenvironment in CRC (TCGA-CRC, DDR mutations). [S snippet] https://pmc.ncbi.nlm.nih.gov/articles/PMC7435056/

Practical rule: label each feature set as (i) TMB-like proxy, (ii) MMR-mechanism readout (signatures, indel/frameshift fraction, MLH1 methylation), (iii) downstream consequence (target-gene hits, immune signature). Only (ii) vs (i) tells you whether anything beyond TMB exists, and (ii) is still label-adjacent. State that in the report.

## Q2. Honest metrics for 63/423 MSI-H (prevalence 14.9%)

- Majority-class accuracy = 360/423 = 85.1%. Any "accuracy above 93%" claim must be placed against that: a model has to beat 85.1% and be judged by balanced accuracy (chance = 50%), sensitivity and specificity at a stated threshold, MCC, and AUPRC (chance = prevalence 0.149; baseline line goes on the plot).
- AUROC alone is insensitive to prevalence and hides precision problems. Saito & Rehmsmeier, PLoS ONE 2015: PR plot is more informative than ROC on imbalanced data. [S] https://pmc.ncbi.nlm.nih.gov/articles/PMC4349800/ . Report both, with PPV/NPV at the operating point.
- Threshold: choose (Youden or fixed sensitivity 0.95 as a screening rule) inside the training folds of nested CV, never on the evaluation fold or the external set. Apply the frozen threshold to MSK-IMPACT; report the drop. [M, standard]
- CIs: stratified bootstrap (resample within class) 2000x for AUROC/AUPRC; for CV estimates remember fold-to-fold dependence makes CIs optimistic; repeated stratified CV and report the spread. With 63 positives, AUROC CI half-width is typically ~0.03; AUPRC wider. Varoquaux "Cross-validation failure: small sample sizes lead to large error bars" is the usual citation; [M], no URL checked.
- Calibration: reliability curve, calibration slope and intercept, Brier score; Van Calster et al. BMC Med 2019 "Calibration: the Achilles heel of predictive analytics" [M, URL not checked]. Report calibration on external data before and after any recalibration; the project already has a Phase 9 calibration step, report it as-is.
- Decision curve analysis (net benefit vs treat-all/treat-none; Vickers and Elkin 2006, Med Decis Making [M]) is useful only if a clinical use is stated, e.g. a "pre-screen to send to IHC/PCR". Keep to one panel; for a genomics proxy the honest comparison curve is "TMB threshold" and "treat all".
- External-set caution: MSK-IMPACT is a targeted panel with different TMB scaling than TCGA exomes; also its MSI labels come from MSIsensor-type scoring on the same sequencing (partly circular). Report that.
- Wording template: "On 423 TCGA patients (15% MSI-H) the panel has AUROC 0.93 [CI], AUPRC x [CI] (chance 0.15), balanced accuracy y at a threshold fixed in inner CV. A TMB-only baseline reaches 0.964; therefore the panel does not add information beyond mutation burden." Avoid "accuracy above 93%" without the 85.1% baseline sentence beside it.

## Q3. Why fusion adds nothing, and a better fusion analysis
- When one modality is a near-sufficient statistic for the label (genomics/TMB at 0.96), the other modality's marginal information is capped by the remaining headroom (~0.04 AUROC) and by the paired noise. A CI for the delta of [-0.023, +0.016] already says "no gain larger than ~0.02 detectable". Also: image models of MSI largely read the same biology (immune infiltrate, mucinous/poorly differentiated morphology) that genomics encodes, so errors overlap. Late fusion of two scores that are both ~monotone in the same latent hypermutation state yields little.
- Fusion adds value only where the dominant modality is uncertain. More informative analyses (cheap, post hoc on existing out-of-fold predictions):
  1. Subgroup AUROC/AUPRC of image-only, genomics-only, and fusion in the ambiguous TMB band (e.g. mid-quantile of TMB where MSI-H and MSS overlap), and in TMB-low MSI-H (false negatives of the genomics model). Report n and CI honestly; the ambiguous band will have a few dozen patients.
  2. Error analysis: list MSI-H cases the genomics model misses (low TMB) and check the image score on exactly those; and POLE/hypermutated MSS cases, where genomics false-positives and the image might correct. Counts, not just AUC.
  3. Complementarity measure: correlation of out-of-fold errors, and the stacking meta-learner's weight on image once TMB is in the model. If the weight on image is ~0, state it.
  4. Reverse framing: image-only vs image + TMB shows what genomics adds to the image (the more commonly useful clinical question, since image is available first).
  5. Net reclassification / decision curve for fusion vs genomics-only in the ambiguous band.
- Do not run many subgroups and report the best; pre-specify two bands and report both.

## Q4. Published image+genomics/multimodal MSI numbers (check before quoting)
- Qiu 2022, Front Oncol: H&E AUC 0.809; H&E + DNA methylation 0.952. [S, summary only]. https://pmc.ncbi.nlm.nih.gov/articles/PMC9295995/ (omics here includes methylation, i.e. strongly MSI-linked features; not comparable to a mutation panel).
- Liu et al., M2Fusion (arXiv 2401.07854): pathology WSI + radiology CT, 352 cases, CV AUC 0.8177 vs 0.7908 (feature-level) and 0.7289 (decision-level). [S] https://arxiv.org/abs/2401.07854 . This is image+radiology, not genomics, so low relevance.
- Review of multimodal WSI in CRC (Jonnagaddala 2025): says most studies integrate modalities to improve diagnosis/survival; no MSI-specific genomics+image number extracted. [S snippet] https://pmc.ncbi.nlm.nih.gov/articles/PMC12644990/
- Not found / unverified: Kather et al. 2019 (Nat Med) deep learning H&E MSI (TCGA CRC AUROC ~0.77, [M]); Echle 2020 Gastroenterology (large multicentre, AUROC ~0.96 external [M]). These are image-only references, useful to state that image-only literature performance is commonly 0.77-0.96 depending on cohort and training size. I did not find a paper reporting that adding mutation panels to an H&E model gives a measured gain on TCGA-CRC MSI; do not claim the literature shows one.
- Treat all "fusion beats unimodal" numbers in small (n<500) cohorts as optimistic unless tested with held-out external data and paired CIs.

## Ranked low-effort analyses (what each can honestly show)
1. TMB-only vs TMB+panel nested comparison, paired bootstrap delta (hours). Shows: panel does or does not add to TMB. Likely: no.
2. Baseline table: majority accuracy 85.1%, TMB, count, strict panel, 24-gene list; AUROC, AUPRC (chance 0.149), balanced accuracy, MCC with inner-CV threshold (hours). Kills the "accuracy above 93%" ambiguity.
3. TMB-matched/strata AUROC of panel (hours). Shows: whether any within-TMB signal exists; low power, report n and CI.
4. Indel fraction, frameshift fraction, MMR SBS (6/15/21/26/44) exposures from the MAF, as a separate "mechanism" feature set, compared with TMB and combined with TMB (half a day). Shows: whether MMR-specific features beat a count; flag as label-adjacent.
5. Fusion subgroup analysis in ambiguous TMB band and in TMB-low MSI-H (hours; uses existing predictions). Shows: whether image helps exactly where genomics is weak; may remain null with a wide CI.
6. POLE/POLD1 hypermutated MSS check (small): does the model call them MSI-H? A model that does is a hypermutation proxy; direct demonstration.
7. MLH1 methylation / CIMP / immune expression as an additional line (half a day; Xena). Strong but near label-defining; report as upper bound, not as independence evidence.
Skip: running MSIsensor/MANTIS on BAMs (controlled access, circular).

## Uncertainty
- Specific numeric counts (POLE n, matched n), TMB threshold bands, and COSMIC ID7/ID14 membership are not verified; compute counts from your own data.
- Items marked [M] come from memory with no URL opened this session.
- Qiu 2022 numbers come from a search-tool summary, not a full read.
