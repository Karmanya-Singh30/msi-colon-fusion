# MSI-H vs MSS colorectal classifier: master plan

Version 1, 2026-12-04. Source of truth for orchestration. Seed for `/gsd:new-project` (use as PRD).
Brief and reasoning: `D:\Karmanya-HQ\10-Projects\msi-colon-fusion-brief.md`. Vault record: `msi-colon-fusion.md`.
Tags: [V] verified, [R] from the ChatGPT report, [K] background knowledge, [A] assumption to verify in a named phase, [E] my estimate.

## 0. Goal and primary question

Predict MSI-H vs MSS from H&E tiles and genomics, explain predictions, and quantify how much apparent performance is leakage.

**Primary endpoint (fixed now, before any result):** patient-level AUROC. Out-of-fold scores are averaged across the 3 CV repeats to one score per patient, then 95% CIs come from bootstrapping patients. This CI does not capture fold-resampling variance; the report says so.
**Primary comparison:** image-only ABMIL (primary encoder, below) vs late fusion with strict genomics, **both evaluated on the identical overlap cohort only** (patients with image AND the genomic modality; N stated), paired bootstrap over patients.
**Expected power (honest):** with about 65 MSI-H patients [R] the CI half-width is likely 0.05-0.08 [E]; a fusion gain below roughly 0.05 AUROC will probably be undetectable. The most likely outcome is therefore "fusion not distinguishable from image-only", and the report's abstract says so up front if that is the result. A null result is valid.
Everything else is secondary or exploratory and is labelled so in the report.

## 1. Fixed design

### Data
- Images: Zenodo 3832231, 512 px tiles, 0.5 um/px, Macenko-normalised, MSI-H vs NonMSIH (MSI-L with MSS), patient-level 2:1 official split, train undersampled, test not [V]. Fallback: 2530835 (positive class is MSI OR hypermutated [V], so its labels are partly defined by mutation burden). **The fallback is image-only work, unless labels are re-derived from an independent TCGA MSI annotation. It is forbidden as the label source for any genomic or fusion claim.**
- Genomics: cBioPortal `coadread_tcga_pan_can_atlas_2018`: mutations (534 pts), RNA (592), CNA (592) [R]. Patient barcode join (first 12 characters, `TCGA-XX-XXXX`).
- External: CPTAC-COAD, 106 subjects, 373 slides, 66.69 GB [R].
- Cohort = patients with image tiles AND the genomic modality in use. Report N per modality; never silently mix label versions.

### Splitting and evaluation (built in Phase 1, frozen after)
- Pool official TRAIN+TEST patients. Repeated patient-level CV, 5 folds x 3 repeats (seeded), stratified by label and by tissue-source-site (TSS) group where counts allow. Official TEST is a sanity check only (it is a subset of the pooled data, not independent, and TRAIN is undersampled).
- **Required result, not an optional check:** performance by TSS group, plus a leave-TSS-group-out (or TSS-adjusted) AUROC, because MSI-H correlates with site and tumour location [K]. Report how much AUROC drops.
- Any feature selection, scaling, imputation, thresholding and stacking happens inside the training fold only. Stacking uses inner out-of-fold predictions (nested), never in-sample branch scores.
- Metrics: AUROC, AUPRC, sensitivity at 90/95% specificity; bootstrap CIs over patients; paired bootstrap for model comparisons. Brier and calibration curves are secondary and reported only after in-fold recalibration, because the tile classifier trains on class-balanced tiles (prior shift). With ~65 MSI-H patients (about 13 per fold) [R], fold-level numbers are noisy; only the pooled per-patient score is headline.
- Baselines always reported: prevalence-only, tile-mean logistic (Kather style), Kather 2019 0.77 and IDaRS 0.90 as literature context only [R].

### Image branch
- **Bag-size control:** 3832231 undersampled tiles in official TRAIN to balance classes but not in TEST [V], so MSS patients in TRAIN can have far fewer tiles than MSI-H or TEST patients, and bag size would track label and split. Phase 1 reports tiles per patient by class and split and flags patients with zero tiles. Every patient is then subsampled to the same fixed tile count N (chosen from that table, seeded) for ALL aggregators and all analyses. Patients below N are reported and handled by one documented rule decided in Phase 1.
- Features cached once per encoder as float16 `.npy` per patient, at that fixed N [E], seeded. Default crop: centre 224 px at native 0.5 um/px (matches foundation-model training scale) [A]; ablation: whole tile resized to 224.
- **Pre-registered primary configuration (fixed now):** ResNet-50 ImageNet encoder (or one named ungated pathology encoder chosen in Phase 0 and written here before any results), centre 224 px crop, fixed N. All other encoders and the whole-tile-resize crop are secondary comparisons, never used to pick the primary.
- **Disclosure (2026-12-04, added after the Phase 2 audit):** the plan fixed ABMIL as the primary image aggregator but not its hyperparameters. Image-only runs were seen first: fixed 40 epochs/wd 1e-3 gave 0.63-0.69, a nested-tuned grid gave 0.706 (the grid was designed after seeing those results). Before ANY fusion result, the primary ABMIL was then fixed to epochs=25, wd=1e-2, d_h=32, drop=0.5, lr=2e-4, N=24 (src/msi/fusion/bases.py ABMIL_CFG); this is the ABMIL used in Phases 4-5 (AUROC 0.680). A brief mislabelling of tile-mean as primary in STATUS.md was reverted within 30 minutes (commits aea5940, 66b0ee5). Primary strict genomics model = rung 3 logistic panel (fixed before fusion). Tile-mean (0.800) and Phikon (0.886) are secondary comparisons, never the primary.
- Encoders: ResNet-50 ImageNet (default, no gate). Gated: UNI, CONCH, Virchow, only if access is granted and the licence allows. Request access on day one (approval can take days). Checked via the Hugging Face API on 2026-12-04 by a subagent (weights not downloaded) [R]: ungated and no login needed are `owkin/phikon` (ViT-B/16, 86M, 768-d; licence listed as "other", terms not read), `owkin/phikon-v2` (ViT-L, 303M, 1024-d; licence "other", terms not read) and the CTransPath port `1aurent/swin_tiny_patch4_window7_224.CTransPath` (Swin-T, GPL-3.0). `histai/hibou-b/L` are gated but auto-approved on login (Apache-2.0). `kaiko-ai/midnight` is MIT but 1.1B parameters, tight on 6 GB, skipped. UNI, UNI2-h, CONCH, Virchow, Virchow2, H-optimus-0 are all gated (auto-approval after accepting terms; UNI/CONCH/Virchow2 are CC-BY-NC-ND-4.0). **Named secondary ungated encoder: `owkin/phikon`** (optional third: phikon-v2). Primary encoder weights are `timm/resnet50.a1_in1k` (Apache-2.0), pinned by id. VRAM headroom for all of these is the subagent's arithmetic, not a test [E]. UNI licence is non-commercial/no-derivatives per the LazySlide excerpt [R]: frozen feature extraction for coursework only; never commit UNI-derived weights or feature files to the repo.
- Aggregators: tile-mean logistic; gated attention MIL (ABMIL) on cached features, 5 seeds (no ensemble was built; uncertainty uses 3-repeat variance and attention entropy). VRAM is not a constraint for ResNet-50, Phikon and ABMIL on cached features [E]; 1B-parameter encoders are skipped.
- **Training protocol (no outer-fold peeking):** hyperparameters and epoch count are fixed in config before any results, or chosen on an inner validation split carved from the training fold only. Early stopping, model selection and threshold choice never use the outer test fold. Phase 2 audit checks this by code reading.

### Genomic branch (leakage tiers, the leakage ladder)
Rungs, each evaluated on identical folds. Each rung's feature list is written to a file in Phase 3 and asserted by an automated test:
1. Image, tile-level split (deliberately wrong, shows inflation).
2. Image, patient-level split (correct).
3. Genomics "strict": curated driver-gene mutation panel only. Excluded: MLH1, MSH2, MSH6, PMS2 (mutation, CNA, expression), TMB or any total mutation count, MANTIS, MSIsensor, indel counts, MLH1 promoter methylation, BRAF [R].
4. Genomics "strict expression": in-fold-selected expression genes with the same exclusions. Caveat: expression and CNA can still proxy MMR deficiency (immune and hypermutation transcriptome), so "strict" means no direct label-defining features, not no proxies [K].
5. Genomics "biology-inclusive": rung 3 plus BRAF.
6. Genomics "forbidden" (control): TMB and MMR genes added on purpose. Pass condition: rung 6 AUROC exceeds rung 3 with the paired-bootstrap lower bound above 0; if not, investigate before continuing.
Implicit-TMB check (an analysis, not a rung): gene-level mutation indicators of large or frequently hit genes can proxy hypermutation even with TMB removed [K]. Report correlation of rung 3/4 scores with total mutation count and a TMB-residualised comparison.
Models: L2/elastic-net logistic first, gradient boosting second, SHAP on the winner.
Expression note: an RNA model will likely score high through genuine immune and MMR biology; the report frames it as prediction, not independent validation [R].

### Fusion
Late fusion of image OOF score and genomic OOF score by a small logistic stack (nested). Stretch: MCAT-style genomics-guided attention, only if the core is done by 2027-01-05.

### Explanations
- Image: attention-ranked top-k tile gallery per patient. **Slide-overlay heatmaps are probably impossible for 3832231** because pre-tiled filenames likely carry no coordinates [A, check in Phase 1]. If true, heatmap demos come from a small set of raw TCGA diagnostic slides (10-20 slides, cap 20 GB, from GDC) that we tile ourselves, so the main explanation figure does NOT depend on the cuttable CPTAC phase. Needs Karmanya's yes (see section 4). CPTAC heatmaps are a bonus.
- Faithfulness test: delete top-k attended tiles vs random tiles, compare AUROC drop. Compare attention vs integrated gradients.
- Genomic: coefficients and SHAP, plus a feature-removal check.
- Model-randomisation sanity check for explanations.

### Unique core analyses (exploratory, labelled as such)
1. Leakage ladder (above).
2. POLE test: patients with POLE exonuclease-domain mutations, usually MSS but hypermutated [K]; descriptive only if n < 5.
3. Immune link: patient-level, does the image score carry immune-gene signal (CD8A, GZMB, PD-L1 pathway) beyond the MSI label (residualised)? Tiles have no expression, so this is patient-level only.
4. Encoder benchmark on identical splits.
5. Uncertainty-aware triage: repeat-to-repeat score variance (no ensemble was built) plus attention entropy, risk-coverage curve, tests saved at fixed sensitivity.
Stretch: MCAT-style fusion, CONCH text probe. Cut: self-supervised pretraining.

## 2. Unknowns, each with a named check and a fallback

| ID | Assumption | Checked in | If false |
|---|---|---|---|
| U1 | 3832231 filenames keep TCGA patient barcodes | Phase 1 | Fall back to 2530835 (barcodes per [R]) for image-only work; genomic and fusion claims require labels re-derived from an independent TCGA MSI annotation, never the MSIMUT label. If neither is possible, drop fusion and say so |
| U2 | Tile coordinates absent | Phase 1 | If present, slide-overlay heatmaps from the tiles directly; if absent, tile 10-20 raw GDC slides ourselves for heatmap demos (needs approval) |
| U3 | Image-dataset label agrees with the cBioPortal MSI annotation | Phase 1 | Measure with Cohen's kappa plus MSI-H recall and precision (accuracy is meaningless at about 13% prevalence). Proceed if kappa >= 0.8 and MSI-H recall and precision >= 0.85 [E thresholds]; otherwise investigate mismatches, document them, and if kappa < 0.6 stop and reassess |
| U4 | Enough patients overlap image and each genomic modality | Phase 1 | Use whichever modality has most overlap; report N and MSI-H count in the overlap cohort. The overlap cohort (not the image cohort) defines the primary comparison. If overlap MSI-H < 40 [E threshold], fusion is reported as exploratory only |
| U5 | POLE-mutant patients >= 5 in overlap | Phase 3 | Descriptive case study only |
| U6 | HF access to UNI/CONCH/Virchow granted | Phase 2 | Benchmark ResNet-50 vs other open encoders available without gating |
| U7 | CPTAC slide type and download route workable | Phase 6 start | Check frozen vs FFPE in metadata before downloading 66 GB; if mostly frozen, run as a domain-shift experiment; if no route, cut the phase |
| U8 | CPTAC MSI labels obtainable from CPTAC clinical tables | Phase 6 start | Use cBioPortal CPTAC `MUTATION_PHENOTYPE`; otherwise cut |

## 3. Phases, gates and audit checklists

Each phase: planner, executors (max 2 parallel), then a fresh-context auditor that sees only the plan and outputs. Gate passes only if every checklist item is met. Two failed audits means stop and ask Karmanya.

| Phase | Target | Deliverables | Audit checklist (must all pass) |
|---|---|---|---|
| 0 Setup | Dec 4-6 | Trimmed skill list, GSD initialised from this plan with `model_overrides` confirmed, `.planning/`, pinned env (lockfile), repo layout, gitignore, example config, STATUS.md | Lockfile matches installed packages; no secrets in repo; data paths outside repo and `src/msi/data/` not ignored; tests runner works; GPU gate: CPU torch is pinned for now and `torch.cuda.is_available()` is recorded as open, blocking Phase 2 (feature extraction) but not Phase 1, until the CUDA wheels are installed |
| 1 Data and harness | by Dec 12 | Downloads, manifest with hashes, patient/tile table, label table, split files, metrics module, leakage assertions | U1-U4 resolved and written down; tiles per patient by class and by split reported, zero-tile patients flagged, fixed per-patient tile count N chosen and documented; no patient in two folds (automated); tile counts and patients per class reported; label agreement reported; metrics unit-tested on synthetic data with known AUROC; dummy and prevalence baselines run end to end |
| 2 Image | by Dec 20 | Feature caches, tile-mean, ABMIL, encoder benchmark, tile-split inflation rung | Tile-mean patient-level AUROC within 0.10 of Kather 2019's 0.77 (i.e. 0.67-0.87) or the gap is explained in writing; 5-seed variance reported; training protocol (fixed hyperparameters or inner validation; no early stopping or selection on the outer fold) confirmed by code reading; after fixed-N subsampling |correlation| of bag size with label and with split < 0.1; TSS-group performance and leave-TSS-group-out AUROC reported; caches reproducible from seed; CIs present; no test-fold information in training (audit by code reading) |
| 3 Genomics | by Dec 27 | Joined cohort, strict/inclusive/forbidden models, ladder, POLE test, implicit-TMB check | Feature lists per rung written to file and matched against the exclusion list by an automated test; selection inside folds (code check); rung 6 vs rung 3 paired-bootstrap lower bound > 0, else investigated before continuing; implicit-TMB correlation reported; ladder figure produced with every rung's CI |
| 4 Fusion | by Jan 5 | Nested late fusion, ablations, triage curves, primary endpoint result | Stack uses inner OOF only; same patients across all compared models; primary comparison reported with paired CI whatever the sign |
| 5 Explanations | by Jan 12 | Tile galleries, faithfulness tests, SHAP/IG, immune link | Faithfulness criterion fixed in advance: top-k deletion AUROC drop exceeds random-deletion drop with paired-CI lower bound > 0 over 5 seeds. If it fails, the report states attention is not shown faithful and drops explanatory claims (the gate checks that report text matches the result, not that the test passes); randomisation sanity check run; claims marked exploratory |
| 6 External (cut candidate) | by Jan 22 | CPTAC tiling, image-only external AUROC, heatmaps | U7/U8 resolved first; domain shift stated; no tuning on CPTAC |
| 7 Write-up | by Jan 31 | Report 8-10 pages, README, figures, reproduction script | Every number in the report traces to a results file; limitations section lists U-items and sample size; clinical-use disclaimer and data attribution present |

Timeline notes: Phase 1 is critical-path slack (downloads, hashes, U1-U4, harness in about 6 days is tight); Dec 20-Jan 1 overlaps the holidays, so expect reduced throughput [E]; the Jan 22-31 window doubles as the buffer if Phase 6 is cut. Disk budget on D: (cap 100 GB): Zenodo 3832231 (3.4 GB [V]) + extracted tiles + feature caches + optional GDC slides (20 GB cap) + CPTAC (66.69 GB [R]) will not all fit with headroom; Phase 1 sizes the extracted tiles, and CPTAC is downloaded only after earlier data is archived or compressed.
Critical path: Phase 1 (U1 decides the dataset). After Phase 1, Phase 2 (image) and Phase 3 data prep can run in parallel with two agents.

## 4. Orchestration rules
- Roles: researcher, planner, plan-checker, executor, debugger, verifier, eval-auditor, code-reviewer, doc-writer (GSD agents). Max 3 parallel. Auditors always fresh-context.
- **PLAN.md is the single source of truth.** GSD's ROADMAP/REQUIREMENTS are seeded from it and diffed against section 3 before acceptance; any change goes into PLAN.md first.
- `.planning/STATUS.md`: agent, task, state, last result; updated on every start and finish. Messages start with a one-line "agents now" summary.
- Failure rule: two attempts per task in a session, then a fresh session with the symptom only. Every third task: one-line "right project, right scope?" check.
- Git: atomic commit per task, branch per phase, merge to main after audit. Push to private GitHub only after `gh auth login`.
- Vault: daily log per task, project file per gate, usage CSV row per session, handoff on pause.
- Pre-approved downloads: Zenodo 3832231, TCGA tables, CPTAC-COAD in Phase 6; cap 100 GB on `D:\Data\msi-colon`. Anything else needs Karmanya.
- **Pending from Karmanya (one batch):** (1) yes/no to 10-20 raw GDC diagnostic slides, cap 20 GB, for heatmaps; (2) Hugging Face access requests for UNI, CONCH, Virchow, today; (3) `gh auth login`; (4) rubric, whenever available.
- Before the first usage-CSV row, read `30-Logs/usage/README.md` in the vault.
- Stop gates: audit failed twice; out-of-list download; scope or dataset change; anything that sends or publishes.

## 5. Repo layout
```
src/msi/{data,features,models,eval,explain}/   configs/   results/   reports/   tests/   scripts/
.planning/   PLAN.md   README.md   env lockfile
```
Data, features, checkpoints stay outside git (manifest with hashes committed).

## 6. Risks and cut list
- Cut order: CPTAC genomics (an optional extension of Phase 6, after the image-only external check), CPTAC external, SHAP depth, then stretch items. Never cut: harness, image baseline, strict genomics, fusion, explanations with sanity checks.
- Main scientific risks: small MSI-H count, site/stain confounding in TCGA (check tissue-source-site vs prediction in Phase 2), implicit-TMB leakage via mutation indicators, frozen-vs-FFPE shift in CPTAC.
- Time-box: any phase over its target by 3 days triggers a scope review (cut list applied).

## 7. Definition of done
Report and repo reproduce every headline number from the lockfile and seeds; primary endpoint and comparison reported with CIs; leakage ladder figure present; limitations honest; vault and git current.

## 8. Not verified (do not assume)
Compute times and VRAM headroom [E]; whether tile filenames hold barcodes or coordinates [A]; POLE count [A]; CPTAC slide type, labels and download route [A]; HF access and licence suitability for UNI/CONCH/Virchow [R]; all [K] biology statements; exact overlap counts.
