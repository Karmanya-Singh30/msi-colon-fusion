# Data report: U3 (label agreement) and U4 (image x genomics overlap)

Run 2026-12-04 by `scripts/build_patient_table.py` (reads zip member names only; no images extracted). Raw numbers: `D:\Data\msi-colon\tables\u3_u4.json`. Nothing here was committed.

## Tables downloaded (about 315 MB total, well under 5 GB)

Study `coadread_tcga_pan_can_atlas_2018`, all in `D:\Data\msi-colon\tables\cbioportal\`.

| File | Source | Note |
|---|---|---|
| data_clinical_patient.txt, data_clinical_sample.txt, meta_* (6 small files) | cBioPortal datahub (raw/media.githubusercontent.com, `cBioPortal/datahub`, `public/coadread_tcga_pan_can_atlas_2018`) | Sample table holds MSI_SCORE_MANTIS, MSI_SENSOR_SCORE, TMB_NONSYNONYMOUS |
| data_cna.txt (33 MB), data_mrna_seq_v2_rsem.txt (101 MB) | same | Discrete CNA; RSEM expression (all genes, 592 columns each) |
| mutations_api.json (183 MB) + sequenced_sample_list.json | cBioPortal API `www.cbioportal.org/api/molecular-profiles/..._mutations/mutations/fetch` | The datahub LFS object for data_mutations.txt returns 404 (server-side missing), so the API was the only route. Same study and profile; 208,739 calls, 534 sequenced samples |

Not downloaded: methylation, RPPA, SV, timelines, z-score expression, segment files. SHA-256 for every file: `D:\Data\msi-colon\tables\manifest.sha256` (derived files: `derived.sha256`). Zips: `raw\manifest.sha256`. Commands: `scripts/download_tables.sh` (written after the fact from what I ran; not re-executed end to end).

Derived: `patients.csv` (423 rows), `msi_scores.csv` (raw MANTIS/MSIsensor/TMB, label-side only, not a feature source), `mutations_slim_nonforbidden.tsv` (all genes except MLH1/MSH2/MSH6/PMS2/BRAF, 208,577 rows), `u3_disagreements.csv`.

`patients.csv` columns: patient_id, image_split, image_label, n_tiles, n_slides, tss, independent_msi_label, has_mut, has_cna, has_rna, has_genomics (= all three present).

## U3: zip label vs independent TCGA annotation

cBioPortal has no categorical MSI status here, only continuous scores. Primary independent label: MANTIS > 0.4 (threshold from my background knowledge, not verified against a source; chosen before looking at results). 421 of 423 patients have a MANTIS score (TCGA-A6-5661 and TCGA-A6-5662 do not; their MSIsensor scores, 33.4 and 1.0, agree with their zip labels 1 and 0).

Confusion matrix, rows = zip label, cols = MANTIS label (non / MSI-H):

|  | indep non | indep MSI-H |
|---|---|---|
| zip nonMSIH | 350 | 9 |
| zip MSIH | 2 | 60 |

- Kappa 0.901; zip-MSIH recall of independent MSI-H 0.968; precision 0.870. Passes the U3 thresholds (kappa >= 0.8, recall and precision >= 0.85).
- By split: train kappa 0.931 (precision 0.909); test kappa 0.845 (precision 0.800, below 0.85 on 21 MSI-H, so noisy).
- Sensitivity: MSIsensor >= 10 kappa 0.933 (n=423, 7 disagreements); MSIsensor >= 3.5 kappa 0.925; MANTIS > 0.5 kappa 0.943.
- 11 disagreements listed in `u3_disagreements.csv`. Nine of the 11 are zip nonMSIH with MANTIS 0.40-0.62; 7 of those have MSIsensor < 2, so they look like MANTIS noise near the threshold. The real conflicts: TCGA-AG-A008 (MANTIS 0.62, MSIsensor 27.4, zip says non), TCGA-AG-A00C (MANTIS 0.56, MSIsensor 0.9), and two zip MSIH with low scores (TCGA-CK-6747 MANTIS 0.37; TCGA-DC-6154 MANTIS 0.33, MSIsensor 1.6).

Surprises and caveats:
- The MANTIS threshold is fragile. The score has a floor near 0.33-0.35 (median 0.345; 294 patients lie in 0.3-0.4). At > 0.3 kappa collapses to 0.05. Kappa is stable only for thresholds around 0.4-0.5. MSIsensor separates more cleanly and is the more robust independent label; consider using it as primary, a decision for the lead.
- Agreement is not fully independent evidence: Kather's labels very likely derive from the same TCGA MSI calls. It shows consistent label transcription, not independent biology.
- Verdict: U3 passes (no stop gate).

## U4: image AND genomics overlap

All 423 image patients are present in all three genomic modalities (mutation, CNA, RNA). Overlap equals the image cohort (checked by header parsing and the sequenced list; also 423/423 have at least one mutation row).

| Split | MSS (non) | MSI-H | Total |
|---|---|---|---|
| train | 239 | 42 | 281 |
| test | 121 | 21 | 142 |
| all | 360 | 63 | 423 |

MSI-H overlap = 63, above the U4 threshold of 40, so fusion is not forced to exploratory-only on that count. POLE-mutated patients in the cohort: 36 (any POLE mutation, not filtered to exonuclease domain, so the U5 count of >= 5 is not yet settled; many will be passengers in hypermutated tumours).

## Other findings

- Bag-size confound is large, as the plan feared. Tiles per patient: train non-MSIH mean 40.9 (max 99, min 1); train MSIH mean 232.8 (median 250); test non mean 224.3, test MSIH 248.7 (max 500 where a patient has two slides). 5 patients have more than one slide. Fixed-N subsampling is mandatory; N must be low (e.g. <= 30) to keep nearly all train non-MSIH patients, and some have 1-2 tiles.
- Tile coordinates are in filenames (`_(x,y).jpg`), consistent with U2 being resolved.
- 34 TSS codes; AA has 79 patients (15 MSI-H), several TSS have 0 MSI-H (e.g. DM, 22 patients). Leave-TSS-group-out will need grouping.
- Raw mutation JSON is kept but includes the forbidden MMR/BRAF genes; downstream code should read only the slim table.

## Forbidden-feature check (`msi.eval.leakage.forbidden_features`)

- Candidate feature columns of patients.csv (n_tiles, n_slides, tss, has_*, image_split, image_label): none flagged. The only flagged column is `independent_msi_label` (matches the MSI token), which is correct since it is a label, never a feature.
- Panel gene names APC, TP53, KRAS, NRAS, PIK3CA, SMAD4, FBXW7, POLE, POLD1, ARID1A, CD8A, GZMB, CD274, PDCD1: none flagged.
- Guard issue for the harness owner (I did not edit it): across all genes in the slim table the guard flags about 290 legitimate gene symbols with a hyphen and number (H1-1, IGHV1-2, KRTAP10-1, NKX2-1, TRBV7-8 ...) because the `_OPAQUE` token regex treats the numeric token after splitting as an opaque id. This does not hit the common driver genes but would reject some hyphenated symbols; false positives, not leaks.

## Not checked

Downloads were not re-run from the script end to end. No tests were run (the new script has asserts only). MANTIS/MSIsensor thresholds are unverified background knowledge. Slide barcodes were not matched against the GDC.
