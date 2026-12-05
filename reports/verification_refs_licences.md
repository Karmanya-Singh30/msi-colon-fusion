# Verification: references and licences (2026-12-05)

Method: web fetches of Europe PMC, PMC, Crossref, arXiv, Zenodo, Hugging Face, GitHub (Owkin LICENSE.txt), plus searches. Nature Medicine full text and PubMed were blocked (cookie/identity walls), so Kather 2019 numbers are second-hand (see D1). Nothing in report.md, README.md or PLAN.md was edited.

## Claims that must change in report/report.md (and README)

| # | Where | Current text | Correct / required |
|---|---|---|---|
| D1 | report.md line 15 | "The literature values from PLAN.md are 0.77 for Kather 2019 and 0.90 for IDaRS; both come from a secondary report and I have not checked them against the papers." | Both values are real but need cohort labels. 0.77 (CI 0.62-0.87) is Kather's TCGA-CRC-DX held-out test AUC, as quoted in Bilal 2021; it was not confirmed in Kather's own full text. 0.90 (SD 0.01) is Bilal's TCGA-CRC-DX result on a train/test split matched to Kather, i.e. internal TCGA, not external. Bilal also reports 0.86 (SD 0.04) four-fold CV on TCGA-CRC-DX and 0.98 on external PAIP (47 slides). Neither is a patient-level CV number comparable to this project, and neither is on 423 patients. Reword to say they are internal TCGA figures on different splits. |
| D2 | report.md lines 32, 192 | "The MANTIS threshold of 0.4 is from my background knowledge and is unverified" and "uses a MANTIS threshold I could not verify against a source" | 0.4 is verified as the default MSI-H cutoff in Kautto et al., Oncotarget 2017 (doi:10.18632/oncotarget.13918). Update both. |
| D3 | report.md line 32 | "MSIsensor at a threshold of 10 gives a kappa of 0.933 and is the more robust independent label" | The MSIsensor paper's own default is 3.5%. The cutoff of 10 is not from the Niu 2014 paper or Kautto 2017; I could not source it. Say the cutoff is a convention taken from the TCGA score scale and is unverified, or drop "more robust". |
| D4 | report.md line 214 (Attribution) | "Phikon: ... listed on Hugging Face with licence "other"; I did not read its terms and used it only for frozen feature extraction for coursework." | Terms now read. Licence is the "Owkin non-commercial license" (LICENSE.txt in owkin/HistoSSLscaling): non-commercial use only, where "non-commercial" means research by non-profit entities; derivatives and "Results" may be shared only non-commercially with the same terms passed on (ShareAlike); attribution required. Features/embeddings are not mentioned. Replace "terms not read" accordingly. |
| D5 | README.md lines 80, 91 | `owkin/phikon` (Hugging Face licence "other"; terms not read) / (licence "other", terms not read) | Same as D4: "Owkin non-commercial license, non-commercial research by non-profit entities only". |
| D6 | README.md lines 86-91 | Two licence sections: "No licence file is present in this repository yet; choose one before sharing the code." followed by "Code is MIT (see `LICENSE`)." | Self-contradictory; delete the stale first section (lines 86-88). |
| D7 | report.md line 214 (Attribution) | "Images: Zenodo record 3832231, licensed CC BY 4.0." | CC BY 4.0 requires crediting the creator. Add: Kather JN, "Histological image tiles for TCGA-CRC-DX, color-normalized, sorted by MSI status, train/test split", Zenodo, 2020, doi:10.5281/zenodo.3832231, CC BY 4.0; state that tiles were used as provided (any modifications, e.g. centre crop to 224 px, resize, float16 features, should be indicated). |
| D8 | report.md Attribution | No attribution for CPTAC-COAD although used in the external check (line 159) | Add: CPTAC-COAD slides via NCI Imaging Data Commons / TCIA (TCIA wiki: CC BY 3.0 Unported), cite Vasaikar et al., Cell 2019 and Fedorov et al., Cancer Research 2021 (see refs.md items 16-17). Labels: cBioPortal CPTAC call. |
| D9 | report.md line 188 | "Phikon was pre-trained on TCGA slides" | Supported: the model card says 40 million pan-cancer tiles from TCGA. No change needed; precise wording would be "tiles extracted from TCGA". |

## Verified without change

- Zenodo 3832231: title, creator (Kather alone), date 2020-05-18, CC BY 4.0, 512 px at 0.5 um/px (tiles from 256 um), Macenko-normalised, MSIH vs NonMSIH with MSI-L and MSS grouped, patients split 2:1, training tiles undersampled and test left unbalanced. This matches report.md line 19 and PLAN.md line 19. The record page itself does not say the tiles came from "pre-extracted" slides beyond manual tumour outlining; no conflict.
- `timm/resnet50.a1_in1k`: Apache-2.0, ImageNet-1k, ResNet strikes back recipe.
- Phikon: ViT Base, 85.8M parameters, 224x224 input, iBOT, TCGA tiles. The card does not state "ViT-B/16" or "768-d" (report.md line 42); these follow from standard ViT-B but are not on the card. Minor, unverified.
- ABMIL, He 2016, Macenko 2009, IG, Adebayo 2018, SHAP, MANTIS, MSIsensor, TCGA 2012, cBioPortal 2012/2013, Vasaikar 2019, IDC 2021: bibliographic details in refs.md.

## Phikon licence: what it allows (for the project)

- Allowed: use, share, derivatives, and results for non-commercial purposes; non-commercial = research by non-profit entities. University coursework/research by a non-profit fits; any for-profit use does not.
- Conditions: pass on the same terms; attribution; no sublicensing without Owkin consent; terms can change without notice.
- Features: not addressed. Phikon features are not committed to the repo (checked `git ls-files`), which is the safe state. Do not publish cached Phikon features or weights under the repo's MIT licence; MIT cannot override the Owkin terms. Phikon-derived numbers in the report and static results page are "Results" and may be shared non-commercially; publishing them on an open site is a judgement call (a public page is reachable by commercial parties), low risk but flag it.
- This is a reading of the licence text, not legal advice.

## Unverified items

- Kather 2019 full-text numbers (0.77 TCGA test; 0.84 [0.72, 0.92] DACHS): publisher and PubMed pages blocked; 0.77 confirmed only via Bilal's quote, 0.84 only via a search snippet of the accepted manuscript.
- Page ranges for ABMIL (PMLR), IG (ICML 2017), SHAP (NIPS 2017), Adebayo (NeurIPS 2018): not shown on sources fetched.
- Full author lists for Macenko, Kautto and Niu beyond first author (Crossref gave counts only; names in refs.md are from memory).
- Phikon peer-reviewed status (only the medRxiv preprint confirmed).
- PLAN.md line 21: "CPTAC-COAD, 106 subjects, 373 slides, 66.69 GB". 373 images and 66.69 GB match the TCIA wiki page; the 106 does not (IDC lists 178 subjects). PLAN.md only; report.md does not cite 106. The count may differ between the TCIA wiki (2021) and current IDC release.
- cBioPortal study counts (534/592/592), CPTAC `MUTATION_PHENOTYPE`, MSIsensor threshold 10, kappa values: not checked in this pass (project-internal or outside the sources fetched).
- TCIA CPTAC-COAD collection DOI: not retrieved.
