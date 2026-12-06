# R2: External data options for MSI-H vs MSS colorectal H&E (web research only, nothing downloaded)

Checked: 2026-12-06 via web pages. Facts = read on the cited page. Inference/uncertain = marked.

## Bottom line
- No open, labelled, non-TCGA FFPE colorectal WSI set was found that can be pulled without a gate. Every open MSI-labelled FFPE set is TCGA-derived (not independent). The independent ones are gated (PAIP: registration; DACHS/NLCS/QUASAR/YCR: not public; IDC cmb_crc: dbGaP).
- Best realistic move: (a) reframe CPTAC-COAD as a frozen-section domain-shift test, and (b) add an independent *genomics* check (cBioPortal CPTAC-COAD + MSK cohorts) plus (c) request PAIP2020 (small, FFPE, Korean, labels included).

## 1. Slide datasets with MSI labels

| Rank | Dataset | Independent of TCGA? | Size | Licence / access | Verdict |
|---|---|---|---|---|---|
| 1 | PAIP 2020 (SNUH/SNUBH/SMG-SNU BMC, Korea). https://paip2020.grand-challenge.org/Dataset/ | Yes | 47 train (12 MSI-H, 35 non-MSI-H per PMC9852683) + 31 val + 40 test = 118 WSIs, SVS 40x (Aperio AT2), resection FFPE (inference: standard H&E resections). Train set has CSV MSI labels + tumour XML. Val/test labels were via leaderboard submission; whether they are now released is unverified | Download page returned 403 to my scraper (https://paip2020.grand-challenge.org/Download/), so terms are UNVERIFIED. Likely a grand-challenge login/registration + rules agreement (inference). Size per WSI is large (~0.5-2 GB each, my estimate), so 47 train slides may exceed 10 GB; fetch levels/subset | Only truly independent FFPE MSI-labelled WSI source found. Ask: sign in, read Rules page, check size before pulling. Small n (12 MSI-H) means wide CIs. Also: label is "MSI-H by pathologists/markers", not pure MSS, comparator is MSI-L+MSS |
| 2 | CPTAC-COAD slides (TCIA). https://www.cancerimagingarchive.net/collection/cptac-coad/ | Yes | 106 subjects, 373 SVS images, 66.69 GB (TCIA page); IDC lists 178 subjects (DICOM) | CC BY 4.0, open. TCIA download needs Aspera; IDC allows direct/idc-index download of selected series | Already in use. Titled "Tissue Slide Images" = frozen (see section 3). MSI from cBioPortal CPTAC study (a 2026 MDPI paper, https://www.mdpi.com/2073-431x/15/9/626, got 105 pts, 24 MSI-H / 81 MSS, 221 SVS, via `MUTATION_PHENOTYPE`). Your 62 patients vs their 105: check your label join/slide filter, you may be dropping patients |
| 3 | Kather TCGA-CRC-DX tiles, Zenodo 2530835 (https://zenodo.org/records/2530835) and 3832231 (https://zenodo.org/records/3832231, 3.4 GB, colour-normalised, sorted by MSI) | NO (TCGA DX) | 2530835: CRC test+train zips 3.3+7.9+5.3+5.3 GB; whole record 47.1 GB (incl. STAD). 3832231: 3.4 GB | Open Zenodo (licence not read; Kather sets are usually CC BY, unverified) | Useful ONLY as a sanity/reference or for a TCGA-split comparison against the Kather split. Not external. Label "MSIMUT" = MSI or hypermutated, differs from strict MSI-H |
| 4 | HunCRC (Hungary, TCIA + figshare). https://www.cancerimagingarchive.net/collection/hungarian-colorectal-screening/ | Yes | 200 biopsy WSIs, patch set 29.4 GB | CC BY 4.0 | Colorectal H&E, independent FFPE, but NO MSI/MMR labels found (labels are lesion class: adenoma/adenocarcinoma etc., per PMC9240013). Use for domain-shift/stain robustness, not MSI AUROC |
| 5 | NCT-CRC-HE-100K / CRC-VAL-HE-7K, Zenodo 1214456 | Mostly TCGA-free (NCT/UMM) | 11.7 GB each variant | Open | Tissue class labels only, no MSI. Useful for tumour-vs-other tile filter, not validation |
| - | DACHS, NLCS, QUASAR, YCR-BCIP (Kather/Echle, Niehues 2023 https://www.sciencedirect.com/science/article/pii/S2666379123000861) | Yes | 1-2k pts each | Not found as open downloads; cohort/DUA based (inference). YCR-BCIP-WSI exists on Zenodo with survival tiles, no MSI label as far as I know (unverified) | Do not plan on them. Cite as literature comparators |
| - | IDC cmb_crc / hcmi_cmdc | Yes | n/a | Labels controlled (dbGaP) per your notes | Excluded |

Gaps: I did not find any open Synapse or GDC non-TCGA CRC image set with MSI. GDC itself has CPTAC-COAD but images are in TCIA/IDC. Searching Synapse/Mendeley/figshare directly was not done (uncovered).

## 2. TCGA-COAD/READ: DX (FFPE) vs frozen
Fact (GDC project pages):
- TCGA-COAD: 461 cases; Diagnostic Slide 451 cases (97.83%), 459 files. https://portal.gdc.cancer.gov/projects/TCGA-COAD
- TCGA-READ: 172 cases; Diagnostic Slide 165 cases (95.93%), 166 files; Tissue Slide 171 cases (99.42%), 364 files. https://portal.gdc.cancer.gov/projects/TCGA-READ
- GDC splits them as separate "Experimental Strategy": "Diagnostic Slide" (FFPE, filename `...-DX1.<uuid>.svs`) vs "Tissue Slide" (frozen, `-TS#`/`-BS#`, top/bottom slide, frozen section). Source: Janowczyk blog https://andrewjanowczyk.com/download-tcga-digital-pathology-images-ffpe/ (practitioner source, no formal GDC doc cited there).
- Combined DX coverage: (451+165)/(461+172) = 616/633 = 97.3%.
Inference for your 423: expect ~97% (about 410, range ~405-415) to have at least one DX slide, assuming your 423 are a random subset after label QC. Verify exactly by joining your patient IDs to the GDC file manifest (filter experimental_strategy = Diagnostic Slide, or filename contains `-DX`). Also check whether your current pipeline mixes TS slides (frozen) in; if so that is a confound to remove and report.
Caveat: some patients have several DX slides (459 files/451 cases for COAD).

## 3. CPTAC-COAD: frozen or FFPE?
- TCIA lists it as "Tissue Slide Images" (SVS, 373 files, 106 subjects, 2021 release). In the GDC/TCGA vocabulary "tissue slide" = frozen. Fact-ish: Ding et al. (Lancet Digit Health 2022, https://www.thelancet.com/journals/landig/article/PIIS2589-7500(22)00168-6/fulltext) state CPTAC-COAD "included fresh-frozen slides" (snippet only; full text not read). Strong evidence your AUROC 0.515 is a frozen-vs-FFPE domain shift, not just a weak model. No separate "diagnostic" FFPE set was seen for CPTAC-COAD on TCIA (only one data row).
- IDC has DICOM-converted version (https://portal.imaging.datacommons.cancer.gov/collections/cptac_coad/, 178 subjects, modality SM, original data DOI 10.5281/zenodo.12666784). Not checked per-slide.
- How to tell frozen vs FFPE (UNVERIFIED for this collection, depends on what converter populated): in the DICOM, SpecimenDescriptionSequence (0040,0560) -> SpecimenPreparationSequence (0040,0610) carries step codes: "Embedding" with a medium code (paraffin wax / "freezing" / OCT compound) and "Sampling"/"Processing" steps; fixative = formalin for FFPE. Also look at SeriesDescription / ContainerTypeCode. If those are sparse, fall back to the TCIA/GDC metadata (Biospecimen "Sample type": TCIA collection metadata, or the CPTAC clinical file field for tissue slide preparation) or image appearance (freezing artefacts, thick/folded sections, pale nuclei). Query via `idc-index` SQL (dicom_all table: look at `SpecimenDescriptionSequence`/`SeriesDescription`) before downloading anything.

## 4. Additional open genomics cohorts with MSI (cBioPortal)
All open, no gate; MSI usually in clinical data as `MSI_SCORE`/`MSI_TYPE`/MSIsensor (field names vary by study, check the clinical tab).
| Study | URL | Notes |
|---|---|---|
| Colorectal Adenocarcinoma (MSK, 2026) `crc_msk_2026` | https://www.cbioportal.org/study?id=crc_msk_2026 | MSK-IMPACT successor/extension; check overlap with your current MSK-IMPACT cohort |
| Rectal Cancer (MSK, Nat Med 2022) `rectal_msk_2022` | https://www.cbioportal.org/study?id=rectal_msk_2022 | 788 samples; rectal-only (MSI-H is rare, ~few %) |
| Colorectal Cancer (MSK, JNCI 2021) `crc_eo_2020` | https://www.cbioportal.org/study?id=crc_eo_2020 | 1,516 samples, early-onset focus (older ages underrepresented) |
| Colorectal Cancer (MSK, Gastroenterology 2020) `crc_apc_impact_2020` | https://www.cbioportal.org/study?id=crc_apc_impact_2020 | APC-focused; overlaps MSK-IMPACT patients |
| Mixed Tumors, MiMSI cohort (MSK, Nat Commun 2024) `pancan_mimsi_msk_2024` | https://www.cbioportal.org/study/clinicalData?id=pancan_mimsi_msk_2024 | Pan-cancer with MSI labels, filter colorectal |
| CPTAC-COAD (cBioPortal) | per MDPI paper above, MSI under `MUTATION_PHENOTYPE` | Same patients as the slide set, a genuinely independent labelled genomic+image pairing |
| TCGA COADREAD Firehose / PanCancer Atlas / GDC 2025 | https://www.cbioportal.org/study/summary?id=coad_tcga_gdc | Same patients as training, NOT independent |
Warning: MSK studies overlap heavily with each other (same MSK-IMPACT patients). Dedupe by patient ID before pooling. None has images. Not verified: sample counts per study beyond those quoted, exact MSI field names.

## Ranked: feasible under 10 GB, labelled, open
1. CPTAC-COAD, re-analysed correctly (open, CC BY 4.0, 66.7 GB total but you only need the SVS you already have; if pulling more via IDC, filter to missing patients, likely under 10 GB). Fix patient count (105 vs 62), label via MUTATION_PHENOTYPE, report as "frozen-section shift" and compare to a TCGA TS-slide baseline.
2. PAIP 2020 train set (47 WSIs; registration, size unverified, probably over 10 GB if full-res; consider levels/subset or contact organizers paip.challenge@gmail.com as listed on the site). Only independent FFPE.
3. Genomics only: cBioPortal MSK 2026 / MiMSI / CPTAC-COAD clinical tables (kilobytes-MB). Open, labelled.
4. TCGA-TS (frozen) slides of your own 423 patients (open GDC, no gate): a within-cohort frozen vs DX test. Size ~tens of GB total; sample a subset to stay under 10 GB. Cheap way to prove the frozen shift hypothesis. (Inference: TS slides open as GDC "Tissue Slide" files; counts 171 READ, COAD not read.)
5. Kather Zenodo 3832231 (3.4 GB): reference tiles only, not external.
Not feasible/no labels: HunCRC, NCT-CRC-HE, DACHS/NLCS/QUASAR/YCR, IDC cmb_crc.

## Not checked
PAIP download terms/file sizes; CPTAC DICOM tag contents; Zenodo licences for Kather sets; Synapse/Mendeley/figshare general sweep; exact cBioPortal MSI field names and per-study MSI-H counts.
