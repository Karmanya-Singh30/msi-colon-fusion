# References and data sources

Checked 2026-12-05 against publisher, PubMed/Crossref, arXiv, Zenodo and Hugging Face pages (see `reports/verification_refs_licences.md`). Items marked **unverified** could not be confirmed; the reason is given.

## Literature

1. Kather JN, Pearson AT, Halama N, Jaeger D, Krause J, Loosen SH, Marx A, Boor P, Tacke F, Neumann UP, Grabsch HI, Yoshikawa T, Brenner H, Chang-Claude J, Hoffmeister M, Trautwein C, Luedde T. Deep learning can predict microsatellite instability directly from histology in gastrointestinal cancer. Nature Medicine 25(7):1054-1056 (2019). doi:10.1038/s41591-019-0462-y. Verified (Europe PMC record).
   - Reported MSI AUC: 0.77 (95% CI 0.62-0.87) on the held-out TCGA-CRC-DX (FFPE) test set, ResNet-based tile classifier. Verified only as quoted by Bilal et al. (ref 2); the Nature Medicine full text was not readable here.
   - The same paper reports an external DACHS validation (378 patients) with patient-level AUC 0.84 [0.72, 0.92]. Seen only in a search snippet of the accepted manuscript; **unverified** against the full text.
2. Bilal M, Raza SEA, Azam A, Graham S, Ilyas M, Cree IA, Snead D, Minhas F, Rajpoot NM. Development and validation of a weakly supervised deep learning framework to predict the status of molecular pathways and key mutations in colorectal cancer from routine histology images: a retrospective study. Lancet Digital Health 3(12):e763-e772 (2021). doi:10.1016/S2589-7500(21)00180-1. Verified (PMC8609154).
   - MSI AUROC 0.90 (SD 0.01) on TCGA-CRC-DX using a train/test split matched to Kather 2019; 0.86 (SD 0.04) in four-fold cross-validation on TCGA-CRC-DX; 0.98 on an external PAIP cohort (47 slides, 12 MSI). The 0.90 is therefore an internal TCGA number, not external. The method is called IDaRS (iterative draw and rank sampling).
3. Ilse M, Tomczak JM, Welling M. Attention-based deep multiple instance learning. ICML 2018 (arXiv:1802.04712). Authors and venue verified; PMLR volume and pages **unverified** (not shown on the arXiv page).
4. Filiot A, Ghermi R, Olivier A, Jacob P, Fidon L, Mac Kain A, Saillard C, Schiratti JB. Scaling self-supervised learning for histopathology with masked image modeling. medRxiv preprint (2023). doi:10.1101/2023.07.21.23292757. Verified from the model card. Preprint only; peer-reviewed publication status **unverified**.
5. He K, Zhang X, Ren S, Sun J. Deep residual learning for image recognition. CVPR 2016, pp. 770-778. doi:10.1109/CVPR.2016.90. Verified (Crossref).
6. Wightman R, Touvron H, Jegou H. ResNet strikes back: an improved training procedure in timm. arXiv:2110.00476 (NeurIPS 2021 Workshop). Verified from the `timm/resnet50.a1_in1k` model card; this is the source of the a1 recipe.
7. Macenko M, Niethammer M, Marron JS, Borland D, Woosley JT, Guan X, Schmitt C, Thomas NE. A method for normalizing histology slides for quantitative analysis. IEEE ISBI 2009, pp. 1107-1110. doi:10.1109/ISBI.2009.5193250. Verified (Crossref lists 8 authors; the full author list above is from memory beyond the first author, **unverified**).
8. Sundararajan M, Taly A, Yan Q. Axiomatic attribution for deep networks. arXiv:1703.01365 (2017); ICML 2017. Authors verified; the ICML venue was not shown on the arXiv page, **unverified**.
9. Adebayo J, Gilmer J, Muelly M, Goodfellow I, Hardt M, Kim B. Sanity checks for saliency maps. NeurIPS 2018 (arXiv:1810.03292). Verified.
10. Lundberg SM, Lee SI. A unified approach to interpreting model predictions. NIPS 2017 (arXiv:1705.07874). Authors verified; arXiv lists "to appear in NIPS 2017", proceedings pages **unverified**.
11. Kautto EA, Bonneville R, Miya J, Yu L, Krook MA, Reeser JW, Roychowdhury S. Performance evaluation for rapid detection of pan-cancer microsatellite instability with MANTIS. Oncotarget 8(5):7452-7463 (2017; online Dec 2016). doi:10.18632/oncotarget.13918. Verified (Crossref, 7 authors; author names beyond the first from memory, **unverified**). Default MSI-H threshold of 0.4 verified in the paper.
12. Niu B, Ye K, Zhang Q, Lu C, Xie M, McLellan MD, Wendl MC, Ding L. MSIsensor: microsatellite instability detection using paired tumor-normal sequence data. Bioinformatics 30(7):1015-1016 (2014; online 2013). doi:10.1093/bioinformatics/btt755. Verified (Crossref, 8 authors; names beyond the first from memory, **unverified**). The paper's default cutoff is 3.5%; the MSIsensor threshold of 10 used in report/report.md is **unverified**.
13. Cancer Genome Atlas Network. Comprehensive molecular characterization of human colon and rectal cancer. Nature 487(7407):330-337 (2012). doi:10.1038/nature11252. Verified (Crossref).
14. Cerami E, Gao J, Dogrusoz U, et al. The cBio Cancer Genomics Portal: an open platform for exploring multidimensional cancer genomics data. Cancer Discovery 2(5):401-404 (2012). doi:10.1158/2159-8290.CD-12-0095. Verified (Crossref).
15. Gao J, Aksoy BA, Dogrusoz U, et al. Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal. Science Signaling 6(269):pl1 (2013). doi:10.1126/scisignal.2004088. Verified (Crossref).
16. Vasaikar S, Huang C, Wang X, et al. Proteogenomic analysis of human colon cancer reveals new therapeutic opportunities. Cell 177(4):1035-1049.e19 (2019). doi:10.1016/j.cell.2019.03.030. Verified (Crossref). CPTAC-COAD cohort paper.
17. Fedorov A, Longabaugh WJR, Pot D, et al. NCI Imaging Data Commons. Cancer Research 81(16):4188-4193 (2021). doi:10.1158/0008-5472.CAN-21-0950. Verified (Crossref).

## Data sources and licences

- Zenodo record 3832231, "Histological image tiles for TCGA-CRC-DX, color-normalized, sorted by MSI status, train/test split". Creator: Jakob Nikolas Kather (RWTH Aachen University). Published 2020-05-18, version v1. DOI 10.5281/zenodo.3832231 (concept DOI 10.5281/zenodo.3832230). Licence CC BY 4.0. Files TRAIN.zip (1.3 GB) and TEST.zip (2.1 GB). Verified from the Zenodo record. CC BY 4.0 requires credit to the creator, a link to the licence and an indication of changes.
- cBioPortal study `coadread_tcga_pan_can_atlas_2018` (Cerami 2012, Gao 2013). Study contents and sample counts (534/592/592) were not re-checked in this pass; **unverified**.
- CPTAC-COAD (Vasaikar 2019): slide images via TCIA / NCI Imaging Data Commons (Fedorov 2021). TCIA wiki lists 373 SVS images, 66.69 GB, under CC BY 3.0 Unported; the IDC portal lists 178 subjects. The "106 subjects" in PLAN.md is **unverified** (not on either page). TCIA collection DOI not retrieved, **unverified**. Labels: cBioPortal CPTAC `MUTATION_PHENOTYPE`, not re-checked.
- `timm/resnet50.a1_in1k`: Apache-2.0; trained on ImageNet-1k (model card).
- `owkin/phikon`: Hugging Face licence tag "other", named "Owkin non-commercial license" on the card; full text at github.com/owkin/HistoSSLscaling (LICENSE.txt). Pre-trained on 40 million tiles from TCGA (card). Summary of the terms (paraphrase, read 2026-12-05):
  - Use, copying and sharing of the material, derivative works and "Results" are permitted for non-commercial purposes only.
  - "Non-commercial" is defined as research by non-profit entities. For-profit use, contract research and research leading to a transfer to a for-profit are excluded; use in patent claims is excluded.
  - Sharing requires passing on the same licence terms (ShareAlike), attribution and notice of modifications; sublicensing needs Owkin's written consent.
  - The text does not mention features or embeddings. Cached features are plausibly a derivative work or a "Result"; either way sharing is non-commercial-only with the terms passed on. This is a reading, not legal advice.
  - Owkin may change the terms without notice; New York law.
- Tooling: timm (Wightman, PyTorch Image Models, doi:10.5281/zenodo.4414861), as cited on the resnet50.a1_in1k card.
