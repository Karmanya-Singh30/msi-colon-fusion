# Phase 6 feasibility: CPTAC-COAD external validation (U7, U8)

Date 2026-12-05. Research only; one 18.7 MB test series downloaded to a scratch dir and deleted. Tables saved in `D:\Data\msi-colon\cptac_tables` (pat.json, samp.json from the cBioPortal API, under 1 MB).
Tags: [F] = fetched/queried in this session, [M] = from memory, not verified, [I] = my inference.

## Verdict: GO-WITH-CAVEATS
Slides and labels are obtainable with no login, per slide, from Windows. But (a) the usable external cohort is about 62 patients (14 MSI-H, 48 MSS), not 106, and (b) the tissue is very probably frozen (OCT), not FFPE, so this is a deliberate frozen-vs-FFPE domain-shift test, not a like-for-like replication. Report it as exploratory with wide CIs (14 positives).

## U7. Slides, format, route
- IDC collection `cptac_coad`: 372 DICOM whole-slide series (Modality SM), 178 PatientIDs, 68.6 GB total, licence CC BY 4.0, all Leica/Aperio-origin converted to DICOM by pixelmed (TIFFToDicom), 40x, 0.00025 mm/px (0.25 um/px), all "Histopathology" studies [F: idc-index 25.0.5 index + sm_index].
- TCIA page for CPTAC-COAD: the page could not be fetched directly (connection refused from the fetch tool). A search snippet reports "Tissue Slide Images, SVS, 66.69 GB" and a DOI 10.7937/TCIA.YZWQ-ZZ63 [F via search snippet only]. The IDC portal page states 178 subjects and says download via `idc download cptac_coad` [F]. Neither source gives 106 subjects or 373 slides; PLAN.md's 106/373 [R] does not match IDC (178 patients/372 series). The extra patients have slides but no cBioPortal label (see U8).
- **Frozen vs FFPE: not recorded in the DICOM metadata** (tissueFixative and embeddingMedium are empty for all 372 series) [F]. Evidence for frozen: cBioPortal SPECIMEN_PRESERVATION = "Frozen Tissue" for 104/110 samples [F], and Vasaikar 2019 text says specimens were "embedded in optimal cutting temperature (OCT) compound" and describes "OCT-embedded tissue curls"; it never says FFPE and mentions "representative diagnostic slide images" for case qualification [F: PMC6768830, first 100k chars]. [I] The slides are therefore most likely frozen sections of the same OCT-embedded tumour. Not proven for the slides specifically. Ask the user to treat as frozen.
- Slide labels: SeriesDescription = "HE tumor_tissue" (82), "HE normal_tissue" (114), "HE" (176, untyped) [F].
- Route that works (tested): `idc-index` (pip), `IDCClient().download_from_selection(seriesInstanceUID=[...], downloadDir=..., dirTemplate='%SeriesInstanceUID')`. Pulled one 18.7 MB series (6 DICOM files, one per pyramid level/tile set) in about 21 s, no login, no agreement; idc-index docs state "No authentication required" [F]. Per-series selection works, so no need for the 66 GB bulk. Index lists `series_aws_url` (s3://idc-open-data/...) so s5cmd/aws-cli `--no-sign-request` is an alternative [F column exists; no-sign-request use is M]. TCIA NBIA API endpoint answered HTTP 200 from this machine [F], but I did not use it; IDC is simpler and per-slide.

## U8. MSI labels
- cBioPortal study `coad_cptac_2019` via public API (no login) [F]: 110 patients, patient ids like `01CO001`. Sample attribute `MSI_STATUS` and patient attribute `MUTATION_PHENOTYPE` both give **MSS 81, MSI-H 24 = 105 labelled** (5 unlabelled; 4 samples have SEQUENCED=0). Also INTEGRATED_PHENOTYPE (Epithelial 62, EMT 25, Hypermutated 21) and TMB_NONSYNONYMOUS exist [F].
- Vasaikar 2019 gives 24 MSI-H and 82 MSS (n=106), defined by WXS MS-INDEL count cutoff 40 (MSMuTect); agreed 100% with PCR on the 85 tumours that had PCR [F: PMC6768830]. cBioPortal has 81 MSS because one patient is unlabelled; minor.
- Label caveat: this MSI-H label is WXS-derived (MS INDELs), the same family as hypermutation; TCGA label in Zenodo 3832231 is a different MSI call [I]. Fine for image-only external AUROC; do not mix with TCGA genomics.
- ID mapping: **IDC PatientID equals the cBioPortal patientId exactly** (e.g. 01CO001); all 105 labelled patients appear in IDC [F]. No mapping table needed.

## Usable cohort (the key number)
- Of the 105 labelled patients, all have at least one slide (221 slides, 33.2 GB), but only **62 patients** have a non-"normal_tissue" slide (110 slides, 15.7 GB). The other 43 have only slides tagged normal_tissue (adjacent normal) and are useless for tumour MSI prediction [F]. Slide tagging by SeriesDescription is trusted, not visually checked.
- One slide per patient (prefer tumor_tissue, else untyped HE, smallest series): **62 slides, 8.97 GB, largest 580 MB; 14 MSI-H / 48 MSS** [F]. Two per patient: 96 slides, 14.1 GB.
- If slide type tagging is unreliable, the untyped "HE" slides would need a quick visual check (thumbnail from lowest pyramid level) before inclusion.

## Tiling on Windows
- `openslide-python` 1.4.7 + `openslide-bin` 4.0.1.2 and `tiffslide` 4.0.0 install as wheels, but **OpenSlide fails on these DICOMs** ("Unsupported photometric interpretation YBR_FULL_422 for JPEG2000") [F]. `wsidicom` 0.38.0 installs and opens them (levels 0.25, 1.0, 2.0 um/px) [F]. Use wsidicom. tiffslide would only help if SVS were taken from TCIA instead.
- 0.5 um/px = read 1024x1024 at level 0 (0.25 um) and downsample 2x to 512 px. Measured on this machine: 0.078 s/tile single process including resize [F, 16-tile test, one slide].
- Tiles per slide [I, from sm_index dimensions]: grid of 512 px/0.5 um cells has median about 2,650 cells; at about 50% tissue, roughly 1,300 tiles/slide (guess for tissue fraction). 62 slides is about 80k tiles. Decode time about 1.7 h single process, under 30 min with 4-6 workers (before Macenko).
- Macenko: not run. Need to check what Zenodo 3832231 used; standard Macenko is implementable with numpy (staintools has install problems on new Python [M]); tile-level fitting with a fixed target reference is the usual approach [M]. Frozen sections will have different stain/morphology; normalisation will not remove that.
- Features: resnet50.a1_in1k centre-224 from timm, on RTX 4050 Laptop (6141 MiB): about 80k tiles is on the order of minutes of GPU in fp16 [E, not benchmarked]; I/O and stain normalisation dominate.

## Step list with disk
1. `pip install idc-index wsidicom` into the project env (not the system env). About 100 MB.
2. Build manifest from idc index + `samp.json`: 62 series, `D:\Data\msi-colon\cptac_tables` (done: labels; manifest to write).
3. Download 62 series, 9.0 GB, to `D:\Data\msi-colon\raw\cptac`. About 1 h at roughly 20 MB/s class speeds [E; the test was 0.9 MB/s on an 18 MB file with startup latency, so measure].
4. Tile at 512 px / 0.5 um with wsidicom, tissue mask, Macenko to the same reference as TCGA; store tiles as feature-only if possible (avoid saving 80k PNGs; if saved, JPEG q90, about 80k x 30 KB = 2.4 GB) [E].
5. Extract resnet50.a1_in1k features, apply the frozen TCGA-trained image model, no tuning on CPTAC, bag AUROC with bootstrap CI over 62 patients.
6. Total disk: about 9 GB slides + a few GB tiles/features; far under 30 GB. Even all 372 slides (68.6 GB) would fit within the 100 GB cap but is not needed.

## Risks
- n=62, 14 MSI-H: AUROC CI will be wide (roughly +-0.1 [E]); state it as exploratory.
- Frozen vs FFPE shift confounded with label definition and site (CPTAC cohort sites differ from TCGA).
- Frozen-slide artifacts will probably lower AUROC; a drop is not evidence of model failure and must be reported with that framing.
- TCIA vs IDC: IDC is a DICOM conversion of the TCIA SVS. Pixel data should be equivalent [I]; not compared.
- PLAN.md says 106 subjects / 373 slides / 66.69 GB; update to "178 IDC patients, 372 series, 68.6 GB; 105 labelled; 62 with tumour/untyped slide" before Phase 6.
- Tissue-type tagging (tumor vs normal) not visually verified.

## Not checked
TCIA page body (fetch refused), TCIA slide-type description, Vasaikar Table S1, Macenko settings of Zenodo 3832231, GPU throughput, the 43 normal-only patients' slide content, whether IDC "HE" untyped slides are tumour.
