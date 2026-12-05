# Part 2: is there a labelled FFPE colorectal H&E set on IDC / TCIA? (feasibility note, written before any download)

Verdict: **No. Part 2 stops here. Nothing was downloaded.** No colorectal slide set was found that is both confirmed FFPE and has an MSI label in a public table.

Method: offline idc-index (v0.13.5, the IDC index bundled with the install; Modality == SM) for every collection, series descriptions and sizes; TCIA/IDC collection pages and the CTDC study page (web, read once); DICOM header of one already-downloaded CPTAC-COAD slide. Nothing was run against the CPTAC or any other external slide.

| Collection (IDC id) | Colorectal slides | Preservation evidence | MSI label in a public table? | Size | Usable? |
|---|---|---|---|---|---|
| `cptac_coad` | 372 series, 178 patients (82 tagged tumour, 114 normal, 176 untyped `HE`) | The 62-patient cohort already used (phase 6). Series names carry no fixative. DICOM header of a downloaded slide lists only staining (hematoxylin, eosin), no fixative or embedding step. Indirect evidence only: CPTAC tissue pipelines are described as snap-frozen tumour blocks (e.g. PMC10826052, a generic CPTAC citation, not specific to these slides). Still "probably frozen, unconfirmed". | Yes (cBioPortal `coad_cptac_2019`) | 70 GB collection, already downloaded for the 62 | No: it is the frozen/unconfirmed set we already used. Not a new check. |
| `cmb_crc` (Cancer Moonshot Biobank) | 166 series, 74 patients, description `FF PE HE` (reads as FFPE; not confirmed in the DICOM header) | Series description only. | **No.** TCIA page: genomic, phenotypic and complete clinical data are on dbGaP (phs002192), controlled access. The open CTDC subset page lists only radiology zip, variant call files and variant reports, all behind an access lock, and no MSI field was visible. | 146 GB in total, median 335 MB per slide; the 72 smallest slides would fit in 10 GB, but a smallest-first pick is size-biased and moot without labels | No: no public label. Would need a dbGaP application. |
| `hcmi_cmdc` | 92 `FFPE HE T` series (all tumour types mixed; colorectal share not determined from the index) | Series description (`FFPE` / `FZ` tags) | Not found. MSI would come from controlled-access WXS; not verified. | 459 MB mean per slide | No: label not obtainable from a public table, colorectal subset unknown. |
| `tcga_coad`, `tcga_read` | 451 FFPE diagnostic (`DX1`) slides in COAD alone | `FFPE HE TP DX1` | Yes (TCGA calls) | 457 GB (COAD), 142 GB (READ) | Not external: these patients are the training cohort. Using their FFPE DX slides would be a same-cohort, different-slide check, not independent. |
| `htan_vanderbilt` | 30 H&E, colon polyps / precancer | not checked | no MSI call | 70 GB | No: pre-cancer, no MSI label. |

Total download required for a valid test: not computable, because no labelled FFPE candidate exists. The 10 GB cap was never approached.

What would unlock it (not done, not claimed): (a) a dbGaP application for CMB-CRC phs002192, then the 74 patients (~146 GB, over the cap, so a subset); (b) TCGA FFPE DX slides as an internal slide-type check (frozen vs FFPE within TCGA is a separate, cheaper question and is not external validation).

Not checked: the CPTAC-COAD fixative remains unconfirmed (no DICOM field, indirect literature only); `FF PE` in CMB-CRC was not verified against pathology metadata; the colorectal fraction of `hcmi_cmdc` and whether HCMI exposes any public MSI field were not resolved; IDC and TCIA may add collections after this index version.
