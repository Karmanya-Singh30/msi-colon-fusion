# MSI-colon-fusion

MSI-H vs MSS colorectal cancer from H&E tiles and tumour genomics, built to measure how much of a good-looking AUROC is real: leakage ladder, proxy tests, calibration and an honest null for fusion.

Research code on public, de-identified TCGA data. **Not for clinical use.**

**Live results site:** https://karmanya-singh30.github.io/msi-colon-fusion/

## Overview

Question: do H&E tiles, tumour genomics, or both predict MSI-H vs MSS status in colorectal cancer, and how much of the apparent performance is leakage or proxy signal? Cohort: 423 TCGA patients, only 63 MSI-H, so every interval is wide. Evaluation is patient-level repeated 5x3 cross-validation with bootstrap confidence intervals, and the design was pre-registered (`PLAN.md`).

The main finding is about inflation, not a new model. A tile-level random split scores 0.901 where the same classifier scores 0.718 at patient level. A "strict" genomics panel scores 0.931, but tumour mutation burden alone scores 0.962 and the panel adds nothing detectable over it, so the genomics score is largely a hypermutation proxy. The image adds nothing on top of genomics or TMB. Exploratory image-only validation on CPTAC-COAD (62 patients) shows no detectable transfer for the declared model.

## Key Features

- Leakage ladder: tile-level split, patient-level split, strict mutation panel, expression, forbidden control
- Proxy tests: gene-removal controls, TMB residualisation, TMB-only vs TMB+panel, external MSK-IMPACT check
- Frozen-feature image models (ResNet-50, Phikon) with attention MIL and tile-mean baselines
- Nested late fusion with paired bootstrap against genomics alone
- Explanations tested for faithfulness (attention fails, signed integrated gradients pass but are near-tautological), plus slide-coordinate overlays labelled "model view, not a diagnosis"
- Calibration and conformal prediction (exploratory, no coverage guarantee)
- Honest metrics: AUROC, AUPRC, balanced accuracy, MCC, with the always-MSS baseline of 0.851 accuracy
- Independent fresh-session audits for every phase (`reports/audit_*.md`)
- Local results website with dark mode (`web/`), checked against the report at build time

## Tech Stack

- Python, PyTorch, timm, scikit-learn, NumPy, pandas, matplotlib
- Phikon and Phikon-v2 (Owkin, non-commercial), ResNet-50
- cBioPortal and GDC/TCIA public data
- Astro 5, static site, `marked`
- pytest

## Model Performance

Patient-level out-of-fold AUROC with 95% bootstrap CI over patients (CIs exclude fold-resampling variance). Every number traces to a results file via `report/numbers_index.csv`.

| Result | AUROC [95% CI] |
|---|---|
| Strict genomics, rung 3 (still proxy-bearing) | 0.931 [0.884, 0.969] |
| TMB alone | 0.962 [0.930, 0.985] |
| TMB + strict panel minus TMB (paired) | -0.012 [-0.048, 0.012] |
| Image-only ABMIL, ResNet-50 (pre-registered primary; optimistic by selection) | 0.680 [0.600, 0.758] |
| Image-only Phikon tile-mean (exploratory; Phikon pre-trained on TCGA) | 0.886 [0.833, 0.928] |
| Image-only ABMIL, leave-site-out | 0.606 [0.525, 0.690] |
| CPTAC-COAD external, declared ABMIL (62 patients) | 0.515 [0.332, 0.702] |
| Fusion minus genomics alone (paired) | -0.003 [-0.023, 0.016] (null) |
| Tile-level split (leakage) vs patient-level split | 0.901 vs 0.718 |
| Strict panel minus 24 MSI-prone genes (post hoc) | 0.844 [0.775, 0.900] |
| External MSK-IMPACT, same frozen genomics model | 0.964 [0.938, 0.984] (a raw mutation count scores 0.956) |

Accuracy misleads at this prevalence: always predicting MSS is 85.1% accurate. With thresholds chosen inside cross-validation only, genomics reaches accuracy 0.937, balanced accuracy 0.913, MCC 0.772, TMB 0.972, 0.957 and 0.892, and the image-only ABMIL 0.734, 0.619 and 0.196. Attention explanations fail the pre-registered faithfulness test; no explanatory claim is made from attention.

## Screenshots

### Results website (dark)
![home dark](screenshot/home_dark.png)

### Results website (light)
![home light](screenshot/home_light.png)

### Leakage ladder
![leakage ladder](screenshot/leakage_ladder.png)

Full write-up: `report/report.md` and `report/report.pdf`. Limitations and every caveat are in the report; the headline is the leakage and proxy analysis, not a deployable classifier.

## Quickstart

Windows, Python venv at `.venv`. Data and feature caches live outside the repo (see below).

```bash
python -m venv .venv && .venv/Scripts/activate
pip install -r requirements.lock.txt
```

CUDA note: `requirements.lock.txt` pins `torch==2.14.1+cu126` and `torchvision==0.29.1+cu126`, the versions used for extraction on an RTX 4050; install the CUDA wheel that matches your GPU. Feature extraction needs CUDA for reasonable speed.

Scripts, in run order (run from the repo root; the `run_*` scripts need `PYTHONPATH=src`). Arguments not shown default to the `D:/Data/msi-colon` paths inside each script. There is no single driver script, and this README's pipeline was not re-run end to end.

```bash
bash scripts/download_tables.sh                                     # cBioPortal tables (mutations via API)
python scripts/build_patient_table.py                               # patients.csv, label agreement (U3), overlap (U4)
python scripts/make_phase1_outputs.py                               # tile counts, N=24, split tables, manifest
python scripts/extract_features.py --encoder resnet50               # primary encoder, centre crop
python scripts/extract_features.py --encoder resnet50 --crop resize # ablation
python scripts/extract_features.py --encoder phikon                 # secondary encoder
PYTHONPATH=src python scripts/run_image_baseline.py                 # dummy, tile-mean, ABMIL (add --nested for the tuned grid)
PYTHONPATH=src python scripts/run_image_extras.py                   # seeds, leave-site-out, tile-split rung
PYTHONPATH=src python scripts/run_abmil_extras.py                   # declared ABMIL: 5 seeds, leave-site-out
PYTHONPATH=src python scripts/run_encoder_benchmark.py              # encoder comparison
PYTHONPATH=src python scripts/run_genomics_ladder.py                # rungs 3-6 -> reports/phase4
PYTHONPATH=src python scripts/run_genomics_fix.py                   # proxy sensitivity, TMB, POLE -> reports/phase4b
PYTHONPATH=src python scripts/run_fusion.py                         # nested late fusion, triage -> reports/phase5_fusion
PYTHONPATH=src python scripts/run_explanations.py                   # faithfulness, randomisation -> reports/phase6_explain
PYTHONPATH=src python scripts/run_phase2_doc_fixes.py                              # short-bag sensitivity, min-positives per-site tables
python scripts/make_ladder_figure.py                                # reports/figures/ladder.png
pytest                                                              # tests (not re-run for this README)
```

Recorded runtimes (`reports/phase3_encoders/README.md`, RTX 4050): Phikon extraction about 5 minutes, ResNet-50 resize extraction about 6 minutes, encoder benchmark about 25 seconds. No other runtimes are recorded.

## Repository layout

```
src/msi/{data,features,models,eval,fusion,genomics,explain}/   library code
scripts/        one script per analysis step (above)
tests/          pytest suites
configs/        example.yaml (paths outside repo, no secrets)
reports/        generated results, one folder per phase, plus audit_*.md independent audits
                phase1 (cohort, N, splits), phase3 (image), phase3_encoders, phase3_nested,
                phase4 (superseded in part, see SUPERSEDED.txt), phase4b (genomics, current),
                phase5_fusion, phase6_explain, figures
report/         final report draft, refs, numbers_index.csv, figures
PLAN.md         pre-registered design, disclosures, definition of done
```

## Data not included

Nothing under `D:\Data\msi-colon` is in git (zips, tiles, feature caches, tables, checkpoints are ignored; `reports/phase1/manifest.json` holds sha256 hashes).

- Images: Zenodo record 3832231 (`TRAIN.zip`, `TEST.zip`), CC BY 4.0, placed in `D:\Data\msi-colon\raw`.
- Genomics: cBioPortal study `coadread_tcga_pan_can_atlas_2018` (mutations via API, RNA, CNA, clinical), fetched by `scripts/download_tables.sh` into `D:\Data\msi-colon\tables\cbioportal`.
- Features: produced by `scripts/extract_features.py` into `D:\Data\msi-colon\features`.
- Models: `timm/resnet50.a1_in1k` (Apache-2.0) and `owkin/phikon` (Owkin non-commercial licence: research use only, attribution and ShareAlike; no Phikon features are stored in this repo), downloaded on first use.

## Phases 9 and 10 (exploratory extensions)

External genomics (MSK-IMPACT), calibration and conformal, slide overlays, bag-seed and encoder variance (`reports/phase9_*`), and the weak-point round (`reports/phase10_*`: Phikon-v2 and all-tile training, genomics against TMB, honest metrics, CPTAC redo). Each has a PROTOCOL or README with deviations and a fresh-session audit (`reports/audit_phase9_*.md`, `reports/audit_phase10_*.md`). None changes a headline number.

## Limitations

See the Limitations section of `report/report.md` and the audits in `reports/audit_*.md`. In short: 63 MSI-H patients, one development data source (TCGA; the only external check, image-only on CPTAC, showed no detectable transfer), ABMIL hyperparameters fixed after image-only results, "strict" genomics still carries MSI/hypermutation proxies, attention is not shown faithful, per-site AUROCs on few positives are anecdotal, and the independent audits of every phase are in `reports/audit_*.md` (Phases 2 and 3 failed twice before passing in round 3).

## License
Code is MIT (see `LICENSE`). Data and model weights keep their own licences: Zenodo 3832231 (CC BY 4.0), TCGA/CPTAC data terms, timm `resnet50.a1_in1k` (Apache-2.0), `owkin/phikon` (Owkin non-commercial licence).

## Results website

`web/` is an Astro site (dark mode toggle, print stylesheet) that renders `report/report.md` with native charts (leakage ladder, image-model decay, fusion and faithfulness intervals). Chart numbers live in `web/src/data/results.js` and `npm run build` fails if any is missing from the report.

```powershell
cd web; npm install; npm run build; npm run preview   # http://localhost:4321
```

The older single-file `site/index.html` (built by `scripts/build_site.py`) still works from a folder. The Astro site is deployed free on GitHub Pages from the `gh-pages` branch (https://karmanya-singh30.github.io/msi-colon-fusion/). To redeploy: `cd web; npm run build`, then push the contents of `web/dist` (plus an empty `.nojekyll`) to `gh-pages`. `web/astro.config.mjs` sets the `/msi-colon-fusion/` base path; for local preview use `npm run preview`.
