# Phase 2/3 encoder benchmark (tile-mean logistic, N=24 bags seed 0, 5-fold x 3 repeats, identical splits)

Script: `scripts/run_encoder_benchmark.py`; table: `encoders.csv`. Patient-level OOF AUROC, bootstrap 95% CI; difference is paired bootstrap vs the pre-registered primary (ResNet-50 ImageNet, centre 224 crop).

| encoder | dim | AUROC [95% CI] | diff vs primary [95% CI] |
|---|---|---|---|
| resnet50 centre (PRIMARY) | 2048 | 0.800 [0.734, 0.860] | - (reproduces image_baselines.csv exactly) |
| resnet50 whole-tile resize (ablation) | 2048 | 0.803 [0.739, 0.863] | +0.003 [-0.048, 0.055] |
| owkin/phikon centre (secondary) | 768 | 0.886 [0.833, 0.928] | +0.086 [0.038, 0.135] |

Status: secondary comparisons only. They are NOT used to pick the primary (pre-registered); phikon is a descriptive finding, not a primary-config change.

Extraction: 423 patients, 51,918 tiles per cache, all finite, tile order (member names) identical to the resnet50 cache (asserted per patient). Caches: `D:\Data\msi-colon\features\{phikon, resnet50_a1_in1k-resize}`. Runtime on RTX 4050 (fp16 autocast, batch 128, 4 workers): phikon ~5 min (~170-200 tiles/s), resnet50-resize ~6 min (~150 tiles/s); benchmark itself ~25 s. Peak VRAM not measured (only that the 6 GB card ran both with batch 128 without error).

Caveats
- Phikon is ViT-B/16 pre-trained on TCGA slides (Owkin); TCGA-COAD/READ tiles are likely in its pre-training data, so a TCGA-internal gain may overstate generalisation (not tested externally). Licence "other", terms not read.
- CIs capture patient resampling only, not fold-resampling variance; 0.086 gain is single-seed, one aggregator, one bag draw (N=24, seed 0).
- Phikon features use ImageNet mean/std and fp16 autocast, CLS token; not compared with fp32. Only 3 repeats; no multiple-comparison correction (2 secondary contrasts).
- The ResNet-50 smoke test and the 3 tests in tests/features pass; no new tests were added for the phikon path beyond the 2-patient smoke run.
