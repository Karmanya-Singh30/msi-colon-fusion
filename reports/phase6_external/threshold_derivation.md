# Tile threshold derivation (TCGA only)

Seeded sample of 2000 of 19557 tiles in TRAIN.zip (seed 0); `scripts/derive_tile_thresholds.py`.

| percentile | tissue fraction (sat>0.08) | Laplacian var |
|---|---|---|
| 1 | 0.487 | 45.8 |
| 5 | 0.594 | 129.1 |
| 10 | 0.657 | 213.4 |

Committed defaults: tissue >= 0.5, blur >= 100.0. Share of the TCGA sample passing both: 0.956 (tissue only 0.989, blur only 0.965).

Tissue default <= p1: False. Blur default <= p1: False.
