# Progress notes (Phase 10 image)
- [done] PROTOCOL.md written before any run (confound found: bag size tracks label in official TRAIN; H-optimus-0 gated -> not run).
- [done] Phikon-v2 downloaded to D:/Data/msi-colon/models/phikon-v2 (1.21 GB, token=False). Library src/msi/image2 + tests/image2 (5 pass).
- [running] `python scripts/phase10_image_extract_v2.py` -> D:/Data/msi-colon/features/phikon-v2 (resumable; log reports/phase10_image/extract_v2.out)
- [next] `python scripts/phase10_image_run.py` (fold results cached as reports/phase10_image/folds_*.pkl; resumable; ABMIL folds cached in folds_abmil.pkl), then README.md.
- [done 15:3x] Phikon-v2 cache (423 pts, 51,918 tiles). `--no-abmil` run done: baseline reproduced 0.886. C1 0.885, C2 0.877, C3 0.884; log(n_tiles)-only 0.833 (!); ResNet all-tile 0.897; cap40 Phikon 0.880 +/-0.007 (5 seeds). Saved as results_noabmil.json.
- [running] full run with ABMIL (C4): `python scripts/phase10_image_run.py` (resumable via folds_abmil.pkl)
- [done] Full run incl. ABMIL (results.json). C4 == C1 (LR won 15/15 folds). README.md written. Tests 5 pass.
