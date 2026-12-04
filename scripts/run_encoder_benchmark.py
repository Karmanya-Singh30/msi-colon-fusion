"""Encoder benchmark: tile-mean logistic on identical splits/bags (N=24, seed 0). Primary = resnet50 centre crop; rest secondary."""
import json, time
from pathlib import Path

import numpy as np
import pandas as pd

from msi.data.bags import build_bag
from msi.eval.baselines import run_baseline
from msi.eval.bootstrap import boot_ci, paired_boot
from msi.eval.ids import normalise_series
from msi.eval.metrics import auroc

ROOT = "D:/Data/msi-colon/features/"
ENC = {"resnet50_center (primary)": "resnet50_a1_in1k", "resnet50_resize": "resnet50_a1_in1k-resize", "phikon_center": "phikon"}
pat = pd.read_csv("D:/Data/msi-colon/tables/patients.csv").assign(patient_id=lambda d: normalise_series(d.patient_id)).rename(columns={"image_label": "label"})
ids, y = list(pat.patient_id), pat.label.to_numpy()
ref_names, res, rows = {}, {}, []
for k, d in ENC.items():
    t = time.time(); bags, nt, tot = [], 0, 0
    for p in ids:
        z = np.load(f"{ROOT}{d}/{p}.npz")
        f, names = z["features"].astype("f4"), z["names"]
        assert np.isfinite(f).all(), (d, p)
        ref_names.setdefault(p, names)  # first encoder (primary) defines the order
        assert (ref_names[p] == names).all(), ("tile order differs", d, p)
        tot += len(f); bags.append(build_bag(f, 24, 0)[0])
    X = np.stack(bags).mean(1)
    (a, lo, hi), sc = run_baseline(pat, X, kind="tilemean", repeats=3)
    res[k] = sc.reindex(ids).to_numpy()
    rows.append(dict(encoder=k, dim=X.shape[1], n_patients=len(ids), n_tiles=tot, auroc=a, lo=lo, hi=hi, secs=round(time.time() - t, 1)))
for r in rows:
    if r["encoder"] != "resnet50_center (primary)":
        d = paired_boot(auroc, y, res[r["encoder"]], res["resnet50_center (primary)"])
        r.update({f"diff_vs_primary_{k}": v for k, v in (d.items() if isinstance(d, dict) else zip(("diff", "lo", "hi"), d))})
tab = pd.DataFrame(rows)
tab.to_csv("reports/phase3_encoders/encoders.csv", index=False)
print(tab.round(3).to_string(index=False))
