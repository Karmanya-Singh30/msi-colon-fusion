"""Phase 2 extras for the image branch: seed variance, leave-site-out, per-site AUROC, tile-level-split inflation rung."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from msi.data.bags import build_bag
from msi.eval.baselines import run_baseline
from msi.eval.bootstrap import boot_ci
from msi.eval.groups import leave_site_out, per_group_auroc
from msi.eval.ids import normalise_series
from msi.eval.metrics import auroc
from msi.eval.splits import repeated_cv

FEAT, N = "D:/Data/msi-colon/features/resnet50_a1_in1k", 24
pat = pd.read_csv("D:/Data/msi-colon/tables/patients.csv").assign(patient_id=lambda d: normalise_series(d.patient_id)).rename(columns={"image_label": "label"})
X = np.stack([build_bag(np.load(f"{FEAT}/{p}.npz")["features"].astype("f4"), N, 0)[0] for p in pat.patient_id])
y, ids = pat.label.to_numpy(), list(pat.patient_id)
idx = {p: i for i, p in enumerate(ids)}
M = X.mean(1)
mk = lambda: make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=1000))
out = {}

seeds = []
for s in range(5):
    (a, *_), _ = run_baseline(pat, M, kind="tilemean", seed=s)
    seeds.append(a)
out["tilemean_5seed_auroc"] = seeds; out["tilemean_5seed_mean_sd"] = [float(np.mean(seeds)), float(np.std(seeds, ddof=1))]

# leave-site-out (whole tissue source sites held out together)
lso = leave_site_out(pat)
sc = pd.Series(index=ids, dtype=float)
for f, d in lso.groupby("fold"):
    tr = [idx[p] for p in d.loc[d.role == "train", "patient_id"]]; te = d.loc[d.role == "test", "patient_id"].tolist()
    sc[te] = mk().fit(M[tr], y[tr]).predict_proba(M[[idx[p] for p in te]])[:, 1]
out["tilemean_leave_site_out"] = boot_ci(auroc, y, sc.to_numpy())
_, sc_cv = run_baseline(pat, M, kind="tilemean")
pg = per_group_auroc(pd.DataFrame({"site": pat.tss, "label": y, "score": sc_cv.reindex(ids).to_numpy()}))
pg.to_csv("reports/phase3/tilemean_per_site.csv", index=False)
out["sites_with_auroc"] = int(pg.auroc.notna().sum()); out["sites_total"] = len(pg)

# rung 1: tile-level random split (WRONG on purpose: tiles of one patient land in train and test)
T = X.reshape(-1, X.shape[-1]); ty = np.repeat(y, N); tp = np.repeat(np.arange(len(ids)), N)
def tile_cv(splitter):
    s = np.zeros(len(T))
    for tr, te in splitter:
        s[te] = mk().fit(T[tr], ty[tr]).predict_proba(T[te])[:, 1]
    return pd.Series(s).groupby(tp).mean().to_numpy()
wrong = tile_cv(StratifiedKFold(5, shuffle=True, random_state=0).split(T, ty))
right = tile_cv((np.flatnonzero(~np.isin(tp, te_p)), np.flatnonzero(np.isin(tp, te_p)))
                for _, te_p in StratifiedKFold(5, shuffle=True, random_state=0).split(np.arange(len(ids)), y))
out["rung1_tile_split_auroc"] = boot_ci(auroc, y, wrong); out["rung2_patient_split_tile_logistic_auroc"] = boot_ci(auroc, y, right)
Path("reports/phase3").mkdir(parents=True, exist_ok=True)
json.dump(out, open("reports/phase3/image_extras.json", "w"), indent=1)
print(json.dumps(out, indent=1))
