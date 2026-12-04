"""ABMIL (declared fixed config) seed variance over 5 CV seeds and leave-site-out AUROC."""
import json

import numpy as np
import pandas as pd

from msi.data.bags import build_bag
from msi.eval.bootstrap import boot_ci
from msi.eval.groups import leave_site_out
from msi.eval.ids import normalise_series
from msi.eval.metrics import auroc
from msi.eval.splits import average_oof, repeated_cv
from msi.fusion.bases import ABMIL_CFG
from msi.models.abmil import fit_predict

FEAT, N = "D:/Data/msi-colon/features/resnet50_a1_in1k", 24
pat = pd.read_csv("D:/Data/msi-colon/tables/patients.csv").assign(patient_id=lambda d: normalise_series(d.patient_id)).rename(columns={"image_label": "label"})
X = np.stack([build_bag(np.load(f"{FEAT}/{p}.npz")["features"].astype("f4"), N, 0)[0] for p in pat.patient_id])
y, ids = pat.label.to_numpy(), list(pat.patient_id)
idx = {p: i for i, p in enumerate(ids)}
fit = lambda tr, te, seed: fit_predict(X[tr], y[tr], X[te], seed=seed, **ABMIL_CFG)

aucs = []
for s in range(5):
    sp = repeated_cv(pat, seed=s, site="tss"); oof = []
    for (r, f), d in sp.groupby(["repeat", "fold"]):
        tr = [idx[p] for p in d.loc[d.role == "train", "patient_id"]]; te_ids = d.loc[d.role == "test", "patient_id"].tolist()
        oof += [(p, r, v) for p, v in zip(te_ids, fit(tr, [idx[p] for p in te_ids], 1000 * s + 10 * r + f))]
    sc = average_oof(pd.DataFrame(oof, columns=["patient_id", "repeat", "score"])).reindex(ids)
    aucs.append(auroc(y, sc.to_numpy())); print("seed", s, aucs[-1], flush=True)
lso = leave_site_out(pat); sc = pd.Series(index=ids, dtype=float)
for f, d in lso.groupby("fold"):
    tr = [idx[p] for p in d.loc[d.role == "train", "patient_id"]]; te = d.loc[d.role == "test", "patient_id"].tolist()
    sc[te] = fit(tr, [idx[p] for p in te], f)
out = {"abmil_cfg": ABMIL_CFG, "abmil_5seed_auroc": aucs, "mean_sd": [float(np.mean(aucs)), float(np.std(aucs, ddof=1))],
       "abmil_leave_site_out": boot_ci(auroc, y, sc.to_numpy())}
json.dump(out, open("reports/phase3/abmil_extras.json", "w"), indent=1); print(json.dumps(out, indent=1))
