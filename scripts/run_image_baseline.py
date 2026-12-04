"""Image-only baselines on cached features: dummy, tile-mean logistic, ABMIL. Patient-level repeated CV, one table out."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from msi.data.bags import build_bag
from msi.eval.baselines import run_baseline
from msi.eval.bootstrap import boot_ci, paired_boot
from msi.eval.groups import inner_oof_split, per_group_auroc
from msi.eval.ids import normalise_series
from msi.eval.metrics import auprc, auroc, sens_at_90
from msi.eval.splits import average_oof, repeated_cv
from msi.models.abmil import fit_predict

ap = argparse.ArgumentParser()
ap.add_argument("--features", default="D:/Data/msi-colon/features/resnet50_a1_in1k")
ap.add_argument("--patients", default="D:/Data/msi-colon/tables/patients.csv")
ap.add_argument("--n", type=int, default=24)
ap.add_argument("--epochs", type=int, default=40)
ap.add_argument("--repeats", type=int, default=3)
ap.add_argument("--nested", action="store_true", help="choose epochs/weight-decay on inner folds of each outer train set")
ap.add_argument("--out", default="reports/phase3")
a = ap.parse_args()

pat = pd.read_csv(a.patients).assign(patient_id=lambda d: normalise_series(d.patient_id)).rename(columns={"image_label": "label"})
bags, uniq = [], []
for p in pat.patient_id:
    b, u = build_bag(np.load(f"{a.features}/{p}.npz")["features"].astype("f4"), a.n, 0)
    bags.append(b); uniq.append(u)
X = np.stack(bags)                      # [P, N, d]
pat["n_unique"] = uniq
y = pat.label.to_numpy()
idx = {p: i for i, p in enumerate(pat.patient_id)}

res = {}
(_, *_), sc = run_baseline(pat, kind="dummy", repeats=a.repeats)
res["dummy"] = sc
_, sc = run_baseline(pat, X.mean(1), kind="tilemean", repeats=a.repeats)
res["tilemean"] = sc
sp = repeated_cv(pat, repeats=a.repeats, site="tss")
oof = []
for (r, f), d in sp.groupby(["repeat", "fold"]):
    tr = [idx[p] for p in d.loc[d.role == "train", "patient_id"]]
    te_ids = d.loc[d.role == "test", "patient_id"].tolist()
    kw = dict(epochs=a.epochs, wd=1e-3)
    if a.nested:  # grid chosen on inner OOF of the outer-train patients only; the outer test fold is never seen
        tr_df = pat.iloc[tr][["patient_id", "label"]]
        inner = inner_oof_split(tr_df, folds=3, seed=1000 * r + f)
        best = (-1, kw)
        for ep, wd, dh, dr in [(10, 1e-3, 128, 0.25), (25, 1e-2, 128, 0.25), (10, 1e-2, 32, 0.5), (25, 1e-1, 32, 0.5),
                               (10, 1e-1, 16, 0.5), (25, 1e-1, 16, 0.7)]:
            if True:
                sc_in = []
                for _, di in inner.groupby("fold"):
                    itr = [idx[q] for q in di.loc[di.role == "train", "patient_id"]]
                    ite = [idx[q] for q in di.loc[di.role == "test", "patient_id"]]
                    sc_in.append((ite, fit_predict(X[itr], y[itr], X[ite], epochs=ep, wd=wd, d_h=dh, drop=dr, seed=7)))
                ii = np.concatenate([i for i, _ in sc_in]); ss = np.concatenate([v for _, v in sc_in])
                v = auroc(y[ii], ss)
                if v > best[0]:
                    best = (v, dict(epochs=ep, wd=wd, d_h=dh, drop=dr))
        kw = best[1]
    s = fit_predict(X[tr], y[tr], X[[idx[p] for p in te_ids]], seed=1000 * r + f, **kw)
    oof += [(p, r, v) for p, v in zip(te_ids, s)]
res["abmil"] = average_oof(pd.DataFrame(oof, columns=["patient_id", "repeat", "score"]))

ids = list(pat.patient_id); yy = y
rows = []
for k, s in res.items():
    s = s.reindex(ids).to_numpy()
    pt, lo, hi = boot_ci(auroc, yy, s)
    rows.append(dict(model=k, auroc=pt, lo=lo, hi=hi, auprc=auprc(yy, s), sens90=sens_at_90(yy, s)))
tab = pd.DataFrame(rows)
sc_a, sc_t = res["abmil"].reindex(ids).to_numpy(), res["tilemean"].reindex(ids).to_numpy()
diff = paired_boot(auroc, yy, sc_a, sc_t)
short = pat.n_unique.to_numpy() < a.n
keep = ~short
sens = boot_ci(auroc, yy[keep], sc_a[keep])
pg = per_group_auroc(pd.DataFrame({"site": pat.tss, "label": yy, "score": sc_a}))
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
tab.to_csv(out / "image_baselines.csv", index=False)
pg.to_csv(out / "abmil_per_site.csv", index=False)
pd.DataFrame({k: v.reindex(ids) for k, v in res.items()} | {"label": yy}, index=ids).to_csv(out / "oof_scores.csv")
json.dump({"abmil_minus_tilemean": diff, "abmil_excluding_short_bags": sens, "n_short": int(short.sum()),
           "n": a.n, "epochs": a.epochs, "repeats": a.repeats}, open(out / "summary.json", "w"), indent=1)
print(tab.round(3).to_string(index=False)); print(diff); print("excl short:", sens)
