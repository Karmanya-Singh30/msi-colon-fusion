"""Phase 10: truly nested Youden thresholds for image-only (ABMIL) and fusion (ABMIL + panel). Same folds, seeds and code as run_fusion.py, but
the inner out-of-fold scores that run_outer_fold discards are kept: cut-off = Youden on inner OOF (outer-train patients only)."""
from pathlib import Path

import numpy as np
import pandas as pd

from msi.analysis2.core import youden_threshold
from msi.data.bags import build_bag
from msi.eval.leakage import assert_no_patient_overlap
from msi.eval.splits import repeated_cv
from msi.fusion.bases import abmil_base, genomics_base
from msi.fusion.nested import fit_stacker, inner_oof_scores, logit
from msi.genomics.data import clean_expression_genes, design, load_patients
from msi.genomics.models import make
from msi.genomics.panel import rung_features

out = Path("reports/phase10_genomics")
pat = load_patients()
ids = pat.patient_id.tolist()
idx = {p: i for i, p in enumerate(ids)}
y = pat.label.to_numpy()
ys = pat.set_index("patient_id").label
res = "D:/Data/msi-colon/features/resnet50_a1_in1k"
Xr = np.stack([build_bag(np.load(f"{res}/{p}.npz")["features"].astype("f4"), 24, 0)[0] for p in ids])
Xdf, _ = design(pat)
F3 = rung_features(clean_expression_genes(Xdf[[c for c in Xdf.columns if c.endswith("_expr")]]))[3]
bases = {"abmil": abmil_base(Xr, idx, y), "gen": genomics_base(make(F3, "lr"), Xdf, ys)}
split = repeated_cv(pat, folds=5, repeats=3, seed=0, site="tss")
assert_no_patient_overlap(split, expected_patients=ids)
rows = []
for (r, f), d in split.groupby(["repeat", "fold"]):
    tr, te = d.loc[d.role == "train", "patient_id"].tolist(), d.loc[d.role == "test", "patient_id"].tolist()
    seed = 1000 * r + f
    inner = inner_oof_scores(bases, tr, ys, seed)
    ytr = ys.loc[tr].to_numpy()
    st = fit_stacker(inner, ytr, ["abmil", "gen"])
    thr_img = youden_threshold(ytr, inner["abmil"].to_numpy())
    thr_fus = youden_threshold(ytr, st.predict_proba(logit(inner[["abmil", "gen"]].to_numpy()))[:, 1])
    t = pd.DataFrame({n: fn(tr, te, seed)[0] for n, fn in bases.items()}, index=te)
    t["fusion"] = st.predict_proba(logit(t[["abmil", "gen"]].to_numpy()))[:, 1]
    rows.append(t.assign(repeat=r, fold=f, thr_image=thr_img, thr_fusion=thr_fus).rename_axis("patient_id").reset_index())
    print(r, f, "done", flush=True)
pd.concat(rows).to_csv(out / "nested_thresholds_long.csv", index=False)
print("finished")
