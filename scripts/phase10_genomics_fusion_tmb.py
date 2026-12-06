"""Phase 10, analysis 6: image-only vs image + TMB (and + panel) nested late fusion, project code, project folds. Re-runs ABMIL once."""
from pathlib import Path

import numpy as np
import pandas as pd

from msi.data.bags import build_bag
from msi.eval.leakage import assert_no_patient_overlap, forbidden_features
from msi.eval.splits import average_oof, repeated_cv
from msi.fusion.bases import abmil_base, genomics_base, tilemean_base
from msi.fusion.nested import run_outer_fold
from msi.genomics.data import clean_expression_genes, design, load_patients
from msi.genomics.models import make
from msi.genomics.panel import rung_features

out = Path("reports/phase10_genomics"); out.mkdir(parents=True, exist_ok=True)
pat = load_patients()
ids = pat.patient_id.tolist()
idx = {p: i for i, p in enumerate(ids)}
y = pat.label.to_numpy()
ys = pat.set_index("patient_id").label
res = "D:/Data/msi-colon/features/resnet50_a1_in1k"
Xr = np.stack([build_bag(np.load(f"{res}/{p}.npz")["features"].astype("f4"), 24, 0)[0] for p in ids])
Xdf, _ = design(pat)
F3 = rung_features(clean_expression_genes(Xdf[[c for c in Xdf.columns if c.endswith("_expr")]]))[3]
assert not forbidden_features(F3)
bases = {"abmil": abmil_base(Xr, idx, y), "tilemean": tilemean_base(Xr.mean(1), idx, y),
         "gen": genomics_base(make(F3, "lr"), Xdf, ys), "tmb": genomics_base(make(["TMB_log1p"], "lr"), Xdf, ys)}
stackers = {"fuse_abmil_tmb": ["abmil", "tmb"], "fuse_abmil_gen": ["abmil", "gen"], "fuse_abmil_gen_tmb": ["abmil", "gen", "tmb"],
            "fuse_tm_tmb": ["tilemean", "tmb"], "fuse_tm_gen": ["tilemean", "gen"]}
split = repeated_cv(pat, folds=5, repeats=3, seed=0, site="tss")
assert_no_patient_overlap(split, expected_patients=ids)
rows, coefs = [], []
for (r, f), d in split.groupby(["repeat", "fold"]):
    tr, te = d.loc[d.role == "train", "patient_id"].tolist(), d.loc[d.role == "test", "patient_id"].tolist()
    t, c, _ = run_outer_fold(bases, stackers, tr, te, ys, seed=1000 * r + f)
    rows.append(t.assign(repeat=r, fold=f).reset_index()); coefs.append(c.assign(repeat=r, fold=f))
    print(r, f, "done", flush=True)
long = pd.concat(rows); long.to_csv(out / "fusion_tmb_oof_long.csv", index=False); pd.concat(coefs).to_csv(out / "fusion_tmb_stack_coefs.csv", index=False)
S = pd.DataFrame({m: average_oof(long[["patient_id", "repeat", m]].rename(columns={m: "score"})).reindex(ids) for m in list(bases) + list(stackers)})
S.insert(0, "label", y); S.to_csv(out / "fusion_tmb_oof_scores.csv")
print("finished")
