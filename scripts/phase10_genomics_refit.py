"""Phase 10, step 1: refit TMB / panel / TMB+panel / mechanism models on the project's folds; save per-repeat OOF scores and
inner-CV Youden thresholds (training fold only). See reports/phase10_genomics/PROTOCOL.md."""
import json
from pathlib import Path

import pandas as pd
from joblib import Parallel, delayed
from sklearn.base import clone

from msi.analysis2.core import inner_threshold, load_mutations_full, make_tmb_panel, mech_features, tmb_count
from msi.eval.leakage import assert_no_patient_overlap, forbidden_features
from msi.eval.splits import repeated_cv
from msi.genomics.data import clean_expression_genes, design, load_patients
from msi.genomics.models import make
from msi.genomics.panel import rung_features

out = Path("reports/phase10_genomics"); out.mkdir(parents=True, exist_ok=True)
pat = load_patients()
ids = pat.patient_id
X, muts = design(pat)
F3 = rung_features(clean_expression_genes(X[[c for c in X.columns if c.endswith("_expr")]]))[3]
assert not forbidden_features(F3)
full = load_mutations_full()
cnt = tmb_count(full, ids)
assert (cnt.to_numpy() == (X["TMB_log1p"].apply(lambda v: round(2.718281828459045 ** v - 1))).to_numpy()).all(), "mechanism table disagrees with TMB table"
M = mech_features(full, ids)
MC = list(M.columns)
X = pd.concat([X, M.set_axis(X.index)], axis=1)
y = pat.set_index("patient_id").label
T = "TMB_log1p"
P = {"tmb": make([T]), "panel": make(F3), "tmb_panel": make(F3 + [T]), "tmb_panel_free": make_tmb_panel(F3 + [T], T, boost=10.0),
     "mech": make(MC), "mech_tmb": make(MC + [T]), "mech_tmb_panel": make(MC + [T] + F3)}
split = repeated_cv(pat, folds=5, repeats=3, seed=0, site="tss")
assert_no_patient_overlap(split, expected_patients=ids)


def job(name, r, f, tr, te):
    m = clone(P[name]).fit(X.loc[tr], y.loc[tr].to_numpy())
    return name, r, f, te, m.predict_proba(X.loc[te])[:, 1], inner_threshold(P[name], X.loc[tr], y.loc[tr].to_numpy(), seed=1000 * r + f)


jobs = []
for (r, f), d in split.groupby(["repeat", "fold"]):
    tr, te = d.loc[d.role == "train", "patient_id"].tolist(), d.loc[d.role == "test", "patient_id"].tolist()
    jobs += [(n, r, f, tr, te) for n in P]
res = Parallel(n_jobs=8, verbose=2)(delayed(job)(*j) for j in jobs)
rows = [(n, r, f, pid, float(s), float(t)) for n, r, f, te, p, t in res for pid, s in zip(te, p)]
pd.DataFrame(rows, columns=["model", "repeat", "fold", "patient_id", "score", "inner_thr"]).to_csv(out / "refit_scores_long.csv", index=False)
X[[T] + MC].assign(count=cnt.to_numpy()).to_csv(out / "patient_tmb_mech.csv")
json.dump({"n": len(pat), "n_msih": int(y.sum()), "mech_features": MC, "panel_features": len(F3)}, open(out / "refit_meta.json", "w"))
print("done", len(rows))
