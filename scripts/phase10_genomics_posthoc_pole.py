"""Phase 10 post hoc: is the TMB+panel AUPRC gain carried by mut_POLE / mut_POLD1? Refit tmb_panel_free without them, same folds."""
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.stats import rankdata
from sklearn.base import clone
from sklearn.metrics import average_precision_score as ap, roc_auc_score as auc

from msi.analysis2.core import make_tmb_panel
from msi.eval.splits import repeated_cv
from msi.genomics.data import clean_expression_genes, design, load_patients
from msi.genomics.panel import rung_features

out = "reports/phase10_genomics/"
pat = load_patients(); ids = pat.patient_id
X, _ = design(pat)
F3 = rung_features(clean_expression_genes(X[[c for c in X.columns if c.endswith("_expr")]]))[3]
y = pat.set_index("patient_id").label
T = "TMB_log1p"
variants = {"tmb_panel_free": F3, "tmb_panel_free_noPOLE_POLD1": [c for c in F3 if c not in ("mut_POLE", "mut_POLD1")]}
P = {k: make_tmb_panel(v + [T], T, boost=10.0) for k, v in variants.items()}
split = repeated_cv(pat, folds=5, repeats=3, seed=0, site="tss")


def job(k, r, f, tr, te):
    return k, r, list(te), clone(P[k]).fit(X.loc[tr], y.loc[tr].to_numpy()).predict_proba(X.loc[te])[:, 1]


jobs = [(k, r, f, d.loc[d.role == "train", "patient_id"].tolist(), d.loc[d.role == "test", "patient_id"].tolist()) for (r, f), d in split.groupby(["repeat", "fold"]) for k in P]
res = Parallel(n_jobs=4)(delayed(job)(*j) for j in jobs)
sc = pd.DataFrame([(k, r, p, s) for k, r, te, ps in res for p, s in zip(te, ps)], columns=["m", "r", "pid", "s"]).groupby(["m", "pid"]).s.mean().unstack(0).reindex(ids)
cnt = pd.read_csv(out + "patient_tmb_mech.csv", index_col=0)["count"].reindex(ids).to_numpy()
yy = y.reindex(ids).to_numpy(); hm = (yy == 0) & (cnt >= 600)
rows = []
for m in ["tmb_panel_free", "tmb_panel_free_noPOLE_POLD1"]:
    s = sc[m].to_numpy()
    rows.append({"model": m, "auroc": auc(yy, s), "auprc": ap(yy, s), "auprc_without_8_hypermutated_MSS": ap(yy[~hm], s[~hm]), "hypermutated_MSS_median_pct_rank": float(np.median(rankdata(s)[hm] / len(yy)))})
d = pd.DataFrame(rows).round(3); d.to_csv(out + "posthoc_pole_ablation.csv", index=False); print(d.to_string())
# display-only coefficients from a full-data fit
m = clone(P["tmb_panel_free"]).fit(X, y.to_numpy()); c = pd.Series(m[-1].coef_[0], index=F3 + [T])
print(c[["mut_POLE", "mut_POLD1", T]].round(3).to_dict(), "| C =", float(m[-1].C_[0]))
