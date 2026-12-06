"""Phase 10 post hoc (NOT in PROTOCOL.md, labelled as such): patient-level listing of every MSI-H with count < 600 and every MSS with count >= 600,
with each model's score percentile rank and call. Descriptive only; explains why the declared strata are not estimable."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata

out = "reports/phase10_genomics/"
A = pd.read_csv("reports/phase5_fusion/oof_scores_fusion.csv").set_index("patient_id")
T = pd.read_csv(out + "patient_tmb_mech.csv", index_col=0)
R = pd.read_csv(out + "refit_scores_long.csv")
S = R.groupby(["model", "patient_id"]).score.mean().unstack(0).reindex(A.index)
d = pd.DataFrame({"label": A.label, "count": T["count"].reindex(A.index), "indel_frac": T.indel_frac.reindex(A.index), "frameshift_frac": T.frameshift_frac.reindex(A.index),
                  "pct_tmb": rankdata(S.tmb) / len(S), "pct_panel": rankdata(S.panel) / len(S), "pct_image": rankdata(A.abmil) / len(A), "pct_fusion": rankdata(A.fuse_abmil_gen) / len(A),
                  "pct_mech": rankdata(S.mech) / len(S), "pct_mech_tmb": rankdata(S.mech_tmb) / len(S)}, index=A.index)
sel = ((d.label == 1) & (d["count"] < 600)) | ((d.label == 0) & (d["count"] >= 600))
d[sel].sort_values(["label", "count"]).round(3).to_csv(out + "posthoc_tails.csv")
print(d[sel].sort_values(["label", "count"]).round(3).to_string())
print("MSS median indel_frac", d[d.label == 0].indel_frac.median(), "hypermut MSS", d[(d.label == 0) & (d["count"] >= 600)].indel_frac.median(), "MSIH", d[d.label == 1].indel_frac.median())

# post hoc AUPRC diagnostic: how much of each model's AUPRC is set by the 8 hypermutated MSS (count >= 600)
from sklearn.metrics import average_precision_score as ap
y, hm = A.label.to_numpy(), ((A.label == 0) & (T["count"].reindex(A.index) >= 600)).to_numpy()
rows = []
for m in ["tmb", "panel", "tmb_panel", "tmb_panel_free", "mech", "mech_tmb"]:
    s = S[m].to_numpy()
    rows.append({"model": m, "auprc": ap(y, s), "auprc_without_8_hypermutated_MSS": ap(y[~hm], s[~hm]), "hypermutated_MSS_median_pct_rank": float(np.median(rankdata(s)[hm] / len(y))),
                 "n_MSIH_scored_below_top_hypermutated_MSS": int((s[y == 1] < s[hm].max()).sum())})
pd.DataFrame(rows).round(3).to_csv(out + "posthoc_auprc_diag.csv", index=False)
print(pd.DataFrame(rows).round(3).to_string())
