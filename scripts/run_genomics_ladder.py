"""Leakage ladder rungs 3-6 on the same folds as the image models. Writes reports/phase4/*."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.stats import spearmanr
from sklearn.base import clone

from msi.eval.bootstrap import boot_ci, paired_boot
from msi.eval.groups import per_group_auroc
from msi.eval.leakage import assert_no_patient_overlap, forbidden_features
from msi.eval.metrics import auprc, auroc, sens_at_90
from msi.eval.splits import average_oof, repeated_cv
from msi.genomics.data import clean_expression_genes, design, load_patients
from msi.genomics.models import InnerSelect, make
from msi.genomics.panel import MMR, PANEL, rung_features

ap = argparse.ArgumentParser()
ap.add_argument("--out", default="reports/phase4")
ap.add_argument("--repeats", type=int, default=3)
ap.add_argument("--jobs", type=int, default=10)
ap.add_argument("--quick", action="store_true", help="skip elastic-net and gradient boosting")
a = ap.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

pat = load_patients()
X, muts = design(pat)
expr_cols = [c for c in X.columns if c.endswith("_expr")]
genes = clean_expression_genes(X[expr_cols])
F = rung_features(genes)
for k, v in F.items():
    (out / f"features_rung{k}.txt").write_text("\n".join(v) + "\n")
    print(f"rung {k}: {len(v)} features; forbidden flagged: {len(forbidden_features(v))}")
for k in (3, 4):
    assert not forbidden_features(F[k]), k
assert forbidden_features(F[5]) == ["mut_BRAF"] and forbidden_features(F[6])  # rung 5 = rung 3 + BRAF on purpose
tmb_all = X["TMB_log1p"]
y = pat.set_index("patient_id").label

split = repeated_cv(pat, folds=5, repeats=a.repeats, seed=0, site="tss")
assert_no_patient_overlap(split, expected_patients=pat.patient_id)

M = {  # name -> (rung, pipeline)
    "r3_lr": (3, make(F[3], "lr")),
    "r4_lr": (4, make(F[4], "lr", "var", 500)),
    "r4f_lr": (4, make(F[4], "lr", "f", 200)),
    "r5_lr": (5, make(F[5], "lr")),
    "r6_lr": (6, make(F[6], "lr")),
}
if not a.quick:
    M |= {"r3_enet": (3, make(F[3], "enet")), "r4_enet": (4, make(F[4], "enet", "var", 500)),
          "r5_enet": (5, make(F[5], "enet")), "r6_enet": (6, make(F[6], "enet")),
          "r3_hgb": (3, make(F[3], "hgb")), "r4_hgb": (4, make(F[4], "hgb", "var", 500)),
          "r5_hgb": (5, make(F[5], "hgb")), "r6_hgb": (6, make(F[6], "hgb"))}
# primary 'strict genomics': chosen per outer fold by inner CV between the two strict logistic models
M["primary_strict"] = (3, InnerSelect({"r3_lr": M["r3_lr"][1], "r4_lr": M["r4_lr"][1]}))
Xall = X  # DataFrame; each pipeline picks its own columns


def job(name, r, f, tr, te):
    m = clone(M[name][1]).fit(Xall.loc[tr], y.loc[tr].to_numpy())
    p = m.predict_proba(Xall.loc[te])[:, 1]
    pick = getattr(m, "best_", "")
    return name, r, f, list(te), p, pick


jobs = []
for (r, f), d in split.groupby(["repeat", "fold"]):
    tr, te = d.loc[d.role == "train", "patient_id"].tolist(), d.loc[d.role == "test", "patient_id"].tolist()
    jobs += [(n, r, f, tr, te) for n in M]
res = Parallel(n_jobs=a.jobs, verbose=5)(delayed(job)(*j) for j in jobs)

rows, picks = [], []
for name, r, f, te, p, pick in res:
    rows += [(name, pid, r, s) for pid, s in zip(te, p)]
    if pick:
        picks.append((r, f, pick))
oof = pd.DataFrame(rows, columns=["model", "patient_id", "repeat", "score"])
avg = {n: average_oof(g[["patient_id", "repeat", "score"]]).reindex(pat.patient_id) for n, g in oof.groupby("model")}
S = pd.DataFrame(avg)
lab = y.reindex(pat.patient_id).to_numpy()
pd.DataFrame(picks, columns=["repeat", "fold", "chosen"]).to_csv(out / "primary_inner_choice.csv", index=False)

# ladder table
lad = []
for n in S:
    r = {"model": n, "rung": M[n][0] if n != "primary_strict" else "3/4 inner-selected"}
    for key, fn in (("auroc", auroc), ("auprc", auprc), ("sens90", sens_at_90)):
        r[key], r[key + "_lo"], r[key + "_hi"] = boot_ci(fn, lab, S[n].to_numpy())
    lad.append(r)
lad = pd.DataFrame(lad); lad.to_csv(out / "ladder.csv", index=False)

# paired comparisons (A - B)
pairs = [("r6_lr", "r3_lr"), ("r5_lr", "r3_lr"), ("r4_lr", "r3_lr"), ("r6_lr", "r4_lr"), ("primary_strict", "r3_lr"),
         ("primary_strict", "r4_lr"), ("r4f_lr", "r4_lr")]
if not a.quick:
    pairs += [("r6_hgb", "r3_hgb"), ("r5_hgb", "r3_hgb"), ("r4_hgb", "r3_hgb"), ("r6_enet", "r3_enet"), ("r6_hgb", "r3_lr")]
cmp = pd.DataFrame([{"A": A, "B": B, **paired_boot(auroc, lab, S[A].to_numpy(), S[B].to_numpy())} for A, B in pairs])
cmp.to_csv(out / "comparisons.csv", index=False)

# per-site AUROC (TSS) for the logistic rungs and the primary
site = pat.set_index("patient_id").tss.reindex(pat.patient_id).to_numpy()
ps = []
for n in ["r3_lr", "r4_lr", "r5_lr", "r6_lr", "primary_strict"]:
    d = per_group_auroc(pd.DataFrame({"site": site, "label": lab, "score": S[n].to_numpy()}), min_n=10)
    ps.append(d.assign(model=n))
ps = pd.concat(ps); ps.to_csv(out / "per_site_auroc.csv", index=False)

# implicit-TMB check: OOF scores vs total mutation count, and TMB-residualised AUROC
tm = tmb_all.reindex(pat.patient_id).to_numpy()
imp = [{"model": "TMB_log1p alone", "spearman_all": np.nan, "spearman_MSS": np.nan, "spearman_MSIH": np.nan,
        "auroc_raw": auroc(lab, tm), "auroc_resid": np.nan}]
for n in ["r3_lr", "r4_lr", "r4f_lr", "r5_lr", "primary_strict", "r3_hgb", "r4_hgb"]:
    if n not in S:
        continue
    s = S[n].to_numpy()
    b = np.polyfit(tm, s, 1); res_ = s - np.polyval(b, tm)
    row = {"model": n, "spearman_all": spearmanr(s, tm)[0], "spearman_MSS": spearmanr(s[lab == 0], tm[lab == 0])[0],
           "spearman_MSIH": spearmanr(s[lab == 1], tm[lab == 1])[0], "auroc_raw": auroc(lab, s), "auroc_resid": auroc(lab, res_)}
    row["resid_lo"], row["resid_hi"] = boot_ci(auroc, lab, res_)[1:]
    row["drop_diff_vs_raw"] = paired_boot(auroc, lab, s, res_)["diff"]
    imp.append(row)
pd.DataFrame(imp).to_csv(out / "implicit_tmb.csv", index=False)

# POLE case study (any non-silent POLE mutation; exonuclease domain NOT filtered: no domain coordinates in the data)
pm = muts[muts.gene == "POLE"]
pole_ids = set(pm.patient_id)
isp = pat.patient_id.isin(pole_ids).to_numpy()
cols = ["r3_lr", "r4_lr", "r6_lr"]
pole = pat.loc[isp, ["patient_id", "label", "tss"]].assign(
    TMB_log1p=tm[isp], mutated_residues=[";".join(sorted(pm[pm.patient_id == p].change.astype(str))) for p in pat.patient_id[isp]])
for c in cols:
    pole[c] = S[c].to_numpy()[isp]
pole.to_csv(out / "pole_case.csv", index=False)
pole_sum = {"n_pole_mutant": int(isp.sum()), "n_msih": int(lab[isp].sum()), "n_mss": int((lab[isp] == 0).sum()),
            "mss_pole_mean_score": {c: float(S[c].to_numpy()[isp & (lab == 0)].mean()) for c in cols},
            "mss_nonpole_mean_score": {c: float(S[c].to_numpy()[~isp & (lab == 0)].mean()) for c in cols},
            "mss_pole_median_log1p_tmb": float(np.median(tm[isp & (lab == 0)])) if (isp & (lab == 0)).any() else None,
            "mss_nonpole_median_log1p_tmb": float(np.median(tm[~isp & (lab == 0)]))}

# OOF file for late fusion: patient_id,label,<models>; same patient order as reports/phase3/oof_scores.csv
keep = [c for c in ["r3_lr", "r4_lr", "primary_strict", "r3_hgb", "r4_hgb", "r3_enet", "r4_enet"] if c in S]
o = S[keep].rename(columns=lambda c: "gen_" + c).copy()
o.insert(0, "label", lab); o.insert(0, "patient_id", pat.patient_id.to_numpy())
o.to_csv(out / "oof_scores_genomics.csv", index=False)

json.dump({"n_patients": len(pat), "n_msih": int(lab.sum()), "repeats": a.repeats, "pole": pole_sum,
           "n_expr_candidates": len(F[4]), "expr_genes_dropped_by_guard": sorted(set(c[:-5] for c in expr_cols) - set(genes))},
          open(out / "summary.json", "w"), indent=1)
pd.set_option("display.width", 200)
print(lad.round(3).to_string()); print(cmp.round(3).to_string()); print(pd.DataFrame(imp).round(3).to_string()); print(json.dumps(pole_sum, indent=1))
