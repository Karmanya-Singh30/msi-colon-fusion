"""Phase 3 audit fixes. Same folds as run_genomics_ladder.py (repeated_cv(pat,5,3,0,site='tss')), in-fold selection.
Re-fits the ladder models (to get OOF scores for every family) plus proxy ablations. Writes ONLY reports/phase4b/*."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.stats import spearmanr
from sklearn.base import clone

from msi.eval.bootstrap import boot_ci, paired_boot
from msi.eval.leakage import assert_no_patient_overlap, forbidden_features
from msi.eval.metrics import auprc, auroc
from msi.eval.splits import average_oof, repeated_cv
from msi.genomics.analysis import (EXO_DOMAIN, MMR_ADJACENT, MSI_PRONE, holm, in_exo_domain, protein_pos, r3_without,
                                   r4_strict_consistent, site_table)
from msi.genomics.data import clean_expression_genes, design, load_patients
from msi.genomics.models import InnerSelect, make
from msi.genomics.panel import rung_features

ap = argparse.ArgumentParser()
ap.add_argument("--out", default="reports/phase4b")
ap.add_argument("--jobs", type=int, default=12)
a = ap.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
assert Path(a.out).name != "phase4"  # never overwrite the primary results

pat = load_patients(); X, muts = design(pat)
genes = clean_expression_genes(X[[c for c in X.columns if c.endswith("_expr")]])
F = rung_features(genes)
y = pat.set_index("patient_id").label
split = repeated_cv(pat, folds=5, repeats=3, seed=0, site="tss"); assert_no_patient_overlap(split, expected_patients=pat.patient_id)

F4c = r4_strict_consistent(genes)
F3a, F3c = r3_without(MSI_PRONE), r3_without(["POLE", "POLD1"])
for n, f in (("rung3_no_msi_prone", F3a), ("rung3_no_pole_pold1", F3c), ("rung4_strict_consistent", F4c)):
    (out / f"features_{n}.txt").write_text("\n".join(f) + "\n"); assert not forbidden_features(f), n
(out / "msi_prone_genes.txt").write_text("\n".join(MSI_PRONE) + "\n")
(out / "mmr_adjacent_genes.txt").write_text("\n".join(MMR_ADJACENT) + "\n")
print("rung3 -MSI-prone:", len(F3a), "rung3 -POLE/POLD1:", len(F3c), "rung4 orig:", len(F[4]), "strict-consistent:", len(F4c))

M = {}
for k in (3, 4, 5, 6):
    M[f"r{k}_lr"] = make(F[k], "lr", *(("var", 500) if k == 4 else ()))
    M[f"r{k}_enet"] = make(F[k], "enet", *(("var", 500) if k == 4 else ()))
    M[f"r{k}_hgb"] = make(F[k], "hgb", *(("var", 500) if k == 4 else ()))
M["r4f_lr"] = make(F[4], "lr", "f", 200)
M["primary_strict"] = InnerSelect({"r3_lr": M["r3_lr"], "r4_lr": M["r4_lr"]})
M |= {"r3_noMSIprone_lr": make(F3a, "lr"), "r3_noMSIprone_hgb": make(F3a, "hgb"), "r3_noPOLE_lr": make(F3c, "lr"),
      "r3_noPOLE_hgb": make(F3c, "hgb"), "r4sc_lr": make(F4c, "lr", "var", 500), "r4sc_f_lr": make(F4c, "lr", "f", 200)}


def job(name, r, f, tr, te):
    m = clone(M[name]).fit(X.loc[tr], y.loc[tr].to_numpy())
    return name, r, list(te), m.predict_proba(X.loc[te])[:, 1]


jobs = [(n, r, f, d.loc[d.role == "train", "patient_id"].tolist(), d.loc[d.role == "test", "patient_id"].tolist())
        for (r, f), d in split.groupby(["repeat", "fold"]) for n in M]
res = Parallel(n_jobs=a.jobs, verbose=2)(delayed(job)(*j) for j in jobs)
oof = pd.DataFrame([(n, p, r, s) for n, r, te, ps in res for p, s in zip(te, ps)], columns=["model", "patient_id", "repeat", "score"])
S = pd.DataFrame({n: average_oof(g[["patient_id", "repeat", "score"]]).reindex(pat.patient_id) for n, g in oof.groupby("model")})
lab = y.reindex(pat.patient_id).to_numpy()
tm = X["TMB_log1p"].reindex(pat.patient_id).to_numpy()
S.assign(label=lab).to_csv(out / "oof_all.csv")

ci = lambda fn, s: boot_ci(fn, lab, s)
lad = pd.DataFrame([{"model": n, **dict(zip(("auroc", "lo", "hi"), ci(auroc, S[n].to_numpy())))} for n in S]); lad.to_csv(out / "ladder_all.csv", index=False)
old = pd.read_csv("reports/phase4/ladder.csv").set_index("model").auroc
chk = {n: float(abs(old[n] - lad.set_index("model").auroc[n])) for n in old.index if n in S}
print("max |AUROC phase4 - rerun| over shared models:", max(chk.values()))

pb = lambda A, B, **kw: paired_boot(auroc, lab, S[A].to_numpy(), S[B].to_numpy(), **kw)
# ---- 1. rung 6 vs rung 3 / primary_strict: confirmatory family of m comparisons
fam = [("r6_lr", "r3_lr"), ("r6_enet", "r3_enet"), ("r6_hgb", "r3_hgb"),
       ("r6_lr", "primary_strict"), ("r6_enet", "primary_strict"), ("r6_hgb", "primary_strict")]
m = len(fam); rows = []
for A, B in fam:
    u, b = pb(A, B), pb(A, B, alpha=0.05 / m)
    rows.append({"A": A, "B": B, "diff": u["diff"], "lo_unadj": u["lo"], "hi_unadj": u["hi"], "lo_bonf": b["lo"], "hi_bonf": b["hi"],
                 "p_le_0": u["p_le_0"], "plan_family": "primary (logistic)" if A == "r6_lr" and B == "r3_lr" else "informational"})
fam_df = pd.DataFrame(rows); fam_df["p_holm"] = holm(np.maximum(fam_df.p_le_0, 1 / 2000)); fam_df["m"] = m
fam_df["pass_unadj"] = fam_df.lo_unadj > 0; fam_df["pass_adj"] = fam_df.lo_bonf > 0
fam_df.to_csv(out / "rung6_vs_rung3.csv", index=False)

# ---- 2. proxy sensitivity (each vs its original)
abl = [("r3_noMSIprone_lr", "r3_lr"), ("r3_noMSIprone_hgb", "r3_hgb"), ("r4sc_lr", "r4_lr"), ("r4sc_f_lr", "r4f_lr"),
       ("r3_noPOLE_lr", "r3_lr"), ("r3_noPOLE_hgb", "r3_hgb")]
ar = []
for A, B in abl:
    la, lb = ci(auroc, S[A].to_numpy()), ci(auroc, S[B].to_numpy())
    ar.append({"variant": A, "baseline": B, "auroc": la[0], "lo": la[1], "hi": la[2], "auprc": auprc(lab, S[A].to_numpy()),
               "baseline_auroc": lb[0], "baseline_lo": lb[1], "baseline_hi": lb[2], **{"paired_" + k: v for k, v in pb(A, B).items()}})
pd.DataFrame(ar).to_csv(out / "proxy_sensitivity.csv", index=False)

# ---- 3. POLE case (descriptive). Variant position: proteinPosStart else first integer in protein change.
pm = muts[muts.gene == "POLE"].copy()
pm["res"] = [protein_pos(p, c) for p, c in zip(pm.pos, pm.change)]
pm["in_exo"] = pm.res.map(in_exo_domain)
pid = pat.set_index("patient_id")
per = pm.groupby("patient_id").agg(variants=("change", lambda s: ";".join(map(str, s))), positions=("res", lambda s: ";".join(map(str, s))),
                                  any_in_exo=("in_exo", "any"))
per = per[per.index.isin(pat.patient_id)].join(pid[["label", "tss"]]);  # mutation table has patients outside the 423 cohort
per["TMB_log1p"] = X["TMB_log1p"].reindex(per.index)
for c in ("r3_lr", "r3_noPOLE_lr", "r4_lr", "r4sc_lr"):
    per[c] = S[c].reindex(per.index)
per.to_csv(out / "pole_case.csv")
mss_other = ~pat.patient_id.isin(per.index).to_numpy() & (lab == 0)
tab = {}
for nm, mask in (("in_domain", per.any_in_exo), ("out_of_domain", ~per.any_in_exo)):
    d = per[mask]
    tab[nm] = {"n": int(len(d)), "n_msih": int((d.label == 1).sum()), "n_mss": int((d.label == 0).sum()), "n_unparsed_pos": int(sum(p is None for p in pm[pm.patient_id.isin(d.index)].res)),
               "mss_median_log1p_tmb": float(d[d.label == 0].TMB_log1p.median()) if (d.label == 0).any() else None,
               "mss_mean_r3": float(d[d.label == 0].r3_lr.mean()) if (d.label == 0).any() else None,
               "mss_mean_r3_noPOLE": float(d[d.label == 0].r3_noPOLE_lr.mean()) if (d.label == 0).any() else None,
               "mss_mean_r4sc": float(d[d.label == 0].r4sc_lr.mean()) if (d.label == 0).any() else None,
               "msih_mean_r3": float(d[d.label == 1].r3_lr.mean()) if (d.label == 1).any() else None,
               "msih_mean_r3_noPOLE": float(d[d.label == 1].r3_noPOLE_lr.mean()) if (d.label == 1).any() else None}
tab["other_mss_no_pole"] = {"n": int(mss_other.sum()), "mean_r3": float(S.r3_lr.to_numpy()[mss_other].mean()),
                            "mean_r3_noPOLE": float(S.r3_noPOLE_lr.to_numpy()[mss_other].mean()), "mean_r4sc": float(S.r4sc_lr.to_numpy()[mss_other].mean()),
                            "median_log1p_tmb": float(np.median(tm[mss_other]))}
tab["rule"] = f"patient 'in domain' if any non-silent POLE variant has residue in {EXO_DOMAIN[0]}-{EXO_DOMAIN[1]}; residue = proteinPosStart, else first integer in proteinChange"
tab["n_patients_pole_mutant"] = int(len(per))

# ---- 4. implicit TMB (upper bound on adjustment); recomputed incl. new variants
imp = [{"model": "TMB_log1p alone", "auroc_raw": auroc(lab, tm)}]
for n in ["r3_lr", "r3_noMSIprone_lr", "r3_noPOLE_lr", "r4_lr", "r4sc_lr", "r4f_lr", "r4sc_f_lr", "r5_lr", "primary_strict", "r3_hgb", "r4_hgb"]:
    s = S[n].to_numpy(); res_ = s - np.polyval(np.polyfit(tm, s, 1), tm)
    imp.append({"model": n, "spearman_all": spearmanr(s, tm)[0], "spearman_MSS": spearmanr(s[lab == 0], tm[lab == 0])[0],
                "spearman_MSIH": spearmanr(s[lab == 1], tm[lab == 1])[0], "auroc_raw": auroc(lab, s), "auroc_resid_on_TMB": auroc(lab, res_),
                "resid_lo": boot_ci(auroc, lab, res_)[1], "resid_hi": boot_ci(auroc, lab, res_)[2]})
pd.DataFrame(imp).to_csv(out / "implicit_tmb.csv", index=False)

# ---- 5. per-site with min-positives flag (3), summaries exclude flagged sites
site = pid.tss.reindex(pat.patient_id).to_numpy(); pst, summ = [], {}
for n in ["r3_lr", "r4_lr", "r5_lr", "r6_lr", "primary_strict", "r3_noMSIprone_lr", "r4sc_lr"]:
    t, s = site_table(site, lab, S[n].to_numpy(), min_pos=3, min_n=10); pst.append(t.assign(model=n)); summ[n] = s
pd.concat(pst).to_csv(out / "per_site_auroc.csv", index=False)

json.dump({"folds": "repeated_cv(pat,5,3,0,site='tss')", "max_abs_auroc_diff_vs_phase4": max(chk.values()), "comparisons_in_family": m,
           "pole": tab, "per_site_summary": summ, "n_features": {"r3_noMSIprone": len(F3a), "r3_noPOLE": len(F3c), "r4": len(F[4]), "r4_strict_consistent": len(F4c)}},
          open(out / "summary.json", "w"), indent=1, default=float)
pd.set_option("display.width", 220)
for t in (lad, fam_df, pd.DataFrame(ar), pd.DataFrame(imp)):
    print(t.round(3).to_string())
print(json.dumps(tab, indent=1, default=float)); print(json.dumps(summ, indent=1, default=float))
