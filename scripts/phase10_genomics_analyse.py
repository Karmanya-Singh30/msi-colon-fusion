"""Phase 10, step 2: all tables from saved OOF scores (phase5) + refit scores (step 1). See PROTOCOL.md for the declared rules."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from msi.analysis2.core import band, boot_repeat_metrics, clopper_pearson, stratum_summary, youden_threshold
from msi.eval.bootstrap import boot_ci, paired_boot
from msi.eval.metrics import auprc, auroc
from msi.genomics.analysis import EXO_DOMAIN, in_exo_domain, protein_pos
from msi.genomics.data import load_mutations, load_patients

out = Path("reports/phase10_genomics")
pat = load_patients()
ids = pat.patient_id.tolist()
y = pat.label.to_numpy()
assert len(y) == 423 and y.sum() == 63
AVG = pd.read_csv("reports/phase5_fusion/oof_scores_fusion.csv").set_index("patient_id").reindex(ids)
assert (AVG.label.to_numpy() == y).all()
L5 = pd.read_csv("reports/phase5_fusion/oof_long.csv")
RF = pd.read_csv(out / "refit_scores_long.csv")
TM = pd.read_csv(out / "patient_tmb_mech.csv", index_col=0).reindex(ids)
cnt = TM["count"].to_numpy()
fmt = lambda t: f"{t[0]:.3f} [{t[1]:.3f}, {t[2]:.3f}]"

# scores: averaged over repeats (AUROC/AUPRC) and per-repeat matrices (n x 3) for thresholded metrics
S, R, THR = {}, {}, {}
for m, g in RF.groupby("model"):
    R[m] = g.pivot(index="patient_id", columns="repeat", values="score").reindex(ids).to_numpy()
    S[m] = R[m].mean(1)
    THR[m] = g.pivot(index="patient_id", columns="repeat", values="inner_thr").reindex(ids).to_numpy()  # per patient/repeat inner-CV cut-off
fold_of = RF[RF.model == "tmb"].pivot(index="patient_id", columns="repeat", values="fold").reindex(ids).to_numpy()
for m, c in (("image", "abmil"), ("gen5", "gen"), ("fusion", "fuse_abmil_gen")):
    p = L5.pivot(index="patient_id", columns="repeat", values=c).reindex(ids)
    R[m], S[m] = p.to_numpy(), AVG[c].to_numpy()
    f5 = L5.pivot(index="patient_id", columns="repeat", values="fold").reindex(ids).to_numpy()
    assert (f5 == fold_of).all(), "folds differ from phase5"
assert abs(auroc(y, S["panel"]) - auroc(y, S["gen5"])) < 0.005, "refit panel does not reproduce the project's rung 3"
S["genomics"], R["genomics"] = S["panel"], R["panel"]


def crossfit_pred(Rm):
    """Predicted class per repeat with the cut-off from the OTHER folds' OOF scores of the same repeat (never the test fold)."""
    P = np.zeros_like(Rm, dtype=int)
    for r in range(Rm.shape[1]):
        for f in np.unique(fold_of[:, r]):
            te = fold_of[:, r] == f
            P[te, r] = Rm[te, r] >= youden_threshold(y[~te], Rm[~te, r])
    return P


PRED = {}  # model -> (preds n x R, threshold method)
for m in ("tmb", "panel", "tmb_panel"):
    PRED[m] = ((R[m] >= THR[m]).astype(int), "inner-CV (train fold only)")
    PRED[m + " [cross-fit check]"] = (crossfit_pred(R[m]), "cross-fit from other folds")
PRED["image"] = (crossfit_pred(R["image"]), "cross-fit from other folds (not nested)")
PRED["fusion"] = (crossfit_pred(R["fusion"]), "cross-fit from other folds (not nested)")
name = {"tmb": "TMB", "panel": "genomics (rung 3 panel)", "tmb_panel": "TMB + panel", "image": "image-only (ABMIL)", "fusion": "fusion (ABMIL + panel)"}

# ---- Analysis 1
rows = []
for m in ("tmb", "panel", "tmb_panel", "tmb_panel_free"):
    rows.append({"model": m, **{f"{k}{s}": v for k, f in (("auroc", auroc), ("auprc", auprc)) for s, v in zip(("", "_lo", "_hi"), boot_ci(f, y, S[m]))}})
pd.DataFrame(rows).to_csv(out / "a1_models.csv", index=False)
rows = []
for a, b, tier in (("tmb_panel", "tmb", "primary"), ("tmb_panel_free", "tmb", "primary"), ("panel", "tmb", "context"), ("tmb_panel", "panel", "context")):
    for k, f in (("auroc", auroc), ("auprc", auprc)):
        rows.append({"A": a, "B": b, "tier": tier, "metric": k, **paired_boot(f, y, S[a], S[b])})
pd.DataFrame(rows).to_csv(out / "a1_paired.csv", index=False)

# ---- Analysis 2
rows = []
for m in ("image", "genomics", "tmb", "fusion"):
    key = "panel" if m == "genomics" else m
    P, how = PRED[key]
    r = {"model": m if m != "genomics" else "genomics", "threshold": how}
    for k, f in (("auroc", auroc), ("auprc", auprc)):
        r[k], r[k + "_lo"], r[k + "_hi"] = boot_ci(f, y, S[key] if m != "genomics" else S["panel"])
    t = boot_repeat_metrics(y, P).set_index("metric")
    for k in t.index:
        r[k], r[k + "_lo"], r[k + "_hi"] = t.loc[k, ["value", "lo", "hi"]]
    rows.append(r)
tab2 = pd.DataFrame(rows)
tab2.insert(1, "always_MSS_accuracy", round((y == 0).mean(), 4)); tab2.insert(2, "auprc_chance", round(y.mean(), 4))
tab2.to_csv(out / "a2_metrics_table.csv", index=False)
extra = []
for m, (P, how) in PRED.items():
    t = boot_repeat_metrics(y, P, n_boot=500).set_index("metric").value
    extra.append({"model": m, "threshold": how, **t.to_dict()})
pd.DataFrame(extra).to_csv(out / "a2_thresholds_all_variants.csv", index=False)
CALL = {m: (PRED[m][0].sum(1) >= 2) for m in PRED}  # called MSI-H in >= 2 of 3 repeats

# ---- Analysis 3: strata
bA = band(cnt).to_numpy()
q = pd.qcut(cnt, 4, labels=["Q1", "Q2", "Q3", "Q4"], duplicates="drop")
rows = []
for scheme, lab in (("A_abs", bA), ("B_quartile", np.asarray(q))):
    for s in pd.unique(lab):
        i = lab == s
        d = stratum_summary(y[i], {"tmb": S["tmb"][i], "panel": S["panel"][i]})
        d.update({"scheme": scheme, "stratum": s, "count_min": int(cnt[i].min()), "count_max": int(cnt[i].max())})
        if not np.isnan(d["auroc_tmb"]):
            pb = paired_boot(auroc, y[i], S["panel"][i], S["tmb"][i])
            d.update({"diff_panel_minus_tmb": pb["diff"], "diff_lo": pb["lo"], "diff_hi": pb["hi"]})
        rows.append(d)
pd.DataFrame(rows).to_csv(out / "a3_strata.csv", index=False)

# ---- Analysis 4: hard cases
muts = load_mutations()
pg = muts[muts.gene.isin(["POLE", "POLD1"])].assign(p=lambda d: [protein_pos(a, b) for a, b in zip(d.pos, d.change)])
pg["exo"] = [g == "POLE" and in_exo_domain(p) for g, p in zip(pg.gene, pg.p)]
has_pol = pd.Series(ids).isin(pg.patient_id).to_numpy()
has_exo = pd.Series(ids).isin(pg[pg.exo].patient_id).to_numpy()
sets = {"a_MSS_POLE_or_POLD1": (y == 0) & has_pol, "b_MSS_POLE_exo_domain": (y == 0) & has_exo, "c_MSS_hypermutated_count>=600": (y == 0) & (cnt >= 600),
        "d_MSIH_TMB_low_count<150": (y == 1) & (cnt < 150), "ref_MSS_other": (y == 0) & ~has_pol & (cnt < 600), "ref_MSIH_all": y == 1}
mk = {"genomics": "panel", "tmb": "tmb", "image": "image", "fusion": "fusion"}
pct = {k: rankdata(S[v]) / len(y) for k, v in mk.items()}
rows = []
for sname, i in sets.items():
    d = {"set": sname, "n": int(i.sum()), "median_count": float(np.median(cnt[i])) if i.any() else np.nan}
    for k, v in mk.items():
        d[f"{k}_median_pct_rank"] = float(np.median(pct[k][i])) if i.any() else np.nan
        d[f"{k}_called_MSIH"] = int(CALL[v if v != "panel" else "panel"][i].sum())
    rows.append(d)
pd.DataFrame(rows).to_csv(out / "a4_hard_cases.csv", index=False)
det = pd.DataFrame({"patient_id": ids, "label": y, "count": cnt, "POLE_POLD1": has_pol, "POLE_exo": has_exo, **{f"{k}_pct": pct[k] for k in mk},
                    **{f"{k}_called": CALL[v] for k, v in mk.items()}})
det[(sets["a_MSS_POLE_or_POLD1"] | sets["c_MSS_hypermutated_count>=600"] | sets["d_MSIH_TMB_low_count<150"])].assign(
    set=lambda d: np.select([sets["b_MSS_POLE_exo_domain"][d.index], sets["c_MSS_hypermutated_count>=600"][d.index], sets["a_MSS_POLE_or_POLD1"][d.index]], ["b", "c", "a"], "d")
).to_csv(out / "a4_hard_case_patients.csv", index=False)

# ---- Analysis 5: subgroups on saved OOF scores
rows = []
i = bA == "ambiguous"
sc = {"image": S["image"], "genomics": S["panel"], "fusion": S["fusion"], "tmb": S["tmb"]}
row = {"subgroup": "ambiguous 150-599", "n": int(i.sum()), "n_pos": int(y[i].sum())}
if y[i].sum() >= 10 and (~y[i].astype(bool)).sum() >= 10:
    for k, s in sc.items():
        for kk, f in (("auroc", auroc), ("auprc", auprc)):
            row[f"{kk}_{k}"], row[f"{kk}_{k}_lo"], row[f"{kk}_{k}_hi"] = boot_ci(f, y[i], s[i])
    pr = []
    for a, b in (("fusion", "genomics"), ("genomics", "image"), ("fusion", "image"), ("fusion", "tmb")):
        pr.append({"subgroup": "ambiguous 150-599", "A": a, "B": b, **paired_boot(auroc, y[i], sc[a][i], sc[b][i])})
    pd.DataFrame(pr).to_csv(out / "a5_ambiguous_paired.csv", index=False)
rows.append(row)
pd.DataFrame(rows).to_csv(out / "a5_ambiguous_band.csv", index=False)
j = (bA == "low") & (y == 1)
rows = []
for k, v in {"image": "image", "genomics": "panel", "fusion": "fusion", "tmb": "tmb"}.items():
    det_n = int(CALL[v][j].sum()); lo, hi = clopper_pearson(det_n, int(j.sum()))
    rows.append({"subgroup": "TMB-low MSI-H (count<150)", "model": k, "n": int(j.sum()), "called_MSIH_majority": det_n, "ci_lo": lo, "ci_hi": hi,
                 "mean_repeat_sensitivity": float(PRED[v][0][j].mean()), "median_pct_rank": float(np.median(rankdata(S[v])[j] / len(y)))})
pd.DataFrame(rows).to_csv(out / "a5_tmb_low_msih.csv", index=False)
# false-positive side in the same low band is trivially few; report MSS counts per band for context
pd.crosstab(bA, y).to_csv(out / "band_counts.csv")

# ---- Analysis 7: mechanism (separate, label-adjacent)
rows = []
for m in ("tmb", "mech", "mech_tmb", "mech_tmb_panel", "tmb_panel"):
    rows.append({"model": m, **{f"{k}{s}": v for k, f in (("auroc", auroc), ("auprc", auprc)) for s, v in zip(("", "_lo", "_hi"), boot_ci(f, y, S[m]))}})
pd.DataFrame(rows).to_csv(out / "a7_mech_models.csv", index=False)
rows = []
for a, b in (("mech", "tmb"), ("mech_tmb", "tmb"), ("mech_tmb_panel", "mech_tmb"), ("mech_tmb_panel", "tmb")):
    for k, f in (("auroc", auroc), ("auprc", auprc)):
        rows.append({"A": a, "B": b, "metric": k, **paired_boot(f, y, S[a], S[b])})
pd.DataFrame(rows).to_csv(out / "a7_mech_paired.csv", index=False)
mf = [c for c in TM.columns if c not in ("TMB_log1p", "count")]
rows = [{"feature": c, "auroc_univariate_raw": auroc(y[TM[c].notna()], TM[c].dropna()), "median_MSS": TM[c][y == 0].median(), "median_MSIH": TM[c][y == 1].median()} for c in mf]
pd.DataFrame(rows).to_csv(out / "a7_mech_univariate.csv", index=False)
json.dump({"n": len(y), "n_pos": int(y.sum()), "refit_panel_auroc": auroc(y, S["panel"]), "phase5_gen_auroc": auroc(y, S["gen5"])}, open(out / "a_meta.json", "w"))
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 50)
for f in sorted(out.glob("a[1-7]*.csv")) + [out / "band_counts.csv"]:
    print("\n==", f.name); print(pd.read_csv(f).round(3).to_string())
