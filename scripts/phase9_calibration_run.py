"""Phase 9: calibration, decision curves, Mondrian conformal on existing OOF scores. Run: PYTHONPATH=src python scripts/phase9_calibration_run.py"""
import json
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from msi.calibration import brier, cv_splits, ece, mondrian_sets, net_benefit, recalibrate_oof, reliability
from msi.eval.metrics import sens_at_90

ROOT = pathlib.Path(__file__).resolve().parents[1]
SRC, OUT = ROOT / "reports/phase5_fusion", ROOT / "reports/phase9_calibration"
MODELS = {"gen": "Strict genomics (rung 3)", "abmil": "Image-only ABMIL", "fuse_abmil_gen": "Fusion (ABMIL+genomics)"}
B, ALPHA = 1000, 0.10
rng = np.random.default_rng(0)

long = pd.read_csv(SRC / "oof_long.csv")
lab = pd.read_csv(SRC / "oof_scores_fusion.csv").set_index("patient_id").label
ids = lab.index.to_numpy()
y = lab.to_numpy()
assert set(long.patient_id) == set(ids) and len(long) == 3 * len(ids)
long = long.reset_index(drop=True)
pos = {p: i for i, p in enumerate(ids)}
long["i"] = long.patient_id.map(pos)

def wide(col, series=None):  # (patient, repeat) matrix
    s = long[col] if series is None else series
    return s.groupby([long.i, long.repeat]).first().unstack().sort_index().to_numpy()

boots = [rng.integers(0, len(y), len(y)) for _ in range(B)]
boots = [b for b in boots if 0 < y[b].sum() < len(y)]

def ci(f):
    v = [f(b) for b in boots]
    return np.percentile(v, [2.5, 97.5])

# ---- 1. calibration ------------------------------------------------------------------------------
rows, scores = [], {}
for m, name in MODELS.items():
    for var in ["raw", "platt", "isotonic"]:
        s = long[m] if var == "raw" else recalibrate_oof(long, m, lab, var)
        p = wide(m, s).mean(1)  # patient-level: mean over the 3 repeats
        scores[(m, var)] = p
        for metric, f in [("brier", brier), ("ece_width10", ece), ("ece_mass10", lambda a, b: ece(a, b, mode="mass"))]:
            lo, hi = ci(lambda b: f(y[b], p[b]))
            rows.append(dict(model=m, variant=var, metric=metric, value=f(y, p), lo=lo, hi=hi))
        rows.append(dict(model=m, variant=var, metric="mean_pred", value=p.mean(), lo=np.nan, hi=np.nan))
cal = pd.DataFrame(rows)
cal.to_csv(OUT / "calibration_metrics.csv", index=False)
print("prevalence", y.mean()); print(cal.pivot_table(index=["model", "variant"], columns="metric", values="value").round(3))

fig, ax = plt.subplots(1, 3, figsize=(13, 4.2))
for a, (m, name) in zip(ax, MODELS.items()):
    a.plot([0, 1], [0, 1], "k:", lw=1)
    for var, c in [("raw", "C3"), ("platt", "C0"), ("isotonic", "C2")]:
        r = np.array(reliability(y, scores[(m, var)], 8, "mass"))
        a.plot(r[:, 0], r[:, 1], "o-", c=c, ms=4, label=var)
    a.set(title=name, xlabel="mean predicted (8 equal-count bins)", ylabel="observed MSI-H rate", xlim=(0, 1), ylim=(0, 1))
    a.legend(fontsize=8)
fig.suptitle("Reliability, patient-level OOF scores (n=423, 63 MSI-H); recalibration fitted on other folds only")
fig.tight_layout(); fig.savefig(OUT / "reliability.png", dpi=130); plt.close(fig)

# ---- 2. decision curve (exploratory) -------------------------------------------------------------
pts = np.round(np.arange(0.02, 0.61, 0.02), 2)
dca = []
for m in MODELS:
    for var in ["raw", "platt"]:
        for t in pts:
            dca.append(dict(model=m, variant=var, pt=t, nb=net_benefit(y, scores[(m, var)], t)))
for t in pts:
    dca.append(dict(model="treat_all", variant="", pt=t, nb=y.mean() - (1 - y.mean()) * t / (1 - t)))
    dca.append(dict(model="treat_none", variant="", pt=t, nb=0.0))
dca = pd.DataFrame(dca); dca.to_csv(OUT / "decision_curve.csv", index=False)
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
for a, var in zip(ax, ["raw", "platt"]):
    for m, name in MODELS.items():
        d = dca[(dca.model == m) & (dca.variant == var)]; a.plot(d.pt, d.nb, label=name)
    for k, ls in [("treat_all", "--"), ("treat_none", ":")]:
        d = dca[dca.model == k]; a.plot(d.pt, d.nb, "k", ls=ls, label=k.replace("_", " "))
    a.set(title=f"{var} scores", xlabel="threshold probability", ylim=(-0.05, 0.17)); a.legend(fontsize=8)
ax[0].set_ylabel("net benefit")
fig.suptitle("EXPLORATORY decision curves, no clinical claim (no costs, no external data, no CIs)")
fig.tight_layout(); fig.savefig(OUT / "decision_curve.png", dpi=130); plt.close(fig)

# ---- 3. Mondrian split conformal -----------------------------------------------------------------
def conformal(m):
    S = np.zeros((len(ids), 3, 2), bool)  # patient, repeat, class-in-set
    for r, k, c, te in cv_splits(long):
        ycal = lab.loc[long.loc[c, "patient_id"]].to_numpy()
        S[long.loc[te, "i"].to_numpy(), r] = mondrian_sets(long.loc[c, m].to_numpy(), ycal, long.loc[te, m].to_numpy(), ALPHA)
    return S

def summ(S, idx):
    yy = y[idx]; s = S[idx]
    n_in = s.sum(2)
    out = {"cov_class0": s[yy == 0, :, 0].mean(), "cov_class1": s[yy == 1, :, 1].mean(),
           "frac_singleton": (n_in == 1).mean(), "frac_both": (n_in == 2).mean(), "frac_empty": (n_in == 0).mean()}
    for c in (0, 1):
        out[f"frac_both_class{c}"] = (n_in[yy == c] == 2).mean()
    return out

def sub_sens(S, sc, idx, rnd=None):
    """Mean over repeats of sens@90%spec of the raw score within the singleton subset (threshold set on the subset)."""
    v = []
    for r in range(3):
        sel = (S[idx, r].sum(1) == 1)
        if rnd is not None: sel = rnd.permutation(sel)
        yy = y[idx][sel]
        if yy.sum() >= 1 and (1 - yy).sum() >= 10: v.append(sens_at_90(yy, sc[idx][sel, r]))
    return np.mean(v) if v else np.nan

def set_sens_spec(S, idx):
    s = S[idx]; yy = y[idx]; sing = s.sum(2) == 1
    pred1 = s[:, :, 1] & sing
    tp = (pred1 & (yy[:, None] == 1)).sum(); p1 = (sing & (yy[:, None] == 1)).sum()
    tn = (sing & ~s[:, :, 1] & (yy[:, None] == 0)).sum(); n0 = (sing & (yy[:, None] == 0)).sum()
    return tp / max(p1, 1), tn / max(n0, 1)

allidx = np.arange(len(y)); crow = []; fold_pos = []
for m, name in MODELS.items():
    S = conformal(m); sc = wide(m)
    pt = summ(S, allidx); frac = pt["frac_singleton"]
    pt["sens90_singleton"] = sub_sens(S, sc, allidx)
    pt["set_sens_singleton"], pt["set_spec_singleton"] = set_sens_spec(S, allidx)
    rr = np.random.default_rng(1)
    pt["sens90_random_same_size"] = np.nanmean([sub_sens(S, sc, allidx, rr) for _ in range(100)])
    pt["sens90_all_patients"] = np.mean([sens_at_90(y, sc[:, r]) for r in range(3)])
    bs = [dict(**summ(S, b), s90=sub_sens(S, sc, b)) for b in boots[:500]]
    for k in ["cov_class0", "cov_class1", "frac_singleton", "frac_both", "frac_empty", "s90"]:
        a = np.nanpercentile([d[k] for d in bs], [2.5, 97.5]); pt[k + "_lo"], pt[k + "_hi"] = a
    pt["model"] = m; crow.append(pt)
    # per outer test fold coverage of class 1 (few positives per fold)
    for r, k, c, te in cv_splits(long):
        ii = long.loc[te, "i"].to_numpy(); yy = y[ii]
        fold_pos.append(dict(model=m, repeat=r, fold=k, n_pos=int(yy.sum()), cov1=S[ii, r, 1][yy == 1].mean(), cov0=S[ii, r, 0][yy == 0].mean()))
conf = pd.DataFrame(crow).set_index("model"); conf.T.to_csv(OUT / "conformal_summary.csv")
fp = pd.DataFrame(fold_pos); fp.to_csv(OUT / "conformal_per_fold.csv", index=False)
print(conf[["cov_class0", "cov_class1", "frac_singleton", "frac_both", "frac_empty", "sens90_singleton", "sens90_random_same_size", "sens90_all_patients", "set_sens_singleton", "set_spec_singleton"]].round(3).to_string())
print(fp.groupby("model").agg(n_pos_min=("n_pos", "min"), n_pos_max=("n_pos", "max"), cov1_min=("cov1", "min"), cov1_sd=("cov1", "std")).round(3))

fig, ax = plt.subplots(1, 2, figsize=(10, 4))
x = np.arange(3); w = .38
for j, c in enumerate(["cov_class0", "cov_class1"]):
    ax[0].bar(x + (j - .5) * w, conf[c], w, yerr=[conf[c] - conf[c + "_lo"], conf[c + "_hi"] - conf[c]], label=f"class {j}", capsize=3)
ax[0].axhline(1 - ALPHA, c="k", ls="--"); ax[0].set(ylim=(.75, 1.02), title="empirical class-conditional coverage (target 0.90)")
ax[0].set_xticks(x, ["genomics", "ABMIL", "fusion"]); ax[0].legend()
bt = np.zeros(3)
for k, (c, col) in enumerate([("frac_singleton", "C2"), ("frac_both", "C1"), ("frac_empty", "C3")]):
    ax[1].bar(x, conf[c], .5, bottom=bt, color=col, label=c.replace("frac_", "")); bt += conf[c].to_numpy()
ax[1].set_xticks(x, ["genomics", "ABMIL", "fusion"]); ax[1].set(title="prediction-set sizes"); ax[1].legend()
fig.tight_layout(); fig.savefig(OUT / "conformal.png", dpi=130); plt.close(fig)

json.dump(dict(n=len(y), n_pos=int(y.sum()), alpha=ALPHA, n_boot=len(boots), conformal=conf.round(4).to_dict("index")), open(OUT / "summary.json", "w"), indent=1, default=float)
