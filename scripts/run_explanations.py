"""Phase 6 explanations for the pre-registered ABMIL (exploratory). Per outer fold of the SAME repeated_cv folds as Phase 5,
train ABMIL on the outer-train patients and explain only the held-out patients. See reports/phase6_explain/README.md."""
import argparse
import io
import json
import re
import zipfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
from PIL import Image
from scipy.stats import rankdata, spearmanr

from msi.data.bags import build_bag
from msi.eval.bootstrap import _draws, boot_ci, paired_boot
from msi.eval.leakage import assert_no_patient_overlap
from msi.eval.metrics import auroc
from msi.eval.splits import average_oof, repeated_cv
from msi.explain.core import (METHODS, attributions, delete_forward, forward, mean_spearman, random_idx, randomise,
                              standardise, topk_idx, train_abmil)
from msi.genomics.data import clean_expression_genes, design, load_patients
from msi.genomics.models import make
from msi.genomics.panel import rung_features

ap = argparse.ArgumentParser()
ap.add_argument("--res", default="D:/Data/msi-colon/features/resnet50_a1_in1k")
ap.add_argument("--zips", default="D:/Data/msi-colon/raw")
ap.add_argument("--n", type=int, default=24)
ap.add_argument("--out", default="reports/phase6_explain")
a = ap.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
KS, SEEDS, R = (2, 4, 8), 5, 3

pat = load_patients()
ids = pat.patient_id.tolist(); idx = {p: i for i, p in enumerate(ids)}; y = pat.label.to_numpy(); ys = pat.set_index("patient_id").label
npz = {p: np.load(f"{a.res}/{p}.npz") for p in ids}
bidx = {p: build_bag(np.arange(len(npz[p]["names"]))[:, None].astype("f4"), a.n, 0)[0][:, 0].astype(int) for p in ids}  # same rng as the bag
X = np.stack([npz[p]["features"].astype("f4")[bidx[p]] for p in ids])
P = len(ids)

split = repeated_cv(pat, folds=5, repeats=R, seed=0, site="tss")
assert_no_patient_overlap(split, expected_patients=pat.patient_id)

# ---------- per-fold training, attention/attributions, deletion, randomisation ----------
prob = {"base": np.full((R, P), np.nan)}
for mth in METHODS:
    for k in KS:
        prob[f"{mth}_k{k}"] = np.full((R, P), np.nan)
for s in range(SEEDS):
    for k in KS:
        prob[f"rand{s}_k{k}"] = np.full((R, P), np.nan)
att_all, ig_all = np.full((R, P, a.n), np.nan), np.full((R, P, a.n), np.nan)
rho = {(lv, m): [] for lv in (1, 2, 3, 4) for m in ("att", "ig", "grad")}
for (r, f), d in split.groupby(["repeat", "fold"]):
    tr, te = d.loc[d.role == "train", "patient_id"].tolist(), d.loc[d.role == "test", "patient_id"].tolist()
    itr, ite = [idx[p] for p in tr], [idx[p] for p in te]
    model, mu, sd = train_abmil(X[itr], y[itr], seed=1000 * r + f)  # same seed as the Phase 5 refit
    Z = standardise(X[ite], mu, sd)  # held-out bags only from here on
    pb, _ = forward(model, Z)
    prob["base"][r, ite] = pb
    A = attributions(model, Z)
    att_all[r, ite], ig_all[r, ite] = A["att"], A["ig_raw"]
    for k in KS:
        for mth in METHODS:
            prob[f"{mth}_k{k}"][r, ite] = delete_forward(model, Z, topk_idx(A[mth], k))
        for s in range(SEEDS):
            rng = np.random.default_rng([s, r, f, k])
            prob[f"rand{s}_k{k}"][r, ite] = delete_forward(model, Z, random_idx(len(ite), a.n, k, rng))
    for lv in (1, 2, 3, 4):
        B = attributions(randomise(model, lv), Z)
        rho[(lv, "att")].append(mean_spearman(A["att"], B["att"]))
        rho[(lv, "ig")].append(mean_spearman(A["ig_raw"], B["ig_raw"]))
        rho[(lv, "grad")].append(mean_spearman(A["grad_pos"], B["grad_pos"]))
    print(r, f, "done", flush=True)
assert all(np.isfinite(v).all() for v in prob.values())
S = {k: v.mean(0) for k, v in prob.items()}  # per-patient score averaged over the 3 repeats (primary-endpoint aggregation)
oof = S["base"]

# reproduction check against the Phase 5 ABMIL OOF
ref = pd.read_csv("reports/phase5_fusion/oof_scores_fusion.csv", index_col=0).reindex(ids)
repro = dict(auroc_here=auroc(y, oof), auroc_phase5=auroc(y, ref.abmil.to_numpy()), spearman=float(spearmanr(oof, ref.abmil)[0]),
             max_abs_diff=float(np.abs(oof - ref.abmil.to_numpy()).max()))
print("repro", repro)

# ---------- faithfulness ----------
base_auc = auroc(y, S["base"])
rows = []
draws = list(_draws(y, 2000, 0))
for k in KS:
    rand_full = [auroc(y, S[f"rand{s}_k{k}"]) for s in range(SEEDS)]
    rand_b = np.array([[auroc(y[i], S[f"rand{s}_k{k}"][i]) for s in range(SEEDS)] for i in draws]).mean(1)
    for mth in METHODS:
        top_b = np.array([auroc(y[i], S[f"{mth}_k{k}"][i]) for i in draws])
        d = rand_b - top_b
        lo, hi = np.percentile(d, [2.5, 97.5])
        top_auc, rand_auc = auroc(y, S[f"{mth}_k{k}"]), float(np.mean(rand_full))
        rows.append(dict(method=mth, k=k, auroc_base=base_auc, auroc_topk_deleted=top_auc, auroc_random_deleted_mean5=rand_auc,
                         random_auroc_sd_over_seeds=float(np.std(rand_full, ddof=1)), drop_topk=base_auc - top_auc,
                         drop_random=base_auc - rand_auc, rand_minus_top=rand_auc - top_auc, lo=float(lo), hi=float(hi), lo_gt_0=bool(lo > 0)))
fa = pd.DataFrame(rows); fa.to_csv(out / "faithfulness.csv", index=False)
att = fa[fa.method == "att"]
verdict = "PASS" if att.lo_gt_0.all() else "FAIL"
print(fa.round(4).to_string()); print("ATTENTION FAITHFULNESS VERDICT:", verdict)

# ---------- model randomisation ----------
rr = []
for (lv, m), v in rho.items():
    v = np.concatenate(v)
    rr.append(dict(level=lv, layers={1: "out", 2: "out+w", 3: "out+w+a+b", 4: "all"}[lv], method=m, mean_rho=float(np.nanmean(v)),
                   sd_rho=float(np.nanstd(v)), median_rho=float(np.nanmedian(v)), n_bags=int(np.isfinite(v).sum())))
pd.DataFrame(rr).to_csv(out / "randomisation.csv", index=False); print(pd.DataFrame(rr).round(3).to_string())

# ---------- selection rule + galleries ----------
sc = pd.DataFrame({"patient_id": ids, "label": y, "abmil_oof": oof})
sel = {"TP1": sc[sc.label == 1].nlargest(2, "abmil_oof").patient_id.iloc[0], "TP2": sc[sc.label == 1].nlargest(2, "abmil_oof").patient_id.iloc[1],
       "FN1": sc[sc.label == 1].nsmallest(2, "abmil_oof").patient_id.iloc[0], "FN2": sc[sc.label == 1].nsmallest(2, "abmil_oof").patient_id.iloc[1],
       "TN1": sc[sc.label == 0].nsmallest(2, "abmil_oof").patient_id.iloc[0], "TN2": sc[sc.label == 0].nsmallest(2, "abmil_oof").patient_id.iloc[1]}
amean = att_all.mean(0)  # each repeat's attention comes from a model that never saw the patient; bag tiles are identical across repeats
zi = {}
for zp in ("TRAIN", "TEST"):
    for n in zipfile.ZipFile(f"{a.zips}/{zp}.zip").namelist():
        zi[n.rsplit("/", 1)[-1]] = (zp, n)
zf = {zp: zipfile.ZipFile(f"{a.zips}/{zp}.zip") for zp in ("TRAIN", "TEST")}
tile_img = lambda nm: Image.open(io.BytesIO(zf[zi[nm][0]].read(zi[nm][1]))).convert("RGB").resize((160, 160))
fig, axs = plt.subplots(len(sel), 12, figsize=(12 * 1.45, len(sel) * 1.85))
srows = []
for ri, (g, p) in enumerate(sel.items()):
    i = idx[p]; nm = npz[p]["names"][bidx[p]]; o = np.argsort(-amean[i], kind="stable")
    seen, order = set(), []
    for j in o:  # collapse duplicated tiles (patients with < N tiles are padded by resampling)
        if nm[j] not in seen:
            seen.add(nm[j]); order.append(j)
    show = [("top", j) for j in order[:8]] + [("low", j) for j in order[::-1][:4]]
    for c, (kind, j) in enumerate(show):
        ax = axs[ri, c]; ax.imshow(tile_img(nm[j])); ax.set_xticks([]); ax.set_yticks([])
        ax.set_xlabel(f"{kind} a={amean[i, j]:.3f}", fontsize=6, labelpad=1)
        srows.append(dict(group=g, patient_id=p, kind=kind, tile=nm[j], x=int(npz[p]["coords"][bidx[p][j], 0]), y=int(npz[p]["coords"][bidx[p][j], 1]), attention=float(amean[i, j])))
    axs[ri, 0].set_ylabel(f"{g} {p[5:]}\ny={y[i]} s={oof[i]:.2f}", fontsize=6)
fig.suptitle("EXPLORATORY: tiles the model attended to (top 8 attention | lowest 4). Mean attention over 3 held-out-patient models; a = attention (uniform = 1/24 = 0.042)", fontsize=8)
fig.tight_layout(); fig.savefig(out / "gallery_top_tiles.png", dpi=75); plt.close(fig)
pd.DataFrame(srows).to_csv(out / "gallery_tiles.csv", index=False)
sc.assign(group=sc.patient_id.map({v: k for k, v in sel.items()})).dropna(subset=["group"]).to_csv(out / "selected_patients.csv", index=False)

mp = [sel["TP1"], sel["FN1"], sel["TN1"]]
slides = {p: sorted({n.split("_(")[0] for n in npz[p]["names"]}) for p in mp}
nc = max(len(v) for v in slides.values())
fig, axs = plt.subplots(len(mp), nc, figsize=(4.2 * nc, 3.6 * len(mp)), squeeze=False)
for ri, p in enumerate(mp):
    i, names, co = idx[p], npz[p]["names"], npz[p]["coords"]
    sl = np.array([n.split("_(")[0] for n in names]); bsel = bidx[p]
    for ci in range(nc):
        ax = axs[ri, ci]
        if ci >= len(slides[p]):
            ax.axis("off"); continue
        m_all = sl == slides[p][ci]
        ax.scatter(co[m_all, 0], co[m_all, 1], c="lightgrey", s=12, label="cached tile, not in 24-tile bag")
        inb = np.isin(np.arange(len(names)), bsel) & m_all
        bpos = {t: j for j, t in enumerate(bsel)}
        jj = np.array([bpos[t] for t in np.flatnonzero(inb)], int) if inb.any() else []
        if len(jj):
            h = ax.scatter(co[inb, 0], co[inb, 1], c=amean[i, jj], cmap="viridis", s=40, edgecolor="k", linewidth=.3, vmin=0, vmax=amean[i].max())
            plt.colorbar(h, ax=ax, label="attention")
        ax.invert_yaxis(); ax.set_aspect("equal"); ax.tick_params(labelsize=6)
        ax.set_title(f"{p} y={y[i]} s={oof[i]:.2f} slide {ci + 1}/{len(slides[p])}", fontsize=7)
fig.suptitle("EXPLORATORY tile map (level-0 px of tile top-left; sparse sampled tiles, not a full heatmap)", fontsize=8)
fig.tight_layout(); fig.savefig(out / "tile_map.png", dpi=75); plt.close(fig)

# ---------- genomic explanation ----------
Xdf, _ = design(pat)
F3 = rung_features(clean_expression_genes(Xdf[[c for c in Xdf.columns if c.endswith("_expr")]]))[3]
full = make(F3, "lr").fit(Xdf, y)
coef = pd.DataFrame({"feature": F3, "coef_std": full[-1].coef_[0]}).assign(abs=lambda d: d.coef_std.abs()).sort_values("abs", ascending=False)
try:
    import shap
    Xs = full[:-1].transform(Xdf)
    coef["mean_abs_shap"] = coef.feature.map(pd.Series(np.abs(shap.LinearExplainer(full[-1], shap.maskers.Independent(Xs, max_samples=len(Xs))).shap_values(Xs)).mean(0), index=F3))
except Exception as e:  # noqa
    print("shap failed:", e)
coef.drop(columns="abs").to_csv(out / "genomic_coefs_all423_DESCRIPTIVE.csv", index=False)
Sg, Sd, Sr, top5 = [], [], [], []
for (r, f), d in split.groupby(["repeat", "fold"]):
    tr, te = d.loc[d.role == "train", "patient_id"].tolist(), d.loc[d.role == "test", "patient_id"].tolist()
    m0 = make(F3, "lr").fit(Xdf.loc[tr], ys.loc[tr].to_numpy())
    t5 = [F3[j] for j in np.argsort(-np.abs(m0[-1].coef_[0]))[:5]]; top5.append(t5)  # chosen from the training fold only
    rng = np.random.default_rng([r, f])
    rest = [c for c in F3 if c not in t5]; rnd = [F3[j] for j in rng.choice(len(F3), 5, replace=False)]
    for lst, drop in ((Sg, []), (Sd, t5), (Sr, rnd)):
        cols = [c for c in F3 if c not in drop]
        pr = make(cols, "lr").fit(Xdf.loc[tr], ys.loc[tr].to_numpy()).predict_proba(Xdf.loc[te])[:, 1]
        lst.append(pd.DataFrame({"patient_id": te, "repeat": r, "score": pr}))
avg = lambda L: average_oof(pd.concat(L)).reindex(ids).to_numpy()
G, D, Rn = avg(Sg), avg(Sd), avg(Sr)
fr = []
for nm_, v in (("full", G), ("drop_top5_infold", D), ("drop_random5", Rn)):
    est, lo, hi = boot_ci(auroc, y, v); fr.append(dict(model=nm_, auroc=est, lo=lo, hi=hi))
for nm_, v in (("drop_top5_infold", D), ("drop_random5", Rn)):
    pb = paired_boot(auroc, y, v, G); fr.append(dict(model=f"{nm_} minus full", auroc=pb["diff"], lo=pb["lo"], hi=pb["hi"]))
pb = paired_boot(auroc, y, D, Rn); fr.append(dict(model="drop_top5 minus drop_random5", auroc=pb["diff"], lo=pb["lo"], hi=pb["hi"]))
pd.DataFrame(fr).to_csv(out / "genomic_feature_removal.csv", index=False); print(pd.DataFrame(fr).round(3).to_string())
pd.Series([c for t in top5 for c in t]).value_counts().rename("n_of_15_folds_in_top5").to_csv(out / "genomic_top5_stability.csv")

# ---------- immune link ----------
rk = lambda v: rankdata(v)
def resid(v, lab):
    v = v.astype(float).copy()
    for c in (0, 1): v[lab == c] -= v[lab == c].mean()
    return v
def stats(sc_, g_, lab):
    w = {c: spearmanr(sc_[lab == c], g_[lab == c])[0] for c in (0, 1)}
    part = np.corrcoef(resid(rk(sc_), lab), resid(rk(g_), lab))[0, 1]
    return w[0], w[1], part, spearmanr(sc_, g_)[0]
rng = np.random.default_rng(0)
irows = []
for g in ["CD8A", "GZMB", "CD274", "PDCD1"]:
    ge = Xdf[f"{g}_expr"].to_numpy()
    est = stats(oof, ge, y); bs = []
    for _ in range(2000):
        b = np.r_[rng.choice(np.flatnonzero(y == 0), (y == 0).sum()), rng.choice(np.flatnonzero(y == 1), (y == 1).sum())]  # stratified by class
        bs.append(stats(oof[b], ge[b], y[b]))
    bs = np.array(bs); ci = np.percentile(bs, [2.5, 97.5], axis=0)
    irows.append(dict(gene=g, rho_within_MSS=est[0], rho_MSS_lo=ci[0, 0], rho_MSS_hi=ci[1, 0], rho_within_MSIH=est[1], rho_MSIH_lo=ci[0, 1],
                      rho_MSIH_hi=ci[1, 1], partial_rho_label_resid=est[2], partial_lo=ci[0, 2], partial_hi=ci[1, 2], marginal_rho=est[3],
                      marginal_lo=ci[0, 3], marginal_hi=ci[1, 3], rho_gene_vs_label=spearmanr(ge, y)[0]))
pd.DataFrame(irows).to_csv(out / "immune_link.csv", index=False); print(pd.DataFrame(irows).round(3).to_string())
json.dump(dict(repro=repro, verdict=verdict, selected=sel, n=P, n_pos=int(y.sum()), n_short_bags=int((pat.n_tiles < a.n).sum())), open(out / "summary.json", "w"), indent=1)
pd.DataFrame({"patient_id": ids, "label": y, "abmil_oof": oof}).to_csv(out / "abmil_oof_repro.csv", index=False)
