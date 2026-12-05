"""Phase 9: tile-level signed-IG overlays on a patient canvas (exploratory). Same ABMIL, same repeated_cv folds as Phase 6.
Every patient is explained only by the model of the fold in which they are held out (checked by overlay.fold_of).
Run: PYTHONPATH=src python scripts/phase9_heatmaps_run.py   (one GPU job; see reports/phase9_heatmaps/README.md)"""
import argparse
import io
import json
import zipfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
from PIL import Image
from scipy.stats import spearmanr

from msi.data.bags import build_bag
from msi.eval.bootstrap import boot_ci
from msi.eval.leakage import assert_no_patient_overlap
from msi.eval.metrics import auroc
from msi.eval.splits import repeated_cv
from msi.explain.core import attributions, forward, mean_spearman, randomise, standardise, train_abmil
from msi.explain.overlay import CAPTION, draw_canvas, fold_of, parse_coords, slide_id, sym_vmax, tile_pitch
from msi.genomics.data import load_patients

ap = argparse.ArgumentParser()
ap.add_argument("--res", default="D:/Data/msi-colon/features/resnet50_a1_in1k")
ap.add_argument("--zips", default="D:/Data/msi-colon/raw")
ap.add_argument("--n", type=int, default=24)
ap.add_argument("--out", default="reports/phase9_heatmaps")
a = ap.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
R, SIZES, DRAWS = 3, (8, 24, 48, 96), 5

pat = load_patients()
ids = pat.patient_id.tolist(); idx = {p: i for i, p in enumerate(ids)}; y = pat.label.to_numpy(); P = len(ids)
npz = {p: np.load(f"{a.res}/{p}.npz") for p in ids}
for p in ids:  # coordinates in the cache must equal the ones in the tile filenames
    assert (np.array([parse_coords(n) for n in npz[p]["names"]]) == npz[p]["coords"]).all(), p
bidx = {p: build_bag(np.arange(len(npz[p]["names"]))[:, None].astype("f4"), a.n, 0)[0][:, 0].astype(int) for p in ids}
X = np.stack([npz[p]["features"].astype("f4")[bidx[p]] for p in ids])
PITCH = tile_pitch([npz[p]["coords"] for p in ids])
print("tile pitch (level-0 px):", PITCH)

split = repeated_cv(pat, folds=5, repeats=R, seed=0, site="tss")
assert_no_patient_overlap(split, expected_patients=pat.patient_id)

# ---- 1. train the 15 Phase 6 models (same seeds) and OOF-score the fixed 24-tile bags ----
models, prob = {}, np.full((R, P), np.nan)
for (r, f), d in split.groupby(["repeat", "fold"]):
    tr, te = d.loc[d.role == "train", "patient_id"].tolist(), d.loc[d.role == "test", "patient_id"].tolist()
    itr, ite = [idx[p] for p in tr], [idx[p] for p in te]
    m, mu, sd = train_abmil(X[itr], y[itr], seed=1000 * r + f)
    models[(r, f)] = (m, mu, sd, set(tr))
    prob[r, ite] = forward(m, standardise(X[ite], mu, sd))[0]
    print("trained", r, f, flush=True)
oof = prob.mean(0)
ref = pd.read_csv("reports/phase5_fusion/oof_scores_fusion.csv", index_col=0).reindex(ids).abmil.to_numpy()
repro = dict(auroc_here=auroc(y, oof), auroc_phase5=auroc(y, ref), max_abs_diff=float(np.abs(oof - ref).max()))
print("repro", repro)
assert repro["max_abs_diff"] < 1e-4

# ---- 2. selection rule (no hand picking) ----
sc = pd.DataFrame({"patient_id": ids, "label": y, "abmil_oof": oof, "n_cached_tiles": pat.n_tiles.to_numpy()})
sel = pd.concat([sc[sc.label == 1].nlargest(3, "abmil_oof").assign(group="TP"),
                 sc[sc.label == 0].nlargest(3, "abmil_oof").assign(group="FP"),
                 sc[sc.label == 1].nsmallest(3, "abmil_oof").assign(group="FN")])
sel["rank_in_group"] = sel.groupby("group").cumcount() + 1
sel.to_csv(out / "selected_patients.csv", index=False)
print(sel.to_string())

# ---- 3. attributions for selected patients: real and cascading-randomised, per repeat; all-tile scores ----
LV = (1, 2, 3, 4)
res = {}
for p in sel.patient_id:
    i = idx[p]; rec = dict(ig=[], ig_rand={lv: [] for lv in LV}, rho={lv: [] for lv in LV}, full_ig=[], full_logit=[], bag_logit=[])
    full_z = npz[p]["features"].astype("f4")
    for r in range(R):
        f = fold_of(split, p, r)
        m, mu, sd, trset = models[(r, f)]
        assert p not in trset  # no patient seen in training explains themselves
        Z = standardise(X[i:i + 1], mu, sd)
        A = attributions(m, Z)["ig_raw"][0]
        rec["ig"].append(A)
        with torch.no_grad():
            rec["bag_logit"].append(float(m(Z)[0]))
        for lv in LV:
            B = attributions(randomise(m, lv), Z)["ig_raw"][0]
            rec["ig_rand"][lv].append(B)
            rec["rho"][lv].append(float(mean_spearman(A[None], B[None])[0]))
        Zf = standardise(full_z[None], mu, sd)
        rec["full_ig"].append(attributions(m, Zf)["ig_raw"][0])
        with torch.no_grad():
            rec["full_logit"].append(float(m(Zf)[0]))
    res[p] = rec

# ---- 4. bag-size sweep over the whole cohort: does the 24-tile model score hold when given more/fewer tiles? ----
sw = {s: np.full((DRAWS, R, P), np.nan) for s in SIZES}; allt = np.full((R, P), np.nan)
for (r, f), d in split.groupby(["repeat", "fold"]):
    m, mu, sd, trset = models[(r, f)]
    for p in d.loc[d.role == "test", "patient_id"]:
        i, F = idx[p], npz[p]["features"].astype("f4"); n = len(F)
        allt[r, i] = forward(m, standardise(F[None], mu, sd))[0][0]
        for s in SIZES:
            for dr in range(DRAWS):
                j = np.random.default_rng([r, f, i, s, dr]).choice(n, min(s, n), replace=False)
                sw[s][dr, r, i] = forward(m, standardise(F[j][None], mu, sd))[0][0]
rows = []
for s in SIZES:
    aucs = np.array([auroc(y, sw[s][dr].mean(0)) for dr in range(DRAWS)])
    rows.append(dict(bag_tiles=str(s), auroc_mean_over_draws=aucs.mean(), auroc_sd_over_draws=aucs.std(ddof=1), draws=DRAWS))
e, lo, hi = boot_ci(auroc, y, allt.mean(0))
rows.append(dict(bag_tiles="all cached", auroc_mean_over_draws=e, auroc_sd_over_draws=np.nan, draws=1, ci_lo=lo, ci_hi=hi))
rows.insert(0, dict(bag_tiles="fixed 24 (Phase 6 bag)", auroc_mean_over_draws=auroc(y, oof), auroc_sd_over_draws=np.nan, draws=1))
sweep = pd.DataFrame(rows); sweep.to_csv(out / "bagsize_cohort_auroc.csv", index=False); print(sweep.round(3).to_string())
ntile = pat.n_tiles.to_numpy()
# score shift with all tiles vs fixed 24 bag, per patient (repeat-mean logit)
shift = pd.DataFrame({"patient_id": ids, "label": y, "n_cached": ntile, "logit_bag24": np.log(oof / (1 - oof)), "p_bag24": oof,
                      "p_all": 1 / (1 + np.exp(-allt.mean(0)))})
shift["spearman_all_vs_24_within_class"] = np.nan
cors = {"all": float(spearmanr(shift.p_all, shift.p_bag24)[0]),
        "MSI-H": float(spearmanr(shift.p_all[y == 1], shift.p_bag24[y == 1])[0]), "MSS": float(spearmanr(shift.p_all[y == 0], shift.p_bag24[y == 0])[0])}
shift.drop(columns="spearman_all_vs_24_within_class").to_csv(out / "bagsize_patient_scores.csv", index=False)

# ---- 5. per-patient table ----
tab = []
for _, s in sel.iterrows():
    rc, p = res[s.patient_id], s.patient_id
    ig = np.mean(rc["ig"], 0)
    cons = [spearmanr(rc["ig"][u], rc["ig"][v])[0] for u, v in ((0, 1), (0, 2), (1, 2))]
    nm = npz[p]["names"][bidx[p]]
    tab.append(dict(group=s.group, patient_id=p, label=int(s.label), abmil_oof=s.abmil_oof, n_cached=int(s.n_cached_tiles),
                    n_unique_bag_tiles=len(set(nm)), ig_sum_mean=float(ig.sum()), ig_min=float(ig.min()), ig_max=float(ig.max()),
                    ig_cross_repeat_rho=float(np.mean(cons)), **{f"rho_real_vs_rand_L{lv}": float(np.mean(rc["rho"][lv])) for lv in LV},
                    logit_bag24=float(np.mean(rc["bag_logit"])), logit_all_tiles=float(np.mean(rc["full_logit"])),
                    rho_bag24_vs_alltile_ig_on_shared_tiles=float(spearmanr(
                        ig, np.mean(rc["full_ig"], 0)[np.array([int(np.flatnonzero(npz[p]["names"] == n)[0]) for n in nm])])[0])))
tab = pd.DataFrame(tab); tab.to_csv(out / "patient_summary.csv", index=False)
allrho = pd.DataFrame([dict(level=lv, layers={1: "out", 2: "out+w", 3: "out+w+a+b", 4: "all"}[lv],
                            mean_rho_selected_bags=float(np.nanmean([v for p in sel.patient_id for v in res[p]["rho"][lv]])),
                            n_bags=len(sel) * R) for lv in LV])
ph6 = pd.read_csv("reports/phase6_explain/randomisation.csv"); ph6 = ph6[ph6.method == "ig"].set_index("level").mean_rho
allrho["mean_rho_all_1263_bags_phase6"] = allrho.level.map(ph6)
allrho.to_csv(out / "randomisation_selected.csv", index=False); print(allrho.round(3).to_string())
fa = pd.read_csv("reports/phase6_explain/faithfulness.csv"); fa = fa[fa.method == "ig_pos"][["k", "rand_minus_top", "lo", "hi", "lo_gt_0"]]
fa.to_csv(out / "deletion_signed_ig_restated.csv", index=False)

# ---- 6. figures ----
zi = {}
for zp in ("TRAIN", "TEST"):
    for n in zipfile.ZipFile(f"{a.zips}/{zp}.zip").namelist():
        zi[n.rsplit("/", 1)[-1]] = (zp, n)
zf = {zp: zipfile.ZipFile(f"{a.zips}/{zp}.zip") for zp in ("TRAIN", "TEST")}
timg = lambda nm: np.asarray(Image.open(io.BytesIO(zf[zi[nm][0]].read(zi[nm][1]))).convert("RGB").resize((96, 96)))


def unique_bag(p, vals):
    """Collapse padded duplicate tiles (keep first copy) -> names, coords, vals."""
    nm = npz[p]["names"][bidx[p]]; _, first = np.unique(nm, return_index=True); first = np.sort(first)
    return nm[first], npz[p]["coords"][bidx[p]][first], np.asarray(vals)[first]


def panel(ax, p, vals, vmax, slide, title):
    nm, co, v = unique_bag(p, vals)
    m = np.array([slide_id(n) for n in nm]) == slide
    h = draw_canvas(ax, co[m], v[m], vmax, PITCH, imgs=[timg(n) for n in nm[m]], scale=2.2)
    ax.set_title(title, fontsize=6.5); return h


def slides_of(p):
    nm = npz[p]["names"][bidx[p]]; s = pd.Series([slide_id(n) for n in nm]).value_counts()
    return list(s.index)


def foot(fig, extra=""):
    fig.text(0.5, 0.005, CAPTION + extra, ha="center", fontsize=7, style="italic")


ig_mean = {p: np.mean(res[p]["ig"], 0) for p in sel.patient_id}
# one symmetric scale per group (TP/FP are within +-3, FN has one tile near -12; a single scale would wash out TP/FP)
VM = {g: sym_vmax(*[ig_mean[p] for p in sel[sel.group == g].patient_id]) for g in ("TP", "FP", "FN")}
VMAX = max(VM.values())
GN = {"TP": "True MSI-H, 3 highest OOF scores (true positives)", "FP": "MSS, 3 highest OOF scores (false-positive side)",
      "FN": "True MSI-H, 3 lowest OOF scores (false-negative side)"}
for g in ("TP", "FP", "FN"):
    ps = sel[sel.group == g].patient_id.tolist(); nc = max(len(slides_of(p)) for p in ps)
    fig, axs = plt.subplots(3, nc, figsize=(4.6 * nc + 1, 4.3 * 3), squeeze=False)
    for ri, p in enumerate(ps):
        sl = slides_of(p)
        for ci in range(nc):
            ax = axs[ri, ci]
            if ci >= len(sl): ax.axis("off"); continue
            hm = panel(ax, p, ig_mean[p], VM[g], sl[ci], f"{p} y={y[idx[p]]} OOF p={oof[idx[p]]:.3f}  slide {ci + 1}/{len(sl)}")
    fig.colorbar(hm, ax=axs, shrink=0.5, label="signed IG per tile (logit units, mean of 3 held-out-patient models); red = pushes toward MSI-H")
    fig.suptitle(f"{GN[g]}. 24 sampled tiles per patient at level-0 (x,y), drawn at 2.2x footprint; border and tint = signed IG; scale symmetric, shared within this figure only (limit +-{VM[g]:.1f})", fontsize=7, wrap=True)
    foot(fig); fig.savefig(out / f"fig1_overlay_{g}.png", dpi=110); plt.close(fig)

# fig2: real vs randomised, TP rank 1 and FN rank 1
pr = [sel[(sel.group == g) & (sel.rank_in_group == 1)].patient_id.iloc[0] for g in ("TP", "FN")]
fig, axs = plt.subplots(2, 3, figsize=(15, 10))
for ri, p in enumerate(pr):
    sl = slides_of(p)[0]; rc = res[p]
    for ci, (v, t) in enumerate(((ig_mean[p], "trained model"), (np.mean(rc["ig_rand"][1], 0), "randomised: output layer only"),
                                 (np.mean(rc["ig_rand"][4], 0), "randomised: all layers"))):
        hm = panel(axs[ri, ci], p, v, VM["TP" if ri == 0 else "FN"], sl, f"{p} y={y[idx[p]]}: {t}\nper-bag rho vs trained = " + ("1" if ci == 0 else f"{np.mean(rc['rho'][1 if ci == 1 else 4]):+.2f}"))
    fig.colorbar(hm, ax=axs[ri], shrink=0.8, label="signed IG per tile (row scale = fig1 scale of that group)")
fig.suptitle("Model randomisation (cascading, Adebayo): trained map vs maps from the randomised model, same scale per row. The rank correlation, not the look, is the check.", fontsize=8)
foot(fig); fig.savefig(out / "fig2_randomisation_panels.png", dpi=110); plt.close(fig)

# fig3: per-patient rank correlation by randomisation level
fig, ax = plt.subplots(figsize=(7, 4))
for _, s in sel.iterrows():
    ax.plot(LV, [np.mean(res[s.patient_id]["rho"][lv]) for lv in LV], "o-", alpha=.7, label=f"{s.group}{s.rank_in_group}")
ax.plot(LV, allrho.mean_rho_selected_bags, "k-", lw=3, label="mean (27 bags)")
ax.axhline(0, c="grey", lw=.5); ax.set_xticks(LV); ax.set_xticklabels(["out", "+w", "+a,b", "all"]); ax.set_ylim(-1, 1)
ax.set_xlabel("layers randomised (cascading from output)"); ax.set_ylabel("Spearman, trained vs randomised IG (per bag, mean of 3 repeats)")
ax.legend(fontsize=5, ncol=2); fig.suptitle("Rank correlation of the exact overlaid IG maps, by randomisation level", fontsize=8)
foot(fig); fig.tight_layout(rect=(0, 0.03, 1, 0.97)); fig.savefig(out / "fig3_randomisation_rho.png", dpi=110); plt.close(fig)

# fig4: bag-size sweep
fig, axs = plt.subplots(1, 2, figsize=(11, 4))
xs = [8, 24, 48, 96]; ax = axs[0]
ax.errorbar(xs, [sweep.loc[sweep.bag_tiles == str(s), "auroc_mean_over_draws"].iloc[0] for s in xs],
            yerr=[sweep.loc[sweep.bag_tiles == str(s), "auroc_sd_over_draws"].iloc[0] for s in xs], fmt="o-", label="random subsets (5 draws, mean ± sd)")
ax.axhline(auroc(y, oof), c="k", ls="--", label="fixed 24-tile bag (Phase 6)")
rall = sweep[sweep.bag_tiles == "all cached"].iloc[0]; ax.errorbar([130], [rall.auroc_mean_over_draws], yerr=[[rall.auroc_mean_over_draws - rall.ci_lo], [rall.ci_hi - rall.auroc_mean_over_draws]], fmt="s", c="C3", label="all cached tiles (95% bootstrap CI)")
ax.set_xlabel("tiles per bag (x=130 marks all cached tiles; median 49, max 500)"); ax.set_ylabel("patient-level OOF AUROC (n=423)"); ax.legend(fontsize=6)
ax = axs[1]
ax.scatter(shift.p_bag24, shift.p_all, c=np.where(y == 1, "C3", "C0"), s=6)
ax.plot([0, 1], [0, 1], "k:", lw=.7); ax.set_xlabel("OOF p, fixed 24-tile bag"); ax.set_ylabel("OOF p, all cached tiles"); ax.set_title("red = MSI-H, blue = MSS", fontsize=7)
foot(fig); fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(out / "fig4_bagsize.png", dpi=110); plt.close(fig)

# fig5 (secondary): all cached tiles for the TP1 and FN1 patients
fig, axs = plt.subplots(1, 2, figsize=(14, 7)); ig_all = {p: np.mean(res[p]["full_ig"], 0) for p in pr}
V2 = sym_vmax(*ig_all.values())
for ax, p in zip(axs, pr):
    nm = npz[p]["names"]; sl = pd.Series([slide_id(n) for n in nm]).value_counts().index[0]; m = np.array([slide_id(n) for n in nm]) == sl
    hm = draw_canvas(ax, npz[p]["coords"][m], ig_all[p][m], V2, PITCH, imgs=[timg(n) for n in nm[m]], scale=1.6)
    ax.set_title(f"{p} y={y[idx[p]]}: all {m.sum()} cached tiles of the largest slide; p(bag24)={oof[idx[p]]:.3f}, p(all)={shift.p_all[idx[p]]:.3f}", fontsize=7)
fig.colorbar(hm, ax=axs, shrink=0.5, label="signed IG per tile, all-tile bag (own symmetric scale; NOT comparable to fig1)")
fig.suptitle("SECONDARY, outside training distribution: model trained on 24-tile bags, here scored on every cached tile (largest slide shown)", fontsize=8)
foot(fig); fig.savefig(out / "fig5_alltile_secondary.png", dpi=110); plt.close(fig)

json.dump(dict(repro=repro, tile_pitch_px=PITCH, vmax_fig1=VMAX, vmax_fig5=V2, shift_spearman_all_vs_24=cors,
               median_cached_tiles=float(np.median(ntile)), max_cached_tiles=int(ntile.max())), open(out / "summary.json", "w"), indent=1)
print("done", cors)
