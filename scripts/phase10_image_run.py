"""Phase 10 image-only candidates under the project's folds. Follows reports/phase10_image/PROTOCOL.md. Usage: python scripts/phase10_image_run.py [--no-abmil]
Writes reports/phase10_image/{results.json,table.csv,oof_scores.npz,folds_*.pkl}. Nothing here is tuned on outer folds; all candidates are reported."""
import argparse
import json
import pickle
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.model_selection import StratifiedKFold

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from msi.eval.bootstrap import boot_ci, paired_boot  # noqa: E402
from msi.eval.ids import normalise_series  # noqa: E402
from msi.eval.metrics import auprc, auroc  # noqa: E402
from msi.eval.splits import average_oof, repeated_cv  # noqa: E402
from msi.image2.core import best_threshold, ensemble, fit_fold, pool_mean_std, thr_metrics  # noqa: E402

FEAT = "D:/Data/msi-colon/features"
OUT = Path("reports/phase10_image"); OUT.mkdir(parents=True, exist_ok=True)
PREV, CAP = 0.149, 40


def load(enc, ids):
    return [np.load(f"{FEAT}/{enc}/{p}.npz")["features"].astype("f4") for p in ids]


def main(abmil=True):
    pat = pd.read_csv("D:/Data/msi-colon/tables/patients.csv").assign(patient_id=lambda d: normalise_series(d.patient_id)).rename(columns={"image_label": "label"})
    ids = list(pat.patient_id); y = pat.label.to_numpy(); ix = {p: i for i, p in enumerate(ids)}
    sp = repeated_cv(pat, 5, 3, 0, site="tss")
    folds = [(r, f, np.array([ix[p] for p in d.loc[d.role == "train", "patient_id"]]), np.array([ix[p] for p in d.loc[d.role == "test", "patient_id"]]))
             for (r, f), d in sp.groupby(["repeat", "fold"])]
    raw = {e: load(e, ids) for e in ("phikon", "phikon-v2", "resnet50_a1_in1k")}
    ntile = np.array([len(b) for b in raw["phikon"]]); assert all(len(raw[e][i]) == ntile[i] for e in raw for i in range(len(ids)))
    P = {e: np.stack([pool_mean_std(b) for b in raw[e]]) for e in raw}
    stored = np.load("reports/phase9_encoders/variance_oof.npz")

    def run(name, X, grid=None, **kw):
        fp = OUT / f"folds_{name}.pkl"
        if fp.exists():
            return pickle.load(open(fp, "rb"))
        res = {}
        for r, f, tr, te in folds:
            res[(r, f)] = fit_fold(X[tr], y[tr], X[te], **({"C_grid": grid} if grid else {}))
        pickle.dump(res, open(fp, "wb")); return res

    def summarize(res):
        """res[(r,f)] -> dict with p, thr (outer test order = folds). Returns avg-OOF scores (array over ids), thresholded metrics per repeat averaged."""
        rows, pr = [], {r: ([], [], []) for r in range(3)}
        for r, f, tr, te in folds:
            d = res[(r, f)]
            rows += [(ids[i], r, v) for i, v in zip(te, d["p"])]
            pr[r][0].append(y[te]); pr[r][1].append(d["p"]); pr[r][2].append(np.full(len(te), d["thr"]))
        sc = average_oof(pd.DataFrame(rows, columns=["patient_id", "repeat", "score"])).reindex(ids).to_numpy()
        tm = pd.DataFrame([thr_metrics(np.concatenate(a), np.concatenate(b), np.concatenate(c)) for a, b, c in pr.values()]).mean().to_dict()
        return sc, tm

    cands, extra = {}, {}
    # baseline: Phikon tile-mean N=24 bag seed 0, fixed C=0.1 (single-value grid -> inner CV only supplies the threshold)
    from msi.data.bags import build_bag
    Xb = np.stack([build_bag(b, 24, 0)[0].mean(0) for b in raw["phikon"]])
    base = run("baseline24", Xb, grid=(0.1,)); sb, tmb = summarize(base)
    assert abs(auroc(y, sb) - 0.886) < 0.0015 and np.allclose(sb, stored["phikon|tilemean|0"], atol=1e-6), "baseline did not reproduce the stored 24-tile primary"
    cands["BASE_phikon_24tile_C0.1"] = (sb, tmb)
    # ResNet-50 stored comparators
    rn_tm, rn_ab = stored["resnet50|tilemean|0"], stored["resnet50|abmil|0"]
    extra["REF_resnet50_24tile_tilemean"] = (rn_tm, None); extra["REF_resnet50_24tile_ABMIL"] = (rn_ab, None)
    # K = 4 declared candidates
    r1 = run("C1", P["phikon"]); r2 = run("C2", P["phikon-v2"])
    cands["C1_phikon_alltiles_meanstd_LR (PRIMARY)"] = summarize(r1); cands["C2_phikonv2_alltiles_meanstd_LR"] = summarize(r2)
    r3 = {}
    for r, f, tr, te in folds:
        e = ensemble([r1[(r, f)], r2[(r, f)]]); e["thr"] = best_threshold(y[tr], e["inner_oof"]); r3[(r, f)] = e
    cands["C3_ensemble_phikon+phikonv2"] = summarize(r3)
    if abmil:
        from msi.image2.abmil_mask import fit_predict_bags
        fp = OUT / "folds_abmil.pkl"; ab = pickle.load(open(fp, "rb")) if fp.exists() else {}
        bags = raw["phikon"]; t0 = time.time()
        for r, f, tr, te in folds:
            if (r, f) in ab:
                continue
            seed = 10 * r + f
            inner = np.zeros(len(tr))
            for itr, ite in StratifiedKFold(5, shuffle=True, random_state=0).split(tr, y[tr]):
                inner[ite] = fit_predict_bags([bags[i] for i in tr[itr]], y[tr][itr], [bags[i] for i in tr[ite]], seed=seed)
            p = fit_predict_bags([bags[i] for i in tr], y[tr], [bags[i] for i in te], seed=seed)
            ab[(r, f)] = dict(p=p, inner_oof=inner, thr=best_threshold(y[tr], inner), inner_auc=auroc(y[tr], inner))
            pickle.dump(ab, open(fp, "wb")); print(f"abmil fold {r},{f} done {time.time()-t0:.0f}s", flush=True)
        r4 = {k: (ab[k] if ab[k]["inner_auc"] > r1[k]["inner_auc"] else r1[k]) for k in ab}
        used = {f"{k[0]},{k[1]}": ("ABMIL" if r4[k] is ab[k] else "LR") for k in ab}
        cands["C4_nested_ABMIL_vs_LR_phikon_alltiles"] = summarize(r4); extra["DIAG_plain_ABMIL_phikon_alltiles"] = summarize(ab)
        extra["DIAG_C4_fold_choices"] = used
    # controls
    nl = np.log(ntile)[:, None].astype("f8")
    extra["CTRL1_log_ntiles_only"] = summarize(run("ctrl_ntiles", nl))
    extra["CTRL4_resnet50_alltiles_meanstd_LR"] = summarize(run("ctrl_resnet_all", P["resnet50_a1_in1k"]))
    capres = {}
    for s in range(5):
        Xc = np.stack([pool_mean_std(b[np.random.default_rng(np.random.SeedSequence([s, len(b)])).choice(len(b), min(len(b), CAP), replace=False)]) for b in raw["phikon"]])
        capres[s] = summarize(run(f"ctrl_cap{CAP}_seed{s}", Xc))
    ncap = np.minimum(ntile, CAP)
    extra["CTRL5_cap40_log_ntiles_only"] = summarize(run("ctrl_ntiles_cap", np.log(ncap)[:, None].astype("f8")))

    # evaluation
    allt = {**cands, **{k: v for k, v in extra.items() if isinstance(v, tuple)}}
    names = {k: v[0] for k, v in allt.items()}
    tmet = {k: v[1] for k, v in allt.items() if v[1] is not None}
    test = (pat.image_split == "test").to_numpy()
    K = [k for k in cands if k.startswith("C")]
    out = {"n": len(y), "n_pos": int(y.sum()), "prevalence": float(y.mean()), "rows": {}, "paired": {}, "caps": {}}
    for k, s in names.items():
        a, lo, hi = boot_ci(auroc, y, s); ap = boot_ci(auprc, y, s)
        out["rows"][k] = dict(auroc=a, lo=lo, hi=hi, auprc=ap[0], auprc_lo=ap[1], auprc_hi=ap[2], **tmet.get(k, {}),
                              auroc_test_split=auroc(y[test], s[test]), auroc_train_split=auroc(y[~test], s[~test]),
                              spearman_ntiles_mss=float(spearmanr(s[y == 0], ntile[y == 0])[0]), spearman_ntiles_msih=float(spearmanr(s[y == 1], ntile[y == 1])[0]))
        if k != "BASE_phikon_24tile_C0.1":
            out["paired"][k] = {"vs_baseline24": paired_boot(auroc, y, s, sb, 5000), "vs_baseline24_bonf4": paired_boot(auroc, y, s, sb, 5000, alpha=0.05 / 4),
                                "vs_resnet_tilemean": paired_boot(auroc, y, s, rn_tm, 5000), "vs_resnet_abmil": paired_boot(auroc, y, s, rn_ab, 5000)}
    # Holm over K
    ps = {k: max(2 * min(out["paired"][k]["vs_baseline24"]["p_le_0"], 1 - out["paired"][k]["vs_baseline24"]["p_le_0"]), 1 / 5000) for k in K}
    m, run_max = len(ps), 0.0
    for i, k in enumerate(sorted(ps, key=ps.get)):
        run_max = max(run_max, min(1.0, (m - i) * ps[k])); out["paired"][k]["holm_p_two_sided_K4"] = run_max; out["paired"][k]["raw_p_two_sided"] = ps[k]
    out["caps"] = {f"seed{s}": dict(auroc=auroc(y, v[0]), **v[1]) for s, v in capres.items()}
    ca = np.array([c["auroc"] for c in out["caps"].values()]); out["caps_summary"] = dict(mean=ca.mean(), sd=ca.std(ddof=1), min=ca.min(), max=ca.max())
    # label sensitivity (scoring only)
    ms = pd.read_csv("D:/Data/msi-colon/tables/msi_scores.csv").assign(patient_id=lambda d: normalise_series(d.patient_id)).set_index("patient_id")
    ind = pat.independent_msi_label.to_numpy(); sens = pat.patient_id.map(ms.MSI_SENSOR_SCORE).to_numpy()
    A = ~np.isnan(ind) & (ind == y)
    B = A & ~np.isnan(sens) & ((sens >= 3.5).astype(int) == y)
    out["label_sets"] = dict(full=int(len(y)), A_n=int(A.sum()), A_pos=int(y[A].sum()), B_n=int(B.sum()), B_pos=int(y[B].sum()), indep_n=int((~np.isnan(ind)).sum()))
    out["label_sens"] = {}
    for k, s in names.items():
        row = {}
        for tag, msk, lab in (("A_consistent_imagelabel_mantis", A, y), ("B_consistent_all3", B, y), ("vs_independent_mantis_label", ~np.isnan(ind), np.nan_to_num(ind).astype(int))):
            a, lo, hi = boot_ci(auroc, lab[msk], s[msk]); row[tag] = [a, lo, hi]
        out["label_sens"][k] = row
    out["extra_notes"] = {k: v for k, v in extra.items() if isinstance(v, dict)}
    out["C_chosen"] = {n: sorted(set(float(d["C"]) for d in r.values())) for n, r in (("C1", r1), ("C2", r2))}
    json.dump(out, open(OUT / "results.json", "w"), indent=1, default=float)
    np.savez(OUT / "oof_scores.npz", ids=np.array(ids), y=y, ntile=ntile, **{k: v for k, v in names.items()})
    pd.DataFrame(out["rows"]).T.to_csv(OUT / "table.csv")
    print(pd.DataFrame(out["rows"]).T[["auroc", "lo", "hi", "auprc", "bal_acc", "mcc", "acc", "auroc_test_split", "spearman_ntiles_mss", "spearman_ntiles_msih"]].round(3).to_string())
    print(out["caps_summary"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--no-abmil", action="store_true"); main(not ap.parse_args().no_abmil)
