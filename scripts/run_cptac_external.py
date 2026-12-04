"""Step 4 (ONLY after scripts/cptac_montage.py has been inspected and reports/phase6_external/exclusions.csv written).
Run order: cptac_download.py -> cptac_extract.py -> cptac_montage.py -> [inspect montage, write exclusions.csv] -> this script.

Trains on ALL 423 TCGA patients with the declared configs and applies once to CPTAC. No tuning, no CPTAC-dependent choice:
 - ABMIL: msi.fusion.bases.ABMIL_CFG via abmil_base (same code as the CV runs), 5 model seeds 0-4, bag N=24, bag seed 0
 - tile-mean: StandardScaler + LogisticRegression(C=0.1) via tilemean_base
 - metrics: patient AUROC and AUPRC with boot_ci (2000 patient bootstraps, seed 0)
Writes reports/phase6_external/{scores.csv,metrics.json,shift.json}.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from msi.data.bags import build_bag  # noqa: E402
from msi.eval.bootstrap import boot_ci  # noqa: E402
from msi.eval.ids import normalise_series  # noqa: E402
from msi.eval.metrics import auprc, auroc  # noqa: E402
from msi.fusion.bases import ABMIL_CFG, abmil_base, tilemean_base  # noqa: E402

N, BAG_SEED, SEEDS = 24, 0, range(5)
TCGA = "D:/Data/msi-colon/features/resnet50_a1_in1k"; CPTAC = "D:/Data/msi-colon/features/cptac_resnet50_a1_in1k"
OUT = Path("reports/phase6_external")

excl_f = OUT / "exclusions.csv"
assert excl_f.exists(), "write exclusions.csv (patient_id,reason; header only if none) after inspecting the montage"
excl = pd.read_csv(excl_f)
man = pd.read_csv("D:/Data/msi-colon/cptac_tables/manifest.csv")
man = man[~man.PatientID.isin(excl.patient_id)].reset_index(drop=True)

tc = pd.read_csv("D:/Data/msi-colon/tables/patients.csv").assign(patient_id=lambda d: normalise_series(d.patient_id))
assert len(tc) == 423
bag = lambda f: build_bag(np.load(f)["features"].astype("f4"), N, BAG_SEED)
Xt = np.stack([bag(f"{TCGA}/{p}.npz")[0] for p in tc.patient_id])
cb = [bag(f"{CPTAC}/{p}.npz") for p in man.PatientID]
Xc = np.stack([b[0] for b in cb]); nuniq = [b[1] for b in cb]
yc = man.label.to_numpy(); yt = tc.image_label.to_numpy()
X = np.concatenate([Xt, Xc]); y = np.r_[yt, yc]
ids = list(tc.patient_id) + ["CPTAC-" + p for p in man.PatientID]; idx = {p: i for i, p in enumerate(ids)}
tr, te = list(tc.patient_id), ["CPTAC-" + p for p in man.PatientID]

sc = pd.DataFrame({"patient_id": man.PatientID, "label": yc, "n_unique_tiles": nuniq,
                   "n_tiles_cached": [int(np.load(f"{CPTAC}/{p}.npz")["features"].shape[0]) for p in man.PatientID]})
ab = abmil_base(X, idx, y)
for s in SEEDS:
    sc[f"abmil_seed{s}"] = ab(tr, te, s)[0]; print("abmil seed", s, flush=True)
sc["abmil_mean"] = sc[[f"abmil_seed{s}" for s in SEEDS]].mean(1)
sc["tilemean"] = tilemean_base(X.mean(1), idx, y)(tr, te, 0)[0]
sc.to_csv(OUT / "scores.csv", index=False)

def met(s):
    a, alo, ahi = boot_ci(auroc, yc, s); p, plo, phi = boot_ci(auprc, yc, s)
    return dict(auroc=a, auroc_lo=alo, auroc_hi=ahi, auprc=p, auprc_lo=plo, auprc_hi=phi)
res = {"n_patients": len(yc), "n_msih": int(yc.sum()), "n_mss": int((1 - yc).sum()), "prevalence": float(yc.mean()),
       "n_excluded": len(excl), "n_short_bags": int((np.array(nuniq) < N).sum()), "abmil_cfg": ABMIL_CFG, "bag_n": N,
       "ABMIL_seedmean": met(sc.abmil_mean.to_numpy()), "tilemean": met(sc.tilemean.to_numpy()),
       "ABMIL_per_seed": {f"seed{s}": met(sc[f"abmil_seed{s}"].to_numpy()) for s in SEEDS}}
json.dump(res, open(OUT / "metrics.json", "w"), indent=1)

# --- shift diagnostics (descriptive; nothing here feeds back into the models) ---
oof = pd.read_csv("reports/phase5_fusion/oof_scores_fusion.csv", index_col=0)  # TCGA out-of-fold scores, same models
sh = {}
for name, col, tcol in (("abmil", "abmil_mean", "abmil"), ("tilemean", "tilemean", "tilemean")):
    s = sc[col].to_numpy(); o = oof[tcol].to_numpy(); ol = oof["label"].to_numpy()
    sh[name] = {"cptac_mean_msih": float(s[yc == 1].mean()), "cptac_mean_mss": float(s[yc == 0].mean()),
                "cptac_msih_minus_mss": float(s[yc == 1].mean() - s[yc == 0].mean()),
                "tcga_oof_mean_msih": float(o[ol == 1].mean()), "tcga_oof_mean_mss": float(o[ol == 0].mean()),
                "cptac_mean_all": float(s.mean()), "tcga_oof_mean_all": float(o.mean()),
                "cptac_frac_ge_0.5": float((s >= .5).mean()), "tcga_oof_frac_ge_0.5": float((o >= .5).mean()),
                "cptac_median": float(np.median(s)), "tcga_oof_median": float(np.median(o))}
mu, sd = Xt.reshape(-1, 2048).mean(0), Xt.reshape(-1, 2048).std(0) + 1e-6
z = lambda A: float(np.abs((A.reshape(-1, 2048).mean(0) - mu) / sd).mean())
sites = tc.tss.value_counts(); sites = sites[sites >= 10].index
site_z = {s: z(Xt[(tc.tss == s).to_numpy()]) for s in sites}
sh["feature_shift_mean_abs_z"] = {"cptac_vs_tcga": z(Xc), "tcga_sites_vs_all_tcga": site_z,
                                  "tcga_site_median": float(np.median(list(site_z.values()))), "tcga_site_max": float(max(site_z.values()))}
json.dump(sh, open(OUT / "shift.json", "w"), indent=1)
pd.set_option("display.width", 200)
print(json.dumps({k: v for k, v in res.items() if k != "abmil_cfg"}, indent=1)); print(json.dumps(sh, indent=1))
