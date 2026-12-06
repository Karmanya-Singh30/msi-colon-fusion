"""Phase 10: apply the declared TCGA recipes ONCE to the 62 CPTAC-COAD patients (see reports/phase10_external/PROTOCOL.md).
Models are refit in memory on all 423 TCGA patients (nothing saved; Phase 6 files are only read). Writes reports/phase10_external/{scores.csv,metrics.json}."""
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
from msi.external2.lib import binary_metrics, calibration_shift, youden_threshold  # noqa: E402
from msi.fusion.bases import ABMIL_CFG, abmil_base, tilemean_base  # noqa: E402

FT = "D:/Data/msi-colon/features/"; OUT = Path("reports/phase10_external"); SEEDS = range(5)
man = pd.read_csv("D:/Data/msi-colon/cptac_tables/manifest.csv"); ids_c = list(man.PatientID); yc = man.label.to_numpy()
assert len(man) == 62 and len(pd.read_csv(OUT / "exclusions.csv")) == 0
tc = pd.read_csv("D:/Data/msi-colon/tables/patients.csv").assign(patient_id=lambda d: normalise_series(d.patient_id)); assert len(tc) == 423
tr, te = list(tc.patient_id), ["CPTAC-" + p for p in ids_c]; yt = tc.image_label.to_numpy()
y = np.r_[yt, yc]; idx = {p: i for i, p in enumerate(tr + te)}
bag = lambda f: build_bag(np.load(f)["features"].astype("f4"), 24, 0)[0]
src = {"resnet50": (FT + "resnet50_a1_in1k", lambda p: bag(f"{FT}cptac_resnet50_a1_in1k/{p}.npz")),  # Phase 6 cache, identical pipeline
       "resnet50_resize": (FT + "resnet50_a1_in1k-resize", lambda p: np.load(f"{FT}cptac2/resnet50_resize/{p}.npz")["features"].astype("f4")),
       "phikon": (FT + "phikon", lambda p: np.load(f"{FT}cptac2/phikon/{p}.npz")["features"].astype("f4"))}
X = {}
for k, (d, cf) in src.items():
    Xt = np.stack([bag(f"{d}/{p}.npz") for p in tr]); Xc = np.stack([cf(p) for p in ids_c])
    assert Xc.shape[1] == 24 and np.isfinite(Xc).all(); X[k] = np.concatenate([Xt, Xc])
sc = pd.DataFrame({"patient_id": ids_c, "label": yc, "slide_type": np.where(man.SeriesDescription == "HE tumor_tissue", "tumor_tagged", "untyped")})
for name, enc, kind in (("M1_abmil_resnet50", "resnet50", "abmil"), ("M5_abmil_phikon", "phikon", "abmil")):
    fn = abmil_base(X[enc], idx, y)
    sc[name + "_seeds"] = [list(map(float, v)) for v in zip(*[fn(tr, te, s)[0] for s in SEEDS])]
    sc[name] = sc[name + "_seeds"].map(np.mean); print(name, flush=True)
for name, enc in (("M2_tilemean_resnet50", "resnet50"), ("M3_tilemean_resnet50_resize", "resnet50_resize"), ("M4_tilemean_phikon", "phikon")):
    sc[name] = tilemean_base(X[enc].mean(1), idx, y)(tr, te, 0)[0]
sc.drop(columns=[c for c in sc if c.endswith("_seeds")]).to_csv(OUT / "scores.csv", index=False)

# reproduction check against Phase 6 (same recipe, same cache): max abs score difference
p6 = pd.read_csv("reports/phase6_external/scores.csv").set_index("patient_id").reindex(ids_c)
repro = {"M1_vs_phase6_abmil_mean": float(np.abs(sc.M1_abmil_resnet50.to_numpy() - p6.abmil_mean.to_numpy()).max()),
         "M2_vs_phase6_tilemean": float(np.abs(sc.M2_tilemean_resnet50.to_numpy() - p6.tilemean.to_numpy()).max()),
         "M1_spearman_vs_phase6": float(pd.Series(sc.M1_abmil_resnet50.to_numpy()).corr(pd.Series(p6.abmil_mean.to_numpy()), method="spearman"))}
chk = [np.load(f"{FT}cptac2/resnet50_center_check/{p}.npz") for p in ids_c]
repro["tile_identity_rel_err_vs_cache_max"] = float(max(float(c["rel_err_vs_cache"]) for c in chk))

oof = pd.read_csv("reports/phase5_fusion/oof_scores_fusion.csv", index_col=0)
oofcol = {"M1_abmil_resnet50": "abmil", "M2_tilemean_resnet50": "tilemean", "M4_tilemean_phikon": "phikon_tm"}
res = {"n": 62, "n_msih": int(yc.sum()), "prevalence": float(yc.mean()), "abmil_cfg": ABMIL_CFG, "reproduction": repro, "models": {}}
sub = {k: sc.slide_type.to_numpy() == k for k in ("tumor_tagged", "untyped")}
for m in oofcol.keys() | {"M3_tilemean_resnet50_resize", "M5_abmil_phikon"}:
    s = sc[m].to_numpy(); a = boot_ci(auroc, yc, s); p = boot_ci(auprc, yc, s)
    r = {"auroc": a, "auprc": p, "calibration": calibration_shift(yc, s), "thresholds": {}, "subgroups": {}}
    thr = {"0.5": 0.5}
    if m in oofcol:
        o = oof[oofcol[m]].to_numpy(); ol = oof["label"].to_numpy(); thr["tcga_oof_youden"] = youden_threshold(ol, o)
        r["tcga_oof"] = calibration_shift(ol, o)
    for tn, t in thr.items():
        r["thresholds"][tn] = {"thr": t, **binary_metrics(yc, s, t),
                               "bal_acc_ci": boot_ci(lambda yy, ss: binary_metrics(yy, ss, t)["bal_acc"], yc, s)[1:],
                               "mcc_ci": boot_ci(lambda yy, ss: binary_metrics(yy, ss, t)["mcc"], yc, s)[1:]}
    for k, mk in sub.items():
        r["subgroups"][k] = {"n": int(mk.sum()), "n_msih": int(yc[mk].sum()), "auroc_point": float(auroc(yc[mk], s[mk]))}
    res["models"][m] = r
    print(m, [round(v, 3) for v in a], flush=True)
json.dump(res, open(OUT / "metrics.json", "w"), indent=1)
