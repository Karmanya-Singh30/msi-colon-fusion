"""Nested late fusion (image x strict genomics rung 3 logistic), comparisons, per-site, stack coefficients, triage."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from msi.data.bags import build_bag
from msi.eval.bootstrap import boot_ci, paired_boot
from msi.eval.groups import per_group_auroc
from msi.eval.leakage import assert_no_patient_overlap, forbidden_features
from msi.eval.metrics import auprc, auroc, sens_at_90
from msi.eval.splits import average_oof, repeated_cv
from msi.fusion.bases import abmil_base, genomics_base, tilemean_base
from msi.fusion.nested import logit, run_outer_fold
from msi.genomics.data import clean_expression_genes, design, load_patients
from msi.genomics.models import make
from msi.genomics.panel import rung_features

ap = argparse.ArgumentParser()
ap.add_argument("--res", default="D:/Data/msi-colon/features/resnet50_a1_in1k")
ap.add_argument("--phikon", default="D:/Data/msi-colon/features/phikon")
ap.add_argument("--n", type=int, default=24)
ap.add_argument("--repeats", type=int, default=3)
ap.add_argument("--out", default="reports/phase5_fusion")
a = ap.parse_args()
out = Path(a.out); out.mkdir(parents=True, exist_ok=True)

pat = load_patients()
ids = pat.patient_id.tolist()
idx = {p: i for i, p in enumerate(ids)}
y = pat.label.to_numpy()
ys = pat.set_index("patient_id").label


def bags(path):
    return np.stack([build_bag(np.load(f"{path}/{p}.npz")["features"].astype("f4"), a.n, 0)[0] for p in ids])


Xr, Xp = bags(a.res), bags(a.phikon)
Xdf, _ = design(pat)
F3 = rung_features(clean_expression_genes(Xdf[[c for c in Xdf.columns if c.endswith("_expr")]]))[3]
assert not forbidden_features(F3)
bases = {"abmil": abmil_base(Xr, idx, y), "tilemean": tilemean_base(Xr.mean(1), idx, y),
         "phikon_tm": tilemean_base(Xp.mean(1), idx, y), "gen": genomics_base(make(F3, "lr"), Xdf, ys)}
stackers = {"fuse_abmil_gen": ["abmil", "gen"], "fuse_tm_gen": ["tilemean", "gen"], "fuse_phikon_gen": ["phikon_tm", "gen"]}

split = repeated_cv(pat, folds=5, repeats=a.repeats, seed=0, site="tss")
assert_no_patient_overlap(split, expected_patients=pat.patient_id)
rows, coefs = [], []
for (r, f), d in split.groupby(["repeat", "fold"]):
    tr, te = d.loc[d.role == "train", "patient_id"].tolist(), d.loc[d.role == "test", "patient_id"].tolist()
    t, c, ex = run_outer_fold(bases, stackers, tr, te, ys, seed=1000 * r + f)
    t["repeat"], t["fold"], t["ent"] = r, f, ex["abmil"]
    rows.append(t.reset_index()); coefs.append(c.assign(repeat=r, fold=f))
    print(r, f, "done", flush=True)
long = pd.concat(rows); coefs = pd.concat(coefs)
long.to_csv(out / "oof_long.csv", index=False); coefs.to_csv(out / "stack_coefs.csv", index=False)

models = ["abmil", "gen", "fuse_abmil_gen", "tilemean", "fuse_tm_gen", "phikon_tm", "fuse_phikon_gen"]
S = pd.DataFrame({m: average_oof(long[["patient_id", "repeat", m]].rename(columns={m: "score"})).reindex(ids) for m in models})
assert S.notna().all().all() and len(S) == len(pat) == 423
S.insert(0, "label", y); S.to_csv(out / "oof_scores_fusion.csv")
tab = []
for m in models:
    r = {"model": m}
    for k, fn in (("auroc", auroc), ("auprc", auprc), ("sens90", sens_at_90)):
        r[k], r[k + "_lo"], r[k + "_hi"] = boot_ci(fn, y, S[m].to_numpy())
    tab.append(r)
pd.DataFrame(tab).to_csv(out / "models.csv", index=False)
pairs = [("fuse_abmil_gen", "abmil", "PRIMARY"), ("fuse_abmil_gen", "gen", "key"), ("abmil", "gen", "context"),
         ("fuse_tm_gen", "tilemean", "secondary"), ("fuse_tm_gen", "gen", "secondary"),
         ("fuse_phikon_gen", "phikon_tm", "exploratory"), ("fuse_phikon_gen", "gen", "exploratory"),
         ("fuse_abmil_gen", "fuse_tm_gen", "secondary"), ("abmil", "tilemean", "context")]
cmp = pd.DataFrame([{"A": A, "B": B, "tier": t, **paired_boot(auroc, y, S[A].to_numpy(), S[B].to_numpy())} for A, B, t in pairs])
cmp.to_csv(out / "comparisons.csv", index=False)
ps = pd.concat([per_group_auroc(pd.DataFrame({"site": pat.tss, "label": y, "score": S[m].to_numpy()}), min_n=10).assign(model=m)
                for m in models])
ps.to_csv(out / "per_site_auroc.csv", index=False)
wide = ps.pivot(index="site", columns="model", values="auroc").dropna(how="all")
ev = wide.index.tolist()
# stack coefficient stability across the 15 outer folds
cs = coefs.melt(id_vars=["stack", "repeat", "fold"]).groupby(["stack", "variable"]).value.agg(
    mean="mean", sd="std", min="min", max="max", frac_pos=lambda v: float((v > 0).mean())).reset_index()
cs.to_csv(out / "stack_coef_summary.csv", index=False)

# triage on the primary fusion (abmil+gen): uncertainty = variance of fused logit across repeats, attention entropy
pv = long.assign(lg=logit(long.fuse_abmil_gen)).groupby("patient_id").agg(var_rep=("lg", "var"), ent=("ent", "mean")).reindex(ids)
sc = S.fuse_abmil_gen.to_numpy()
rk = lambda v: pd.Series(v).rank().to_numpy()
unc = {"repeat_variance": pv.var_rep.to_numpy(), "attention_entropy": pv.ent.to_numpy(),
       "combined_rank": rk(pv.var_rep) + rk(pv.ent)}
rng = np.random.default_rng(0)
tri = []
for cov in [0, .1, .2, .3, .4, .5]:
    k = int(round(cov * len(y)))
    for name, u in unc.items():
        keep = np.argsort(u)[: len(y) - k]  # refer the k most uncertain
        yk, sk = y[keep], sc[keep]
        tri.append(dict(rule=name, referred_frac=cov, n_remaining=len(keep), pos_remaining=int(yk.sum()),
                        sens90_remaining=sens_at_90(yk, sk), auroc_remaining=auroc(yk, sk)))
    rs = []
    for _ in range(200):
        keep = rng.permutation(len(y))[: len(y) - k]
        if 0 < y[keep].sum() < len(keep):
            rs.append((sens_at_90(y[keep], sc[keep]), y[keep].sum()))
    tri.append(dict(rule="random(mean of 200)", referred_frac=cov, n_remaining=len(y) - k, pos_remaining=float(np.mean([p for _, p in rs])),
                    sens90_remaining=float(np.mean([s for s, _ in rs])), auroc_remaining=np.nan))
pd.DataFrame(tri).to_csv(out / "triage_risk_coverage.csv", index=False)
json.dump({"n": len(y), "n_msih": int(y.sum()), "n_evaluable_sites": len(ev), "sites": ev, "abmil_cfg": "epochs25 wd1e-2 d_h32 drop0.5 lr2e-4",
           "bag_n": a.n, "repeats": a.repeats}, open(out / "summary.json", "w"), indent=1)
pd.set_option("display.width", 220)
print(pd.DataFrame(tab).round(3).to_string()); print(cmp.round(3).to_string()); print(cs.round(3).to_string())
print(pd.DataFrame(tri).round(3).to_string()); print(len(ev), "evaluable sites")
