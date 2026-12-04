"""Control for the 'strict is not proxy-free' ablation: remove 24 RANDOM genes from the 40-gene rung-3 panel (instead of the
MSI-prone 24) and compare. Reuses run_genomics_fix.py's folds (repeated_cv(pat,5,3,0,site='tss')), model (make(cols,'lr')),
OOF averaging over repeats and metric (auroc). Writes reports/phase4b/random24_control.csv (+ .md is hand-written)."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.base import clone

from msi.eval.leakage import assert_no_patient_overlap
from msi.eval.metrics import auroc
from msi.eval.splits import average_oof, repeated_cv
from msi.genomics.analysis import MSI_PRONE, r3_without
from msi.genomics.data import design, load_patients
from msi.genomics.models import make
from msi.genomics.panel import PANEL

ap = argparse.ArgumentParser()
ap.add_argument("--draws", type=int, default=200)
ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--jobs", type=int, default=8)
ap.add_argument("--out", default="reports/phase4b")
a = ap.parse_args()
out = Path(a.out)

pat = load_patients(); X, _ = design(pat)
y = pat.set_index("patient_id").label
split = repeated_cv(pat, folds=5, repeats=3, seed=0, site="tss"); assert_no_patient_overlap(split, expected_patients=pat.patient_id)
lab = y.reindex(pat.patient_id).to_numpy()
folds = [(r, d.loc[d.role == "train", "patient_id"].tolist(), d.loc[d.role == "test", "patient_id"].tolist()) for (r, f), d in split.groupby(["repeat", "fold"])]


def job(cols, r, tr, te):
    m = make(cols, "lr").fit(X.loc[tr], y.loc[tr].to_numpy())
    return r, te, m.predict_proba(X.loc[te])[:, 1]


def oof_auroc(cols):
    res = [job(cols, *f) for f in folds]
    return oof_from(res)


def oof_from(res):
    d = pd.DataFrame([(p, r, s) for r, te, ps in res for p, s in zip(te, ps)], columns=["patient_id", "repeat", "score"])
    return auroc(lab, average_oof(d).reindex(pat.patient_id).to_numpy())


rng = np.random.default_rng(a.seed)
panel = list(PANEL); assert len(panel) == 40
draws = [sorted(rng.choice(panel, 24, replace=False).tolist()) for _ in range(a.draws)]
sets = {"full_40": r3_without([]), "msi_prone_24_removed": r3_without(MSI_PRONE)} | {f"random_{i}": r3_without(d) for i, d in enumerate(draws)}
for k, v in sets.items():
    assert len(v) == (40 if k == "full_40" else 16), k

allres = Parallel(n_jobs=a.jobs, verbose=1)(delayed(job)(cols, *f) for cols in sets.values() for f in folds)
n = len(folds)
au = {k: oof_from(allres[i * n:(i + 1) * n]) for i, k in enumerate(sets)}

rows = [{"set": k, "n_features": len(sets[k]), "auroc": au[k], "removed": "" if k == "full_40" else
         ";".join(MSI_PRONE if k == "msi_prone_24_removed" else draws[int(k.split("_")[1])])} for k in sets]
pd.DataFrame(rows).to_csv(out / "random24_control.csv", index=False)

r = np.array([au[k] for k in sets if k.startswith("random_")]); obs = au["msi_prone_24_removed"]
summ = {"draws": len(r), "seed": a.seed, "full_40": au["full_40"], "msi_prone_removed": obs, "mean": r.mean(), "sd": r.std(ddof=1),
        "p2.5": np.percentile(r, 2.5), "p50": np.percentile(r, 50), "p97.5": np.percentile(r, 97.5), "min": r.min(), "max": r.max(),
        "frac_le_observed": float((r <= obs + 1e-12).mean()), "n_le_observed": int((r <= obs + 1e-12).sum()),
        "n_overlap_with_msi_prone_set_mean": float(np.mean([len(set(d) & set(MSI_PRONE)) for d in draws]))}
print(json.dumps(summ, indent=1, default=float))
