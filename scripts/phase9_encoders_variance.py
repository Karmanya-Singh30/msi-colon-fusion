"""Part 1: bag-sampling-seed variance of image-only AUROC, ResNet-50 (primary) vs Phikon, tile-mean and declared ABMIL.
Same harness as the primary runs: repeated_cv(pat,5,3,seed=0,site='tss'), OOF averaged over 3 repeats, N=24 bags (msi.data.bags.build_bag),
ABMIL_CFG via abmil_base with model seed 10*r+f (fixed schedule; only the BAG seed varies). Extra control: bag seed 0 with 5 model-seed offsets,
to separate training noise from bag sampling. Writes reports/phase9_encoders/variance_*.csv/json."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from msi.data.bags import build_bag  # noqa: E402
from msi.eval.bootstrap import paired_boot  # noqa: E402
from msi.eval.ids import normalise_series  # noqa: E402
from msi.eval.metrics import auroc  # noqa: E402
from msi.eval.splits import average_oof, repeated_cv  # noqa: E402
from msi.fusion.bases import abmil_base, tilemean_base  # noqa: E402

import torch  # noqa: E402
torch.set_num_threads(1)  # default threads oversubscribe the CPU on this box (3.4x slower per ABMIL epoch); numerics unchanged up to float order
N, NSEED, NCTRL = 24, 10, 5
FEAT = {"resnet50": "D:/Data/msi-colon/features/resnet50_a1_in1k", "phikon": "D:/Data/msi-colon/features/phikon"}
OUT = Path("reports/phase9_encoders"); OUT.mkdir(parents=True, exist_ok=True)
pat = pd.read_csv("D:/Data/msi-colon/tables/patients.csv").assign(patient_id=lambda d: normalise_series(d.patient_id)).rename(columns={"image_label": "label"})
ids = list(pat.patient_id); y = pat.label.to_numpy(); idx = {p: i for i, p in enumerate(ids)}
sp = repeated_cv(pat, 5, 3, 0, site="tss")
folds = [(r, f, d.loc[d.role == "train", "patient_id"].tolist(), d.loc[d.role == "test", "patient_id"].tolist()) for (r, f), d in sp.groupby(["repeat", "fold"])]


def cv_auc(fn, off=0):
    oof = []
    for r, f, tr, te in folds:
        oof += [(p, r, v) for p, v in zip(te, fn(tr, te, 10 * r + f + off)[0])]
    sc = average_oof(pd.DataFrame(oof, columns=["patient_id", "repeat", "score"])).reindex(ids)
    return auroc(y, sc.to_numpy()), sc.to_numpy()


rows, scores = [], {}
for enc, d in FEAT.items():
    raw = [np.load(f"{d}/{p}.npz")["features"].astype("f4") for p in ids]
    for s in range(NSEED):
        X = np.stack([build_bag(a, N, s)[0] for a in raw])
        for meth, fn in (("tilemean", tilemean_base(X.mean(1), idx, y)), ("abmil", abmil_base(X, idx, y))):
            a, sc = cv_auc(fn); scores[(enc, meth, s)] = sc
            rows.append(dict(encoder=enc, method=meth, bag_seed=s, model_offset=0, auroc=a)); print(rows[-1], flush=True)
        if s == 0:  # control: same bag (seed 0), different ABMIL training seeds
            for o in range(1, NCTRL):
                a, _ = cv_auc(abmil_base(X, idx, y), off=100 * o)
                rows.append(dict(encoder=enc, method="abmil_bag0", bag_seed=0, model_offset=o, auroc=a)); print(rows[-1], flush=True)
df = pd.DataFrame(rows); df.to_csv(OUT / "variance_auroc.csv", index=False)
np.savez(OUT / "variance_oof.npz", **{f"{e}|{m}|{s}": v for (e, m, s), v in scores.items()})

summ, rng = {}, np.random.default_rng(0)
g = df[df.model_offset == 0].groupby(["encoder", "method"]).auroc
for (e, m), v in g:
    summ[f"{e}|{m}"] = dict(mean=v.mean(), sd=v.std(ddof=1), min=v.min(), max=v.max(), bag0=float(v.iloc[0]), n=len(v))
for e in FEAT:
    c = df[(df.encoder == e) & (df.method == "abmil_bag0")].auroc.tolist() + [df[(df.encoder == e) & (df.method == "abmil") & (df.bag_seed == 0)].auroc.iloc[0]]
    summ[f"{e}|abmil_bag0_modelseeds"] = dict(mean=np.mean(c), sd=np.std(c, ddof=1), min=min(c), max=max(c), n=len(c))
for m in ("tilemean", "abmil"):
    d = np.array([df[(df.encoder == "phikon") & (df.method == m) & (df.bag_seed == s)].auroc.iloc[0] - df[(df.encoder == "resnet50") & (df.method == m) & (df.bag_seed == s)].auroc.iloc[0] for s in range(NSEED)])
    bm = [rng.choice(d, len(d)).mean() for _ in range(10000)]
    ens = {e: np.mean([scores[(e, m, s)] for s in range(NSEED)], 0) for e in FEAT}
    pb = paired_boot(auroc, y, ens["phikon"], ens["resnet50"])
    summ[f"phikon_minus_resnet50|{m}"] = dict(per_seed=d.tolist(), mean=d.mean(), sd=d.std(ddof=1), seed_boot_ci=[np.percentile(bm, 2.5), np.percentile(bm, 97.5)],
                                              min=d.min(), max=d.max(), n_seeds_positive=int((d > 0).sum()), seedavg_scores_patient_paired_boot=pb)
json.dump(summ, open(OUT / "variance_summary.json", "w"), indent=1, default=float); print(json.dumps(summ, indent=1, default=float))
