"""Short-bag sensitivity (exclude patients with <24 tiles) for the declared primary image models, and per-site tables with a minimum-positives rule."""
import json

import pandas as pd

from msi.eval.bootstrap import boot_ci
from msi.eval.ids import normalise_series
from msi.eval.metrics import auroc

pat = pd.read_csv("D:/Data/msi-colon/tables/patients.csv").assign(patient_id=lambda d: normalise_series(d.patient_id))
short = set(pat.loc[pat.n_tiles < 24, "patient_id"])
f = pd.read_csv("reports/phase5_fusion/oof_scores_fusion.csv").set_index("patient_id")
keep = ~f.index.isin(short)
out = {"n_short": len(short), "n_kept": int(keep.sum()), "n_pos_kept": int(f.label[keep].sum())}
for m in ["abmil", "tilemean", "gen", "fuse_abmil_gen"]:
    out[m] = {"all": boot_ci(auroc, f.label, f[m]), "excluding_short_bags": boot_ci(auroc, f.label[keep], f[m][keep])}
json.dump(out, open("reports/phase3/short_bag_sensitivity.json", "w"), indent=1); print(json.dumps(out, indent=1))
for fn in ["reports/phase3/abmil_per_site.csv", "reports/phase3/tilemean_per_site.csv"]:
    d = pd.read_csv(fn); d["low_pos"] = d.n_pos < 3
    d.loc[d.low_pos, "auroc"] = float("nan")
    d.to_csv(fn.replace(".csv", "_minpos3.csv"), index=False)
    print(fn, "sites with >=3 positives and AUROC:", int(d.auroc.notna().sum()), "of", len(d))
