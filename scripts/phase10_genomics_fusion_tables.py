"""Phase 10, analysis 6 tables from fusion_tmb_oof_scores.csv (paired bootstrap, same patients, 2000 resamples, seed 0)."""
from pathlib import Path

import pandas as pd

from msi.eval.bootstrap import boot_ci, paired_boot
from msi.eval.metrics import auprc, auroc

out = Path("reports/phase10_genomics")
S = pd.read_csv(out / "fusion_tmb_oof_scores.csv").set_index("patient_id")
y = S.label.to_numpy()
rows = [{"model": m, **{f"{k}{s}": v for k, f in (("auroc", auroc), ("auprc", auprc)) for s, v in zip(("", "_lo", "_hi"), boot_ci(f, y, S[m].to_numpy()))}}
        for m in S.columns if m != "label"]
pd.DataFrame(rows).to_csv(out / "a6_models.csv", index=False)
pairs = [("fuse_abmil_tmb", "abmil", "primary"), ("fuse_abmil_gen", "abmil", "context"), ("fuse_abmil_gen_tmb", "fuse_abmil_tmb", "secondary"),
         ("fuse_abmil_gen", "fuse_abmil_tmb", "secondary"), ("fuse_abmil_gen", "gen", "context"), ("fuse_abmil_tmb", "tmb", "context"),
         ("fuse_tm_tmb", "tilemean", "secondary"), ("fuse_tm_gen", "fuse_tm_tmb", "secondary")]
pd.DataFrame([{"A": a, "B": b, "tier": t, "metric": k, **paired_boot(f, y, S[a].to_numpy(), S[b].to_numpy())}
              for a, b, t in pairs for k, f in (("auroc", auroc), ("auprc", auprc))]).to_csv(out / "a6_paired.csv", index=False)
c = pd.read_csv(out / "fusion_tmb_stack_coefs.csv")
c.drop(columns=["repeat", "fold"]).groupby("stack").agg(["mean", "std"]).to_csv(out / "a6_stack_coefs.csv")
pd.set_option("display.width", 250)
print(pd.read_csv(out / "a6_models.csv").round(3).to_string()); print(pd.read_csv(out / "a6_paired.csv").round(3).to_string())
print(pd.read_csv(out / "a6_stack_coefs.csv").round(3).to_string())
