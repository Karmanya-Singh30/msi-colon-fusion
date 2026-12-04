"""Leakage-ladder forest plot: every rung with its 95% CI (patient bootstrap). Rungs 1-2 from reports/phase3, 3-6 from reports/phase4."""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

ex = json.load(open("reports/phase3/image_extras.json"))
lad = pd.read_csv("reports/phase4/ladder.csv").set_index("model")
rows = [("1 Image, tile-level split (WRONG on purpose)", *ex["rung1_tile_split_auroc"]),
        ("2 Image, patient-level split (tile logistic)", *ex["rung2_patient_split_tile_logistic_auroc"])]
for lab, m in [("3 Genomics strict: driver panel", "r3_lr"), ("4 Genomics strict expression (top-500 var)", "r4_lr"),
               ("5 Biology-inclusive: panel + BRAF", "r5_lr"), ("6 Forbidden control: + TMB, MMR genes", "r6_lr"),
               ("Primary strict (inner-CV choice of 3/4)", "primary_strict")]:
    rows.append((lab, lad.loc[m, "auroc"], lad.loc[m, "auroc_lo"], lad.loc[m, "auroc_hi"]))
df = pd.DataFrame(rows, columns=["rung", "auroc", "lo", "hi"])
df.to_csv("reports/figures/ladder_table.csv", index=False)
fig, ax = plt.subplots(figsize=(8, 3.8))
y = range(len(df))[::-1]
ax.errorbar(df.auroc, list(y), xerr=[df.auroc - df.lo, df.hi - df.auroc], fmt="o", color="#1f4e79", capsize=3)
ax.set_yticks(list(y)); ax.set_yticklabels(df.rung, fontsize=8)
ax.axvline(0.5, color="grey", ls=":", lw=1); ax.set_xlim(0.45, 1.0)
ax.set_xlabel("Patient-level AUROC (95% CI over patients; n=423, 63 MSI-H)")
ax.set_title("Leakage ladder: how much of the score is leakage or proxy", fontsize=10)
fig.tight_layout(); fig.savefig("reports/figures/ladder.png", dpi=160)
print(df.round(3).to_string(index=False))
