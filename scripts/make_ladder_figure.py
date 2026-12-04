"""Leakage-ladder forest plot: every rung with its 95% CI (patient bootstrap).
Rungs 1-2 from reports/phase3, 3-6 from reports/phase4, extra points from reports/phase4b (TMB alone has no CI)."""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

ex = json.load(open("reports/phase3/image_extras.json"))
lad = pd.read_csv("reports/phase4/ladder.csv").set_index("model")
lb = pd.read_csv("reports/phase4b/ladder_all.csv").set_index("model")
tmb = pd.read_csv("reports/phase4b/implicit_tmb.csv").set_index("model").loc["TMB_log1p alone", "auroc_raw"]
S = "strict (no direct label-defining"+chr(10)+"features; still proxy-bearing)"
rows = [("1 Image, tile split (WRONG on purpose)", *ex["rung1_tile_split_auroc"]),
        ("2 Image, patient-level split (tile logistic)", *ex["rung2_patient_split_tile_logistic_auroc"])]
for lab, m in [(f"3 Genomics {S}: driver panel", "r3_lr")]:
    rows.append((lab, lad.loc[m, "auroc"], lad.loc[m, "auroc_lo"], lad.loc[m, "auroc_hi"]))
rows.append(("3b Rung 3 without 24 MSI-prone\ngenes (post hoc)", *lb.loc["r3_noMSIprone_lr", ["auroc", "lo", "hi"]]))
for lab, m in [(f"4 Genomics {S}: expr. top-500", "r4_lr")]:
    rows.append((lab, lad.loc[m, "auroc"], lad.loc[m, "auroc_lo"], lad.loc[m, "auroc_hi"]))
rows.append(("4b Rung 4 strict-consistent\n(plan exclusions; post hoc)", *lb.loc["r4sc_lr", ["auroc", "lo", "hi"]]))
for lab, m in [("5 Biology-inclusive: panel + BRAF", "r5_lr"), ("6 Forbidden control: + TMB, MMR genes", "r6_lr"),
               ("Primary strict (inner-CV choice of 3/4)", "primary_strict")]:
    rows.append((lab, lad.loc[m, "auroc"], lad.loc[m, "auroc_lo"], lad.loc[m, "auroc_hi"]))
rows.append(("TMB alone (point estimate, no CI)", tmb, float("nan"), float("nan")))
df = pd.DataFrame(rows, columns=["rung", "auroc", "lo", "hi"])
df.to_csv("reports/figures/ladder_table.csv", index=False)
fig, ax = plt.subplots(figsize=(10.5, 6.2))
y = list(range(len(df)))[::-1]
ci = df.dropna(subset=["lo"]); yc = [yy for yy, l in zip(y, df.lo) if l == l]
ax.errorbar(ci.auroc, yc, xerr=[ci.auroc - ci.lo, ci.hi - ci.auroc], fmt="o", color="#1f4e79", capsize=3)
ax.plot([tmb], [y[-1]], "D", color="#a33")
ax.set_yticks(y); ax.set_yticklabels(df.rung, fontsize=7.5)
ax.axvline(0.5, color="grey", ls=":", lw=1); ax.set_xlim(0.45, 1.0)
ax.set_xlabel("Patient-level AUROC (95% CI over patients; n=423, 63 MSI-H)")
fig.suptitle("Leakage ladder: AUROC by feature set (strict rungs still carry MSI/hypermutation proxies)", fontsize=10, x=0.5)
fig.text(0.01, 0.01, "Rungs 1-2 use a tile-level logistic on ResNet-50 features (single seed) and are NOT comparable to the tile-mean (0.800) or ABMIL models.\n"
         "3b, 4b, TMB alone are post hoc (reports/phase4b); TMB alone is a point estimate with no CI.", fontsize=7, va="bottom")
fig.subplots_adjust(left=0.4, right=0.97, bottom=0.17, top=0.92); fig.savefig("reports/figures/ladder.png", dpi=160)
print(df.round(3).to_string(index=False))
