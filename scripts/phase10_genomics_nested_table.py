"""Thresholded metrics for image-only and fusion with truly nested (inner-CV, training-fold-only) Youden cut-offs."""
import numpy as np
import pandas as pd

from msi.analysis2.core import boot_repeat_metrics
from msi.eval.bootstrap import boot_ci
from msi.eval.metrics import auprc, auroc
from msi.genomics.data import load_patients

out = "reports/phase10_genomics/"
pat = load_patients(); ids = pat.patient_id.tolist(); y = pat.label.to_numpy()
L = pd.read_csv(out + "nested_thresholds_long.csv")
rows = []
for name, sc, th in (("image", "abmil", "thr_image"), ("fusion", "fusion", "thr_fusion"), ("genomics (rung 3)", "gen", None)):
    S = L.pivot(index="patient_id", columns="repeat", values=sc).reindex(ids).to_numpy()
    r = {"model": name, "threshold": "inner-CV (nested)" if th else "no cut-off (scores only)"}
    for k, f in (("auroc", auroc), ("auprc", auprc)):
        r[k], r[k + "_lo"], r[k + "_hi"] = boot_ci(f, y, S.mean(1))
    if th:
        P = (S >= L.pivot(index="patient_id", columns="repeat", values=th).reindex(ids).to_numpy()).astype(int)
        t = boot_repeat_metrics(y, P).set_index("metric")
        for k in t.index:
            r[k], r[k + "_lo"], r[k + "_hi"] = t.loc[k, ["value", "lo", "hi"]]
    rows.append(r)
d = pd.DataFrame(rows); d.to_csv(out + "a2_nested_image_fusion.csv", index=False)
pd.set_option("display.width", 250); print(d.round(3).T.to_string())
