"""Floor baselines and an end-to-end runner over the repeated-CV harness."""
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline

from .bootstrap import boot_ci
from .ids import normalise_series
from .metrics import auroc
from .splits import average_oof, repeated_cv


def run_baseline(patients: pd.DataFrame, X: np.ndarray | None = None, kind="dummy", folds=5, repeats=3, seed=0):
    """Out-of-fold patient-level AUROC for `dummy` (prevalence) or `tilemean` (logistic on per-patient mean features).

    `X` rows align with `patients` rows (one mean tile feature vector per patient). Returns ((auroc, lo, hi), per-patient score).
    """
    if kind not in ("dummy", "tilemean"):
        raise ValueError(f"unknown baseline kind {kind!r}")
    if kind == "tilemean" and (X is None or len(X) != len(patients)):
        raise ValueError("tilemean needs X with one row per patient")
    pat = patients.assign(patient_id=normalise_series(patients["patient_id"])).reset_index(drop=True)
    idx = {p: i for i, p in enumerate(pat["patient_id"])}
    y = pat["label"].to_numpy()
    split = repeated_cv(pat, folds, repeats, seed, site=next((c for c in ("site", "tss") if c in pat), None))
    oof = []
    for (r, f), d in split.groupby(["repeat", "fold"]):
        tr = [idx[p] for p in d.loc[d.role == "train", "patient_id"]]
        te_ids = d.loc[d.role == "test", "patient_id"].tolist()
        te = [idx[p] for p in te_ids]
        if kind == "dummy":
            s = np.zeros(len(te))  # constant score: exactly chance (per-fold prevalence would anti-correlate with the test label)
        else:
            m = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=1000)).fit(X[tr], y[tr])
            s = m.predict_proba(X[te])[:, 1]
        oof += [(p, r, v) for p, v in zip(te_ids, s)]
    sc = average_oof(pd.DataFrame(oof, columns=["patient_id", "repeat", "score"]))
    yy = pat.set_index("patient_id").loc[sc.index, "label"].to_numpy()
    return boot_ci(auroc, yy, sc.to_numpy()), sc
