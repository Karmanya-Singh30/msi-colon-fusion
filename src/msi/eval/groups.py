"""Site (TSS) helpers: per-site metric, leave-site-out split, inner split for stacking."""
import numpy as np
import pandas as pd
from sklearn.model_selection import GroupKFold, StratifiedKFold

from .ids import normalise_series
from .metrics import auroc


def tss_of(patient_id: str) -> str:
    """Tissue source site: characters 6-7 of a TCGA barcode (TCGA-XX-YYYY)."""
    p = str(patient_id)
    if not p.upper().startswith("TCGA-") or len(p) < 12:
        raise ValueError(f"not a TCGA patient barcode: {p!r}")
    return p[5:7].upper()


def per_group_auroc(df: pd.DataFrame, group="site", label="label", score="score", min_n=10) -> pd.DataFrame:
    """AUROC per group; groups with <min_n patients or one class get NaN (reported, not hidden)."""
    rows = []
    for g, d in df.groupby(group):
        ok = len(d) >= min_n and d[label].nunique() == 2
        rows.append((g, len(d), int(d[label].sum()), auroc(d[label], d[score]) if ok else np.nan))
    return pd.DataFrame(rows, columns=[group, "n", "n_pos", "auroc"])


def leave_site_out(patients: pd.DataFrame, folds=5, label="label") -> pd.DataFrame:
    """Whole sites held out together (GroupKFold on TSS). Raises if a test fold lacks a class."""
    pid = normalise_series(patients["patient_id"]).to_numpy()
    if len(set(pid)) != len(pid):
        raise ValueError("patient_id must be unique after normalisation")
    if patients[label].isna().any():
        raise ValueError("NaN in label")
    groups = np.array([tss_of(p) for p in pid])
    y = patients[label].to_numpy()
    rows = []
    for f, (tr, te) in enumerate(GroupKFold(folds).split(pid, y, groups)):
        if len(set(y[te])) < 2 or len(set(y[tr])) < 2:
            raise ValueError(f"fold {f} has a single class; use fewer folds")
        rows += [(0, f, p, "train") for p in pid[tr]] + [(0, f, p, "test") for p in pid[te]]
    return pd.DataFrame(rows, columns=["repeat", "fold", "patient_id", "role"])


def inner_oof_split(train: pd.DataFrame, folds=5, seed=0, label="label") -> pd.DataFrame:
    """Inner patient-level split inside one outer train set, for stacking/late-fusion weights.

    Returns (fold, patient_id, role); fit the stacker on inner out-of-fold scores only.
    """
    pid = normalise_series(train["patient_id"]).to_numpy()
    y = train[label]
    if len(set(pid)) != len(pid):
        raise ValueError("patient_id must be unique after normalisation")
    if y.isna().any() or set(y.unique()) - {0, 1} or y.sum() < folds:
        raise ValueError("labels must be 0/1 with at least `folds` positives")
    rows = []
    skf = StratifiedKFold(folds, shuffle=True, random_state=int(np.random.SeedSequence([seed, 99]).generate_state(1)[0]))
    for f, (tr, te) in enumerate(skf.split(pid, train[label].to_numpy())):
        rows += [(f, p, "train") for p in pid[tr]] + [(f, p, "test") for p in pid[te]]
    return pd.DataFrame(rows, columns=["fold", "patient_id", "role"])


def tile_count_report(tiles: pd.DataFrame, patients: pd.DataFrame, split="split", label="label") -> pd.DataFrame:
    """Tiles per patient by split and class; patients with zero tiles are listed with count 0."""
    n = tiles.assign(patient_id=normalise_series(tiles["patient_id"])).groupby("patient_id").size()
    if set(n.index) - set(normalise_series(patients["patient_id"])):
        raise ValueError("tiles belong to patients missing from the patient table")
    p = patients.assign(patient_id=normalise_series(patients["patient_id"])).set_index("patient_id")
    p["n_tiles"] = n.reindex(p.index).fillna(0).astype(int)
    return p.groupby([split, label])["n_tiles"].agg(["count", "min", "median", "max", lambda s: int((s == 0).sum())]).rename(columns={"<lambda_0>": "zero_tile"})
