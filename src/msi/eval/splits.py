"""Repeated patient-level cross-validation. One row per patient, so a patient can never be split."""
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold

from .ids import normalise_series


def repeated_cv(patients: pd.DataFrame, folds=5, repeats=3, seed=0, label="label", site=None) -> pd.DataFrame:
    """Return rows (repeat, fold, patient_id, role). `patients` has unique `patient_id`, `label`, optional `site`.

    Stratified by label; if `site` is given, by site+label, but any site+label group with fewer
    than `folds` patients falls back to label only (so rare sites are not balanced).
    """
    patients = patients.assign(patient_id=normalise_series(patients["patient_id"]))
    if patients["patient_id"].duplicated().any():
        raise ValueError("patient_id must be unique after normalisation (case, spaces, underscore, 12 chars): one row per patient")
    if set(patients[label].dropna().unique()) - {0, 1, False, True} or patients[label].sum() < folds:
        raise ValueError("labels must be 0/1 with at least `folds` positives")
    if patients["patient_id"].str.upper().duplicated().any():
        raise ValueError("patient ids differ only by case")
    if patients[label].isna().any() or (site is not None and patients[site].isna().any()):
        raise ValueError("NaN in label or site")
    pid = patients["patient_id"].to_numpy()
    strata = patients[label].astype(str)
    if site is not None:
        key = patients[site].astype(str) + "|" + strata
        strata = key.where(key.map(key.value_counts()) >= folds, strata)
    rows = []
    for r in range(repeats):
        skf = StratifiedKFold(folds, shuffle=True, random_state=int(np.random.SeedSequence([seed, r]).generate_state(1)[0]))
        for f, (tr, te) in enumerate(skf.split(pid, strata.to_numpy())):
            rows += [(r, f, p, "train") for p in pid[tr]] + [(r, f, p, "test") for p in pid[te]]
    return pd.DataFrame(rows, columns=["repeat", "fold", "patient_id", "role"])


def average_oof(oof: pd.DataFrame) -> pd.Series:
    """Average out-of-fold scores over repeats: one score per patient (primary-endpoint aggregation).

    `oof` has columns patient_id, repeat, score with exactly one row per patient and repeat.
    """
    if not np.isfinite(oof["score"].astype(float)).all():
        raise ValueError("non-finite out-of-fold score")
    if oof.groupby("patient_id")["repeat"].nunique().nunique() != 1:
        raise ValueError("patients have different numbers of repeats")
    if oof.duplicated(["patient_id", "repeat"]).any():
        raise ValueError("more than one out-of-fold score for a patient in the same repeat")
    return oof.groupby("patient_id")["score"].mean()
