"""Nested late fusion. For one outer fold: inner OOF scores (outer-train patients only) -> stacker -> refit bases on
full outer-train -> score outer test -> apply stacker. The outer test ids are only ever passed to the final refit's predict step.

A base model is a callable fit_score(train_ids, test_ids, seed) -> (scores in (0,1) for test_ids, extra array or None).
"""
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from msi.eval.groups import inner_oof_split


def logit(p, eps=1e-6):
    p = np.clip(np.asarray(p, float), eps, 1 - eps)
    return np.log(p / (1 - p))


def fit_stacker(inner_oof: pd.DataFrame, y, cols, C=0.1):
    """Logistic stack on logits of inner OOF scores (standardised on these rows only). Strong L2 (C=0.1)."""
    return make_pipeline(StandardScaler(), LogisticRegression(C=C, max_iter=1000)).fit(logit(inner_oof[cols].to_numpy()), y)


def inner_oof_scores(bases: dict, train_ids, y: pd.Series, seed, folds=3) -> pd.DataFrame:
    """Out-of-fold score per outer-train patient for every base model (fit and scored inside the outer-train set)."""
    tr = pd.DataFrame({"patient_id": list(train_ids), "label": y.loc[list(train_ids)].to_numpy()})
    sp = inner_oof_split(tr, folds=folds, seed=seed)
    out = pd.DataFrame(index=pd.Index(train_ids, name="patient_id"), columns=list(bases), dtype=float)
    for f, d in sp.groupby("fold"):
        itr, ite = d.loc[d.role == "train", "patient_id"].tolist(), d.loc[d.role == "test", "patient_id"].tolist()
        for name, fn in bases.items():
            out.loc[ite, name] = fn(itr, ite, 100 * seed + f)[0]
    assert not out.isna().any().any()
    return out


def run_outer_fold(bases: dict, stackers: dict, train_ids, test_ids, y: pd.Series, seed, folds=3):
    """stackers: name -> list of base names. Returns (test score table, coef table, extras dict name->array)."""
    train_ids, test_ids = list(train_ids), list(test_ids)
    assert not set(train_ids) & set(test_ids)
    inner = inner_oof_scores(bases, train_ids, y, seed, folds)
    ytr = y.loc[train_ids].to_numpy()
    test, extras = pd.DataFrame(index=pd.Index(test_ids, name="patient_id")), {}
    for n, fn in bases.items():
        test[n], extras[n] = fn(train_ids, test_ids, seed)
    coefs = []
    for sname, cols in stackers.items():
        st = fit_stacker(inner, ytr, cols)
        test[sname] = st.predict_proba(logit(test[cols].to_numpy()))[:, 1]
        coefs.append({"stack": sname, **{f"coef_{c}": v for c, v in zip(cols, st[-1].coef_[0])}, "intercept": st[-1].intercept_[0]})
    return test, pd.DataFrame(coefs), extras
