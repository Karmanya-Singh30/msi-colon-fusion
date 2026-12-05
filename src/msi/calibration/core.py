"""Calibration, decision-curve and Mondrian split-conformal helpers for out-of-fold patient scores.

Protocol (see reports/phase9_calibration/README.md): inside one CV repeat every patient has exactly one
out-of-fold score. For test fold k, the calibration set is the patients of the OTHER folds of the same repeat.
"""
import numpy as np
import pandas as pd
from sklearn.isotonic import IsotonicRegression
from sklearn.linear_model import LogisticRegression

__all__ = ["brier", "ece", "reliability", "fit_platt", "fit_isotonic", "cv_splits", "recalibrate_oof",
           "net_benefit", "conformal_threshold", "mondrian_sets"]
EPS = 1e-6


def _logit(p):
    p = np.clip(np.asarray(p, float), EPS, 1 - EPS)
    return np.log(p / (1 - p))


def brier(y, p) -> float:
    return float(np.mean((np.asarray(p, float) - np.asarray(y, float)) ** 2))


def _bins(p, n_bins, mode):
    if mode == "width":
        return np.clip((np.asarray(p) * n_bins).astype(int), 0, n_bins - 1)
    ranks = np.argsort(np.argsort(p, kind="stable"), kind="stable")  # equal-mass bins
    return np.minimum(ranks * n_bins // len(p), n_bins - 1)


def reliability(y, p, n_bins=10, mode="width"):
    """Per non-empty bin: (mean predicted, observed rate, count)."""
    y, p = np.asarray(y, float), np.asarray(p, float)
    b = _bins(p, n_bins, mode)
    return [(p[b == i].mean(), y[b == i].mean(), int((b == i).sum())) for i in range(n_bins) if (b == i).any()]


def ece(y, p, n_bins=10, mode="width") -> float:
    """Expected calibration error: count-weighted mean |observed rate - mean predicted| over bins."""
    rel = reliability(y, p, n_bins, mode)
    n = sum(c for _, _, c in rel)
    return float(sum(c * abs(o - m) for m, o, c in rel) / n)


def fit_platt(p, y):
    lr = LogisticRegression(C=1e6, max_iter=1000).fit(_logit(p).reshape(-1, 1), y)
    return lambda q: lr.predict_proba(_logit(q).reshape(-1, 1))[:, 1]


def fit_isotonic(p, y):
    iso = IsotonicRegression(y_min=0, y_max=1, out_of_bounds="clip").fit(p, y)
    return lambda q: iso.predict(np.asarray(q, float))


def cv_splits(long: pd.DataFrame):
    """Yield (repeat, fold, cal_index, test_index): test = fold k of a repeat, cal = its other folds (row indices)."""
    for r, g in long.groupby("repeat"):
        for k in sorted(g.fold.unique()):
            yield r, k, g.index[g.fold != k].to_numpy(), g.index[g.fold == k].to_numpy()


def recalibrate_oof(long: pd.DataFrame, col: str, y: pd.Series, method: str) -> pd.Series:
    """Platt/isotonic map fitted on the other folds' OOF scores of the same repeat, applied to the test fold."""
    fit = {"platt": fit_platt, "isotonic": fit_isotonic}[method]
    out = pd.Series(np.nan, index=long.index)
    for _, _, cal, te in cv_splits(long):
        f = fit(long.loc[cal, col].to_numpy(), y.loc[long.loc[cal, "patient_id"]].to_numpy())
        out.loc[te] = f(long.loc[te, col].to_numpy())
    return out


def net_benefit(y, p, pt):
    """Net benefit of treating patients with score >= pt (decision-curve analysis)."""
    y, p = np.asarray(y), np.asarray(p)
    n = len(y)
    tp = ((p >= pt) & (y == 1)).sum()
    fp = ((p >= pt) & (y == 0)).sum()
    return tp / n - fp / n * pt / (1 - pt)


def conformal_threshold(a_cal, alpha):
    """Finite-sample split-conformal quantile: the ceil((n+1)(1-alpha))-th smallest score (inf if n too small)."""
    a = np.sort(np.asarray(a_cal, float))
    k = int(np.ceil((len(a) + 1) * (1 - alpha)))
    return np.inf if k > len(a) else a[k - 1]


def mondrian_sets(p_cal, y_cal, p_test, alpha=0.10):
    """Class-conditional split conformal. Nonconformity = 1 - P(class). Returns bool (n_test, 2): class c in set."""
    p_cal, y_cal, p_test = (np.asarray(v) for v in (p_cal, y_cal, p_test))
    out = np.zeros((len(p_test), 2), bool)
    for c in (0, 1):
        pc = lambda p: p if c == 1 else 1 - p  # noqa: E731
        q = conformal_threshold(1 - pc(p_cal[y_cal == c]), alpha)
        out[:, c] = (1 - pc(p_test)) <= q
    return out
