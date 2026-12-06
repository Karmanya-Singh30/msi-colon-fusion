"""Patient pooling, inner-CV selection of C and of the decision threshold, ensembles. All selection uses training patients only."""
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, matthews_corrcoef, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

C_GRID = tuple(10.0 ** np.arange(-5, 0.01, 0.5))


def pool_mean_std(feats: np.ndarray) -> np.ndarray:
    """concat(mean, std over tiles), ddof=0, so std is 0 for a single tile. feats [n, d] -> [2d] float32."""
    f = np.asarray(feats, dtype=np.float32)
    if f.ndim != 2 or len(f) == 0:
        raise ValueError("need a non-empty [n, d] tile matrix")
    return np.concatenate([f.mean(0), f.std(0)])


def _lr(C):
    return make_pipeline(StandardScaler(), LogisticRegression(C=C, max_iter=2000))


def inner_oof(X, y, C_grid=C_GRID, folds=5, seed=0):
    """Inner-CV OOF probabilities for each C: array [len(C_grid), n]."""
    X, y = np.asarray(X), np.asarray(y)
    oof = np.zeros((len(C_grid), len(y)))
    for tr, te in StratifiedKFold(folds, shuffle=True, random_state=seed).split(X, y):
        for k, C in enumerate(C_grid):
            oof[k, te] = _lr(C).fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
    return oof


def select_C(oof, y, C_grid=C_GRID):
    """Best C by inner-OOF AUROC (ties -> smaller C). Returns (C, index, auroc)."""
    aucs = [roc_auc_score(y, o) for o in oof]
    k = int(np.argmax(np.round(aucs, 12)))  # argmax returns the first = smallest C on ties (grid ascending)
    return C_grid[k], k, float(aucs[k])


def best_threshold(y, s):
    """Threshold maximising balanced accuracy on (y, s); ties -> larger threshold. Prediction rule: s >= t."""
    y, s = np.asarray(y), np.asarray(s)
    best, bt = -1.0, 1.0
    for t in np.unique(s):
        b = balanced_accuracy_score(y, (s >= t).astype(int))
        if b >= best:
            best, bt = b, float(t)
    return bt


def fit_fold(Xtr, ytr, Xte, C_grid=C_GRID, folds=5, seed=0):
    """One outer fold: inner CV picks C, threshold from the inner OOF at that C, refit on all training patients.
    Returns dict(p=test probs, thr, C, inner_auc, inner_oof=OOF probs at chosen C)."""
    oof = inner_oof(Xtr, ytr, C_grid, folds, seed)
    C, k, auc = select_C(oof, ytr, C_grid)
    p = _lr(C).fit(Xtr, ytr).predict_proba(Xte)[:, 1]
    return dict(p=p, thr=best_threshold(ytr, oof[k]), C=C, inner_auc=auc, inner_oof=oof[k])


def ensemble(parts):
    """Mean of probability vectors / dicts from fit_fold (p, inner_oof averaged; threshold re-chosen on the averaged inner OOF)."""
    if isinstance(parts[0], dict):
        o = np.mean([d["inner_oof"] for d in parts], 0)
        return dict(p=np.mean([d["p"] for d in parts], 0), inner_oof=o)
    return np.mean(parts, 0)


def thr_metrics(y, s, thr):
    """Balanced accuracy, MCC, accuracy at per-sample thresholds (thr scalar or array)."""
    pred = (np.asarray(s) >= np.asarray(thr)).astype(int)
    y = np.asarray(y)
    return dict(bal_acc=float(balanced_accuracy_score(y, pred)), mcc=float(matthews_corrcoef(y, pred)), acc=float((pred == y).mean()))
