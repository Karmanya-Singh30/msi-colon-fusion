"""Pipelines for the leakage ladder. Everything data-dependent (column pick, imputation, variance/univariate
selection, scaling, C, internal GBM early stopping, rung choice for the primary model) is fitted on the training
fold only, inside the Pipeline / estimator."""
import numpy as np
from sklearn.base import BaseEstimator, ClassifierMixin, clone
from sklearn.compose import ColumnTransformer
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegressionCV
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler


def _var(X, y):
    return np.nanvar(X, axis=0)  # label-free score; SelectKBest applies it to the training fold only


def _cv(seed=0):
    return StratifiedKFold(5, shuffle=True, random_state=seed)


def _lr(enet=False):
    if enet:
        return LogisticRegressionCV(Cs=[0.01, 0.03, 0.1, 0.3, 1], penalty="elasticnet", solver="saga", l1_ratios=[0.2, 0.5, 0.8],
                                    scoring="roc_auc", cv=_cv(), class_weight="balanced", max_iter=3000, tol=1e-3, random_state=0)
    return LogisticRegressionCV(Cs=np.logspace(-3, 1, 9), scoring="roc_auc", cv=_cv(), class_weight="balanced", max_iter=3000)


def _hgb():  # hyperparameters fixed in advance; early stopping uses an internal split of the training fold
    return HistGradientBoostingClassifier(max_depth=3, learning_rate=0.05, max_iter=300, l2_regularization=1.0,
                                          early_stopping=True, validation_fraction=0.15, n_iter_no_change=20,
                                          class_weight="balanced", random_state=0)


def make(cols, kind="lr", select=None, k=500):
    """kind: lr (L2), enet (elastic net), hgb. select: None | 'var' (top-k variance) | 'f' (top-k ANOVA F), in-fold."""
    steps = [("cols", ColumnTransformer([("c", "passthrough", list(cols))])), ("imp", SimpleImputer(strategy="median"))]
    if select == "var":
        steps.append(("sel", SelectKBest(_var, k=k)))
    elif select == "f":
        steps.append(("sel", SelectKBest(f_classif, k=k)))
    if kind != "hgb":
        steps.append(("sc", StandardScaler()))
    steps.append(("clf", _hgb() if kind == "hgb" else _lr(kind == "enet")))
    return Pipeline(steps)


class InnerSelect(BaseEstimator, ClassifierMixin):
    """Pick the candidate pipeline with the best pooled inner-CV AUROC on the training fold, refit it, predict.
    The outer test fold is never seen: this is how the 'primary strict genomics' model is chosen."""

    def __init__(self, candidates, seed=0):
        self.candidates, self.seed = candidates, seed

    def fit(self, X, y):
        self.inner_auc_ = {}
        for name, est in self.candidates.items():
            s = cross_val_predict(clone(est), X, y, cv=_cv(self.seed + 7), method="predict_proba")[:, 1]
            self.inner_auc_[name] = roc_auc_score(y, s)
        self.best_ = max(self.inner_auc_, key=self.inner_auc_.get)
        self.model_ = clone(self.candidates[self.best_]).fit(X, y)
        self.classes_ = self.model_.classes_
        return self

    def predict_proba(self, X):
        return self.model_.predict_proba(X)
