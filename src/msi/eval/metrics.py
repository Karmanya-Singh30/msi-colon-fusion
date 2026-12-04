"""Patient-level metrics. Inputs are per-patient labels (0/1) and scores."""
import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score, roc_curve


def _check(y):
    y = np.asarray(y)
    if set(np.unique(y)) - {0, 1} or len(np.unique(y)) < 2:
        raise ValueError("labels must be 0/1 with both classes present")
    return y


def auroc(y, s) -> float:
    """Area under the ROC curve."""
    y = _check(y)
    return float(roc_auc_score(y, s))


def auprc(y, s) -> float:
    """Area under the precision-recall curve (average precision)."""
    y = _check(y)
    return float(average_precision_score(y, s))


def sens_at_spec(y, s, spec: float) -> float:
    """Best sensitivity among thresholds whose specificity is at least `spec`."""
    if not 0 < spec <= 1:
        raise ValueError("spec must be in (0, 1]")
    fpr, tpr, _ = roc_curve(_check(y), s, drop_intermediate=False)  # default drops reachable points
    return float(tpr[fpr <= 1 - spec + 1e-12].max())


def sens_at_90(y, s) -> float:
    """Sensitivity at 90% specificity."""
    return sens_at_spec(y, s, 0.90)


def sens_at_95(y, s) -> float:
    """Sensitivity at 95% specificity."""
    return sens_at_spec(y, s, 0.95)


def prevalence_scores(y_train, n: int) -> np.ndarray:
    """Prevalence-only baseline: the same score for every patient (AUROC 0.5)."""
    return np.full(n, float(np.mean(y_train)))
