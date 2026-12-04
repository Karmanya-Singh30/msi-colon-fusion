import numpy as np
from sklearn.metrics import average_precision_score, roc_auc_score

from msi.eval.metrics import auprc, auroc, prevalence_scores, sens_at_90, sens_at_95


def test_perfect_inverted_constant():
    y = np.array([0, 0, 1, 1])
    assert auroc(y, [.1, .2, .8, .9]) == 1.0
    assert auroc(y, [.9, .8, .2, .1]) == 0.0
    assert auroc(y, [.5, .5, .5, .5]) == 0.5


def test_hand_computed_matches_sklearn():
    y, s = [0, 0, 1, 1], [.1, .4, .35, .8]  # textbook example: AUROC 0.75, AP 5/6
    assert auroc(y, s) == 0.75 == roc_auc_score(y, s)
    assert abs(auprc(y, s) - 5 / 6) < 1e-12
    assert auprc(y, s) == average_precision_score(y, s)


def test_random_scores_auroc_near_half():
    rng = np.random.default_rng(0)
    y = rng.integers(0, 2, 5000)
    assert abs(auroc(y, rng.random(5000)) - 0.5) < 0.05


def test_sensitivity_at_fixed_specificity():
    y = np.r_[np.zeros(10), np.ones(10)]
    s = np.r_[np.arange(10), np.arange(5, 15)]  # negatives 0..9, positives 5..14
    assert sens_at_90(y, s) == 0.6   # one false positive allowed: threshold 9 -> positives 9..14
    assert sens_at_95(y, s) == 0.5   # no false positive: positives 10..14


def test_prevalence_baseline_is_chance():
    y = np.array([0, 0, 0, 1, 1, 0, 1, 0])
    assert auroc(y, prevalence_scores(y, len(y))) == 0.5
