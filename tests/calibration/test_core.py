import numpy as np
import pandas as pd

from msi.calibration import (brier, cv_splits, ece, mondrian_sets, net_benefit, recalibrate_oof)


def test_ece_perfectly_calibrated_is_zero():
    # bin of p=0.2 with 20% positives and bin of p=0.8 with 80% positives
    p = np.r_[np.full(10, 0.2), np.full(10, 0.8)]
    y = np.r_[[1, 1] + [0] * 8, [1] * 8 + [0, 0]]
    assert ece(y, p) < 1e-12 and abs(brier(y, p) - 0.16) < 1e-12


def test_ece_anticalibrated_is_large():
    p = np.r_[np.full(50, 0.95), np.full(50, 0.05)]
    y = np.r_[np.zeros(50), np.ones(50)]  # confidently wrong
    assert abs(ece(y, p) - 0.95) < 1e-12 and brier(y, p) > 0.9


def test_mondrian_coverage_on_exchangeable_data():
    rng = np.random.default_rng(0)
    alpha, trials, cov = 0.10, 600, {0: [], 1: []}
    for _ in range(trials):
        n = 300
        y = (rng.random(n) < 0.2).astype(int)
        p = np.clip(rng.normal(0.25 + 0.4 * y, 0.2), 0.001, 0.999)  # iid given class => exchangeable within class
        s = mondrian_sets(p[:150], y[:150], p[150:], alpha)
        for c in (0, 1):
            cov[c].append(s[y[150:] == c, c].mean())
    for c in (0, 1):
        m = np.nanmean(cov[c])
        assert 0.89 <= m <= 0.95, (c, m)  # >= 1-alpha up to MC error, not grossly conservative


def test_mondrian_too_few_calibration_points_gives_full_class():
    s = mondrian_sets(np.array([0.9, 0.8]), np.array([1, 1]), np.array([0.01]), 0.1)
    assert s[0, 1]  # n=2, k=ceil(3*.9)=3>2 -> threshold inf -> class kept


def _long():
    rng = np.random.default_rng(1)
    ids = [f"P{i}" for i in range(100)]
    rows = []
    for r in range(3):
        f = rng.permutation(np.arange(100) % 5)
        rows += [dict(patient_id=i, repeat=r, fold=int(k), s=rng.random()) for i, k in zip(ids, f)]
    return pd.DataFrame(rows), pd.Series((rng.random(100) < .3).astype(int), index=ids)


def test_no_patient_shared_between_calibration_and_test():
    long, _ = _long()
    n = 0
    for r, k, cal, te in cv_splits(long):
        a, b = set(long.loc[cal, "patient_id"]), set(long.loc[te, "patient_id"])
        assert not a & b and len(a) + len(b) == 100
        assert set(long.loc[te, "fold"]) == {k} and set(long.loc[cal, "repeat"]) == {r}
        n += 1
    assert n == 15


def test_recalibration_uses_only_other_folds():
    long, y = _long()
    # labels of test fold flipped must not change that fold's recalibrated scores
    base = recalibrate_oof(long, "s", y, "platt")
    k0 = long[(long.repeat == 0) & (long.fold == 0)].patient_id
    y2 = y.copy()
    y2.loc[k0] = 1 - y2.loc[k0]
    alt = recalibrate_oof(long, "s", y2, "platt")
    m = (long.repeat == 0) & (long.fold == 0)
    assert np.allclose(base[m], alt[m]) and not np.allclose(base[~m & (long.repeat == 0)], alt[~m & (long.repeat == 0)])


def test_net_benefit_treat_all_matches_formula():
    y = np.array([1, 0, 0, 0])
    assert abs(net_benefit(y, np.ones(4), 0.2) - (0.25 - 0.75 * 0.25)) < 1e-12
