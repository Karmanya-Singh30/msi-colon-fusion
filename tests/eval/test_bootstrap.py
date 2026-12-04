import numpy as np
from scipy.stats import norm

from msi.eval.bootstrap import boot_ci, paired_boot
from msi.eval.metrics import auroc


def binormal(rng, n=200, d=1.0, prev=0.3):
    y = (rng.random(n) < prev).astype(int)
    return y, rng.normal(0, 1, n) + d * y


def test_ci_covers_true_auroc_most_of_the_time():
    # binormal with separation d: true AUROC = Phi(d / sqrt(2)). Tolerance: coverage of a nominal
    # 95% interval in 100 trials has SE ~0.02, so accept 0.85-0.99.
    truth, rng, hit = norm.cdf(1 / np.sqrt(2)), np.random.default_rng(1), 0
    for t in range(100):
        y, s = binormal(rng)
        _, lo, hi = boot_ci(auroc, y, s, n_boot=150, seed=t)
        hit += lo <= truth <= hi
    assert 0.85 <= hit / 100 <= 0.99


def test_point_inside_interval_and_deterministic():
    y, s = binormal(np.random.default_rng(2))
    a, b = boot_ci(auroc, y, s, n_boot=200, seed=5), boot_ci(auroc, y, s, n_boot=200, seed=5)
    assert a == b and a[1] <= a[0] <= a[2]


def test_paired_bootstrap_self_comparison_is_zero():
    y, s = binormal(np.random.default_rng(3))
    r = paired_boot(auroc, y, s, s, n_boot=200)
    assert r["diff"] == 0.0 and r["lo"] == r["hi"] == 0.0 and r["p_le_0"] == 1.0


def test_paired_bootstrap_detects_a_better_model():
    rng = np.random.default_rng(4)
    y, good = binormal(rng, n=400, d=2.0)
    r = paired_boot(auroc, y, good, rng.normal(size=len(y)), n_boot=300)
    assert r["diff"] > 0.2 and r["lo"] > 0 and r["p_le_0"] == 0.0


def test_too_few_positives_rejected():
    import pytest
    y = np.r_[np.ones(3), np.zeros(97)]
    with pytest.raises(ValueError):
        boot_ci(auroc, y, np.random.default_rng(0).random(100))
