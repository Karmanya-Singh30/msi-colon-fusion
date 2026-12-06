import numpy as np
import pytest

from msi.image2.core import best_threshold, ensemble, fit_fold, inner_oof, pool_mean_std, select_C, thr_metrics


def test_pool_single_tile_std_zero_and_values():
    f = np.arange(6, dtype=np.float16).reshape(1, 6)
    p = pool_mean_std(f)
    assert p.shape == (12,) and (p[6:] == 0).all() and np.allclose(p[:6], f[0])
    g = np.array([[0., 2.], [2., 2.], [4., 2.]])
    p = pool_mean_std(g)
    assert np.allclose(p, [2, 2, np.sqrt(8 / 3), 0])  # ddof=0
    with pytest.raises(ValueError):
        pool_mean_std(np.zeros((0, 3)))


def data(n=150, seed=0, signal=1.5):
    r = np.random.default_rng(seed)
    y = (np.arange(n) % 4 == 0).astype(int)
    X = r.normal(size=(n, 6)); X[:, 0] += signal * y
    return X, y


def test_select_C_uses_only_given_data_and_ties_pick_smaller():
    X, y = data()
    grid = (1e-4, 1e-2, 1.0)
    oof = inner_oof(X, y, grid, folds=5, seed=0)
    C, k, auc = select_C(oof, y, grid)
    assert C in grid and 0.5 < auc <= 1 and k == grid.index(C)
    same = np.tile(oof[:1], (3, 1))  # identical columns -> tie -> smallest C
    assert select_C(same, y, grid)[0] == 1e-4
    # permuting labels destroys signal: inner AUROC near chance
    yp = np.random.default_rng(1).permutation(y)
    assert select_C(inner_oof(X, yp, grid), yp, grid)[2] < 0.65


def test_threshold_selected_from_training_scores_only():
    y = np.array([0, 0, 0, 0, 1, 1]); s = np.array([.1, .2, .3, .4, .35, .9])
    t = best_threshold(y, s)
    from sklearn.metrics import balanced_accuracy_score
    assert balanced_accuracy_score(y, (s >= t).astype(int)) == max(balanced_accuracy_score(y, (s >= u).astype(int)) for u in s)
    X, yy = data(); Xte, _ = data(60, seed=5)
    r1 = fit_fold(X, yy, Xte, C_grid=(1e-2, 1.0))
    r2 = fit_fold(X, yy, Xte * 1000, C_grid=(1e-2, 1.0))  # test data cannot change C or thr
    assert (r1["C"], r1["thr"]) == (r2["C"], r2["thr"]) and len(r1["p"]) == 60


def test_ensemble_mean_and_metrics():
    a = dict(p=np.array([.2, .8]), inner_oof=np.array([.1, .3])); b = dict(p=np.array([.4, .6]), inner_oof=np.array([.3, .5]))
    e = ensemble([a, b])
    assert np.allclose(e["p"], [.3, .7]) and np.allclose(e["inner_oof"], [.2, .4])
    assert np.allclose(ensemble([np.array([0., 1.]), np.array([1., 1.])]), [.5, 1.])
    m = thr_metrics([0, 0, 1, 1], [.1, .6, .4, .9], 0.5)
    assert m["acc"] == 0.5 and abs(m["mcc"]) < 1e-9 and m["bal_acc"] == 0.5


def test_masked_abmil_padding_invariant():
    torch = pytest.importorskip("torch")
    from msi.image2.abmil_mask import masked_forward
    from msi.models.abmil import ABMIL
    torch.manual_seed(0)
    m = ABMIL(5, 4, 0.0).eval()
    x = torch.randn(1, 3, 5)
    ref = m(x)[0]
    xp = torch.cat([x, torch.randn(1, 4, 5)], 1)
    mk = torch.tensor([[True] * 3 + [False] * 4])
    assert torch.allclose(masked_forward(m, xp, mk), ref, atol=1e-6)
