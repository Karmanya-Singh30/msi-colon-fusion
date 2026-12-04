import numpy as np
import pandas as pd

from msi.fusion import nested
from msi.fusion.nested import run_outer_fold


def cohort(n=120, seed=0):
    rng = np.random.default_rng(seed)
    ids = [f"TCGA-AA-{i:04d}" for i in range(n)]
    y = pd.Series((rng.random(n) < 0.3).astype(int), index=ids)
    return ids, y


def make_bases(log, ids, y):
    def mk(name):
        def fn(tr, te, seed):
            log.append((name, set(tr), set(te)))
            return np.clip(0.3 + 0.2 * y.loc[te].to_numpy() + np.random.default_rng(seed).normal(0, .1, len(te)), .01, .99), None
        return fn
    return {"img": mk("img"), "gen": mk("gen")}


def test_no_outer_test_patient_in_any_fit_and_stacker_uses_inner_oof_only(monkeypatch):
    ids, y = cohort()
    tr, te = ids[:90], ids[90:]
    log, stk = [], []
    real = nested.fit_stacker
    monkeypatch.setattr(nested, "fit_stacker", lambda inner, yy, cols, **k: (stk.append((set(inner.index), len(yy))), real(inner, yy, cols, **k))[1])
    test, coefs, _ = run_outer_fold(make_bases(log, ids, y), {"fuse": ["img", "gen"]}, tr, te, y, seed=1)
    assert len(stk) == 1 and stk[0][0] == set(tr) and stk[0][1] == 90      # stacker rows = each outer-train patient once
    for name, fit_ids, score_ids in log:
        assert not fit_ids & set(te)                                     # outer test never in a fit
    inner = [l for l in log if not l[2] & set(te) and l[2] <= set(tr)]
    assert len(inner) == 6 and all(l[1] <= set(tr) for l in inner)       # 3 inner folds x 2 bases, all inside outer-train
    assert sum(1 for l in log if l[2] == set(te)) == 2                   # outer test scored only in the final refit
    assert [l[1] for l in log if l[2] == set(te)] == [set(tr)] * 2       # final refit on the full outer-train set
    # inner test folds partition the outer-train set
    assert set().union(*[l[2] for l in inner if l[0] == "img"]) == set(tr)


def test_same_patient_order_across_models():
    ids, y = cohort()
    test, _, _ = run_outer_fold(make_bases([], ids, y), {"fuse": ["img", "gen"]}, ids[:90], ids[90:], y, seed=2)
    assert list(test.index) == ids[90:]
    assert test.notna().all().all() and set(test.columns) >= {"img", "gen", "fuse"}


def test_stacker_changes_with_labels_only_of_train():
    ids, y = cohort()
    y2 = y.copy(); y2.loc[ids[90:]] = 1 - y2.loc[ids[90:]]                # flip outer-test labels
    a = run_outer_fold(make_bases([], ids, y), {"f": ["img", "gen"]}, ids[:90], ids[90:], y2, seed=3)[1]
    b = run_outer_fold(make_bases([], ids, y), {"f": ["img", "gen"]}, ids[:90], ids[90:], y, seed=3)[1]
    assert np.allclose(a.coef_img, b.coef_img)                           # stack coefficients independent of outer-test labels


def test_scores_aligned_to_ids_and_fused_beats_noise():
    ids, y = cohort(seed=4)
    test, _, _ = run_outer_fold(make_bases([], ids, y), {"fuse": ["img", "gen"]}, ids[:90], ids[90:], y, seed=5)
    from msi.eval.metrics import auroc
    yt = y.loc[test.index].to_numpy()
    assert auroc(yt, test["fuse"].to_numpy()) > 0.8       # misaligned scores would drop this to ~0.5
    assert auroc(yt, test["img"].to_numpy()) > 0.8


def test_stacker_inputs_are_inner_rows_only(monkeypatch):
    ids, y = cohort(seed=6)
    seen = []
    real = nested.fit_stacker
    monkeypatch.setattr(nested, "fit_stacker", lambda inner, yy, cols, **k: (seen.append(inner.copy()), real(inner, yy, cols, **k))[1])
    tr, te = ids[:90], ids[90:]
    run_outer_fold(make_bases([], ids, y), {"f": ["img", "gen"]}, tr, te, y, seed=7)
    assert list(seen[0].index) == sorted(tr) or set(seen[0].index) == set(tr)
    assert not set(seen[0].index) & set(te)


def test_stacker_scaler_uses_inner_logits_only(monkeypatch):
    ids, y = cohort(seed=8)
    cap = []
    real = nested.fit_stacker
    def spy(inner, yy, cols, **k):
        m = real(inner, yy, cols, **k); cap.append((inner[cols].to_numpy(), m)); return m
    monkeypatch.setattr(nested, "fit_stacker", spy)
    run_outer_fold(make_bases([], ids, y), {"f": ["img", "gen"]}, ids[:90], ids[90:], y, seed=9)
    inner, m = cap[0]
    assert np.allclose(m[0].mean_, nested.logit(inner).mean(0))      # scaler fit on inner OOF logits only
