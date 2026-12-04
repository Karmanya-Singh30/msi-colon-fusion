import numpy as np
import torch

from msi.explain.core import (attributions, delete_forward, forward, randomise, random_idx, topk_idx, train_abmil)

DEV = "cpu"
CFG = dict(epochs=5, wd=1e-2, d_h=8, drop=0.0, lr=1e-2)


def data(n=40, N=12, d=16, seed=0):
    rng = np.random.default_rng(seed)
    y = (np.arange(n) % 3 == 0).astype(int)
    X = rng.normal(size=(n, N, d)).astype("f4")
    X[y == 1, :3] += 1.5  # a few informative tiles in positives
    return X, y


def test_topk_selection_is_by_attention_and_deletion_removes_exactly_those():
    X, y = data()
    m, mu, sd = train_abmil(X, y, 0, CFG, device=DEV)
    Z = torch.as_tensor((X - mu) / sd, dtype=torch.float32)
    _, att = forward(m, Z)
    rm = topk_idx(att, 3)
    for b in range(len(att)):
        assert set(rm[b]) == set(np.argsort(-att[b])[:3])
    seen = []
    orig = m.forward
    m.forward = lambda z: (seen.append(z.shape), orig(z))[1]
    delete_forward(m, Z, rm)
    assert seen[-1] == (len(Z), Z.shape[1] - 3, Z.shape[2])
    # bag content: remaining tiles equal the original tiles minus removed ones
    keep = [i for i in range(Z.shape[1]) if i not in rm[0]]
    p_manual = forward(m, Z[:1, keep])[0]
    assert np.allclose(delete_forward(m, Z[:1], rm[:1]), p_manual, atol=1e-6)


def test_deletion_only_touches_heldout_bags():
    X, y = data()
    tr, te = np.arange(30), np.arange(30, 40)
    m, mu, sd = train_abmil(X[tr], y[tr], 0, CFG, device=DEV)
    Zte = torch.as_tensor((X[te] - mu) / sd, dtype=torch.float32)
    seen = []
    orig = m.forward
    m.forward = lambda z: (seen.append(z.detach().clone()), orig(z))[1]
    attributions(m, Zte, steps=4)
    delete_forward(m, Zte, random_idx(len(te), X.shape[1], 2, np.random.default_rng(0)))
    train_tiles = torch.as_tensor((X[tr] - mu) / sd, dtype=torch.float32).reshape(-1, X.shape[-1])
    assert all(z.shape[0] == len(te) for z in seen)
    seen_tiles = torch.cat([z.reshape(-1, z.shape[-1]) for z in seen[-1:]])
    d_te = torch.cdist(seen_tiles, Zte.reshape(-1, Zte.shape[-1])).min(1).values
    d_tr = torch.cdist(seen_tiles, train_tiles).min(1).values
    assert d_te.max() < 1e-2 and d_tr.min() > 1e-1  # all fed tiles are held-out tiles


def test_ig_completeness():
    X, y = data()
    m, mu, sd = train_abmil(X, y, 0, CFG, device=DEV)
    Z = torch.as_tensor((X[:5] - mu) / sd, dtype=torch.float32)
    a = attributions(m, Z, steps=200)
    f1 = m(Z)[0].detach().numpy()
    f0 = m(torch.zeros_like(Z))[0].detach().numpy()
    assert np.allclose(a["ig_raw"].sum(1), f1 - f0, atol=2e-2)


def test_randomisation_changes_outputs_and_out_only_keeps_attention():
    X, y = data()
    m, mu, sd = train_abmil(X, y, 0, CFG, device=DEV)
    Z = torch.as_tensor((X - mu) / sd, dtype=torch.float32)
    p0, a0 = forward(m, Z)
    p1, a1 = forward(randomise(m, 1), Z)
    p2, a2 = forward(randomise(m, 2), Z)
    assert not np.allclose(p0, p1) and np.allclose(a0, a1)  # classifier head does not feed attention
    assert not np.allclose(a0, a2)
    assert np.allclose(forward(m, Z)[0], p0)  # original model untouched
