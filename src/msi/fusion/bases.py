"""Base-model factories used by scripts/run_fusion.py. Each returns fit_score(train_ids, test_ids, seed) -> (scores, extra)."""
import numpy as np
import torch
from sklearn.base import clone
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from msi.models.abmil import ABMIL

ABMIL_CFG = dict(epochs=25, wd=1e-2, d_h=32, drop=0.5, lr=2e-4)  # fixed after the ABMIL image-only results were seen (disclosed in PLAN section 1), before any fusion result; not tuned further


def abmil_base(X, idx, y, cfg=ABMIL_CFG, device="cuda", bs=16):
    """Same training as msi.models.abmil.fit_predict, plus normalised attention entropy for the test bags."""
    def fn(tr, te, seed):
        Xtr, Xte = X[[idx[p] for p in tr]], X[[idx[p] for p in te]]
        ytr = y[[idx[p] for p in tr]]
        torch.manual_seed(seed)
        m = ABMIL(Xtr.shape[-1], cfg["d_h"], cfg["drop"]).to(device)
        opt = torch.optim.AdamW(m.parameters(), lr=cfg["lr"], weight_decay=cfg["wd"])
        pos = float(ytr.mean())
        lossf = torch.nn.BCEWithLogitsLoss(pos_weight=torch.tensor((1 - pos) / pos, device=device))
        mu, sd = Xtr.reshape(-1, Xtr.shape[-1]).mean(0), Xtr.reshape(-1, Xtr.shape[-1]).std(0) + 1e-6  # train tiles only
        Xt, yt = torch.as_tensor((Xtr - mu) / sd, dtype=torch.float32), torch.as_tensor(ytr, dtype=torch.float32)
        g = torch.Generator().manual_seed(seed)
        for _ in range(cfg["epochs"]):
            m.train()
            for i in torch.randperm(len(Xt), generator=g).split(bs):
                opt.zero_grad()
                lossf(m(Xt[i].to(device))[0], yt[i].to(device)).backward()
                opt.step()
        m.eval()
        with torch.no_grad():
            lg, att = m(torch.as_tensor((Xte - mu) / sd, dtype=torch.float32).to(device))
        att = att.clamp_min(1e-12)
        ent = (-(att * att.log()).sum(1) / np.log(att.shape[1])).cpu().numpy()
        return torch.sigmoid(lg).cpu().numpy(), ent
    return fn


def tilemean_base(Xm, idx, y):
    """Tile-mean logistic, identical to msi.eval.baselines (StandardScaler + LR C=0.1)."""
    def fn(tr, te, seed):
        m = make_pipeline(StandardScaler(), LogisticRegression(C=0.1, max_iter=1000))
        m.fit(Xm[[idx[p] for p in tr]], y[[idx[p] for p in tr]])
        return m.predict_proba(Xm[[idx[p] for p in te]])[:, 1], None
    return fn


def genomics_base(pipe, Xdf, y_ser):
    """Strict rung-3 logistic panel pipeline (msi.genomics.models.make); all selection/scaling happens inside the pipeline fit."""
    def fn(tr, te, seed):
        m = clone(pipe).fit(Xdf.loc[tr], y_ser.loc[tr].to_numpy())
        return m.predict_proba(Xdf.loc[te])[:, 1], None
    return fn
