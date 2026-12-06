"""ABMIL on full-size (variable) bags: padded batches with an attention mask. Reuses msi.models.abmil.ABMIL unchanged."""
import numpy as np
import torch

from msi.models.abmil import ABMIL

CFG = dict(epochs=25, wd=1e-2, d_h=32, drop=0.5, lr=2e-4)  # = msi.fusion.bases.ABMIL_CFG


def _pad(bags, idx):
    n = max(len(bags[i]) for i in idx)
    x = np.zeros((len(idx), n, bags[0].shape[1]), np.float32)
    m = np.zeros((len(idx), n), bool)
    for j, i in enumerate(idx):
        x[j, :len(bags[i])] = bags[i]; m[j, :len(bags[i])] = True
    return torch.from_numpy(x), torch.from_numpy(m)


def masked_forward(model, x, mask):
    h = model.proj(x)
    s = model.w(torch.tanh(model.a(h)) * torch.sigmoid(model.b(h))).squeeze(-1).masked_fill(~mask, float("-inf"))
    att = torch.softmax(s, 1)
    return model.out((att.unsqueeze(-1) * h).sum(1)).squeeze(-1)


def fit_predict_bags(tr_bags, ytr, te_bags, seed=0, cfg=CFG, device="cuda", bs=16):
    """tr_bags/te_bags: lists of [n_i, d] arrays (all tiles). Standardises with train-tile mean/std. Returns test probabilities."""
    ytr = np.asarray(ytr, float)
    allt = np.concatenate(tr_bags)
    mu, sd = allt.mean(0), allt.std(0) + 1e-6
    tr = [((b - mu) / sd).astype(np.float32) for b in tr_bags]
    te = [((b - mu) / sd).astype(np.float32) for b in te_bags]
    torch.manual_seed(seed)
    m = ABMIL(tr[0].shape[1], cfg["d_h"], cfg["drop"]).to(device)
    opt = torch.optim.AdamW(m.parameters(), lr=cfg["lr"], weight_decay=cfg["wd"])
    pos = float(ytr.mean())
    lossf = torch.nn.BCEWithLogitsLoss(pos_weight=torch.tensor((1 - pos) / pos, device=device))
    yt = torch.as_tensor(ytr, dtype=torch.float32)
    g = torch.Generator().manual_seed(seed)
    for _ in range(cfg["epochs"]):
        m.train()
        for i in torch.randperm(len(tr), generator=g).split(bs):
            x, mk = _pad(tr, i.tolist())
            opt.zero_grad()
            lossf(masked_forward(m, x.to(device), mk.to(device)), yt[i].to(device)).backward()
            opt.step()
    m.eval(); out = []
    with torch.no_grad():
        for s in range(0, len(te), bs):
            x, mk = _pad(te, list(range(s, min(s + bs, len(te)))))
            out.append(torch.sigmoid(masked_forward(m, x.to(device), mk.to(device))).cpu().numpy())
    return np.concatenate(out)
