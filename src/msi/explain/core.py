"""Explanation tools for the pre-registered ABMIL: per-fold training, tile attributions, deletion, randomisation.
All functions work on standardised bags Z [B, N, d] (train-tile mean/sd already applied)."""
import numpy as np
import torch
from scipy.stats import spearmanr

from msi.fusion.bases import ABMIL_CFG
from msi.models.abmil import ABMIL

METHODS = ["att", "ig_pos", "ig_abs", "grad_pos", "grad_abs"]


def train_abmil(Xtr, ytr, seed, cfg=ABMIL_CFG, device="cuda", bs=16):
    """Same loop as msi.fusion.bases.abmil_base, but returns (model, mu, sd) so explanations can be computed."""
    torch.manual_seed(seed)
    m = ABMIL(Xtr.shape[-1], cfg["d_h"], cfg["drop"]).to(device)
    opt = torch.optim.AdamW(m.parameters(), lr=cfg["lr"], weight_decay=cfg["wd"])
    pos = float(ytr.mean())
    lossf = torch.nn.BCEWithLogitsLoss(pos_weight=torch.tensor((1 - pos) / pos, device=device))
    mu, sd = Xtr.reshape(-1, Xtr.shape[-1]).mean(0), Xtr.reshape(-1, Xtr.shape[-1]).std(0) + 1e-6
    Xt, yt = torch.as_tensor((Xtr - mu) / sd, dtype=torch.float32), torch.as_tensor(ytr, dtype=torch.float32)
    g = torch.Generator().manual_seed(seed)
    for _ in range(cfg["epochs"]):
        m.train()
        for i in torch.randperm(len(Xt), generator=g).split(bs):
            opt.zero_grad()
            lossf(m(Xt[i].to(device))[0], yt[i].to(device)).backward()
            opt.step()
    return m.eval(), mu, sd


def standardise(X, mu, sd, device="cuda"):
    return torch.as_tensor((X - mu) / sd, dtype=torch.float32).to(device)


@torch.no_grad()
def forward(model, Z):
    """-> (prob [B], attention [B, N]) as numpy."""
    lg, att = model(Z)
    return torch.sigmoid(lg).cpu().numpy(), att.cpu().numpy()


def attributions(model, Z, steps=32):
    """Tile scores [B, N] per method. Attribution target is the logit. IG: zero baseline (= train-mean tile), midpoint rule,
    tile score = sum over feature dims. Vanilla gradient: sum over dims (signed) or L2 norm over dims (abs)."""
    model.eval()
    _, att = forward(model, Z)
    x = Z.detach().clone().requires_grad_(True)
    model(x)[0].sum().backward()  # bags are independent, so summing logits gives per-bag gradients
    g = x.grad.detach()
    tot = torch.zeros_like(Z)
    for i in range(steps):
        xi = (Z * ((i + 0.5) / steps)).detach().requires_grad_(True)
        model(xi)[0].sum().backward()
        tot += xi.grad.detach()
    ig = Z * tot / steps
    ig_t, g_t = ig.sum(-1).cpu().numpy(), g.sum(-1).cpu().numpy()
    return {"att": att, "ig_pos": ig_t, "ig_abs": np.abs(ig_t), "grad_pos": g_t, "grad_abs": g.norm(dim=-1).cpu().numpy(), "ig_raw": ig_t}


def topk_idx(S, k):
    """Indices [B, k] of the k highest tile scores per bag (ties broken by position)."""
    return np.argsort(-S, axis=1, kind="stable")[:, :k]


def random_idx(B, N, k, rng):
    return np.stack([rng.permutation(N)[:k] for _ in range(B)])


def delete_forward(model, Z, rm):
    """Remove tiles rm [B, k] from each bag, re-feed the remaining N-k tiles to the SAME model (softmax renormalises)."""
    B, N = Z.shape[:2]
    keep = np.ones((B, N), bool)
    np.put_along_axis(keep, rm, False, axis=1)
    kidx = torch.as_tensor(np.stack([np.flatnonzero(r) for r in keep]), device=Z.device)
    return forward(model, torch.gather(Z, 1, kidx[:, :, None].expand(-1, -1, Z.shape[2])))[0]


def randomise(model, level, seed=123):
    """Adebayo cascading randomisation from the top: 1 out | 2 +w (attention score head) | 3 +a,b (gate) | 4 +proj (all)."""
    import copy
    m = copy.deepcopy(model)
    torch.manual_seed(seed)
    for name in [["out"], ["w"], ["a", "b"], ["proj"]][:level]:
        for n in name:
            for mod in getattr(m, n).modules():
                if hasattr(mod, "reset_parameters"):
                    mod.reset_parameters()
    return m.eval()


def mean_spearman(A, B):
    """Per-bag Spearman between two tile-score matrices; returns array [B] (nan for constant rows)."""
    return np.array([spearmanr(a, b)[0] if np.ptp(a) > 0 and np.ptp(b) > 0 else np.nan for a, b in zip(A, B)])
