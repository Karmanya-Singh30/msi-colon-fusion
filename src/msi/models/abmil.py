"""Gated attention MIL (Ilse 2018) on cached tile features. Small enough for 6 GB; fixed epochs, no test-set selection."""
import numpy as np
import torch
from torch import nn


class ABMIL(nn.Module):
    def __init__(self, d_in=2048, d_h=128, drop=0.25):
        super().__init__()
        self.proj = nn.Sequential(nn.Dropout(drop), nn.Linear(d_in, d_h), nn.ReLU())
        self.a = nn.Linear(d_h, d_h)
        self.b = nn.Linear(d_h, d_h)
        self.w = nn.Linear(d_h, 1)
        self.out = nn.Linear(d_h, 1)

    def forward(self, x):  # x [B, N, d_in] -> logit [B], attention [B, N]
        h = self.proj(x)
        att = torch.softmax(self.w(torch.tanh(self.a(h)) * torch.sigmoid(self.b(h))).squeeze(-1), dim=1)
        return self.out((att.unsqueeze(-1) * h).sum(1)).squeeze(-1), att


def fit_predict(Xtr, ytr, Xte, epochs=40, lr=2e-4, wd=1e-3, seed=0, device="cuda", bs=16, d_h=128, drop=0.25):
    """Train on bags Xtr [P,N,d] with labels ytr; return test probabilities. Class-balanced loss weight."""
    torch.manual_seed(seed)
    m = ABMIL(Xtr.shape[-1], d_h, drop).to(device)
    opt = torch.optim.AdamW(m.parameters(), lr=lr, weight_decay=wd)
    pos = float(ytr.mean())
    lossf = nn.BCEWithLogitsLoss(pos_weight=torch.tensor((1 - pos) / pos, device=device))
    mu, sd = Xtr.reshape(-1, Xtr.shape[-1]).mean(0), Xtr.reshape(-1, Xtr.shape[-1]).std(0) + 1e-6  # train tiles only
    Xtr, Xte = (Xtr - mu) / sd, (Xte - mu) / sd
    Xt, yt = torch.as_tensor(Xtr, dtype=torch.float32), torch.as_tensor(ytr, dtype=torch.float32)
    g = torch.Generator().manual_seed(seed)
    for _ in range(epochs):
        m.train()
        for i in torch.randperm(len(Xt), generator=g).split(bs):
            opt.zero_grad()
            lossf(m(Xt[i].to(device))[0], yt[i].to(device)).backward()
            opt.step()
    m.eval()
    with torch.no_grad():
        return torch.sigmoid(m(torch.as_tensor(Xte, dtype=torch.float32).to(device))[0]).cpu().numpy()
