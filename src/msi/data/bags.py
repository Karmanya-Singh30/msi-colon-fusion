"""Fixed-size per-patient bags. Patients with fewer than N tiles are resampled WITH replacement and flagged."""
import numpy as np


def build_bag(features: np.ndarray, n: int, seed: int):
    """Return (bag [n, d], n_unique). Subsample without replacement if enough tiles, else pad by resampling.

    Every real tile is kept once before any duplicate is drawn, so short bags lose no information.
    `n_unique < n` marks a patient for the sensitivity run that excludes short bags.
    """
    m = len(features)
    if m == 0:
        raise ValueError("patient has zero tiles")
    rng = np.random.default_rng(np.random.SeedSequence([seed, m]))
    if m >= n:
        idx = rng.choice(m, n, replace=False)
    else:
        idx = np.r_[np.arange(m), rng.choice(m, n - m, replace=True)]
    return features[idx], int(min(m, n))
