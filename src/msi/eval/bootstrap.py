"""Patient-level bootstrap. Resamples patients with replacement; one-class resamples are skipped."""
import numpy as np


def _draws(y, n_boot, seed):
    rng = np.random.default_rng(seed)
    y = np.asarray(y)
    if np.isnan(y.astype(float)).any():
        raise ValueError("NaN in labels")
    if y.sum() < 10 or (len(y) - y.sum()) < 10:
        raise ValueError("fewer than 10 patients in a class: bootstrap CI not meaningful")
    for _ in range(n_boot):
        idx = rng.integers(0, len(y), len(y))
        if 0 < y[idx].sum() < len(idx):
            yield idx


def boot_ci(metric, y, s, n_boot=2000, seed=0, alpha=0.05):
    """Return (point estimate, lower, upper) with a percentile bootstrap CI over patients."""
    y, s = np.asarray(y), np.asarray(s)
    if len(y) != len(s) or np.isnan(s.astype(float)).any():
        raise ValueError("length mismatch or NaN score")
    vals = [metric(y[i], s[i]) for i in _draws(y, n_boot, seed)]
    if len(vals) < 0.9 * n_boot:
        raise ValueError(f"only {len(vals)}/{n_boot} resamples had both classes; too few positives")
    lo, hi = np.percentile(vals, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return float(metric(y, s)), float(lo), float(hi)


def paired_boot(metric, y, s1, s2, n_boot=2000, seed=0, alpha=0.05) -> dict:
    """Paired bootstrap of metric(s1) - metric(s2) on the SAME patients.

    Returns diff, lo, hi and p_le_0 (fraction of resamples with difference <= 0).
    """
    y, s1, s2 = np.asarray(y), np.asarray(s1), np.asarray(s2)
    if not len(y) == len(s1) == len(s2) or np.isnan(np.c_[s1, s2].astype(float)).any():
        raise ValueError("length mismatch or NaN score")
    d = np.array([metric(y[i], s1[i]) - metric(y[i], s2[i]) for i in _draws(y, n_boot, seed)])
    if len(d) < 0.9 * n_boot:
        raise ValueError(f"only {len(d)}/{n_boot} resamples had both classes; too few positives")
    lo, hi = np.percentile(d, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return {"diff": float(metric(y, s1) - metric(y, s2)), "lo": float(lo), "hi": float(hi),
            "p_le_0": float((d <= 0).mean())}
