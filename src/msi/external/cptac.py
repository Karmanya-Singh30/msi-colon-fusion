"""CPTAC-COAD external-validation helpers: labels, one-tumour-slide-per-patient manifest, tissue mask, Macenko."""
import json

import numpy as np
import pandas as pd
from scipy import ndimage


def load_labels(samp_json):
    """cBioPortal sample attributes -> DataFrame[patient_id, label] (MSI-H=1, MSS=0); unlabelled patients dropped."""
    rows = [r for r in json.load(open(samp_json)) if r["clinicalAttributeId"] == "MSI_STATUS"]
    m = {"MSI-H": 1, "MSS": 0}
    out = {r["patientId"]: m[r["value"]] for r in rows if r["value"] in m}
    unk = {r["value"] for r in rows} - set(m)
    if unk:
        raise ValueError(f"unexpected MSI_STATUS values {unk}")
    return pd.DataFrame({"patient_id": list(out), "label": list(out.values())})


def pick_slides(sm, labels):
    """One slide per labelled patient: prefer 'HE tumor_tissue', else untyped 'HE'; never 'normal_tissue'.
    Tie-break: smallest series (then UID) for determinism. sm needs PatientID, SeriesInstanceUID, SeriesDescription, series_size_MB."""
    d = sm[sm.PatientID.isin(labels.patient_id) & ~sm.SeriesDescription.fillna("").str.contains("normal")].copy()
    d["pref"] = (d.SeriesDescription.fillna("") != "HE tumor_tissue").astype(int)
    d = d.sort_values(["PatientID", "pref", "series_size_MB", "SeriesInstanceUID"]).groupby("PatientID").head(1)
    return d.merge(labels, left_on="PatientID", right_on="patient_id").drop(columns=["pref"])


def tissue_mask(rgb, sat_min=0.05, white_v=0.92, sat_thr=None):
    """rgb uint8 [H,W,3] -> bool mask: saturation > threshold and not near-white (V<white_v). Threshold = Otsu on the image
    (use for thumbnails, which mix glass and tissue) unless sat_thr is given (use for tiles: Otsu would split pure tissue)."""
    x = rgb.astype(np.float32) / 255
    mx, mn = x.max(-1), x.min(-1)
    sat = np.where(mx > 0, (mx - mn) / np.maximum(mx, 1e-6), 0)
    t = sat_thr if sat_thr is not None else max(otsu(sat), sat_min)
    return (sat > t) & (mx < white_v)


def otsu(v, bins=256):
    h, e = np.histogram(v, bins=bins, range=(0, 1))
    h = h.astype(float); w0 = np.cumsum(h); w1 = w0[-1] - w0
    m0 = np.cumsum(h * e[:-1]) / np.maximum(w0, 1)
    m1 = ((h * e[:-1]).sum() - np.cumsum(h * e[:-1])) / np.maximum(w1, 1)
    return float(e[:-1][np.argmax(w0 * w1 * (m0 - m1) ** 2)])


def tile_ok(rgb, min_tissue=0.5, min_blur=100.0, sat_thr=0.08):
    """Keep tile if >= min_tissue of pixels are tissue (fixed saturation threshold) and Laplacian variance of grey >= min_blur.
    Defaults fixed from TCGA Zenodo tiles only (1st pct: tissue 0.48, blur 137), never from CPTAC."""
    frac = float(tissue_mask(rgb, sat_thr=sat_thr).mean())
    g = rgb.astype(np.float32) @ np.array([0.299, 0.587, 0.114], np.float32)
    blur = float(ndimage.laplace(g).var())
    return frac >= min_tissue and blur >= min_blur, frac, blur


# --- Macenko (Macenko 2009), standard; reference stain matrix/max-conc fixed in advance from a TCGA Zenodo tile ---
def macenko_fit(rgb, io=255, alpha=1, beta=0.15):
    """-> (HE [3,2] stain matrix, maxC [2]) from an RGB uint8 image."""
    od = -np.log((rgb.reshape(-1, 3).astype(np.float64) + 1) / io)
    od = od[~np.any(od < beta, axis=1)]
    if len(od) < 100:
        raise ValueError("too few non-background pixels for Macenko")
    _, v = np.linalg.eigh(np.cov(od.T))
    v = v[:, 1:3]
    if v[0, 0] < 0: v[:, 0] *= -1
    if v[0, 1] < 0: v[:, 1] *= -1
    ang = np.arctan2(od @ v[:, 1], od @ v[:, 0])
    lo, hi = np.percentile(ang, [alpha, 100 - alpha])
    h1, h2 = v @ [np.cos(lo), np.sin(lo)], v @ [np.cos(hi), np.sin(hi)]
    HE = np.array([h1, h2]).T if h1[0] > h2[0] else np.array([h2, h1]).T
    C = np.linalg.lstsq(HE, od.T, rcond=None)[0]
    return HE, np.percentile(C, 99, axis=1)


def macenko_normalise(rgb, ref_HE, ref_maxC, io=255, beta=0.15):
    """Map rgb uint8 [H,W,3] to the reference stain. Falls back to the unnormalised tile if the fit fails."""
    h, w, _ = rgb.shape
    try:
        HE, maxC = macenko_fit(rgb, io, beta=beta)
    except (ValueError, np.linalg.LinAlgError):
        return rgb, False
    od = -np.log((rgb.reshape(-1, 3).astype(np.float64) + 1) / io)
    C = np.linalg.lstsq(HE, od.T, rcond=None)[0]
    C = C * (ref_maxC / np.maximum(maxC, 1e-6))[:, None]
    out = io * np.exp(-ref_HE @ C)
    return np.clip(out.T.reshape(h, w, 3), 0, 255).astype(np.uint8), True


# --- window selection ---
def patient_seed(pid, base=0):
    import hashlib
    return int(hashlib.sha1(f"{base}:{pid}".encode()).hexdigest()[:8], 16)


def candidate_windows(mask_thumb, scale, win=1024, min_frac=0.5, seed=0):
    """Level-0 windows (x, y) on a non-overlapping win-px grid whose thumbnail tissue fraction >= min_frac,
    in a seeded random order. `scale` = level-0 px per thumbnail px. Windows must lie fully inside the slide
    (thumbnail extent * scale), so partial edge windows are dropped."""
    th, tw = mask_thumb.shape
    s = win / scale
    out = []
    for j in range(int(th // s)):
        for i in range(int(tw // s)):
            y0, y1, x0, x1 = round(j * s), round((j + 1) * s), round(i * s), round((i + 1) * s)
            if mask_thumb[y0:y1, x0:x1].mean() >= min_frac:
                out.append((i * win, j * win))
    order = np.random.default_rng(seed).permutation(len(out))
    return [out[k] for k in order]
