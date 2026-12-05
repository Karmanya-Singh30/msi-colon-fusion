"""Derive tile_ok thresholds from a seeded sample of TCGA Zenodo tiles (TRAIN.zip, read in place; CPU only, no CPTAC).
Reports tissue fraction (saturation > 0.08 and V < 0.92) and Laplacian variance of grey at the 1st/5th/10th percentiles,
compares with the committed tile_ok defaults (0.5 / 100) and writes reports/phase6_external/threshold_derivation.{json,md}.
Usage: python scripts/derive_tile_thresholds.py [--n 2000] [--seed 0]"""
import argparse
import io
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from msi.external.cptac import tile_ok, tissue_mask  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--n", type=int, default=2000)
ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--zip", default="D:/Data/msi-colon/raw/TRAIN.zip")
a = ap.parse_args()

with zipfile.ZipFile(a.zip) as z:
    names = sorted(n for n in z.namelist() if n.lower().endswith(".jpg"))
    pick = [names[i] for i in np.random.default_rng(a.seed).choice(len(names), a.n, replace=False)]
    fr, bl = [], []
    for n in pick:
        rgb = np.asarray(Image.open(io.BytesIO(z.read(n))).convert("RGB"))
        fr.append(float(tissue_mask(rgb, sat_thr=0.08).mean()))
        bl.append(float(ndimage.laplace(rgb.astype(np.float32) @ np.array([0.299, 0.587, 0.114], np.float32)).var()))
fr, bl = np.array(fr), np.array(bl)
sig = tile_ok.__defaults__  # (min_tissue, min_blur, sat_thr)
P = [1, 5, 10]
out = {"zip": a.zip, "n_tiles_in_zip": len(names), "n_sampled": a.n, "seed": a.seed,
       "tissue_fraction_pct": {f"p{p}": float(np.percentile(fr, p)) for p in P},
       "blur_laplacian_var_pct": {f"p{p}": float(np.percentile(bl, p)) for p in P},
       "committed": {"min_tissue": sig[0], "min_blur": sig[1], "sat_thr": sig[2]},
       "frac_tcga_sample_passing_committed": float(np.mean((fr >= sig[0]) & (bl >= sig[1]))),
       "frac_pass_tissue_only": float(np.mean(fr >= sig[0])), "frac_pass_blur_only": float(np.mean(bl >= sig[1]))}
out["tissue_default_at_or_below_p1"] = bool(sig[0] <= out["tissue_fraction_pct"]["p1"])
out["blur_default_at_or_below_p1"] = bool(sig[1] <= out["blur_laplacian_var_pct"]["p1"])
d = ROOT / "reports" / "phase6_external"
(d / "threshold_derivation.json").write_text(json.dumps(out, indent=2))
md = [f"# Tile threshold derivation (TCGA only)\n",
      f"Seeded sample of {a.n} of {len(names)} tiles in TRAIN.zip (seed {a.seed}); `scripts/derive_tile_thresholds.py`.\n",
      "| percentile | tissue fraction (sat>0.08) | Laplacian var |", "|---|---|---|"]
md += [f"| {p} | {out['tissue_fraction_pct'][f'p{p}']:.3f} | {out['blur_laplacian_var_pct'][f'p{p}']:.1f} |" for p in P]
md += [f"\nCommitted defaults: tissue >= {sig[0]}, blur >= {sig[1]}. Share of the TCGA sample passing both: "
       f"{out['frac_tcga_sample_passing_committed']:.3f} (tissue only {out['frac_pass_tissue_only']:.3f}, blur only {out['frac_pass_blur_only']:.3f}).",
       f"\nTissue default <= p1: {out['tissue_default_at_or_below_p1']}. Blur default <= p1: {out['blur_default_at_or_below_p1']}."]
(d / "threshold_derivation.md").write_text("\n".join(md) + "\n")
print(json.dumps(out, indent=2))
