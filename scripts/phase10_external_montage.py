"""QC montage for Phase 10 (same thumbnails as Phase 6, new output path; adds slide type tag). Inspect BEFORE scoring."""
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image, ImageDraw

W = Path("D:/Data/msi-colon/cptac_work/thumbs"); F = Path("D:/Data/msi-colon/features/cptac_resnet50_a1_in1k")
man = pd.read_csv("D:/Data/msi-colon/cptac_tables/manifest.csv").set_index("PatientID")
fs = sorted(W.glob("*.jpg")); S, cols = 300, 8
M = Image.new("RGB", (cols * S, -(-len(fs) // cols) * (S + 14)), "white"); dr = ImageDraw.Draw(M)
for k, f in enumerate(fs):
    im = Image.open(f); im.thumbnail((S, S)); x, y = (k % cols) * S, (k // cols) * (S + 14)
    M.paste(im, (x, y + 14))
    with np.load(F / f"{f.stem}.npz") as d:
        n = len(d["coords"])
    dr.text((x + 2, y + 1), f"{f.stem} n={n} {'T' if 'tumor' in man.SeriesDescription[f.stem] else 'untyped'}", fill="black")
M.save("reports/phase10_external/slide_montage.jpg", quality=70); print(len(fs), M.size)
