"""Step 3. Montage of all slide thumbnails (green = tissue mask, red dots = accepted tile centres) with patient id and tile count.
Output reports/phase6_external/slide_montage.jpg. Inspect it, then write reports/phase6_external/exclusions.csv
(patient_id,reason) BEFORE running scripts/run_cptac_external.py (the scoring step refuses to run without that file)."""
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw

W = Path("D:/Data/msi-colon/cptac_work/thumbs"); F = Path("D:/Data/msi-colon/features/cptac_resnet50_a1_in1k")
fs = sorted(W.glob("*.jpg")); S, cols = 300, 8
rows = -(-len(fs) // cols)
M = Image.new("RGB", (cols * S, rows * (S + 14)), "white"); dr = ImageDraw.Draw(M)
for k, f in enumerate(fs):
    im = Image.open(f); im.thumbnail((S, S))
    x, y = (k % cols) * S, (k // cols) * (S + 14)
    M.paste(im, (x, y + 14))
    with np.load(F / f"{f.stem}.npz") as d:
        n = len(d["coords"])
    dr.text((x + 2, y + 1), f"{f.stem} n={n}", fill="black")
M.save("reports/phase6_external/slide_montage.jpg", quality=70)
print(len(fs), M.size)
