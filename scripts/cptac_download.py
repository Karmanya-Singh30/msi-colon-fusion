"""Step 1. Download the manifest's 62 IDC series (one tumour slide per labelled patient) to D:/Data/msi-colon/raw/cptac/<patient>/.
Resumable. Hard cap: refuses to start if manifest size > 30 GB. Manifest cptac_tables/manifest.csv is reproduced by scripts/build_cptac_manifest.py (offline idc-index + samp.json; no --manifest option exists)."""
import sys
from pathlib import Path

import pandas as pd
from idc_index import IDCClient

OUT = Path("D:/Data/msi-colon/raw/cptac")
m = pd.read_csv("D:/Data/msi-colon/cptac_tables/manifest.csv")
assert m.series_size_MB.sum() / 1024 < 30, "would exceed 30 GB cap"
c = IDCClient()
# optional: `--helper K` starts from the end with offset K (parallel workers); skips dirs another worker has begun
h = int(sys.argv[sys.argv.index("--helper") + 1]) if "--helper" in sys.argv else None
rows = list(m.iterrows())[::-1][h::3] if h is not None else list(m.iterrows())
for i, r in rows:
    d = OUT / r.PatientID
    if h is not None and d.exists():
        continue
    if d.exists() and any(d.rglob("*.dcm")) and (d / ".done").exists():
        continue
    c.download_from_selection(seriesInstanceUID=[r.SeriesInstanceUID], downloadDir=str(d), dirTemplate="%SeriesInstanceUID")
    (d / ".done").write_text(r.SeriesInstanceUID)
    print(i + 1, len(m), r.PatientID, r.series_size_MB, flush=True)
