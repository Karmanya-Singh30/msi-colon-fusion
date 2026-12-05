"""Rebuild cptac_tables/manifest.csv: one slide per MSI-labelled patient from the IDC `cptac_coad` series (offline, uses the
idc-index parquet bundled with the installed `idc-index` package; no download), via msi.external.cptac.pick_slides.
Needs cptac_tables/samp.json (cBioPortal coad_cptac_2019 clinical sample attributes).
Writes <out> (default: cptac_tables/manifest_rebuilt.csv) and, if cptac_tables/manifest.csv exists, prints a comparison.
The IDC index is versioned, so a newer idc-index can in principle change series size/UID; compare before overwriting."""
import argparse
import sys
from pathlib import Path

import pandas as pd
from idc_index import IDCClient

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from msi.external.cptac import load_labels, pick_slides  # noqa: E402

T = Path("D:/Data/msi-colon/cptac_tables")
ap = argparse.ArgumentParser()
ap.add_argument("--out", default=str(T / "manifest_rebuilt.csv"))
a = ap.parse_args()

c = IDCClient()
sm = c.index.query("collection_id == 'cptac_coad' and Modality == 'SM'")[
    ["PatientID", "SeriesInstanceUID", "SeriesDescription", "series_size_MB"]]
m = pick_slides(sm, load_labels(T / "samp.json")).sort_values("PatientID").reset_index(drop=True)
m.to_csv(a.out, index=False)
print(f"wrote {a.out}: {len(m)} rows, {m.PatientID.nunique()} patients, labels {m.label.value_counts().to_dict()}")
ref = T / "manifest.csv"
if ref.exists() and Path(a.out).resolve() != ref.resolve():
    r = pd.read_csv(ref).sort_values("PatientID").reset_index(drop=True)
    same = list(r.columns) == list(m.columns) and len(r) == len(m) and (r.PatientID == m.PatientID).all()
    print("columns equal:", list(r.columns) == list(m.columns), "| same patients:", same)
    if same:
        print("UID equal:", (r.SeriesInstanceUID == m.SeriesInstanceUID).all(), "| label equal:", (r.label == m.label).all(),
              "| size equal:", ((r.series_size_MB - m.series_size_MB).abs() < 1e-3).all())
