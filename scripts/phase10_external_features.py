"""Phase 10: features of the SAME 24 bag tiles (bag seed 0) Phase 6 used, for ResNet-50 resize and Phikon, plus a ResNet-50 centre
recompute as a tile-identity check against the Phase 6 cache. Tiles are re-read from the saved level-0 window coords
(1024 px -> 512 px LANCZOS -> Macenko to the same fixed reference). Phase 6 files are only read. HF offline (no weights download).
Output: D:/Data/msi-colon/features/cptac2/{resnet50_resize,phikon,resnet50_center_check}/<patient>.npz"""
import os
import sys
from pathlib import Path

os.environ["HF_HUB_OFFLINE"] = "1"
import numpy as np
import pandas as pd
import torch
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from msi.data.bags import build_bag  # noqa: E402
from msi.external.cptac import macenko_normalise  # noqa: E402
from msi.features.extract import CROP, Phikon, TimmResNet50  # noqa: E402

RAW, OLD = Path("D:/Data/msi-colon/raw/cptac"), Path("D:/Data/msi-colon/features/cptac_resnet50_a1_in1k")
OUT = Path("D:/Data/msi-colon/features/cptac2"); dev = "cuda"
ref = np.load("D:/Data/msi-colon/cptac_work/macenko_ref.npz", allow_pickle=True); HE, maxC = ref["HE"], ref["maxC"]
encs = {}
for name, cls in (("resnet", TimmResNet50), ("phikon", Phikon)):
    e = cls().to(dev); encs[name] = (e, torch.tensor(e.mean, device=dev).view(1, 3, 1, 1), torch.tensor(e.std, device=dev).view(1, 3, 1, 1))


def feats(name, x):  # x uint8 [B,3,224,224]
    e, m, s = encs[name]
    with torch.inference_mode(), torch.autocast("cuda", dtype=torch.float16):
        return e((x.to(dev).float() / 255 - m) / s).float().cpu().numpy()


from wsidicom import WsiDicom  # noqa: E402
man = pd.read_csv("D:/Data/msi-colon/cptac_tables/manifest.csv")
for k in ("resnet50_resize", "phikon", "resnet50_center_check"):
    (OUT / k).mkdir(parents=True, exist_ok=True)
for r in man.itertuples():
    if all((OUT / k / f"{r.PatientID}.npz").exists() for k in ("resnet50_resize", "phikon", "resnet50_center_check")):
        continue
    d = np.load(OLD / f"{r.PatientID}.npz"); co = d["coords"]
    sel = build_bag(np.arange(len(co))[:, None].astype("f4"), 24, 0)[0][:, 0].astype(int)  # same indices as Phase 6 bag
    cen, rsz = [], []
    with WsiDicom.open(str(RAW / r.PatientID / r.SeriesInstanceUID)) as s:
        for i in sel:
            a = s.read_region(tuple(int(v) for v in co[i]), 0, (1024, 1024)).convert("RGB").resize((512, 512), Image.LANCZOS)
            a, _ = macenko_normalise(np.asarray(a), HE, maxC)
            o = (512 - CROP) // 2
            cen.append(a[o:o + CROP, o:o + CROP])
            rsz.append(np.asarray(Image.fromarray(a).resize((CROP, CROP), Image.BICUBIC, reducing_gap=None)))
    t = lambda L: torch.from_numpy(np.stack(L)).permute(0, 3, 1, 2)
    fc = feats("resnet", t(cen)); fr = feats("resnet", t(rsz)); fp = feats("phikon", t(cen))
    old = d["features"][sel].astype("f4")
    err = float(np.abs(fc - old).max()); rel = float(np.linalg.norm(fc - old) / np.linalg.norm(old))
    for k, f in (("resnet50_resize", fr), ("phikon", fp), ("resnet50_center_check", fc)):
        np.savez(OUT / k / f"{r.PatientID}.npz", features=f.astype(np.float16), sel=sel, coords=co[sel], max_abs_vs_cache=err, rel_err_vs_cache=rel)
    print(r.PatientID, f"maxabs={err:.4f} rel={rel:.5f}", flush=True)
