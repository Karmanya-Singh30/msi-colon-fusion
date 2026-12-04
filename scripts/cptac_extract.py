"""Step 2 (after scripts/cptac_download.py). CPTAC-COAD tiling + resnet50.a1_in1k features. NO model scores are produced here.

Per slide (wsidicom, level 0 = 0.25 um/px): thumbnail -> tissue mask -> grid of non-overlapping 1024 px windows with >=50% tissue
-> seeded shuffle -> read 1024 px, downsample to 512 px (0.5 um/px, LANCZOS) -> tile filter (>=50% tissue, Laplacian var >= 100)
-> Macenko to a fixed TCGA-Zenodo reference tile -> centre-224 crop -> resnet50.a1_in1k (same code path as
msi.features.extract: ImageNet-timm normalisation, fp16 autocast). Stops at 400 accepted tiles/slide.
Output: D:/Data/msi-colon/features/cptac_resnet50_a1_in1k/<patient>.npz (features f16, coords, tissue, blur) and
D:/Data/msi-colon/cptac_work/thumbs/<patient>.jpg (mask overlay), then run scripts/cptac_montage.py.
Resumable. Usage: python scripts/cptac_extract.py [--limit K]
"""
import argparse
import io
import sys
import zipfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from msi.external.cptac import (candidate_windows, macenko_fit, macenko_normalise, patient_seed, tile_ok,  # noqa: E402
                                tissue_mask)
from msi.features.extract import CROP, TimmResNet50, index_zips  # noqa: E402

RAW, WORK = Path("D:/Data/msi-colon/raw/cptac"), Path("D:/Data/msi-colon/cptac_work")
OUT = Path("D:/Data/msi-colon/features/cptac_resnet50_a1_in1k")
MAX_TILES, MAX_READS, WIN = 400, 1500, 1024


def reference():
    """Fixed in advance: first (sorted) tile of TCGA-3L-AA1B in TRAIN.zip with >=80% tissue. Cached to WORK/macenko_ref.npz."""
    f = WORK / "macenko_ref.npz"
    if f.exists():
        d = np.load(f, allow_pickle=True)
        return d["HE"], d["maxC"], str(d["name"])
    zp = "D:/Data/msi-colon/raw/TRAIN.zip"
    it = index_zips([zp])["TCGA-3L-AA1B"]
    with zipfile.ZipFile(zp) as z:
        for _, member, _, _ in it:
            im = np.asarray(Image.open(io.BytesIO(z.read(member))).convert("RGB"))
            if tissue_mask(im, sat_thr=0.08).mean() >= 0.8:
                HE, maxC = macenko_fit(im)
                np.savez(f, HE=HE, maxC=maxC, name=member)
                return HE, maxC, member
    raise RuntimeError("no reference tile")


def process(pid, slide_dir, enc, dev, mean, std, ref, pool):
    from wsidicom import WsiDicom
    with WsiDicom.open(str(slide_dir)) as s:
        sp = float(s.pixel_spacing.width) * 1000
        assert abs(sp - 0.25) < 0.01, (pid, sp)
        th = s.read_thumbnail((2000, 2000)).convert("RGB")
        W, H = s.size.width, s.size.height
        scale = W / th.width
        tha = np.asarray(th)
        mask = tissue_mask(tha)
        cands = candidate_windows(mask, scale, WIN, 0.5, patient_seed(pid))[:MAX_READS]

        def load(xy):
            im = s.read_region(xy, 0, (WIN, WIN)).convert("RGB").resize((512, 512), Image.LANCZOS)
            a = np.asarray(im)
            ok, frac, blur = tile_ok(a)
            if not ok:
                return None
            a, _ = macenko_normalise(a, ref[0], ref[1])
            return a, frac, blur

        feats, coords, fr, bl, nread, nnorm = [], [], [], [], 0, 0
        for c0 in range(0, len(cands), 48):
            if len(coords) >= MAX_TILES:
                break
            chunk = cands[c0:c0 + 48]
            res = list(pool.map(load, chunk))
            nread += len(chunk)
            keep = [(xy, r) for xy, r in zip(chunk, res) if r is not None][:MAX_TILES - len(coords)]
            if not keep:
                continue
            o = (CROP - 512) // 2 * -1
            x = torch.from_numpy(np.stack([r[0][o:o + CROP, o:o + CROP] for _, r in keep])).permute(0, 3, 1, 2)
            with torch.inference_mode(), torch.autocast("cuda", dtype=torch.float16):
                f = enc((x.to(dev).float() / 255 - mean) / std).float().cpu().numpy()
            feats.append(f); coords += [xy for xy, _ in keep]; fr += [r[1] for _, r in keep]; bl += [r[2] for _, r in keep]
    # thumbnail overlay: tissue mask tint + accepted tile centres
    ov = tha.copy()
    ov[mask] = (0.6 * ov[mask] + 0.4 * np.array([0, 255, 0])).astype(np.uint8)
    for x_, y_ in coords:
        cx, cy = int((x_ + WIN / 2) / scale), int((y_ + WIN / 2) / scale)
        ov[max(cy - 2, 0):cy + 3, max(cx - 2, 0):cx + 3] = (255, 0, 0)
    (WORK / "thumbs").mkdir(parents=True, exist_ok=True)
    Image.fromarray(ov).save(WORK / "thumbs" / f"{pid}.jpg", quality=85)
    return dict(features=np.concatenate(feats).astype(np.float16) if feats else np.zeros((0, 2048), np.float16),
                coords=np.array(coords, np.int64).reshape(-1, 2), tissue=np.array(fr, np.float32), blur=np.array(bl, np.float32),
                n_candidates=len(cands), n_read=nread, slide_wh=np.array([W, H]), mask_frac=float(mask.mean()))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--limit", type=int); ap.add_argument("--threads", type=int, default=6)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True); WORK.mkdir(parents=True, exist_ok=True)
    man = pd.read_csv("D:/Data/msi-colon/cptac_tables/manifest.csv")
    ref = reference()
    print("macenko ref", ref[2], flush=True)
    dev = "cuda"
    e = TimmResNet50(); enc = e.to(dev)
    mean = torch.tensor(e.mean, device=dev).view(1, 3, 1, 1); std = torch.tensor(e.std, device=dev).view(1, 3, 1, 1)
    pool = ThreadPoolExecutor(a.threads)
    for i, r in enumerate(man.itertuples()):
        if a.limit and i >= a.limit:
            break
        f = OUT / f"{r.PatientID}.npz"
        d = RAW / r.PatientID
        if f.exists() or not (d / ".done").exists():
            continue
        t = time.time()
        o = process(r.PatientID, d / r.SeriesInstanceUID, e, dev, mean, std, ref, pool)
        np.savez(f.with_suffix(".tmp.npz"), **o, series=r.SeriesInstanceUID)
        f.with_suffix(".tmp.npz").replace(f)
        print(f"{i + 1}/{len(man)} {r.PatientID} tiles={len(o['coords'])} cand={o['n_candidates']} read={o['n_read']} "
              f"mask={o['mask_frac']:.2f} {time.time() - t:.0f}s", flush=True)
