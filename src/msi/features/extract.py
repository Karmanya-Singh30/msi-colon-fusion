"""Resumable frozen-encoder feature extraction straight from the Zenodo tile zips (no unzip).

Cache: <out>/<encoder>[-resize]/<patient>.npz with features (float16 [n,d]), coords (int64 [n,2]),
names (member basenames), splits. One file per patient, written atomically; existing valid files are skipped.
"""
from __future__ import annotations

import hashlib
import io
import json
import logging
import os
import re
import time
import zipfile
from collections import defaultdict
from pathlib import Path

import numpy as np
import torch
from PIL import Image
from torch.utils.data import DataLoader, Dataset

_NAME = re.compile(r"(TCGA-\w\w-\w{4})[^/]*_\((\d+),(\d+)\)\.jpg$", re.I)
CROP = 224


def parse_member(name: str):
    """-> (patient_id, x, y) or None for non-tile members."""
    m = _NAME.search(name)
    return (m.group(1).upper(), int(m.group(2)), int(m.group(3))) if m else None


def index_zips(zip_paths):
    """patient -> sorted list of (zip_path, member, x, y). Deterministic order."""
    idx = defaultdict(list)
    for zp in map(Path, zip_paths):
        with zipfile.ZipFile(zp) as z:
            for n in z.namelist():
                p = parse_member(n)
                if p:
                    idx[p[0]].append((str(zp), n, p[1], p[2]))
    return {k: sorted(v, key=lambda t: (t[0], t[1])) for k, v in sorted(idx.items())}


class TileDataset(Dataset):
    """Reads JPEG bytes from zips; one ZipFile handle per (worker, zip), opened lazily after fork/spawn."""

    def __init__(self, items, crop="center"):
        assert crop in ("center", "resize")
        self.items, self.crop, self._z = items, crop, {}

    def __len__(self):
        return len(self.items)

    def __getitem__(self, i):
        zp, member = self.items[i][:2]
        z = self._z.get(zp) or self._z.setdefault(zp, zipfile.ZipFile(zp))
        im = Image.open(io.BytesIO(z.read(member))).convert("RGB")
        if self.crop == "resize":
            im = im.resize((CROP, CROP), Image.BICUBIC, reducing_gap=None)
        else:  # native 0.5 um/px centre crop (PLAN default); pad-free if tile >= 224
            w, h = im.size
            l, t = (w - CROP) // 2, (h - CROP) // 2
            im = im.crop((l, t, l + CROP, t + CROP))
        return torch.from_numpy(np.asarray(im).copy()).permute(2, 0, 1)  # uint8 [3,224,224]

    def __getstate__(self):
        return {**self.__dict__, "_z": {}}


class Encoder:
    """Interface: .name, .dim, .mean, .std, __call__(float [B,3,224,224], already normalised) -> [B,dim]."""

    name: str
    dim: int
    mean = (0.485, 0.456, 0.406)
    std = (0.229, 0.224, 0.225)

    def to(self, device):
        return self

    def __call__(self, x):
        raise NotImplementedError


class TimmResNet50(Encoder):
    name, dim = "resnet50_a1_in1k", 2048

    def __init__(self):
        import timm
        self.model = timm.create_model("resnet50.a1_in1k", pretrained=True, num_classes=0).eval()
        cfg = timm.data.resolve_data_config({}, model=self.model)
        self.mean, self.std = tuple(cfg["mean"]), tuple(cfg["std"])

    def to(self, device):
        self.model.to(device)
        return self

    def __call__(self, x):
        return self.model(x)  # num_classes=0 -> global-avg-pooled 2048-d


class Phikon(Encoder):
    name, dim = "phikon", 768

    def __init__(self):
        from transformers import ViTModel
        self.model = ViTModel.from_pretrained("owkin/phikon", add_pooling_layer=False).eval()

    def to(self, device):
        self.model.to(device)
        return self

    def __call__(self, x):
        return self.model(pixel_values=x).last_hidden_state[:, 0, :]  # CLS token, as in the model card


ENCODERS = {"resnet50": TimmResNet50, "phikon": Phikon}


def _sha_lookup(sha_file):
    out = {}
    if sha_file and Path(sha_file).exists():
        for line in Path(sha_file).read_text().splitlines():
            if line.strip():
                h, n = line.split(None, 1)
                out[n.strip().lstrip("*")] = h
    return out


def zip_sha256(path, known=None):
    path = Path(path)
    if known and path.name in known:
        return known[path.name]
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def _valid(path, n):
    try:
        with np.load(path) as d:
            return d["features"].shape[0] == n == d["coords"].shape[0]
    except Exception:
        return False


def _save(path, feats, items, encoder, crop):
    tmp = path.with_name(path.stem + ".tmp.npz")
    np.savez(tmp, features=np.concatenate(feats).astype(np.float16),
             coords=np.array([[i[2], i[3]] for i in items], dtype=np.int64),
             names=np.array([i[1].rsplit("/", 1)[-1] for i in items]),
             splits=np.array([Path(i[0]).stem for i in items]),
             encoder=encoder.name, crop=crop)
    os.replace(tmp, path)


def extract(zip_paths, out_root, encoder, *, crop="center", device=None, batch_size=None, num_workers=4,
            patients=None, max_tiles=None, sha_file=None, log=None):
    """Extract features for every patient not already cached. Returns the manifest dict."""
    device = device or ("cuda" if torch.cuda.is_available() else "cpu")
    batch_size = batch_size or (128 if device == "cuda" else 32)
    out = Path(out_root) / (encoder.name + ("" if crop == "center" else "-resize"))
    out.mkdir(parents=True, exist_ok=True)
    lg = log or logging.getLogger("msi.extract")
    if not lg.handlers:
        lg.setLevel(logging.INFO)
        for h in (logging.FileHandler(out / "extract.log"), logging.StreamHandler()):
            h.setFormatter(logging.Formatter("%(asctime)s %(message)s"))
            lg.addHandler(h)

    idx = index_zips(zip_paths)
    if patients is not None:
        idx = dict(list(idx.items())[:patients]) if isinstance(patients, int) else {p: idx[p] for p in patients}
    if max_tiles:
        idx = {p: v[:max_tiles] for p, v in idx.items()}
    todo = {p: v for p, v in idx.items() if not _valid(out / f"{p}.npz", len(v))}
    lg.info("device=%s encoder=%s crop=%s patients=%d todo=%d tiles_todo=%d", device, encoder.name, crop,
            len(idx), len(todo), sum(map(len, todo.values())))

    if todo:
        enc = encoder.to(device)
        mean = torch.tensor(encoder.mean, device=device).view(1, 3, 1, 1)
        std = torch.tensor(encoder.std, device=device).view(1, 3, 1, 1)
        flat = [(p, it) for p, v in todo.items() for it in v]
        dl = DataLoader(TileDataset([it for _, it in flat], crop), batch_size=batch_size, shuffle=False,
                        num_workers=num_workers, persistent_workers=num_workers > 0,
                        pin_memory=device == "cuda")
        order, pos, buf, done, t0 = list(todo), 0, [], 0, time.time()
        got = 0  # tiles accumulated for current patient
        with torch.inference_mode():
            for xb in dl:
                x = (xb.to(device, non_blocking=True).float() / 255 - mean) / std
                with torch.autocast("cuda", dtype=torch.float16, enabled=device == "cuda"):
                    f = enc(x)
                f = f.float().cpu().numpy()
                assert f.shape[1] == encoder.dim, (f.shape, encoder.dim)
                s = 0
                while s < len(f):  # a batch can span patients
                    p = order[pos]
                    take = min(len(todo[p]) - got, len(f) - s)
                    buf.append(f[s:s + take]); got += take; s += take
                    if got == len(todo[p]):
                        _save(out / f"{p}.npz", buf, todo[p], encoder, crop)
                        pos, buf, got, done = pos + 1, [], 0, done + 1
                        if done % 10 == 0 or done == len(todo):
                            lg.info("%d/%d patients, %.1f tiles/s", done, len(todo),
                                    sum(len(todo[q]) for q in order[:done]) / (time.time() - t0))
    return write_manifest(out, zip_paths, encoder, crop, sha_file)


def write_manifest(out, zip_paths, encoder, crop, sha_file=None):
    known = _sha_lookup(sha_file)
    counts = {}
    for f in sorted(Path(out).glob("*.npz")):
        if not f.name.endswith(".tmp.npz"):
            with np.load(f) as d:
                counts[f.stem] = int(d["features"].shape[0])
    m = {"encoder": encoder.name, "dim": encoder.dim, "crop": crop, "n_patients": len(counts),
         "n_tiles": sum(counts.values()), "tiles_per_patient": counts,
         "zips": {Path(z).name: {"sha256": zip_sha256(z, known), "bytes": Path(z).stat().st_size}
                  for z in zip_paths}}
    (Path(out) / "manifest.json").write_text(json.dumps(m, indent=1))
    return m
