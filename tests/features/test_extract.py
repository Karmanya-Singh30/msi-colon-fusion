import zipfile

import numpy as np
import torch
from PIL import Image

from msi.features.extract import Encoder, extract, index_zips, parse_member


class Fake(Encoder):
    name, dim = "fake", 4
    calls = 0

    def __call__(self, x):
        Fake.calls += x.shape[0]
        return x.mean((2, 3)).repeat(1, 2)[:, :4] if x.shape[1] == 3 else None


def _jpg(color):
    import io
    b = io.BytesIO()
    Image.new("RGB", (512, 512), color).save(b, "JPEG")
    return b.getvalue()


def _make(tmp_path):
    spec = {"TRAIN": {"MSIH": [("TCGA-AA-0001", 3), ("TCGA-AA-0002", 2)]}, "TEST": {"nonMSIH": [("TCGA-BB-0003", 5)]}}
    zips = []
    for split, d in spec.items():
        zp = tmp_path / f"{split}.zip"
        with zipfile.ZipFile(zp, "w") as z:
            for lab, pats in d.items():
                for p, n in pats:
                    for i in range(n):
                        z.writestr(f"{split}/{lab}/{p}-01Z-00-DX1.UUID_({100 + i},{200 + i}).jpg", _jpg((40 * i, 90, 160)))
        zips.append(zp)
    return zips


def test_parse():
    assert parse_member("TRAIN/MSIH/TCGA-5M-AAT6-01Z-00-DX1.8834C952-14E3_(12089,43730).jpg") == ("TCGA-5M-AAT6", 12089, 43730)
    assert parse_member("TRAIN/MSIH/") is None


def test_extract_resume_and_manifest(tmp_path):
    zips = _make(tmp_path)
    assert {k: len(v) for k, v in index_zips(zips).items()} == {"TCGA-AA-0001": 3, "TCGA-AA-0002": 2, "TCGA-BB-0003": 5}
    out = tmp_path / "feat"
    # batch 4 spans patient boundaries; num_workers=2 exercises per-worker handles
    m = extract(zips, out, Fake(), device="cpu", batch_size=4, num_workers=2, log=None)
    assert m["n_patients"] == 3 and m["n_tiles"] == 10
    d = np.load(out / "fake" / "TCGA-BB-0003.npz")
    assert d["features"].dtype == np.float16 and d["features"].shape == (5, 4)
    assert d["coords"].tolist()[0] == [100, 200] and str(d["splits"][0]) == "TEST" and len(d["names"]) == 5
    assert len(m["zips"]["TRAIN.zip"]["sha256"]) == 64
    # tile order is preserved: brighter red channel with i -> monotone feature
    r = np.load(out / "fake" / "TCGA-AA-0001.npz")["features"][:, 0].astype(float)
    assert (np.diff(r) > 0).all()
    # resume: second run does no encoder work
    Fake.calls = 0
    extract(zips, out, Fake(), device="cpu", batch_size=4, num_workers=0)
    assert Fake.calls == 0
    # corrupt/partial cache file is recomputed
    (out / "fake" / "TCGA-AA-0002.npz").write_bytes(b"junk")
    extract(zips, out, Fake(), device="cpu", batch_size=4, num_workers=0)
    assert Fake.calls == 2 and np.load(out / "fake" / "TCGA-AA-0002.npz")["features"].shape == (2, 4)


def test_crop_modes_and_subset(tmp_path):
    zips = _make(tmp_path)
    m = extract(zips, tmp_path / "f2", Fake(), crop="resize", device="cpu", num_workers=0, patients=2, max_tiles=2)
    assert m["n_patients"] == 2 and m["n_tiles"] == 4 and (tmp_path / "f2" / "fake-resize").is_dir()
