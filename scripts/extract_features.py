"""Usage: python scripts/extract_features.py --encoder resnet50 [--crop center|resize] [--device cuda]
Subset test: add --patients 2 --max-tiles 16 --out D:/tmp/feat_test  (--out required for subsets)."""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from msi.features.extract import ENCODERS, extract  # noqa: E402

if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("--encoder", choices=ENCODERS, default="resnet50")
    a.add_argument("--crop", choices=["center", "resize"], default="center")
    a.add_argument("--raw", default="D:/Data/msi-colon/raw")
    a.add_argument("--out", default=None)
    a.add_argument("--device", default=None)
    a.add_argument("--batch-size", type=int, default=None)
    a.add_argument("--num-workers", type=int, default=4)
    a.add_argument("--patients", type=int, default=None)
    a.add_argument("--max-tiles", type=int, default=None)
    a = a.parse_args()
    if (a.patients or a.max_tiles) and not a.out:
        sys.exit("subset runs need an explicit --out (would pollute the real cache)")
    raw = Path(a.raw)
    m = extract([raw / "TRAIN.zip", raw / "TEST.zip"], a.out or "D:/Data/msi-colon/features", ENCODERS[a.encoder](),
                crop=a.crop, device=a.device, batch_size=a.batch_size, num_workers=a.num_workers,
                patients=a.patients, max_tiles=a.max_tiles, sha_file=raw / "manifest.sha256")
    print({k: v for k, v in m.items() if k != "tiles_per_patient"})
