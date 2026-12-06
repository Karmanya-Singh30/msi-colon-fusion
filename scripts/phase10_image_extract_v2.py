"""Extract Phikon-v2 CLS features (224 centre crop, same as the Phikon v1 cache) for all tiles. Resumable. Local safetensors only."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from msi.features.extract import extract  # noqa: E402
from msi.image2.encoders import PhikonV2  # noqa: E402

if __name__ == "__main__":
    raw = Path("D:/Data/msi-colon/raw")
    m = extract([raw / "TRAIN.zip", raw / "TEST.zip"], "D:/Data/msi-colon/features", PhikonV2(), sha_file=raw / "manifest.sha256",
                num_workers=4, batch_size=64)
    print({k: v for k, v in m.items() if k != "tiles_per_patient"})
