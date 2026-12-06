"""Phikon-v2 encoder for msi.features.extract.extract (safetensors from a local dir; no pickle, no tokens)."""
from msi.features.extract import Encoder


class PhikonV2(Encoder):
    name, dim = "phikon-v2", 1024
    mean, std = (0.485, 0.456, 0.406), (0.229, 0.224, 0.225)  # preprocessor_config.json

    def __init__(self, path="D:/Data/msi-colon/models/phikon-v2"):
        from transformers import AutoModel
        self.model = AutoModel.from_pretrained(path, local_files_only=True).eval()

    def to(self, device):
        self.model.to(device)
        return self

    def __call__(self, x):
        return self.model(pixel_values=x).last_hidden_state[:, 0, :]  # CLS token, as in the model card
