import json

import numpy as np
import pandas as pd
import pytest

from msi.data.bags import build_bag
from msi.external.cptac import (candidate_windows, load_labels, macenko_fit, macenko_normalise, patient_seed,
                                pick_slides, tile_ok, tissue_mask)


def test_load_labels(tmp_path):
    rec = lambda p, v: {"patientId": p, "clinicalAttributeId": "MSI_STATUS", "value": v}
    f = tmp_path / "s.json"
    f.write_text(json.dumps([rec("A", "MSI-H"), rec("B", "MSS"), rec("C", "NA"), {"patientId": "A", "clinicalAttributeId": "X", "value": "q"}]))
    with pytest.raises(ValueError):  # unexpected value is loud, not silently dropped
        load_labels(f)
    f.write_text(json.dumps([rec("A", "MSI-H"), rec("B", "MSS")]))
    d = load_labels(f)
    assert dict(zip(d.patient_id, d.label)) == {"A": 1, "B": 0}


def test_pick_slides_one_per_patient_never_normal():
    sm = pd.DataFrame({"PatientID": ["A", "A", "A", "B", "C", "C"],
                       "SeriesInstanceUID": list("uvwxyz"),
                       "SeriesDescription": ["HE", "HE tumor_tissue", "HE normal_tissue", "HE normal_tissue", "HE", "HE"],
                       "series_size_MB": [1, 50, 1, 1, 9, 5]})
    lab = pd.DataFrame({"patient_id": ["A", "B", "C", "D"], "label": [1, 0, 0, 1]})
    m = pick_slides(sm, lab)
    got = dict(zip(m.PatientID, m.SeriesInstanceUID))
    assert got == {"A": "v", "C": "z"}  # tumour tag beats smaller untyped; B (normal only) and D (no slide) absent


def _img():
    im = np.full((200, 200, 3), 250, np.uint8)  # white background
    im[50:150, 50:150] = (200, 90, 160)  # pink-purple tissue
    return im


def test_tissue_mask_and_tile_ok():
    m = tissue_mask(_img())
    assert m[100, 100] and not m[10, 10]
    assert 0.2 < m.mean() < 0.3
    assert not tile_ok(np.full((64, 64, 3), 250, np.uint8))[0]  # blank


def test_candidate_windows_in_bounds_seeded():
    mask = np.zeros((40, 80), bool); mask[:, :32] = True  # left 2 window-columns tissue; scale 64 px -> 16 thumb px windows
    w = candidate_windows(mask, 64, 1024, 0.5, seed=1)
    assert sorted(w) == sorted({(i * 1024, j * 1024) for i in range(2) for j in range(2)})
    assert w == candidate_windows(mask, 64, 1024, 0.5, seed=1)
    assert patient_seed("01CO001") == patient_seed("01CO001") != patient_seed("01CO002")


def test_macenko_self_map_close_and_changes_other_stain():
    rng = np.random.default_rng(0)
    H, E = np.array([0.65, 0.70, 0.29]), np.array([0.07, 0.99, 0.11])
    def synth(a, b):
        c = rng.uniform(0.1, 1.5, (2, 128 * 128))
        return np.clip(255 * np.exp(-np.stack([a, b], 1) @ c), 0, 255).T.reshape(128, 128, 3).astype(np.uint8)
    ref = synth(H, E)
    HE, mx = macenko_fit(ref)
    same, ok = macenko_normalise(ref, HE, mx)
    assert ok and np.abs(same.astype(int) - ref).mean() < 8
    other = synth(np.array([0.5, 0.75, 0.40]), np.array([0.2, 0.95, 0.2]))
    out, _ = macenko_normalise(other, HE, mx)
    assert np.abs(out.mean((0, 1)) - ref.mean((0, 1))).sum() < np.abs(other.mean((0, 1)) - ref.mean((0, 1))).sum()


def test_bag_short_slide_flagged():
    b, u = build_bag(np.ones((10, 4), "f4"), 24, 0)
    assert b.shape == (24, 4) and u == 10
