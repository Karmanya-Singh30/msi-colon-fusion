import json
from pathlib import Path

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
    assert dict(zip(m.PatientID, m.label)) == {"A": 1, "C": 0}  # labels follow the patient, not the row order
    assert (m.patient_id == m.PatientID).all()


T = Path("D:/Data/msi-colon/cptac_tables")


@pytest.mark.skipif(not (T / "manifest.csv").exists() or not (T / "samp.json").exists(), reason="CPTAC tables not on this machine")
def test_manifest_labels_match_load_labels():
    m, lab = pd.read_csv(T / "manifest.csv"), load_labels(T / "samp.json")
    assert m.PatientID.is_unique and (m.PatientID == m.patient_id).all()
    assert not m.SeriesDescription.fillna("").str.contains("normal").any()
    assert dict(zip(m.PatientID, m.label)) == {p: l for p, l in zip(lab.patient_id, lab.label) if p in set(m.PatientID)}


def _img():
    im = np.full((200, 200, 3), 250, np.uint8)  # white background
    im[50:150, 50:150] = (200, 90, 160)  # pink-purple tissue
    return im


def _flat(rgb, n=64):
    return np.full((n, n, 3), rgb, np.uint8)


def _textured(rgb, amp=60, n=64, seed=0):
    return np.clip(_flat(rgb, n) + np.random.default_rng(seed).integers(-amp, amp, (n, n, 3)), 0, 240).astype(np.uint8)


def test_tissue_mask():
    m = tissue_mask(_img())
    assert m[100, 100] and not m[10, 10]
    assert 0.2 < m.mean() < 0.3
    # bright saturated pixel (V=1, sat 0.22) is glass/artefact, not tissue: white cutoff must act
    assert not tissue_mask(_flat((255, 200, 200)), sat_thr=0.08).any()
    assert tissue_mask(_flat((200, 150, 150)), sat_thr=0.08).all()


def test_tile_ok_thresholds():
    ok = lambda im: tile_ok(im)[0]
    assert not ok(_flat((250, 250, 250)))  # blank
    base = np.full((64, 64, 3), 250, np.uint8)
    tex = _textured((190, 110, 160))
    assert ok(tex)  # textured tissue passes (blur threshold must not be huge)
    assert not ok(_flat((190, 110, 160)))  # fully tissue but perfectly smooth: blur filter must act (threshold > 0)
    t = base.copy(); t[:, :19] = tex[:, :19]  # ~30% tissue, sharp
    assert 0.25 < tile_ok(t)[1] < 0.35 and not ok(t)  # tissue-fraction threshold must be well above 0.2
    t = base.copy(); t[:, :38] = tex[:, :38]  # ~59% tissue
    assert ok(t)
    low = _textured((200, 175, 175), amp=30)  # sat ~0.12-0.15: above 0.08, below 0.25
    assert tile_ok(low, min_blur=0)[1] > 0.9  # saturation threshold must be near 0.08, not 0.25


def test_candidate_windows_in_bounds_seeded():
    mask = np.zeros((40, 80), bool); mask[:, :32] = True  # left 2 window-columns tissue; scale 64 px -> 16 thumb px windows
    w = candidate_windows(mask, 64, 1024, 0.5, seed=1)
    assert sorted(w) == sorted({(i * 1024, j * 1024) for i in range(2) for j in range(2)})
    assert w == candidate_windows(mask, 64, 1024, 0.5, seed=1)
    assert patient_seed("01CO001") == patient_seed("01CO001") != patient_seed("01CO002")


H_VEC, E_VEC = np.array([0.65, 0.70, 0.29]), np.array([0.07, 0.99, 0.11])


def _synth(a, b, lo=0.1, hi=1.5, bg=0.0, seed=0, n=128):
    """Two-stain image with known concentrations U(lo, hi); first `bg` fraction of pixels is faint grey-ish background (OD < 0.15)."""
    rng = np.random.default_rng(seed)
    od = np.stack([a, b], 1) @ rng.uniform(lo, hi, (2, n * n))
    k = int(bg * n * n)
    od[:, :k] = rng.uniform(0, 0.1, (1, k)) * np.array([[1.0], [0.3], [0.9]])
    return np.clip(255 * np.exp(-od), 0, 255).T.reshape(n, n, 3).astype(np.uint8)


def test_macenko_fit_recovers_stains_and_ignores_background():
    HE, mx = macenko_fit(_synth(H_VEC, E_VEC))
    assert np.all((mx > 1.4) & (mx < 1.7))  # 99th pct of U(0.1, 1.5) is 1.49 (not the median 0.8)
    HEb, mxb = macenko_fit(_synth(H_VEC, E_VEC, bg=0.4))  # beta must drop faint pixels, else stain angles/maxC are corrupted
    assert np.abs(HEb - HE).max() < 0.05 and np.abs(mxb / mx - 1).max() < 0.05


def test_macenko_self_map_close_and_changes_other_stain():
    ref = _synth(H_VEC, E_VEC)
    HE, mx = macenko_fit(ref)
    same, ok = macenko_normalise(ref, HE, mx)
    assert ok and np.abs(same.astype(int) - ref).mean() < 8
    other = _synth(np.array([0.5, 0.75, 0.40]), np.array([0.2, 0.95, 0.2]), 0.2, 3.0, seed=1)  # other stains, 2x concentration
    out, _ = macenko_normalise(other, HE, mx)
    assert np.abs(out.mean((0, 1)) - ref.mean((0, 1))).sum() < np.abs(other.mean((0, 1)) - ref.mean((0, 1))).sum()
    HEo, mxo = macenko_fit(out)  # normalised tile must carry the reference stains and reference max concentrations
    assert np.abs(HEo - HE).max() < 0.05 and np.abs(mxo / mx - 1).max() < 0.05


def test_macenko_fallback_flag():
    blank = np.full((64, 64, 3), 255, np.uint8)
    out, ok = macenko_normalise(blank, np.eye(3)[:, :2], np.ones(2))
    assert ok is False and out is blank


def test_bag_short_slide_flagged():
    b, u = build_bag(np.ones((10, 4), "f4"), 24, 0)
    assert b.shape == (24, 4) and u == 10
