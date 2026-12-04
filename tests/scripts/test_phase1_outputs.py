import importlib.util
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

spec = importlib.util.spec_from_file_location("mk", Path(__file__).parents[2] / "scripts" / "make_phase1_outputs.py")
mk = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mk)


def _pat():
    rng = np.random.default_rng(1)
    n = 60
    lab = np.r_[np.ones(12, int), np.zeros(48, int)]
    return pd.DataFrame({"patient_id": [f"TCGA-{i % 6:02d}-{i:04d}" for i in range(n)], "image_split": "train",
                         "image_label": lab, "tss": [f"{i % 6:02d}" for i in range(n)],
                         "n_tiles": np.where(lab == 1, 200, rng.integers(5, 60, n))})


def test_tile_tables_and_choice():
    p = _pat()
    pat, summ = mk.tile_tables(p, p.set_index("patient_id").n_tiles)
    t, N = mk.choose_N(pat)
    assert N in mk.CANDIDATES and len(summ) == 2
    assert t.loc[t.N == N, "train_nonMSIH_retained_frac"].iloc[0] >= mk.MIN_RETAIN or N == min(mk.CANDIDATES)
    assert (mk.subsample_sizes(pat, N) == np.minimum(pat.n_tiles, N)).all()


def test_zero_tiles_and_mismatch_fail():
    p = _pat()
    with pytest.raises(AssertionError):
        mk.tile_tables(p, p.set_index("patient_id").n_tiles + 1)
    p.loc[0, "n_tiles"] = 0
    with pytest.raises(AssertionError):
        mk.tile_tables(p, p.set_index("patient_id").n_tiles)


def test_split_tables_cover_cohort():
    cv, lso, k, _ = mk.split_tables(_pat())
    assert cv.patient_id.nunique() == 60 and set(cv.repeat) == {0, 1, 2} and k in (5, 4, 3, 2)


def test_zip_counts(tmp_path):
    for z, d in (("TRAIN", "MSIH"), ("TEST", "nonMSIH")):
        with zipfile.ZipFile(tmp_path / f"{z}.zip", "w") as f:
            f.writestr(f"{z}/{d}/", "")
            for i in range(3):
                f.writestr(f"{z}/{d}/TCGA-AA-000{int(z == 'TEST')}-01Z-00-DX1.x_({i},0).jpg", "")
    assert mk.zip_tile_counts(tmp_path).to_dict() == {"TCGA-AA-0000": 3, "TCGA-AA-0001": 3}
