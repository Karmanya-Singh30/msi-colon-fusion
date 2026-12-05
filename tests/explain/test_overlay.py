import numpy as np
import pandas as pd
import pytest

from msi.explain.overlay import canvas_extent, fold_of, parse_coords, sym_vmax, tile_pitch, tile_rects


def test_parse_coords():
    assert parse_coords("TCGA-AA-1234-01Z-00-DX1.abc-def_(81630,12427).jpg") == (81630, 12427)
    for bad in ("x_(1,2).png", "x_(1;2).jpg", "x.jpg"):
        with pytest.raises(ValueError):
            parse_coords(bad)


def test_tile_pitch_is_modal_step():
    co = np.array([[0, 0], [1013, 0], [2026, 1013], [3039, 2026], [3039, 5000]])
    assert tile_pitch([co]) == 1013


def test_canvas_placement_centres_tiles_and_contains_all():
    co = np.array([[1000, 2000], [5000, 3000]])
    r = tile_rects(co, 1000, scale=3.0)
    assert np.allclose((r[:, 0] + r[:, 2]) / 2, co[:, 0] + 500) and np.allclose((r[:, 1] + r[:, 3]) / 2, co[:, 1] + 500)
    assert np.allclose(r[:, 2] - r[:, 0], 3000)
    x0, x1, y0, y1 = canvas_extent(r)
    assert x0 < r[:, 0].min() and x1 > r[:, 2].max() and y0 < r[:, 1].min() and y1 > r[:, 3].max()
    # relative geometry preserved: x order and y order of tiles equal those of coords
    assert (np.argsort(r[:, 0]) == np.argsort(co[:, 0])).all()


def test_sym_vmax_symmetric_and_nonzero():
    assert sym_vmax(np.array([-3.0, 1.0]), np.array([2.0])) == 3.0
    assert sym_vmax(np.array([0.0, 0.0])) == 1.0
    assert sym_vmax(np.array([2.0, np.nan])) == 2.0


def _split():
    rows = []
    for r in range(2):
        for f in range(3):
            for p in range(6):
                rows.append(dict(repeat=r, fold=f, patient_id=f"P{p}", role="test" if p % 3 == f else "train"))
    return pd.DataFrame(rows)


def test_fold_of_returns_heldout_fold_and_patient_not_in_its_train():
    s = _split()
    for p in range(6):
        f = fold_of(s, f"P{p}", 1)
        assert f == p % 3
        d = s[(s.repeat == 1) & (s.fold == f)]
        assert p not in [int(q[1:]) for q in d[d.role == "train"].patient_id]


def test_fold_of_rejects_leaky_split():
    s = _split()
    s = pd.concat([s, pd.DataFrame([dict(repeat=0, fold=0, patient_id="P0", role="train")])])  # P0 is test AND train in fold 0
    with pytest.raises(AssertionError):
        fold_of(s, "P0", 0)
    with pytest.raises(ValueError):
        fold_of(_split(), "PX", 0)


def test_fold_of_on_real_splits():
    pytest.importorskip("msi.genomics.data")
    try:
        from msi.eval.splits import repeated_cv
        from msi.genomics.data import load_patients
        pat = load_patients()
    except Exception as e:  # data outside the repo may be absent
        pytest.skip(str(e))
    sp = repeated_cv(pat, folds=5, repeats=3, seed=0, site="tss")
    for p in pat.patient_id.iloc[:40]:
        for r in range(3):
            fold_of(sp, p, r)
