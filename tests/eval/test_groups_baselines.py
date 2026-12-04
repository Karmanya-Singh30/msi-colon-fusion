import numpy as np
import pandas as pd
import pytest

from msi.eval.baselines import run_baseline
from msi.eval.groups import inner_oof_split, leave_site_out, per_group_auroc, tile_count_report, tss_of


def cohort(n=200, seed=0):
    r = np.random.default_rng(seed)
    sites = np.array(["A1", "A2", "A6", "AA", "AG", "CA", "D5", "F5"])
    return pd.DataFrame({
        "patient_id": [f"TCGA-{sites[i % 8]}-{i:04d}" for i in range(n)],
        "label": (r.random(n) < 0.3).astype(int), "site": [sites[i % 8] for i in range(n)],
    })


def test_tss_and_bad_barcode():
    assert tss_of("TCGA-A6-6653-01Z") == "A6"
    with pytest.raises(ValueError):
        tss_of("XYZ")


def test_leave_site_out_no_site_in_both_roles():
    sp = leave_site_out(cohort())
    sp["site"] = sp.patient_id.map(tss_of)
    for _, d in sp.groupby("fold"):
        assert not set(d[d.role == "train"].site) & set(d[d.role == "test"].site)
    assert sp[sp.role == "test"].patient_id.is_unique


def test_leave_site_out_single_class_fold_raises():
    p = cohort()
    p.loc[p.site == "A1", "label"] = 0
    p.loc[p.site != "A1", "label"] = 1
    with pytest.raises(ValueError):
        leave_site_out(p, folds=2)


def test_inner_split_patient_disjoint_and_complete():
    c = cohort()
    sp = inner_oof_split(c)
    for _, d in sp.groupby("fold"):
        assert not set(d[d.role == "train"].patient_id) & set(d[d.role == "test"].patient_id)
    assert sorted(sp[sp.role == "test"].patient_id) == sorted(c.patient_id)


def test_per_group_auroc_nan_for_small_or_one_class():
    r = np.random.default_rng(1)
    df = pd.DataFrame({"site": ["a"] * 40 + ["b"] * 5, "label": r.integers(0, 2, 45), "score": r.random(45)})
    out = per_group_auroc(df).set_index("site")
    assert np.isfinite(out.loc["a", "auroc"]) and np.isnan(out.loc["b", "auroc"])
    df.loc[df.site == "a", "label"] = 1
    assert np.isnan(per_group_auroc(df).set_index("site").loc["a", "auroc"])


def test_dummy_is_chance_and_tilemean_learns_signal():
    c = cohort(300)
    r = np.random.default_rng(2)
    X = r.normal(size=(300, 8)) + 1.5 * c.label.to_numpy()[:, None] * np.eye(8)[0]
    (a0, *_), _ = run_baseline(c, kind="dummy")
    (a1, lo, hi), sc = run_baseline(c, X, kind="tilemean")
    assert abs(a0 - 0.5) < 0.05 and a1 > 0.8 and lo < a1 < hi and len(sc) == 300


def test_tilemean_needs_features():
    with pytest.raises(ValueError):
        run_baseline(cohort(), kind="tilemean")


def test_tile_count_report_flags_zero_tile_patients():
    p = cohort(20)
    p["split"] = "train"
    t = pd.DataFrame({"patient_id": p.patient_id[1:].repeat(3)})
    assert tile_count_report(t, p)["zero_tile"].sum() == 1
