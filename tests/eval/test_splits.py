import numpy as np
import pandas as pd
import pytest

from msi.eval.leakage import assert_no_patient_overlap
from msi.eval.splits import average_oof, repeated_cv


def make_patients(n=60, pos=0.2, seed=0):
    rng = np.random.default_rng(seed)
    return pd.DataFrame({"patient_id": [f"TCGA-XX-{i:04d}" for i in range(n)],
                         "label": (rng.random(n) < pos).astype(int),
                         "site": rng.choice(["A", "B", "C"], n)})


def test_no_overlap_for_1000_seeds():
    p = make_patients(40)
    for seed in range(1000):
        assert_no_patient_overlap(repeated_cv(p, seed=seed))


def test_corrupted_split_is_caught():
    t = repeated_cv(make_patients())
    victim = t[(t.repeat == 0) & (t.fold == 0) & (t.role == "test")].patient_id.iloc[0]
    bad = pd.concat([t, pd.DataFrame([(0, 0, victim, "train")], columns=t.columns)])
    with pytest.raises(AssertionError):
        assert_no_patient_overlap(bad)


def test_missing_test_row_is_caught():
    t = repeated_cv(make_patients())
    first_test = t[t.role == "test"].index[0]
    with pytest.raises(AssertionError):
        assert_no_patient_overlap(t.drop(index=first_test))


def test_reproducible_by_seed():
    p = make_patients()
    assert repeated_cv(p, seed=3).equals(repeated_cv(p, seed=3))
    assert not repeated_cv(p, seed=3).equals(repeated_cv(p, seed=4))


def test_every_patient_tested_once_per_repeat_and_labels_balanced():
    p = make_patients(100, pos=0.2)
    t = repeated_cv(p, folds=5, repeats=3, site="site")
    te = t[t.role == "test"].merge(p, on="patient_id")
    assert (te.groupby(["repeat", "patient_id"]).size() == 1).all()
    per_fold = te.groupby(["repeat", "fold"]).label.sum()
    assert per_fold.max() - per_fold.min() <= 2  # positives spread near-evenly


def test_rare_site_does_not_break_stratification():
    p = make_patients(60)
    p.loc[:1, "site"] = "RARE"  # a site with 2 patients, fewer than folds
    assert_no_patient_overlap(repeated_cv(p, site="site"))


def test_duplicate_patient_rejected():
    p = make_patients(10)
    with pytest.raises(ValueError):
        repeated_cv(pd.concat([p, p.iloc[:1]]))


def test_average_oof_one_score_per_patient():
    oof = pd.DataFrame({"patient_id": ["a", "a", "a", "b", "b", "b"], "repeat": [0, 1, 2] * 2,
                        "score": [.1, .2, .3, 1, 1, 0]})
    out = average_oof(oof)
    assert out["a"] == pytest.approx(.2) and out["b"] == pytest.approx(2 / 3)
    with pytest.raises(ValueError):
        average_oof(pd.concat([oof, oof.iloc[:1]]))


def test_sample_level_ids_collapse_to_patient_and_are_rejected():
    p = pd.DataFrame({"patient_id": ["TCGA-AA-0001-01A", "TCGA-AA-0001-11A"] + [f"TCGA-AA-{i:04d}" for i in range(2, 20)],
                      "label": [0, 1] * 10})
    with pytest.raises(ValueError):
        repeated_cv(p)


def test_adjacent_seeds_do_not_share_a_repeat():
    p = make_patients(60)
    a, b = repeated_cv(p, seed=0), repeated_cv(p, seed=1)
    assert not a[a.repeat == 1].reset_index(drop=True).equals(b[b.repeat == 0].reset_index(drop=True))


def test_bad_labels_and_nan_oof_rejected():
    p = make_patients(30)
    with pytest.raises(ValueError):
        repeated_cv(p.assign(label=0))
    with pytest.raises(ValueError):
        repeated_cv(p.assign(label=p.label * 2))
    with pytest.raises(ValueError):
        average_oof(pd.DataFrame({"patient_id": ["a", "b"], "repeat": [0, 0], "score": [0.1, np.nan]}))
