import numpy as np
import pandas as pd

from msi.analysis2.core import (band, boot_repeat_metrics, clopper_pearson, make_tmb_panel, mech_features, stratum_summary,
                                substitution_class, threshold_metrics, youden_threshold)


def test_band_edges():
    assert band([149, 150, 599, 600]).tolist() == ["low", "ambiguous", "ambiguous", "high"]


def test_substitution_class_collapses_strands():
    assert substitution_class("G", "A") == "C>T" and substitution_class("C", "T") == "C>T"
    assert substitution_class("A", "G") == "T>C" and substitution_class("AT", "A") is None and substitution_class("A", "A") is None


def test_mech_features():
    m = pd.DataFrame({"patient_id": ["a", "a", "a", "b"], "type": ["Frame_Shift_Del", "Missense_Mutation", "Missense_Mutation", "Nonsense_Mutation"],
                      "vtype": ["DEL", "SNP", "SNP", "SNP"], "ref": ["A", "C", "G", "T"], "alt": ["-", "T", "A", "G"]})
    f = mech_features(m, ["a", "b", "c"])
    assert f.loc["a", "frameshift_frac"] == 1 / 3 and f.loc["a", "indel_frac"] == 1 / 3 and f.loc["a", "sub_C>T"] == 1.0
    assert f.loc["b", "sub_T>G"] == 1.0 and f.loc["c"].isna().all()


def test_youden_and_metrics():
    y, s = np.array([0, 0, 0, 1, 1]), np.array([.1, .2, .6, .5, .9])
    t = youden_threshold(y, s)
    assert t == 0.5  # sens 1, spec 2/3 beats cut 0.9 (0.5, 1.0)
    m = threshold_metrics(y, (s >= t).astype(int))
    assert m["sensitivity"] == 1 and abs(m["specificity"] - 2 / 3) < 1e-9 and abs(m["accuracy"] - 0.8) < 1e-9
    assert threshold_metrics([0, 0, 0, 0], [0, 0, 0, 0])["mcc"] == 0.0  # always-MSS: accuracy 1, MCC 0, balanced accuracy 0.5


def test_always_mss_misleading():
    y = np.r_[np.zeros(85), np.ones(15)].astype(int)
    m = threshold_metrics(y, np.zeros(100, int))
    assert m["accuracy"] == 0.85 and m["balanced_accuracy"] == 0.5 and m["mcc"] == 0.0


def test_boot_metrics_shape_and_ci_contains_point():
    rng = np.random.default_rng(0)
    y = (rng.random(200) < .2).astype(int)
    p = np.c_[(y ^ (rng.random(200) < .1)), (y ^ (rng.random(200) < .1))].astype(int)
    t = boot_repeat_metrics(y, p, n_boot=200)
    assert set(t.metric) >= {"mcc", "sensitivity", "balanced_accuracy"} and (t.lo <= t.value + 1e-9).all() and (t.value <= t.hi + 1e-9).all()


def test_stratum_requires_ten_per_class():
    y = np.r_[np.zeros(50), np.ones(5)]
    assert np.isnan(stratum_summary(y, {"a": np.arange(55)})["auroc_a"])
    y = np.r_[np.zeros(50), np.ones(20)]
    assert stratum_summary(y, {"a": np.arange(70)}, n_boot=100)["auroc_a"] > 0.9


def test_clopper_pearson():
    lo, hi = clopper_pearson(0, 10)
    assert lo == 0 and 0.25 < hi < 0.35


def test_tmb_boost_changes_weight():
    rng = np.random.default_rng(0)
    X = pd.DataFrame({"a": rng.normal(size=300), "TMB_log1p": rng.normal(size=300)})
    y = (X.TMB_log1p + .5 * rng.normal(size=300) > 1).astype(int).to_numpy()
    c = [make_tmb_panel(["a", "TMB_log1p"], boost=b).fit(X, y)[-1].coef_[0] for b in (1, 10)]
    assert abs(c[1][1]) * 10 >= abs(c[0][1]) * 0.5 and abs(c[1][0]) < abs(c[1][1])
