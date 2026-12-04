from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from sklearn.feature_selection import SelectKBest

from msi.eval.leakage import forbidden_features
from msi.genomics.data import mutation_matrix, tmb_log1p
from msi.genomics.models import InnerSelect, make
from msi.genomics.panel import MMR, PANEL, rung_features

GENES = ["APC_x", "CD8A", "GZMB", "MLH1", "BRAF", "MSH3"]
F = rung_features(GENES)
OUT = Path(__file__).parents[2] / "reports" / "phase4"


def test_rungs_3_4_clean_rung5_only_braf_rung6_forbidden():
    assert forbidden_features(F[3]) == []
    assert forbidden_features(F[4]) == []
    assert forbidden_features(F[5]) == ["mut_BRAF"]  # plan: rung 5 = rung 3 + BRAF on purpose
    bad = set(forbidden_features(F[6]))
    assert "TMB_log1p" in bad and {f"mut_{g}" for g in MMR} <= bad and {f"{g}_expr" for g in MMR} <= bad


def test_rung4_drops_mmr_and_braf_expression_and_panel_has_no_mmr():
    assert not {"MLH1_expr", "BRAF_expr"} & set(F[4]) and "MSH3_expr" in F[4]
    assert not set(PANEL) & (set(MMR) | {"BRAF", "MSH3", "MLH3", "PMS1"}) and "POLE" in PANEL


@pytest.mark.skipif(not (OUT / "features_rung3.txt").exists(), reason="run scripts/run_genomics_ladder.py first")
def test_written_feature_files():
    rd = lambda k: (OUT / f"features_rung{k}.txt").read_text().split()
    assert forbidden_features(rd(3)) == [] and forbidden_features(rd(4)) == []
    assert forbidden_features(rd(5)) == ["mut_BRAF"]
    assert "TMB_log1p" in forbidden_features(rd(6))
    assert len(rd(4)) > 1000


def test_mutation_matrix_and_tmb():
    m = pd.DataFrame({"patient_id": ["A", "A", "B"], "gene": ["APC", "APC", "TP53"]})
    mm = mutation_matrix(m, ["APC", "TP53"], ["A", "B", "C"])
    assert mm.loc["A", "mut_APC"] == 1 and mm.loc["B", "mut_APC"] == 0 and mm.loc["C"].sum() == 0
    assert np.allclose(tmb_log1p(m, ["A", "B", "C"]).to_numpy(), np.log1p([2, 1, 0]))


def _toy(n=120, p=30, seed=0):
    r = np.random.default_rng(seed)
    X = pd.DataFrame(r.normal(size=(n, p)), columns=[f"g{i}" for i in range(p)])
    y = (X.g0 + 0.5 * r.normal(size=n) > 0).astype(int).to_numpy()
    return X, y


def test_selection_is_fitted_on_training_rows_only():
    X, y = _toy()
    X.loc[100:, "g5"] = 100.0 * np.arange(20)  # huge variance only in the held-out rows
    m = make(list(X.columns), "lr", "var", k=3).fit(X.iloc[:100], y[:100])
    assert "g5" not in set(np.array(X.columns)[m["sel"].get_support()])  # would be chosen if test rows were seen
    assert isinstance(m["sel"], SelectKBest)
    m2 = make(list(X.columns), "lr", "var", k=3).fit(X, y)
    assert "g5" in set(np.array(X.columns)[m2["sel"].get_support()])  # control: the check can detect it


def test_inner_select_ignores_test_rows_and_picks_signal_model():
    X, y = _toy()
    c = {"good": make(["g0", "g1"], "lr"), "noise": make(["g7", "g8"], "lr")}
    s = InnerSelect(c).fit(X.iloc[:90], y[:90])
    assert s.best_ == "good" and s.predict_proba(X.iloc[90:]).shape == (30, 2)
    flipped = y.copy(); flipped[90:] = 1 - flipped[90:]  # changing test labels cannot change the choice
    assert InnerSelect(c).fit(X.iloc[:90], flipped[:90]).inner_auc_ == s.inner_auc_


@pytest.mark.skipif(not ((OUT / "oof_scores_genomics.csv").exists() and (OUT.parent / "phase3" / "oof_scores.csv").exists()), reason="needs both OOF files")
def test_oof_joins_image_scores_on_patient_id():
    g = pd.read_csv(OUT / "oof_scores_genomics.csv")
    i = pd.read_csv(OUT.parent / "phase3" / "oof_scores.csv", index_col=0)  # image file: patient id is the unnamed first column
    m = g.merge(i.reset_index(names="patient_id"), on="patient_id", suffixes=("", "_img"))
    assert len(m) == len(g) == len(i) == 423 and (m.label == m.label_img).all()
