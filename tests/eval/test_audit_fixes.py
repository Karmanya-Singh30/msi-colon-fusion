import numpy as np
import pandas as pd
import pytest

from msi.eval import baselines, bootstrap
from msi.eval.baselines import run_baseline
from msi.eval.groups import inner_oof_split, leave_site_out, tile_count_report
from msi.eval.ids import normalise_patient_id
from msi.eval.leakage import assert_no_patient_overlap, assert_no_tile_leakage, forbidden_features
from msi.eval.metrics import auprc, auroc, sens_at_spec
from msi.eval.splits import repeated_cv


def cohort(n=200, seed=0):
    r = np.random.default_rng(seed)
    sites = ["A1", "A2", "A6", "AA", "AG", "CA", "D5", "F5"]
    return pd.DataFrame({"patient_id": [f"TCGA-{sites[i % 8]}-{i:04d}" for i in range(n)],
                         "label": (r.random(n) < 0.3).astype(int), "site": [sites[i % 8] for i in range(n)]})


# --- ids -------------------------------------------------------------------------------------
@pytest.mark.parametrize("v", [" TCGA-AA-0001", "TCGA_AA_0001", "﻿TCGA-AA-0001", "tcga-aa-0001", "TCGA-AA-0001-01Z-00-DX1"])
def test_id_variants_collapse(v):
    assert normalise_patient_id(v) == "TCGA-AA-0001"


@pytest.mark.parametrize("fn", [lambda p: " " + p, lambda p: p.replace("-", "_"), lambda p: "﻿" + p, str.lower])
def test_repeated_cv_rejects_id_variants_of_same_patient(fn):
    c = cohort(60)
    extra = c.iloc[[0]].assign(patient_id=fn(c.loc[0, "patient_id"]))
    with pytest.raises(ValueError):
        repeated_cv(pd.concat([c, extra], ignore_index=True))


def test_overlap_guard_sees_case_and_whitespace_variants():
    t = pd.DataFrame({"repeat": 0, "fold": 0, "patient_id": ["TCGA-AA-0001", "tcga-aa-0001", "TCGA-AA-0002"],
                      "role": ["train", "test", "test"]})
    with pytest.raises(AssertionError):
        assert_no_patient_overlap(t)
    with pytest.raises(AssertionError):
        assert_no_tile_leakage(pd.DataFrame({"patient_id": ["TCGA-AA-0001", " tcga-aa-0001"], "split": ["train", "test"]}))


def test_tested_twice_in_one_repeat_fails():
    t = pd.DataFrame({"repeat": 0, "fold": [0, 0, 1, 1], "patient_id": ["a", "b", "a", "b"],
                      "role": ["test", "train", "test", "train"]})
    with pytest.raises(AssertionError):
        assert_no_patient_overlap(t)


# --- splits ----------------------------------------------------------------------------------
def test_repeats_differ_and_seed_reproducible():
    c = cohort()
    a, b = repeated_cv(c, seed=1), repeated_cv(c, seed=1)
    assert a.equals(b)
    te = a[a.role == "test"]
    fold_of = [te[te.repeat == r].set_index("patient_id").fold for r in range(3)]
    assert not fold_of[0].equals(fold_of[1].reindex(fold_of[0].index))
    other = repeated_cv(c, seed=2)
    assert not a.equals(other)


def test_site_stratification_balances_sites_across_folds():
    c = cohort(400)
    sp = repeated_cv(c, site="site")
    te = sp[(sp.role == "test") & (sp.repeat == 0)].merge(c, on="patient_id")
    counts = te.groupby(["site", "fold"]).size().unstack()
    assert (counts.max(axis=1) - counts.min(axis=1)).max() <= 2


def test_inner_split_seed_matters_and_validates():
    c = cohort()
    assert not inner_oof_split(c, seed=0).equals(inner_oof_split(c, seed=1))
    assert inner_oof_split(c, seed=3).equals(inner_oof_split(c, seed=3))
    bad = c.copy(); bad["label"] = 0; bad.loc[:2, "label"] = 1
    with pytest.raises(ValueError):
        inner_oof_split(bad)
    with pytest.raises(ValueError):
        inner_oof_split(pd.concat([c, c.iloc[[0]]]))
    nan = c.copy(); nan.loc[0, "label"] = np.nan
    with pytest.raises(ValueError):
        inner_oof_split(nan)
    with pytest.raises(ValueError):
        leave_site_out(nan)


def test_tile_report_rejects_orphan_tiles():
    p = cohort(10); p["split"] = "train"
    with pytest.raises(ValueError):
        tile_count_report(pd.DataFrame({"patient_id": ["TCGA-ZZ-9999"]}), p)


# --- baselines: kill fit-on-wrong-rows mutants -------------------------------------------------
def test_tilemean_fits_on_scaled_train_rows_only(monkeypatch):
    seen = []
    real = baselines.LogisticRegression

    class Spy(real):
        def fit(self, X, y, *a, **k):
            seen.append(np.asarray(X))
            return super().fit(X, y, *a, **k)

    monkeypatch.setattr(baselines, "LogisticRegression", Spy)
    c = cohort(200)
    X = np.random.default_rng(0).normal(5, 3, size=(200, 4))  # nonzero mean: unscaled or wrongly-scaled fits show it
    run_baseline(c, X, kind="tilemean", folds=5, repeats=1)
    assert len(seen) == 5
    for x in seen:
        assert x.shape[0] == 160                         # train rows only (never all 200, never the 40 test rows)
        assert np.allclose(x.mean(axis=0), 0, atol=1e-8)  # scaler fitted on exactly these train rows


def test_dummy_is_exactly_chance_and_kind_validated():
    (a, *_), _ = run_baseline(cohort(300), kind="dummy")
    assert abs(a - 0.5) < 1e-9
    with pytest.raises(ValueError):
        run_baseline(cohort(), kind="tilemen")


# --- bootstrap -------------------------------------------------------------------------------
def test_ci_levels_are_2p5_and_97p5(monkeypatch):
    got = []
    real = np.percentile
    monkeypatch.setattr(np, "percentile", lambda a, q, *x, **k: (got.append(list(q)), real(a, q, *x, **k))[1])
    y = np.r_[np.ones(15), np.zeros(45)]
    bootstrap.boot_ci(auroc, y, np.random.default_rng(0).random(60), n_boot=200)
    assert got == [[2.5, 97.5]]


def test_draws_skip_one_class_resamples(monkeypatch):
    y = np.r_[np.ones(10), np.zeros(10)]
    real_rng = np.random.default_rng(0)

    class Rng:
        calls = 0

        def integers(self, lo, hi, n):
            Rng.calls += 1
            return np.zeros(n, int) if Rng.calls == 1 else real_rng.integers(lo, hi, n)  # first draw is all-positive

    monkeypatch.setattr(np.random, "default_rng", lambda seed=None: Rng())
    draws = list(bootstrap._draws(y, 20, 0))
    assert len(draws) == 19 and all(0 < y[i].sum() < len(i) for i in draws)


# --- metrics ---------------------------------------------------------------------------------
def test_metrics_reject_one_class_and_bad_spec():
    with pytest.raises(ValueError):
        auroc([0, 0, 0], [0.1, 0.2, 0.3])
    with pytest.raises(ValueError):
        auprc([0, 0, 0], [0.1, 0.2, 0.3])
    with pytest.raises(ValueError):
        auroc([0, 2, 1], [0.1, 0.2, 0.3])
    with pytest.raises(ValueError):
        sens_at_spec([0, 1, 0, 1], [0.1, 0.9, 0.2, 0.8], -1)


# --- forbidden-feature regressions (audit's 24 leaks) -----------------------------------------
LEAKS = ["dMMR", "MMR_status", "mismatch_repair_deficiency", "IHC_MMR", "MLH1PromoterMeth", "BRAFmut", "V600E",
         "number_of_mutations", "silent_mutation_count", "n_snv", "mut_rate", "InDel_rate", "ＭＬＨ１",
         "M​LH1", "SBS6", "ID2", "neoantigen_load", "7157", "ENSG00000141510.12", "cg00000029"]
OK = ["IGHV1-2", "KRTAP10-1", "NKX2-1", "KRAS_mutation_count", "CD8A", "GZMB", "POLE", "PMS2P1", "MLH1-AS1", "TMBIM1"]


@pytest.mark.parametrize("name", LEAKS)
def test_audit_leaks_are_caught(name):
    assert forbidden_features([name]) == [name]


@pytest.mark.parametrize("name", OK)
def test_legit_names_not_flagged(name):
    assert forbidden_features([name]) == []


@pytest.mark.parametrize("name", ["n_somatic_variants", "mut_per_Mb", "mutational_load", "tumour_mutational_burden", "total_variants", "neoantigens", "signature_6"])
def test_round2_leaks_caught(name):
    assert forbidden_features([name]) == [name]


def test_run_baseline_uses_tss_column_for_stratification(monkeypatch):
    seen = {}
    real = baselines.repeated_cv
    monkeypatch.setattr(baselines, "repeated_cv", lambda *a, **k: (seen.update(site=k.get("site")), real(*a, **k))[1])
    c = cohort(100).rename(columns={"site": "tss"})
    run_baseline(c, kind="dummy", repeats=1)
    assert seen["site"] == "tss"
