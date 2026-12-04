import numpy as np
import pandas as pd
import pytest

from msi.eval.leakage import (assert_no_forbidden_features, assert_no_tile_leakage, bag_size_check,
                              forbidden_features)

FORBIDDEN = ["MLH1", "MLH1_mut", "expr|MLH1", "mlh1_promoter_methylation", "MSH2", "MSH2_cna", "MSH2-expr",
             "MSH6", "MSH6_mut", "PMS2", "PMS2_methylation", "BRAF", "BRAF_V600E", "braf_mutation",
             "TMB", "tmb_score", "tumor_mutational_burden", "MANTIS", "mantis_score", "MSIsensor",
             "msisensor_score", "indel_count", "microsatellite_indels", "mutation_count", "TotalMutations"]
CLEAN = ["APC_mut", "KRAS_mut", "TP53_mut", "PIK3CA_mut", "SMAD4_cna", "CD8A_expr", "GZMB_expr", "TMBIM1_expr"]


@pytest.mark.parametrize("name", FORBIDDEN)
def test_each_forbidden_name_is_caught(name):
    with pytest.raises(AssertionError):
        assert_no_forbidden_features(["APC_mut", name])


def test_clean_list_passes_and_extension_works():
    assert_no_forbidden_features(CLEAN)
    assert forbidden_features(CLEAN + ["POLE_mut"], extra_genes=["POLE"]) == ["POLE_mut"]


def test_tile_level_split_is_detected():
    ok = pd.DataFrame({"patient_id": ["a", "a", "b", "b"], "split": ["train", "train", "test", "test"]})
    assert_no_tile_leakage(ok)
    bad = pd.DataFrame({"patient_id": ["a", "a", "b", "b"], "split": ["train", "test", "test", "test"]})
    with pytest.raises(AssertionError):
        assert_no_tile_leakage(bad)


def test_bag_size_check_flags_shortcuts_and_passes_independent():
    rng = np.random.default_rng(0)
    label, split = rng.integers(0, 2, 2000), rng.integers(0, 2, 2000)
    assert bag_size_check(rng.integers(100, 500, 2000), label, split)["passes"]
    assert not bag_size_check(50 + 200 * label, label, split)["passes"]   # bag size equals label
    assert not bag_size_check(50 + 200 * split, label, split)["passes"]   # bag size tracks split
    assert bag_size_check(np.full(10, 5), label[:10], split[:10])["passes"]  # constant: no correlation
