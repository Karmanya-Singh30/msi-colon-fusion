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


@pytest.mark.parametrize("name", ["mutMLH1", "hMLH1", "TMBscore", "tmbScore", "MSI_status", "MSI_H", "MSI",
                                  "hypermutated", "mutation_load", "MUTATION_RATE", "mutation_count", "MutCount",
                                  "4292", "ENSG00000076242", "cg00893636"])
def test_reviewer_missed_names_now_caught(name):
    assert forbidden_features([name]) == [name]


@pytest.mark.parametrize("name", ["PMS2P1", "MLH1-AS1", "KRAS_mutation_count", "MSH3_mut", "TP53_mut"])
def test_other_genes_not_flagged(name):
    assert forbidden_features([name]) == []


def test_patient_missing_entirely_is_caught():
    from msi.eval.splits import repeated_cv
    p = pd.DataFrame({"patient_id": [f"TCGA-AA-{i:04d}" for i in range(40)], "label": [i % 5 == 0 for i in range(40)]})
    t = repeated_cv(p)
    from msi.eval.leakage import assert_no_patient_overlap
    assert_no_patient_overlap(t, expected_patients=p.patient_id)
    with pytest.raises(AssertionError):
        assert_no_patient_overlap(t[t.patient_id != "TCGA-AA-0003"], expected_patients=p.patient_id)
    with pytest.raises(AssertionError):
        assert_no_patient_overlap(t.assign(role=t.role.str.title()))


@pytest.mark.parametrize("name", ["microsatellite_instability", "MSIscore", "BRAFV600E", "hypermut", "mutations",
                                  "total_snv", "SNV_count", "variant_count", "num_variants", "nonsynonymous_mutations"])
def test_audit_missed_names_now_caught(name):
    assert forbidden_features([name]) == [name]


def test_sample_ids_collapse_in_guards_and_empty_table_fails():
    from msi.eval.leakage import assert_no_patient_overlap
    bad = pd.DataFrame({"patient_id": ["TCGA-AA-0001-01A", "TCGA-AA-0001-11A"], "split": ["train", "test"]})
    with pytest.raises(AssertionError):
        assert_no_tile_leakage(bad)
    with pytest.raises(AssertionError):
        assert_no_patient_overlap(pd.DataFrame(columns=["repeat", "fold", "patient_id", "role"]))
