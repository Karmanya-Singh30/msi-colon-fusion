import numpy as np
import pandas as pd
import pytest

from msi.external2.lib import binary_metrics, calibration_shift, cohort_status, phenotype_labels, youden_threshold


def rec(p, v, a="MUTATION_PHENOTYPE"):
    return {"patientId": p, "clinicalAttributeId": a, "value": v}


def test_phenotype_labels():
    d = phenotype_labels([rec("A", "MSI-H"), rec("B", "MSS"), rec("C", "x", "OTHER")])
    assert dict(zip(d.patient_id, d.label)) == {"A": 1, "B": 0}
    with pytest.raises(ValueError):
        phenotype_labels([rec("A", "Hypermutated")])
    with pytest.raises(ValueError):
        phenotype_labels([rec("A", "MSS"), rec("A", "MSS")])


def test_cohort_status():
    lab = phenotype_labels([rec("A", "MSI-H"), rec("B", "MSS"), rec("C", "MSS"), rec("D", "MSS")])
    sm = pd.DataFrame({"PatientID": ["A", "B", "B", "D", "E"],
                       "SeriesDescription": ["HE", "HE normal_tissue", "HE normal_tissue", "HE normal_tissue", "HE"]})
    d = cohort_status(["A", "B", "C", "D", "E"], lab, sm).set_index("patient_id").status
    assert d.to_dict() == {"A": "kept", "B": "only_normal_slides", "C": "no_slide", "D": "only_normal_slides", "E": "no_label"}


def test_binary_metrics_hand_checked():
    y = np.array([1, 1, 0, 0, 0, 0]); s = np.array([.9, .2, .8, .1, .1, .1])
    m = binary_metrics(y, s, 0.5)  # tp1 fn1 fp1 tn3
    assert m["sens"] == 0.5 and m["spec"] == 0.75 and m["bal_acc"] == 0.625
    assert m["mcc"] == pytest.approx((3 - 1) / np.sqrt(2 * 2 * 4 * 4))
    assert binary_metrics(y, s, 2.0)["mcc"] == 0.0  # nothing predicted positive -> degenerate, not NaN


def test_youden_and_calibration():
    y = np.array([0, 0, 0, 1, 1]); s = np.array([.1, .2, .3, .6, .9])
    assert youden_threshold(y, s) == 0.6
    c = calibration_shift(y, s)
    assert c["mean_pred"] == pytest.approx(0.42) and c["prevalence"] == 0.4 and c["msih_minus_mss"] == pytest.approx(0.75 - 0.2)
