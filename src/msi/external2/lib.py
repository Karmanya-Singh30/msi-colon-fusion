"""Phase 10 CPTAC-COAD re-check helpers: MUTATION_PHENOTYPE labels, cohort accounting, threshold metrics, calibration."""
import numpy as np
import pandas as pd

_MAP = {"MSI-H": 1, "MSS": 0}


def phenotype_labels(records):
    """cBioPortal PATIENT clinical-data records (attribute MUTATION_PHENOTYPE) -> DataFrame[patient_id, label, raw]. MSI-H=1, MSS=0.
    Patients with no record are simply absent; an unexpected value raises (never silently dropped)."""
    rows = [r for r in records if r["clinicalAttributeId"] == "MUTATION_PHENOTYPE"]
    bad = {r["value"] for r in rows} - set(_MAP)
    if bad:
        raise ValueError(f"unexpected MUTATION_PHENOTYPE values {bad}")
    d = pd.DataFrame({"patient_id": [r["patientId"] for r in rows], "raw": [r["value"] for r in rows]})
    if d.patient_id.duplicated().any():
        raise ValueError("duplicate patient records")
    d["label"] = d.raw.map(_MAP)
    return d


def cohort_status(all_patients, labels, sm):
    """One row per cBioPortal patient: why kept or dropped. sm = IDC series table (PatientID, SeriesDescription).
    status: no_label | no_slide | only_normal_slides | kept (has >=1 slide not tagged normal_tissue)."""
    lab = dict(zip(labels.patient_id, labels.label))
    desc = sm.assign(SeriesDescription=sm.SeriesDescription.fillna("HE")).groupby("PatientID").SeriesDescription.apply(list)
    out = []
    for p in sorted(all_patients):
        d = desc.get(p, [])
        if p not in lab:
            s = "no_label"
        elif not d:
            s = "no_slide"
        elif all("normal" in x for x in d):
            s = "only_normal_slides"
        else:
            s = "kept"
        out.append(dict(patient_id=p, label=lab.get(p), n_slides=len(d), status=s))
    return pd.DataFrame(out)


def binary_metrics(y, s, thr):
    """Balanced accuracy, MCC, sensitivity, specificity of (s >= thr). MCC is 0 when a margin is empty (sklearn convention)."""
    y, p = np.asarray(y).astype(int), (np.asarray(s) >= thr).astype(int)
    tp, tn = int(((p == 1) & (y == 1)).sum()), int(((p == 0) & (y == 0)).sum())
    fp, fn = int(((p == 1) & (y == 0)).sum()), int(((p == 0) & (y == 1)).sum())
    sens, spec = tp / max(tp + fn, 1), tn / max(tn + fp, 1)
    den = np.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return dict(bal_acc=(sens + spec) / 2, mcc=(tp * tn - fp * fn) / den if den else 0.0, sens=sens, spec=spec,
                frac_pred_pos=float(p.mean()))


def youden_threshold(y, s):
    """Threshold maximising sens+spec-1 on (y, s); used on TCGA out-of-fold scores only, never on CPTAC."""
    y, s = np.asarray(y).astype(int), np.asarray(s)
    best = max(np.unique(s), key=lambda t: (binary_metrics(y, s, t)["bal_acc"], -t))
    return float(best)


def calibration_shift(y, s):
    """Mean predicted probability vs prevalence (descriptive; ABMIL uses pos_weight so it is not prevalence-calibrated even in-distribution)."""
    y, s = np.asarray(y), np.asarray(s)
    return dict(mean_pred=float(s.mean()), prevalence=float(y.mean()), mean_pred_minus_prevalence=float(s.mean() - y.mean()),
                mean_pred_msih=float(s[y == 1].mean()), mean_pred_mss=float(s[y == 0].mean()),
                msih_minus_mss=float(s[y == 1].mean() - s[y == 0].mean()))
