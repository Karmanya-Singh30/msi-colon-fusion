"""Phase 10 helpers: TMB strata, MMR-mechanism features, threshold selection and thresholded metrics with patient bootstrap.
TMB and mechanism features are label-adjacent (consequences of the MMR defect that defines MSI-H); never call them independent."""
import json

import numpy as np
import pandas as pd
from scipy.stats import beta
from sklearn.base import clone
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.metrics import roc_curve
from sklearn.model_selection import StratifiedKFold, cross_val_predict
from sklearn.pipeline import FunctionTransformer, Pipeline
from sklearn.preprocessing import StandardScaler

from msi.eval.ids import normalise_patient_id
from msi.genomics.models import _lr
from msi.genomics.panel import SILENT_LIKE

EDGES = (150, 600)  # scheme A, pre-declared in PROTOCOL.md: low < 150 <= ambiguous < 600 <= high
BANDS = ("low", "ambiguous", "high")
SUBST = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
_COMP = str.maketrans("ACGT", "TGCA")


def load_mutations_full(path="D:/Data/msi-colon/tables/cbioportal/mutations_api.json") -> pd.DataFrame:
    rows = json.load(open(path))
    m = pd.DataFrame({"patient_id": [normalise_patient_id(r["patientId"]) for r in rows], "gene": [r["gene"]["hugoGeneSymbol"] for r in rows],
                      "type": [r["mutationType"] for r in rows], "vtype": [r.get("variantType") for r in rows],
                      "ref": [r.get("referenceAllele") for r in rows], "alt": [r.get("variantAllele") for r in rows],
                      "pos": [r.get("proteinPosStart") for r in rows], "change": [r.get("proteinChange") for r in rows]})
    return m[~m["type"].isin(SILENT_LIKE)].reset_index(drop=True)


def tmb_count(muts, ids) -> pd.Series:
    return muts.groupby("patient_id").size().reindex(ids, fill_value=0).astype(int)


def band(count, edges=EDGES) -> pd.Series:
    c = pd.Series(count)
    return pd.Series(np.where(c < edges[0], "low", np.where(c < edges[1], "ambiguous", "high")), index=c.index)


def substitution_class(ref, alt):
    """Pyrimidine-collapsed SNV class ('C>T' etc.) or None for non single-base or non-ACGT alleles."""
    if not (isinstance(ref, str) and isinstance(alt, str) and len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT" and ref != alt):
        return None
    if ref in "AG":
        ref, alt = ref.translate(_COMP), alt.translate(_COMP)
    return f"{ref}>{alt}"


def mech_features(muts, ids) -> pd.DataFrame:
    """Per-patient fractions over non-silent variants: frameshift, indel, and six SNV substitution classes (fractions of SNVs)."""
    d = muts.assign(fs=muts.type.str.startswith("Frame_Shift"), indel=muts.vtype.isin(["DEL", "INS"]),
                    sub=[substitution_class(r, a) if v == "SNP" else None for r, a, v in zip(muts.ref, muts.alt, muts.vtype)])
    g = d.groupby("patient_id")
    out = pd.DataFrame({"frameshift_frac": g.fs.mean(), "indel_frac": g.indel.mean()})
    sub = pd.crosstab(d.patient_id, d["sub"]).reindex(columns=SUBST, fill_value=0)
    out = out.join(sub.div(sub.sum(1).replace(0, np.nan), axis=0).add_prefix("sub_"))
    return out.reindex(ids)  # patients without variants -> NaN, median-imputed in the pipeline


def make_tmb_panel(cols, tmb_col="TMB_log1p", boost=1.0):
    """LR on `cols` + TMB. boost > 1 multiplies the standardised TMB column (weaker effective L2 penalty on TMB)."""
    cols = list(cols)
    j = cols.index(tmb_col)

    def scale(x):
        x = np.array(x, float, copy=True)
        x[:, j] *= boost
        return x
    return Pipeline([("cols", ColumnTransformer([("c", "passthrough", cols)])), ("imp", SimpleImputer(strategy="median")),
                     ("sc", StandardScaler()), ("boost", FunctionTransformer(scale)), ("clf", _lr())])


def youden_threshold(y, s) -> float:
    """Score cut-off maximising sensitivity + specificity - 1 (predict positive if score >= cut-off); ties go to the higher cut-off."""
    fpr, tpr, thr = roc_curve(y, s, drop_intermediate=False)
    j = tpr - fpr
    t = thr[int(np.argmax(j))]  # roc_curve thresholds descend: first max = highest cut-off
    return float(np.nextafter(np.max(s), np.inf)) if not np.isfinite(t) else float(t)


def inner_threshold(pipe, X, y, seed=0) -> float:
    """Youden cut-off from inner 5-fold OOF scores of the training data only (nothing from the test fold)."""
    s = cross_val_predict(clone(pipe), X, y, cv=StratifiedKFold(5, shuffle=True, random_state=seed + 11), method="predict_proba")[:, 1]
    return youden_threshold(y, s)


def threshold_metrics(y, pred) -> dict:
    y, pred = np.asarray(y).astype(int), np.asarray(pred).astype(int)
    tp, fn = int(((y == 1) & (pred == 1)).sum()), int(((y == 1) & (pred == 0)).sum())
    tn, fp = int(((y == 0) & (pred == 0)).sum()), int(((y == 0) & (pred == 1)).sum())
    sens, spec = tp / max(tp + fn, 1), tn / max(tn + fp, 1)
    den = np.sqrt(float(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return {"accuracy": (tp + tn) / len(y), "balanced_accuracy": (sens + spec) / 2, "mcc": (tp * tn - fp * fn) / den if den else 0.0,
            "sensitivity": sens, "specificity": spec, "ppv": tp / (tp + fp) if tp + fp else np.nan, "npv": tn / (tn + fn) if tn + fn else np.nan}


def repeat_avg_metrics(y, preds) -> dict:
    """preds: n x R 0/1 matrix (one column per CV repeat). Metrics computed per repeat, then averaged (nan-aware for ppv/npv)."""
    rows = pd.DataFrame([threshold_metrics(y, preds[:, r]) for r in range(preds.shape[1])])
    return rows.mean().to_dict()


def boot_repeat_metrics(y, preds, n_boot=2000, seed=0, alpha=0.05) -> pd.DataFrame:
    """Point estimate and percentile patient-bootstrap CI for every thresholded metric (same resamples for every call with same seed)."""
    y = np.asarray(y)
    rng = np.random.default_rng(seed)
    pt = repeat_avg_metrics(y, preds)
    vals = []
    for _ in range(n_boot):
        i = rng.integers(0, len(y), len(y))
        if 0 < y[i].sum() < len(i):
            vals.append(repeat_avg_metrics(y[i], preds[i]))
    v = pd.DataFrame(vals)
    lo, hi = v.quantile(alpha / 2), v.quantile(1 - alpha / 2)
    return pd.DataFrame({"metric": list(pt), "value": list(pt.values()), "lo": lo[list(pt)].to_numpy(), "hi": hi[list(pt)].to_numpy()})


def clopper_pearson(k, n, alpha=0.05):
    if n == 0:
        return (np.nan, np.nan)
    return (0.0 if k == 0 else float(beta.ppf(alpha / 2, k, n - k + 1)), 1.0 if k == n else float(beta.ppf(1 - alpha / 2, k + 1, n - k)))


def stratum_summary(y, scores: dict, min_class=10, n_boot=2000, seed=0) -> dict:
    """n, positives and AUROC [CI] per score in one stratum; AUROC only when both classes have >= min_class patients."""
    from msi.eval.bootstrap import boot_ci
    from msi.eval.metrics import auroc
    y = np.asarray(y)
    out = {"n": len(y), "n_pos": int(y.sum())}
    ok = y.sum() >= min_class and (len(y) - y.sum()) >= min_class
    for k, s in scores.items():
        out[f"auroc_{k}"], out[f"lo_{k}"], out[f"hi_{k}"] = boot_ci(auroc, y, np.asarray(s), n_boot, seed) if ok else (np.nan,) * 3
    return out
