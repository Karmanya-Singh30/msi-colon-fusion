"""Leakage guards: patient overlap, forbidden features, bag-size shortcuts."""
import re

import numpy as np

# Gene symbols matched anywhere in a feature name when not glued to other letters/digits on the left
# or digits on the right (so MLH1_mut, expr|MLH1, MLH1mut match; MLH10 does not). PLAN.md section 1, rung 3.
FORBIDDEN_GENES = {"MLH1", "MSH2", "MSH6", "PMS2", "BRAF"}
# Whole tokens (name split on non-alphanumerics); exact so TMBIM1 (a real gene) is not flagged.
FORBIDDEN_TOKENS = {"TMB", "MANTIS", "MSISENSOR", "INDEL", "INDELS"}
# Substrings of the name with separators removed.
FORBIDDEN_PHRASES = {"TUMORMUTATIONALBURDEN", "MUTATIONBURDEN", "MUTATIONCOUNT", "TOTALMUTATION",
                     "NMUTATIONS", "NUMMUTATIONS", "MSISENSOR", "MANTIS"}
# Limit: opaque ids (e.g. methylation probe cg... in the MLH1 promoter) cannot be detected by name.


def assert_no_patient_overlap(split_table) -> None:
    """Fail if a patient is in train and test of one (repeat, fold), or tested != once per repeat."""
    for (r, f), g in split_table.groupby(["repeat", "fold"]):
        both = set(g.loc[g.role == "train", "patient_id"]) & set(g.loc[g.role == "test", "patient_id"])
        if both:
            raise AssertionError(f"patients in train and test (repeat {r}, fold {f}): {sorted(both)[:5]}")
    everyone = split_table.patient_id.unique()
    te = split_table[split_table.role == "test"]
    for r in split_table.repeat.unique():
        n = te[te.repeat == r].groupby("patient_id").size().reindex(everyone, fill_value=0)
        if (n != 1).any():
            raise AssertionError(f"repeat {r}: {int((n != 1).sum())} patients not tested exactly once")


def assert_no_tile_leakage(tiles, patient_col="patient_id", split_col="split") -> None:
    """Fail if any patient has tiles in more than one split (tile-level splitting)."""
    n = tiles.groupby(patient_col)[split_col].nunique()
    if (n > 1).any():
        raise AssertionError(f"{int((n > 1).sum())} patients have tiles in more than one split")


def forbidden_features(names, extra_genes=(), extra_tokens=(), extra_phrases=()) -> list:
    """Return the feature names that match the exclusion list."""
    genes = FORBIDDEN_GENES | {g.upper() for g in extra_genes}
    toks = FORBIDDEN_TOKENS | {t.upper() for t in extra_tokens}
    phrases = FORBIDDEN_PHRASES | {p.upper() for p in extra_phrases}
    gene_re = re.compile(r"(?<![A-Z0-9])(" + "|".join(sorted(genes)) + r")(?![0-9])")
    bad = []
    for n in names:
        u = str(n).upper()
        tokens = set(re.split(r"[^A-Z0-9]+", u))
        squashed = re.sub(r"[^A-Z0-9]", "", u)
        if gene_re.search(u) or tokens & toks or any(p in squashed for p in phrases):
            bad.append(n)
    return bad


def assert_no_forbidden_features(names, **extra) -> None:
    """Fail if any feature name is on the exclusion list."""
    bad = forbidden_features(names, **extra)
    if bad:
        raise AssertionError(f"forbidden features present: {bad[:10]}")


def bag_size_check(bag_sizes, labels, split) -> dict:
    """Correlate bag size with label and with split (0 = train, 1 = test); pass if both |r| < 0.1."""
    b = np.asarray(bag_sizes, float)
    out = {}
    for name, v in (("corr_label", labels), ("corr_split", split)):
        v = np.asarray(v, float)
        out[name] = 0.0 if b.std() == 0 or v.std() == 0 else float(np.corrcoef(b, v)[0, 1])
    out["passes"] = abs(out["corr_label"]) < 0.1 and abs(out["corr_split"]) < 0.1
    return out
