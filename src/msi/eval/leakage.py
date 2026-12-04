"""Leakage guards: patient overlap, forbidden features, bag-size shortcuts."""
import re
import unicodedata

import numpy as np
import pandas as pd

from .ids import normalise_series

# Gene symbols matched as whole tokens after camelCase/underscore splitting, plus glued prefixes
# (mutMLH1, hMLH1). PMS2P1, MLH1-AS1, MSH3 etc. are different genes and are NOT flagged by name here.
FORBIDDEN_GENES = {"MLH1", "MSH2", "MSH6", "PMS2", "BRAF"}
# Whole tokens; exact so TMBIM1 (a real gene) is not flagged. MSI* are the label itself.
FORBIDDEN_TOKENS = {"TMB", "MANTIS", "MSISENSOR", "INDEL", "INDELS", "MSI", "MSIH", "MSISTATUS", "MSISCORE",
                    "HYPERMUTATED", "HYPERMUTATION", "MMR", "DMMR", "PMMR", "MMRD", "MMRP",
                    "SBS6", "SBS14", "SBS15", "SBS20", "SBS21", "SBS26", "SBS44", "ID2", "ID7"}  # last row: MMR-deficiency signatures
# Substrings of the name with separators removed.
FORBIDDEN_PHRASES = {"TUMORMUTATIONALBURDEN", "MUTATIONBURDEN", "MUTATIONLOAD", "MUTATIONRATE", "MUTBURDEN",
                     "TOTALMUT", "NMUT", "NUMMUT", "MUTATIONSCOUNT", "TOTALMUTATION", "NMUTATIONS",
                     "NUMMUTATIONS", "MSISENSOR", "MANTIS", "TMBSCORE", "MSISCORE", "MSISTATUS", "MICROSATELLITEINSTABILITY", "HYPERMUT", "BRAFV600E", "TOTALSNV", "SNVCOUNT", "VARIANTCOUNT", "NUMVARIANTS", "NONSYNONYMOUSMUTATIONS", "NONSYNONYMOUSCOUNT", "FRAMESHIFTCOUNT",
                     "MISMATCHREPAIR", "MLH1PROMOTER", "MLH1METH", "V600E", "NUMBEROFMUTATIONS", "NUMBEROFSNV",
                     "SILENTMUTATION", "NSNV", "SOMATICVARIANTS", "TOTALVARIANTS", "MUTPERMB", "MUTATIONALLOAD", "TUMOURMUTATIONAL", "NEOANTIGENS", "MMRD", "SIGNATURE6", "MUTRATE", "INDELRATE", "NEOANTIGENLOAD"}
# A bare mutation count (not per-gene) is leakage; a per-gene count such as KRAS_mutation_count is fine.
_BARE_COUNT = {"MUTATIONCOUNT", "MUTCOUNT", "MUTATIONSCOUNT", "MUTATIONS", "SNVS", "VARIANTS"}
# Limit: opaque ids (Entrez, Ensembl, cg probes) cannot be detected by name; map to symbols first.
_OPAQUE = re.compile(r"^(\d+|ENSG\d+(\.\d+)?|CG\d+)$")  # whole name only: IGHV1-2 is a symbol, 7157 is not


def assert_no_patient_overlap(split_table, expected_patients=None) -> None:
    """Fail unless, in every (repeat, fold), each patient is in exactly one of train/test, and across
    folds of a repeat each patient is tested exactly once. `expected_patients` (if given) is the
    full cohort: any patient missing from the table also fails."""
    if len(split_table) == 0:
        raise AssertionError("empty split table")
    split_table = split_table.assign(patient_id=normalise_series(split_table.patient_id))
    if expected_patients is not None:
        expected_patients = list(normalise_series(pd.Series(list(expected_patients))))
    if not split_table.role.isin(["train", "test"]).all():
        raise AssertionError("roles must be 'train' or 'test'")
    everyone = set(split_table.patient_id) if expected_patients is None else set(expected_patients)
    if expected_patients is not None and set(split_table.patient_id) - everyone:
        raise AssertionError("split table contains patients outside the expected cohort")
    for (r, f), g in split_table.groupby(["repeat", "fold"]):
        n = g.groupby("patient_id").size().reindex(sorted(everyone), fill_value=0)
        if (n != 1).any():
            raise AssertionError(f"repeat {r} fold {f}: {int((n != 1).sum())} patients not in exactly one of train/test")
    te = split_table[split_table.role == "test"]
    for r in split_table.repeat.unique():
        n = te[te.repeat == r].groupby("patient_id").size().reindex(sorted(everyone), fill_value=0)
        if (n != 1).any():
            raise AssertionError(f"repeat {r}: {int((n != 1).sum())} patients not tested exactly once")


def assert_no_tile_leakage(tiles, patient_col="patient_id", split_col="split") -> None:
    """Fail if any patient has tiles in more than one split (tile-level splitting)."""
    if tiles[[patient_col, split_col]].isna().any().any():
        raise AssertionError("NaN patient id or split in tile table")
    n = tiles.assign(**{patient_col: normalise_series(tiles[patient_col])}).groupby(patient_col)[split_col].nunique()
    if (n > 1).any():
        raise AssertionError(f"{int((n > 1).sum())} patients have tiles in more than one split")


def forbidden_features(names, extra_genes=(), extra_tokens=(), extra_phrases=()) -> list:
    """Return the feature names that match the exclusion list (unmapped opaque ids are returned too)."""
    genes = FORBIDDEN_GENES | {g.upper() for g in extra_genes}
    toks = FORBIDDEN_TOKENS | {t.upper() for t in extra_tokens}
    phrases = FORBIDDEN_PHRASES | {p.upper() for p in extra_phrases}
    bad = []
    for n in names:
        raw = "".join(c for c in unicodedata.normalize("NFKC", str(n)) if unicodedata.category(c) != "Cf")
        whole = raw.strip().upper()
        spaced = re.sub(r"([a-z])([A-Z])", r"\1_\2", raw)          # tmbScore -> tmb_Score
        spaced = re.sub(r"([A-Z]{2,})([A-Z][a-z])", r"\1_\2", spaced)  # TMBScore -> TMB_Score
        u = spaced.upper()
        tokens = set(re.split(r"[^A-Z0-9]+", u)) - {""}
        squashed = re.sub(r"[^A-Z0-9]", "", u)
        unsplit = set(re.split(r"[^A-Z0-9]+", whole)) - {""}  # BRAFmut: camel split would cut BRA_Fmut
        antisense = bool(tokens & {"AS1", "AS2", "AS3"})  # MLH1-AS1 is a different gene
        glued = not antisense and any(re.fullmatch(r"(MUT|EXPR?|CNA|METH|H)?(" + "|".join(genes) + r")(MUT|MUTATION|MUTANT|STATUS)?", t) for t in tokens | unsplit)
        bare_count = squashed in _BARE_COUNT or any(squashed.endswith(c) and squashed == c for c in _BARE_COUNT)
        if (glued or tokens & toks or any(p in squashed for p in phrases) or bare_count
                or _OPAQUE.match(whole)):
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
