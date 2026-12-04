"""Load the cohort, mutation matrix, total mutation count and expression for the 423 patients."""
import json

import numpy as np
import pandas as pd

from msi.eval.ids import normalise_patient_id, normalise_series
from msi.eval.leakage import forbidden_features

from .panel import MMR, PANEL, SILENT_LIKE

T = "D:/Data/msi-colon/tables"


def load_patients(path=f"{T}/patients.csv") -> pd.DataFrame:
    """Same table and row order the image models use (label = image_label, site = tss)."""
    return pd.read_csv(path).assign(patient_id=lambda d: normalise_series(d.patient_id)).rename(columns={"image_label": "label"})


def load_mutations(path=f"{T}/cbioportal/mutations_api.json") -> pd.DataFrame:
    rows = json.load(open(path))
    m = pd.DataFrame({"patient_id": [normalise_patient_id(r["patientId"]) for r in rows],
                      "gene": [r["gene"]["hugoGeneSymbol"] for r in rows],
                      "type": [r["mutationType"] for r in rows],
                      "pos": [r.get("proteinPosStart") for r in rows],
                      "change": [r.get("proteinChange") for r in rows]})
    return m[~m["type"].isin(SILENT_LIKE)]


def mutation_matrix(muts, genes, patients) -> pd.DataFrame:
    """Binary any-mutation indicator per patient and gene, named mut_GENE; rows follow `patients`."""
    hit = muts[muts.gene.isin(genes)].groupby(["patient_id", "gene"]).size().unstack(fill_value=0)
    out = (hit.reindex(index=patients, columns=list(genes), fill_value=0) > 0).astype(float)
    out.columns = [f"mut_{g}" for g in genes]
    return out


def tmb_log1p(muts, patients) -> pd.Series:
    """log1p of the total mutation-row count per patient. Label-side/forbidden: used only in rung 6 and diagnostics."""
    return np.log1p(muts.groupby("patient_id").size().reindex(patients, fill_value=0)).rename("TMB_log1p")


def load_expression(patients, path=f"{T}/cbioportal/data_mrna_seq_v2_rsem.txt") -> pd.DataFrame:
    """log2(RSEM+1), columns GENE_expr, one primary-tumour (-01) sample per patient. Name-forbidden genes are
    dropped here (MLH1/MSH2/MSH6/PMS2/BRAF and anything the guard flags); MMR expression is returned separately."""
    hdr = pd.read_csv(path, sep="\t", nrows=0).columns
    pid = {c: normalise_patient_id(c) for c in hdr[2:] if c.upper().endswith("-01")}
    keep = {c: p for c, p in pid.items() if p in set(patients)}
    d = pd.read_csv(path, sep="\t", usecols=["Hugo_Symbol", *keep], low_memory=False)
    d = d[d.Hugo_Symbol.notna() & (d.Hugo_Symbol != "")].drop_duplicates("Hugo_Symbol").set_index("Hugo_Symbol")
    x = np.log2(d.rename(columns=keep).T.astype(float).reindex(patients) + 1)
    if x.isna().all(axis=1).any():
        raise ValueError("patient without an expression sample")
    x.columns = [f"{g}_expr" for g in x.columns]
    return x


def design(patients_df, muts=None, expr=None):
    """Full design matrix (all rungs' columns) plus the candidate lists. Column subsets are chosen per rung in-pipeline."""
    muts = load_mutations() if muts is None else muts
    expr = load_expression(patients_df.patient_id) if expr is None else expr
    ids = patients_df.patient_id
    X = pd.concat([mutation_matrix(muts, PANEL + ["BRAF"] + MMR, ids), tmb_log1p(muts, ids).to_frame(), expr], axis=1)
    X.index = ids
    return X, muts


def clean_expression_genes(expr) -> list:
    """Expression genes surviving the name guard (applied to the GENE_expr names the models see)."""
    bad = set(forbidden_features(list(expr.columns)))
    return [c[:-5] for c in expr.columns if c not in bad]
