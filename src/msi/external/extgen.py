"""External validation of the frozen rung 3 genomics panel on a targeted-panel cohort (cBioPortal crc_msk_2017).
Pure helpers only; I/O lives in scripts/phase9_extgenomics_run.py."""
import numpy as np
import pandas as pd

from msi.eval.ids import normalise_patient_id


def parse_msi_status(v):
    """MSI -> 1, MSS -> 0, anything else (Inconclusive, NA, missing) -> None."""
    s = str(v).strip().upper()
    return {"MSI": 1, "MSS": 0}.get(s)


def score_label(score, thr=10.0):
    """MSIsensor-style score >= thr -> 1 else 0; missing/NA -> None."""
    try:
        x = float(score)
    except (TypeError, ValueError):
        return None
    return None if np.isnan(x) else int(x >= thr)


def pick_one_sample(samples_by_patient, status_by_sample):
    """One tumour sample per patient: prefer a sample with a recorded MSI status, then lowest sample id."""
    return {p: sorted(ss, key=lambda s: (s not in status_by_sample, s))[0] for p, ss in samples_by_patient.items()}


def drop_tcga_overlap(ext_ids, tcga_ids):
    """Return (kept ids, dropped ids). IDs are compared after the repo's normaliser (12-char upper-case barcode)."""
    t = {normalise_patient_id(x) for x in tcga_ids}
    kept = [p for p in ext_ids if normalise_patient_id(p) not in t]
    return kept, [p for p in ext_ids if normalise_patient_id(p) in t]


def panel_coverage(genes, panel_genes, sample_panel):
    """Per gene: fraction of samples whose sequencing panel includes it, plus whether every used panel has it.
    panel_genes: {panel_id: iterable of genes}; sample_panel: Series sample/patient -> panel_id."""
    used = sorted(set(sample_panel))
    pg = {p: set(panel_genes[p]) for p in used}
    frac = {g: float(np.mean([g in pg[p] for p in sample_panel])) for g in genes}
    return pd.DataFrame({"gene": list(genes), "frac_samples_sequenced": [frac[g] for g in genes],
                         "in_all_used_panels": [all(g in pg[p] for p in used) for g in genes]})


def mutation_matrix_ext(muts, genes, patients):
    """mut_GENE any-nonsilent indicator per patient (0 when unmutated OR unsequenced; see panel_coverage). Rows follow `patients`."""
    hit = muts[muts.gene.isin(genes)].groupby(["patient_id", "gene"]).size().unstack(fill_value=0)
    out = (hit.reindex(index=list(patients), columns=list(genes), fill_value=0) > 0).astype(float)
    out.columns = [f"mut_{g}" for g in genes]
    return out
