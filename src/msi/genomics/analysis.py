"""Helpers for the Phase 3 audit-fix analyses (reports/phase4b): proxy ablations, POLE domain rule, per-site min-positives,
Holm adjustment. Post-hoc lists below were chosen AFTER seeing phase4 results (audit), so they are sensitivity analyses."""
import re

import numpy as np
import pandas as pd

from .panel import MMR, PANEL

# 24 panel genes that are microsatellite frameshift targets in MSI-H CRC, long passenger-prone genes in hypermutated
# tumours, or proofreading polymerases (POLE/POLD1). Literature provenance NOT re-checked (from memory); ERBB3, CDK8,
# BCL9 are the weakest members (kept because the audit's 24-gene ablation removed them). Remaining 16 = canonical CRC drivers.
MSI_PRONE = ["ACVR2A", "TGFBR2", "RNF43", "B2M", "JAK1", "CASP8", "ELF3", "AXIN2", "ZFHX3", "BMPR2", "TCF7L2", "SOX9",
             "AMER1", "SMAD2", "SMAD3", "ERBB3", "CDK8", "BCL9",  # repeat-tract frameshift targets
             "ARID1A", "ATM", "KMT2C", "KMT2D",  # very large genes, hit by passengers in hypermutated tumours
             "POLE", "POLD1"]  # proofreading polymerases: hypermutation drivers
CANONICAL = [g for g in PANEL if g not in MSI_PRONE]
# rung-4 genes that proxy MMR status: other MMR/repair genes the plan excludes as mutations, and EPM2AIP1 (shares the MLH1 bidirectional
# promoter, co-silenced by MLH1 hypermethylation, so its expression is a methylation readout of MLH1)
MMR_ADJACENT = ["MSH3", "MLH3", "PMS1", "MBD4", "EXO1", "EPM2AIP1"]
EXO_DOMAIN = (268, 471)  # POLE exonuclease domain residues (rule fixed by the task, not re-derived)


def r4_strict_consistent(expr_genes):
    """Rung-4 expression features minus MMR genes, BRAF and MMR_ADJACENT."""
    drop = set(MMR) | {"BRAF"} | set(MMR_ADJACENT)
    return [f"{g}_expr" for g in expr_genes if g not in drop]


def r3_without(genes):
    return [f"mut_{g}" for g in PANEL if g not in set(genes)]


def protein_pos(pos, change):
    """Residue position: proteinPosStart if present, else the first integer in the protein change (e.g. 'V411L'), else None."""
    if pos is not None and not (isinstance(pos, float) and np.isnan(pos)) and int(pos) > 0:
        return int(pos)
    m = re.search(r"(\d+)", str(change)) if change is not None else None
    return int(m.group(1)) if m else None


def in_exo_domain(pos, lo_hi=EXO_DOMAIN):
    return pos is not None and lo_hi[0] <= pos <= lo_hi[1]


def holm(p):
    """Holm step-down adjusted p-values (same order as input)."""
    p = np.asarray(p, float); m = len(p); o = np.argsort(p)
    adj = np.minimum(1.0, np.maximum.accumulate((m - np.arange(m)) * p[o]))
    out = np.empty(m); out[o] = adj
    return out


def site_table(site, label, score, min_pos=3, min_n=10):
    """Per-site AUROC with n_pos and a low_pos flag; AUROC is NaN for flagged/small sites. Returns (table, summary)."""
    from msi.eval.metrics import auroc
    rows = []
    for g, d in pd.DataFrame({"site": site, "label": label, "score": score}).groupby("site"):
        n, k = len(d), int(d.label.sum())
        ok = n >= min_n and k >= min_pos and n - k >= 1
        rows.append((g, n, k, k < min_pos, auroc(d.label, d.score) if ok else np.nan))
    t = pd.DataFrame(rows, columns=["site", "n", "n_pos", "low_pos", "auroc"])
    a = t.auroc.dropna()
    return t, {"sites_total": len(t), "sites_flagged_low_pos": int(t.low_pos.sum()), "sites_summarised": len(a),
               "mean_auroc": float(a.mean()) if len(a) else np.nan, "median_auroc": float(a.median()) if len(a) else np.nan,
               "min_auroc": float(a.min()) if len(a) else np.nan}
