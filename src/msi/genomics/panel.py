"""Rung 3 curated driver-gene panel and the MMR/BRAF/TMB features of rungs 5 and 6.

Panel provenance: assembled from memory of the TCGA COAD/READ marker paper (Nature 2012, 487:330) significantly
mutated gene list, the Pan-Cancer Atlas colorectal driver calls and common CRC pathway genes (WNT, RAS/MAPK, PI3K,
TGF-beta, TP53, polymerase proofreading, chromatin). NOT re-checked against those papers in this session.
Excluded on purpose: MLH1 MSH2 MSH6 PMS2 BRAF (plan), plus the other mismatch-repair genes MSH3 MLH3 PMS1 (direct
MMR proxies; our choice, beyond the plan). POLE and POLD1 are allowed on purpose (plan, rung 3).
Caveat: ACVR2A, TGFBR2, RNF43, B2M, JAK1, CASP8, ELF3 and others are frameshift targets in MSI tumours, so the panel
can still carry MSI signal; the implicit-TMB analysis addresses this. Strict = no label-defining feature, not no proxies.
"""
PANEL = ["APC", "TP53", "KRAS", "NRAS", "PIK3CA", "PIK3R1", "PTEN", "AKT1", "FBXW7", "SMAD4", "SMAD2", "SMAD3",
         "TGFBR2", "ACVR2A", "BMPR2", "CTNNB1", "TCF7L2", "AMER1", "SOX9", "ARID1A", "ATM", "RNF43", "AXIN2",
         "POLE", "POLD1", "ERBB2", "ERBB3", "EGFR", "GNAS", "KMT2D", "KMT2C", "ZFHX3", "B2M", "JAK1", "CASP8",
         "ELF3", "CDK8", "BCL9", "MAP2K1", "NF1"]
MMR = ["MLH1", "MSH2", "MSH6", "PMS2"]
SILENT_LIKE = {"Silent", "Intron", "3'UTR", "5'UTR", "3'Flank", "5'Flank", "IGR", "RNA"}  # none occur in the API data; kept as a guard


def rung_features(expr_genes):
    """Feature-name lists per rung. Names: mut_GENE, GENE_expr, TMB_log1p. `expr_genes` = candidate expression pool."""
    mut = [f"mut_{g}" for g in PANEL]
    r4 = [f"{g}_expr" for g in expr_genes if g not in MMR + ["BRAF"]]
    r5 = mut + ["mut_BRAF"]
    r6 = mut + ["TMB_log1p"] + [f"mut_{g}" for g in MMR] + [f"{g}_expr" for g in MMR]
    return {3: mut, 4: r4, 5: r5, 6: r6}
