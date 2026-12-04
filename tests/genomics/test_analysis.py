import numpy as np
import pandas as pd

from msi.genomics.analysis import (CANONICAL, MMR_ADJACENT, MSI_PRONE, holm, in_exo_domain, protein_pos,
                                   r3_without, r4_strict_consistent, site_table)
from msi.genomics.panel import MMR, PANEL


def test_msi_prone_list_is_24_panel_genes_and_16_canonical_remain():
    assert len(MSI_PRONE) == 24 == len(set(MSI_PRONE)) and set(MSI_PRONE) <= set(PANEL) and len(CANONICAL) == 16
    assert "mut_POLE" not in r3_without(MSI_PRONE) and "mut_APC" in r3_without(MSI_PRONE)
    assert r3_without(["POLE", "POLD1"]) == [f"mut_{g}" for g in PANEL if g not in ("POLE", "POLD1")]


def test_r4_strict_consistent_drops_mmr_adjacent_and_braf():
    f = r4_strict_consistent(["CD8A", "MSH3", "EPM2AIP1", "EXO1", "MLH1", "BRAF", "MBD4", "PMS1", "MLH3"])
    assert f == ["CD8A_expr"] and set(MMR_ADJACENT) >= {"MSH3", "EPM2AIP1"}


def test_protein_pos_and_domain_boundaries():
    assert protein_pos(None, "V411L") == 411 and protein_pos(float("nan"), "P286R") == 286 and protein_pos(300, "x") == 300
    assert protein_pos(None, None) is None and protein_pos(None, "splice") is None
    assert in_exo_domain(268) and in_exo_domain(471) and not in_exo_domain(267) and not in_exo_domain(472) and not in_exo_domain(None)


def test_holm_matches_hand_values_and_is_monotone():
    assert np.allclose(holm([0.01, 0.04, 0.03]), [0.03, 0.06, 0.06])
    assert (holm([0.5, 0.5]) <= 1).all()


def test_site_table_flags_low_positive_sites_and_excludes_from_summary():
    site = ["A"] * 12 + ["B"] * 12
    label = [1, 1, 1] + [0] * 9 + [1] + [0] * 11  # A has 3 pos, B has 1
    score = list(np.linspace(1, 0, 12)) + list(np.linspace(1, 0, 12))
    t, s = site_table(site, label, score, min_pos=3)
    assert t.set_index("site").low_pos.to_dict() == {"A": False, "B": True}
    assert np.isnan(t.set_index("site").loc["B", "auroc"]) and s["sites_summarised"] == 1 and s["sites_flagged_low_pos"] == 1
    assert s["mean_auroc"] == t.auroc.iloc[0] == 1.0
