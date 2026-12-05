import numpy as np
import pandas as pd

from msi.external.extgen import (drop_tcga_overlap, mutation_matrix_ext, panel_coverage, parse_msi_status,
                                 pick_one_sample, score_label)


def test_parse_msi_status():
    assert [parse_msi_status(v) for v in ("MSI", "mss", " MSS ", "Inconclusive", "NA", None)] == [1, 0, 0, None, None, None]


def test_score_label():
    assert (score_label("10"), score_label(9.99), score_label("NA"), score_label(None), score_label(float("nan"))) == (1, 0, None, None, None)


def test_pick_one_sample_prefers_status_then_lowest_id():
    out = pick_one_sample({"P1": ["P1-T02", "P1-T01"], "P2": ["P2-T01", "P2-T02"]}, {"P2-T02": "MSS"})
    assert out == {"P1": "P1-T01", "P2": "P2-T02"}


def test_drop_tcga_overlap_normalises_ids():
    kept, dropped = drop_tcga_overlap(["P-1", "tcga-aa-1234", "TCGA_BB_0001_01"], ["TCGA-AA-1234", "TCGA-BB-0001"])
    assert kept == ["P-1"] and dropped == ["tcga-aa-1234", "TCGA_BB_0001_01"]
    assert drop_tcga_overlap(["P-1"], []) == (["P-1"], [])


def test_panel_coverage():
    sp = pd.Series({"a": "small", "b": "small", "c": "big"})
    c = panel_coverage(["X", "Y", "Z"], {"small": ["X", "Y"], "big": ["X", "Y", "Z"]}, sp).set_index("gene")
    assert c.loc["X", "in_all_used_panels"] and not c.loc["Z", "in_all_used_panels"]
    assert np.isclose(c.loc["Z", "frac_samples_sequenced"], 1 / 3)


def test_mutation_matrix_ext_zero_for_unmutated_and_absent_gene():
    m = pd.DataFrame({"patient_id": ["a", "a", "b"], "gene": ["X", "X", "Y"]})
    out = mutation_matrix_ext(m, ["X", "Y", "Z"], ["a", "b", "c"])
    assert list(out.columns) == ["mut_X", "mut_Y", "mut_Z"]
    assert out.values.tolist() == [[1, 0, 0], [0, 1, 0], [0, 0, 0]]
