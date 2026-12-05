"""Phase 9: freeze the TCGA rung 3 strict logistic panel (40 driver-gene indicators, msi.genomics.models.make(..., 'lr')),
fit on all 423 TCGA patients, apply ONCE to cBioPortal crc_msk_2017 (no tuning on the external data).
Variants: A = frozen model, all 40 genes, genes not on a sample's panel count as unmutated (0);
          B = TCGA refit on only the genes present in EVERY MSK-IMPACT panel used (absent genes excluded, not zero-filled).
Each also without the 24 MSI-prone genes (refit on TCGA). Labels: MSI_STATUS (primary) and MSI_SCORE >= 10 (sensitivity).
Inputs: D:/Data/msi-colon/external_crc_msk/*.json (API tables). Outputs: reports/phase9_extgenomics/."""
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from msi.eval.bootstrap import boot_ci  # noqa: E402
from msi.eval.metrics import auprc, auroc  # noqa: E402
from msi.external.extgen import (drop_tcga_overlap, mutation_matrix_ext, panel_coverage, parse_msi_status,  # noqa: E402
                                 pick_one_sample, score_label)
from msi.genomics.analysis import MSI_PRONE  # noqa: E402
from msi.genomics.data import load_mutations, load_patients, mutation_matrix  # noqa: E402
from msi.genomics.models import make  # noqa: E402
from msi.genomics.panel import PANEL, SILENT_LIKE  # noqa: E402

D = Path("D:/Data/msi-colon/external_crc_msk"); OUT = ROOT / "reports/phase9_extgenomics"; OUT.mkdir(exist_ok=True)
J = lambda f: json.load(open(D / f))
attr = lambda f: {x["sampleId"]: x["value"] for x in J(f)}

# ---- TCGA (frozen training set)
tc = load_patients(); Xt = mutation_matrix(load_mutations(), PANEL, tc.patient_id); yt = tc.label.to_numpy()
assert len(tc) == 423 and yt.sum() == 63

# ---- external cohort
samples = J("samples.json"); by_pat = defaultdict(list)
for s in samples:
    by_pat[s["patientId"]].append(s["sampleId"])
status, score, side, stype, gpanel = (attr(f) for f in ("msi_status.json", "msi_score.json", "loc.json", "stype.json", "panel.json"))
kept, dropped = drop_tcga_overlap(list(by_pat), tc.patient_id)
chosen = pick_one_sample({p: by_pat[p] for p in kept}, status)
rows = pd.DataFrame({"patient_id": list(chosen), "sample_id": list(chosen.values())})
rows["y_status"] = [parse_msi_status(status.get(s)) for s in rows.sample_id]
rows["y_score"] = [score_label(score.get(s)) for s in rows.sample_id]
rows["side"] = rows.sample_id.map(side); rows["sample_type"] = rows.sample_id.map(stype); rows["panel"] = rows.sample_id.map(gpanel)
rows["msi_score"] = rows.sample_id.map(lambda s: pd.to_numeric(score.get(s), errors="coerce"))

m = J("mutations.json"); print("mutationStatus:", Counter(r["mutationStatus"] for r in m))
mu = pd.DataFrame({"patient_id": [r["patientId"] for r in m], "sample_id": [r["sampleId"] for r in m],
                   "gene": [r["gene"]["hugoGeneSymbol"] for r in m], "type": [r["mutationType"] for r in m]})
mu = mu[~mu.type.isin(SILENT_LIKE) & mu.sample_id.isin(set(rows.sample_id))]

panel_genes = {p: set(json.load(open(D / f"panel_{p}.json"))) for p in ("IMPACT341", "IMPACT410", "IMPACT468")}
cov = panel_coverage(PANEL, panel_genes, rows.panel.reset_index(drop=True))
cov["tcga_mut_freq"] = [float(Xt[f"mut_{g}"].mean()) for g in cov.gene]
Xe_all = mutation_matrix_ext(mu, PANEL, rows.patient_id)
cov["ext_mut_freq"] = [float(Xe_all[f"mut_{g}"].mean()) for g in cov.gene]
cov.to_csv(OUT / "panel_coverage.csv", index=False)
absent = cov[~cov.in_all_used_panels].gene.tolist(); common = [g for g in PANEL if g not in absent]
canon = [g for g in PANEL if g not in MSI_PRONE]

variants = {"A_all40_zerofill": PANEL, "A_no_msi_prone": canon, "B_exclude_absent": common,
            "B_no_msi_prone": [g for g in common if g not in MSI_PRONE]}
labels = {"status": "y_status", "score10": "y_score"}
scores = rows.copy(); res = []; fits = {}
for v, genes in variants.items():
    cols = [f"mut_{g}" for g in genes]
    fits[v] = make(cols, "lr").fit(Xt, yt)  # refit on all 423 TCGA patients; nothing external is used
    scores[v] = fits[v].predict_proba(Xe_all)[:, 1]
    for ln, lc in labels.items():
        ok = rows[lc].notna().to_numpy(); y = rows.loc[ok, lc].astype(int).to_numpy(); s = scores.loc[ok, v].to_numpy()
        a, al, ah = boot_ci(auroc, y, s, seed=0); p, pl, ph = boot_ci(auprc, y, s, seed=0)
        res.append(dict(variant=v, label=ln, n_genes=len(genes), n=len(y), n_msih=int(y.sum()), prevalence=y.mean(), auroc=a, auroc_lo=al,
                        auroc_hi=ah, auprc=p, auprc_lo=pl, auprc_hi=ph))
R = pd.DataFrame(res); R.to_csv(OUT / "metrics.csv", index=False)

# descriptive subgroups: variant A, primary label
sub = []
ok = rows.y_status.notna()
for col in ("side", "sample_type", "panel"):
    for g, d in rows[ok].groupby(col):
        y = d.y_status.astype(int).to_numpy(); s = scores.loc[d.index, "A_all40_zerofill"].to_numpy()
        r = dict(by=col, group=g, n=len(d), n_msih=int(y.sum()))
        try:
            r["auroc"], r["lo"], r["hi"] = boot_ci(auroc, y, s, seed=0)
        except ValueError as e:
            r["note"] = str(e)[:60]
        sub.append(r)
pd.DataFrame(sub).to_csv(OUT / "subgroups.csv", index=False)
scores.to_csv(OUT / "scores.csv", index=False)

coef = pd.Series(fits["A_all40_zerofill"].named_steps["clf"].coef_[0], index=PANEL).sort_values()
meta = dict(ext_study="crc_msk_2017", n_samples=len(samples), n_patients=len(by_pat), tcga_overlap_dropped=len(dropped),
            absent_in_some_used_panel=absent, panels_used=dict(Counter(rows.panel)),
            n_status_labelled=int(rows.y_status.notna().sum()), n_msih_status=int(rows.y_status.sum()),
            n_score_labelled=int(rows.y_score.notna().sum()), n_msih_score=int(rows.y_score.sum()),
            status_vs_score_agreement=float((rows.y_status == rows.y_score)[rows.y_status.notna() & rows.y_score.notna()].mean()),
            tcga_prevalence=float(yt.mean()), frozen_C=float(fits["A_all40_zerofill"].named_steps["clf"].C_[0]),
            top_pos_coef=coef.tail(5).round(3).to_dict(), top_neg_coef=coef.head(5).round(3).to_dict())
json.dump(meta, open(OUT / "meta.json", "w"), indent=1)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(R.round(3).to_string()); print(pd.DataFrame(sub).round(3).to_string()); print(json.dumps(meta, indent=1))
print(cov.round(3).to_string())
