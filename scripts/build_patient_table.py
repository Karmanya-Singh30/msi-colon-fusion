"""Build D:/Data/msi-colon/tables/patients.csv (+ slim mutation table, MSI score table, U3/U4 outputs).

Reads zip member NAMES only (no image extraction). Independent MSI label = TCGA MANTIS score > 0.4
(primary; threshold from background knowledge [K], sensitivity shown with MSIsensor), never the zip folder label.
"""
import json, re, sys, zipfile, collections
from pathlib import Path
import pandas as pd
from sklearn.metrics import cohen_kappa_score, confusion_matrix

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from msi.eval.leakage import forbidden_features, FORBIDDEN_GENES  # noqa: E402

ROOT = Path("D:/Data/msi-colon"); RAW = ROOT / "raw"; T = ROOT / "tables"; C = T / "cbioportal"
MANTIS_T = 0.4

# ---- images: patient / split / label / tile counts from zip member names
NAME = re.compile(r"^(TRAIN|TEST)/(MSIH|nonMSIH)/(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})-[^/]*\.jpg$")
rows = []
for z in ("TRAIN", "TEST"):
    for n in zipfile.ZipFile(RAW / f"{z}.zip").namelist():
        if n.endswith("/"):
            continue
        m = NAME.match(n)
        assert m, f"unparsable member name {n}"
        rows.append((m[3], m[1].lower(), int(m[2] == "MSIH"), re.search(r"(TCGA-[^_]*)_\(", n)[1].split(".")[0]))
tiles = pd.DataFrame(rows, columns=["patient_id", "image_split", "image_label", "slide"])
g = tiles.groupby("patient_id")
assert (g.image_split.nunique() == 1).all(), "patient in both TRAIN and TEST"
assert (g.image_label.nunique() == 1).all(), "patient with both labels"
pat = g.agg(image_split=("image_split", "first"), image_label=("image_label", "first"),
            n_tiles=("slide", "size"), n_slides=("slide", "nunique")).reset_index()
pat["tss"] = pat.patient_id.str[5:7]

# ---- cBioPortal clinical: independent MSI annotation
cs = pd.read_csv(C / "data_clinical_sample.txt", sep="\t", comment="#", dtype=str)
cs["patient_id"] = cs.PATIENT_ID.str[:12]
prim = cs[cs.SAMPLE_ID.str.endswith("-01")].drop_duplicates("patient_id")
sc = prim[["patient_id", "MSI_SCORE_MANTIS", "MSI_SENSOR_SCORE", "TMB_NONSYNONYMOUS", "TUMOR_TISSUE_SITE"]].copy()
for c in ["MSI_SCORE_MANTIS", "MSI_SENSOR_SCORE", "TMB_NONSYNONYMOUS"]:
    sc[c] = pd.to_numeric(sc[c], errors="coerce")
sc["msi_mantis_gt0.4"] = (sc.MSI_SCORE_MANTIS > MANTIS_T).astype("Int64").where(sc.MSI_SCORE_MANTIS.notna())
sc.to_csv(T / "msi_scores.csv", index=False)  # label-side table only; never a feature source
pat = pat.merge(sc[["patient_id", "msi_mantis_gt0.4"]].rename(columns={"msi_mantis_gt0.4": "independent_msi_label"}),
                on="patient_id", how="left")

# ---- genomics availability per modality (patient = first 12 chars)
def cols12(f):
    h = pd.read_csv(f, sep="\t", nrows=0).columns[2:]
    return {c[:12] for c in h if c.endswith("-01")}
seq = {s[:12] for s in json.load(open(C / "sequenced_sample_list.json"))["sampleIds"] if s.endswith("-01")}
pat["has_mut"], pat["has_cna"], pat["has_rna"] = (pat.patient_id.isin(s) for s in
        (seq, cols12(C / "data_cna.txt"), cols12(C / "data_mrna_seq_v2_rsem.txt")))
pat["has_genomics"] = pat.has_mut & pat.has_cna & pat.has_rna  # all three modalities
pat.to_csv(T / "patients.csv", index=False)

# ---- slim mutation table without forbidden genes (raw JSON stays as provenance)
mj = json.load(open(C / "mutations_api.json"))
mut = pd.DataFrame([(m["patientId"], m["sampleId"], m["gene"]["hugoGeneSymbol"], m["mutationType"], m["variantType"],
                     m.get("proteinChange", "")) for m in mj],
                   columns=["patient_id", "sample_id", "gene", "mutation_type", "variant_type", "protein_change"])
n_all = len(mut); mut = mut[~mut.gene.isin(FORBIDDEN_GENES)]
mut.to_csv(T / "mutations_slim_nonforbidden.tsv", sep="\t", index=False)

# ---- U3: zip label vs independent annotation
out = {"n_patients": len(pat), "mutations_total": n_all, "mutations_kept": len(mut)}
ov = pat.dropna(subset=["independent_msi_label"]).copy()
ov["independent_msi_label"] = ov.independent_msi_label.astype(int)
def agree(a, b):
    cm = confusion_matrix(a, b, labels=[0, 1])
    tp, fp, fn = cm[1, 1], cm[0, 1], cm[1, 0]
    return dict(n=len(a), kappa=round(float(cohen_kappa_score(a, b)), 4), cm_rows_zip_cols_indep=cm.tolist(),
                zip_msih_recall_of_indep=round(tp / max(tp + fn, 1), 4), zip_msih_precision_vs_indep=round(tp / max(tp + fp, 1), 4))
out["u3_mantis0.4"] = agree(ov.image_label, ov.independent_msi_label)
out["u3_by_split"] = {s: agree(d.image_label, d.independent_msi_label) for s, d in ov.groupby("image_split")}
alt = pat.merge(sc[["patient_id", "MSI_SENSOR_SCORE", "MSI_SCORE_MANTIS"]], on="patient_id").dropna(subset=["MSI_SENSOR_SCORE"])
for t in (3.5, 10):
    out[f"u3_msisensor>={t}"] = agree(alt.image_label, (alt.MSI_SENSOR_SCORE >= t).astype(int))
for t in (0.3, 0.5):
    d = alt.dropna(subset=["MSI_SCORE_MANTIS"]); out[f"u3_mantis>{t}"] = agree(d.image_label, (d.MSI_SCORE_MANTIS > t).astype(int))
out["images_without_independent_label"] = pat[pat.independent_msi_label.isna()].patient_id.tolist()
dis = ov[ov.image_label != ov.independent_msi_label].merge(sc, on="patient_id")
dis.drop(columns="msi_mantis_gt0.4").to_csv(T / "u3_disagreements.csv", index=False)
out["n_disagreements"] = len(dis)

# ---- U4: image AND genomics, per class and split
def tab(mask):
    d = pat[mask]; return {f"{s}/{'MSIH' if l else 'non'}": int(n) for (s, l), n in d.groupby(["image_split", "image_label"]).size().items()} | {"total": len(d), "MSIH": int(d.image_label.sum())}
out["u4_images"] = tab(pat.patient_id.notna())
for k in ("has_mut", "has_cna", "has_rna", "has_genomics"):
    out[f"u4_{k}"] = tab(pat[k])
out["tile_counts"] = {f"{s}/{l}": pat[(pat.image_split == s) & (pat.image_label == l)].n_tiles.describe().round(1).to_dict() for s in ("train", "test") for l in (0, 1)}
out["multi_slide_patients"] = int((pat.n_slides > 1).sum())

# ---- forbidden-feature guard: columns usable as features, gene names in the slim mutation table, clinical cols we use
out["forbidden_in_patients_columns"] = forbidden_features([c for c in pat.columns if c not in ("patient_id",)])
out["forbidden_in_slim_genes"] = forbidden_features(sorted(mut.gene.unique()))
json.dump(out, open(T / "u3_u4.json", "w"), indent=1)
print(json.dumps(out, indent=1))
