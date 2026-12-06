"""Phase 10 STEP 0/1 audit (no downloads, no model scores): fresh cBioPortal labels, label comparison vs Phase 6, cohort accounting,
cap arithmetic, DICOM specimen tags of the slides already on disk. Writes reports/phase10_external/audit_*.csv|json."""
import glob
import json
import sys
from pathlib import Path

import pandas as pd
import pydicom
import requests
from idc_index import IDCClient

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from msi.external.cptac import load_labels  # noqa: E402
from msi.external2.lib import cohort_status, phenotype_labels  # noqa: E402

OUT = Path("reports/phase10_external"); T = Path("D:/Data/msi-colon/cptac_tables"); RAW = Path("D:/Data/msi-colon/raw/cptac")
API = "https://www.cbioportal.org/api/studies/coad_cptac_2019/clinical-data"
get = lambda typ, attr: requests.get(API, params=dict(clinicalDataType=typ, attributeId=attr, projection="SUMMARY"), timeout=60).json()
pat = get("PATIENT", "MUTATION_PHENOTYPE"); samp = get("SAMPLE", "MSI_STATUS"); pres = get("SAMPLE", "SPECIMEN_PRESERVATION")
cnt = get("PATIENT", "SAMPLE_COUNT")
json.dump({"MUTATION_PHENOTYPE": pat, "MSI_STATUS": samp, "SPECIMEN_PRESERVATION": pres, "SAMPLE_COUNT": cnt}, open(OUT / "cbioportal_raw.json", "w"))
allp = sorted({r["patientId"] for r in requests.get("https://www.cbioportal.org/api/studies/coad_cptac_2019/patients", timeout=60).json()})

lab = phenotype_labels(pat); lab[["patient_id", "label", "raw"]].to_csv(OUT / "labels_mutation_phenotype.csv", index=False)
old = load_labels(T / "samp.json")  # Phase 6 source: MSI_STATUS sample attribute (cached copy)
m = lab.merge(old, on="patient_id", how="outer", suffixes=("_new", "_old"))
cmp_ = dict(n_new=len(lab), n_old=len(old), both=int(m.label_new.notna().mul(m.label_old.notna()).sum()),
            disagree=int(((m.label_new != m.label_old) & m.label_new.notna() & m.label_old.notna()).sum()),
            only_new=m[m.label_old.isna()].patient_id.tolist(), only_old=m[m.label_new.isna()].patient_id.tolist(),
            live_MSI_STATUS_equals_cached=sorted((r["patientId"], r["value"]) for r in samp if r["value"] in ("MSI-H", "MSS")) ==
            sorted(zip(old.patient_id, old.label.map({1: "MSI-H", 0: "MSS"}))))
sc = {r["patientId"]: int(r["value"]) for r in cnt}
cmp_["patients_with_>1_sample"] = {p: n for p, n in sc.items() if n > 1}
cmp_["n_samples_per_patient_MSI_STATUS"] = pd.Series([r["patientId"] for r in samp]).value_counts().value_counts().to_dict()

c = IDCClient()
sm = c.index.query("collection_id == 'cptac_coad' and Modality == 'SM'")[["PatientID", "SeriesInstanceUID", "SeriesDescription", "series_size_MB"]]
st = cohort_status(sorted(set(allp) | set(lab.patient_id)), lab, sm)
st.to_csv(OUT / "audit_cohort_status.csv", index=False)
cmp_["status_counts"] = st.status.value_counts().to_dict()
cmp_["idc_patients_total"] = int(sm.PatientID.nunique()); cmp_["idc_patients_not_in_cbioportal"] = int((~pd.Series(sm.PatientID.unique()).isin(allp)).sum())
cmp_["labelled_kept_by_class"] = st[st.status == "kept"].label.value_counts().to_dict()

# cap arithmetic (decimal GB). What the 43 normal-only patients would cost, smallest slide each.
on_disk = sum(f.stat().st_size for f in RAW.rglob("*") if f.is_file())
no = st[st.status == "only_normal_slides"].patient_id
need = sm[sm.PatientID.isin(no)].groupby("PatientID").series_size_MB.min()
cmp_["cap"] = dict(on_disk_bytes=on_disk, on_disk_GB_decimal=on_disk / 1e9, cap_GB=10, headroom_GB=10 - on_disk / 1e9,
                   normal_only_patients=len(no), smallest_slide_each_total_GB_decimal=float(need.sum() * 1048576 / 1e9),
                   smallest_single_normal_slide_MB=float(need.min()),
                   n_normal_only_fitting_in_headroom=int((need.sort_values().cumsum() * 1048576 / 1e9 <= 10 - on_disk / 1e9).sum()))
json.dump(cmp_, open(OUT / "audit_labels_cohort.json", "w"), indent=1, default=str)

# DICOM specimen tags of the 62 slides on disk, plus SPECIMEN_PRESERVATION
pr = {r["patientId"]: r["value"] for r in pres} if "patientId" in pres[0] else {}
man = pd.read_csv(T / "manifest.csv"); rows = []
for r in man.itertuples():
    ds = pydicom.dcmread(glob.glob(str(RAW / r.PatientID / "**/*.dcm"), recursive=True)[0], stop_before_pixels=True)
    sd = ds.SpecimenDescriptionSequence[0]
    steps = [(i.ConceptNameCodeSequence[0].CodeMeaning, i.get("TextValue") or (i.ConceptCodeSequence[0].CodeMeaning if "ConceptCodeSequence" in i else ""))
             for p in sd.get("SpecimenPreparationSequence", []) for i in p.SpecimenPreparationStepContentItemSequence]
    ap = sd.PrimaryAnatomicStructureSequence[0] if "PrimaryAnatomicStructureSequence" in sd else None
    rows.append(dict(patient_id=r.PatientID, series_desc=r.SeriesDescription, label=r.label, specimen_short=sd.get("SpecimenShortDescription"),
                     specimen_detailed=sd.get("SpecimenDetailedDescription"), specimen_id_style="bracket" if str(sd.SpecimenIdentifier).startswith("[") else "uuid",
                     anatomic=ap.CodeMeaning if ap else None, anatomic_modifier=(ap.PrimaryAnatomicStructureModifierSequence[0].CodeMeaning if ap and "PrimaryAnatomicStructureModifierSequence" in ap else None),
                     prep_steps=json.dumps([s for s in steps if s[0] != "Specimen Identifier"]), has_fixative_or_embedding=any(k in str(steps).lower() for k in ("fix", "embed", "paraffin", "frozen", "oct", "formalin")),
                     cbio_preservation=pr.get(r.PatientID)))
d = pd.DataFrame(rows); d.to_csv(OUT / "audit_dicom_specimen.csv", index=False)
print(json.dumps(cmp_, indent=1, default=str)); print(d.drop(columns=["prep_steps"]).groupby(["series_desc", "specimen_id_style", "anatomic_modifier", "has_fixative_or_embedding"], dropna=False).size())
print(d.specimen_detailed.value_counts(dropna=False).head()); print(d.cbio_preservation.value_counts(dropna=False))
