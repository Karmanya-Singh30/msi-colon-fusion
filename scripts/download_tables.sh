#!/usr/bin/env bash
# Pre-approved TCGA tables (PLAN section 4). cBioPortal datahub for the small files; the datahub LFS
# object for data_mutations.txt is missing on the server (404), so mutations come from the cBioPortal API.
set -euo pipefail
OUT="${1:-/d/Data/msi-colon/tables/cbioportal}"; mkdir -p "$OUT"; cd "$OUT"
S=coadread_tcga_pan_can_atlas_2018
R=https://raw.githubusercontent.com/cBioPortal/datahub/master/public/$S
M=https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/$S
for f in meta_study meta_clinical_patient meta_clinical_sample meta_cna meta_mutations meta_mrna_seq_v2_rsem; do curl -sfLO "$R/$f.txt"; done
for f in data_clinical_patient data_clinical_sample data_cna data_mrna_seq_v2_rsem; do curl -sfLO "$M/$f.txt"; done
curl -sf "https://www.cbioportal.org/api/sample-lists/${S}_sequenced" -o sequenced_sample_list.json
curl -sf -X POST -H "Content-Type: application/json" -H "Accept: application/json" \
  -d "{\"sampleListId\":\"${S}_sequenced\"}" \
  "https://www.cbioportal.org/api/molecular-profiles/${S}_mutations/mutations/fetch?projection=DETAILED" -o mutations_api.json
sha256sum * > ../manifest.sha256
