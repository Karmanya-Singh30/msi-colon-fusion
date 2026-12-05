// Every number here is copied from report/report.md (table or sentence named in `src`).
// scripts/check-numbers.mjs fails the build if a value is not found in the report.

export const ladder = [
  // kind: leak | honest | strict | proxy | forbidden | single
  { id: 'r1', label: 'Image, tile-level split', note: 'Wrong on purpose: one patient on both sides', est: 0.901, lo: 0.852, hi: 0.946, kind: 'leak' },
  { id: 'r2', label: 'Image, patient-level split', note: 'The same classifier, split by patient', est: 0.718, lo: 0.646, hi: 0.786, kind: 'honest' },
  { id: 'r3', label: 'Strict mutation panel', note: '40 driver genes, no label-defining features', est: 0.931, lo: 0.884, hi: 0.969, kind: 'strict' },
  { id: 'r3b', label: 'Rung 3 without 24 MSI-prone genes', note: 'List chosen from memory', est: 0.844, lo: 0.775, hi: 0.900, kind: 'proxy', posthoc: true },
  { id: 'r4', label: 'Strict expression', note: 'Top 500 genes chosen inside each fold', est: 0.946, lo: 0.890, hi: 0.989, kind: 'strict' },
  { id: 'r5', label: 'Panel plus BRAF', note: '', est: 0.941, lo: 0.896, hi: 0.975, kind: 'strict' },
  { id: 'r6', label: 'Forbidden control', note: 'TMB and MMR genes added on purpose', est: 0.973, lo: 0.942, hi: 0.992, kind: 'forbidden' },
  { id: 'ps', label: 'Primary strict', note: 'Inner choice of rung 3 or 4', est: 0.945, lo: 0.897, hi: 0.982, kind: 'strict' },
  { id: 'tmb', label: 'TMB alone', note: 'One feature, no interval, post hoc', est: 0.964, lo: null, hi: null, kind: 'single', posthoc: true },
];

// Random removal of 24 of the 40 panel genes (200 draws), report section "Genomics and the leakage ladder".
export const random24 = { mean: 0.909, lo: 0.861, hi: 0.950, msiProne: 0.844 };

// Image model going down: reported patient-level AUROC with 95% CI.
export const decay = [
  { label: 'TCGA, patient-level cross-validation', note: 'ABMIL, declared config; optimistic by selection', est: 0.680, lo: 0.600, hi: 0.758 },
  { label: 'TCGA, whole tissue sites held out', note: 'ABMIL, leave-site-out', est: 0.606, lo: 0.525, hi: 0.690 },
  { label: 'CPTAC-COAD, applied once', note: '62 patients, 14 MSI-H, probably frozen slides', est: 0.515, lo: 0.332, hi: 0.702 },
];

export const fusion = [
  { label: 'Fusion minus genomics alone', note: 'Key comparison', est: -0.003, lo: -0.023, hi: 0.016 },
  { label: 'Tile-mean fusion minus genomics', note: 'Secondary', est: 0.007, lo: -0.021, hi: 0.036 },
  { label: 'Phikon fusion minus genomics', note: 'Exploratory', est: 0.019, lo: -0.011, hi: 0.054 },
  { label: 'Fusion minus image-only ABMIL', note: 'Pre-registered, but any model beats a weak one', est: 0.248, lo: 0.172, hi: 0.328 },
];

// Random-tile deletion AUROC minus top-k deletion AUROC. Faithful needs the lower bound above zero.
export const faith = [
  { label: 'Attention, delete 2 tiles', est: -0.078, lo: -0.133, hi: -0.029, kind: 'attn' },
  { label: 'Attention, delete 4 tiles', est: -0.046, lo: -0.103, hi: 0.007, kind: 'attn' },
  { label: 'Attention, delete 8 tiles', est: 0.031, lo: -0.031, hi: 0.090, kind: 'attn' },
  { label: 'Signed IG, delete 2 tiles', est: 0.025, lo: 0.004, hi: 0.050, kind: 'ig' },
  { label: 'Signed IG, delete 4 tiles', est: 0.039, lo: 0.012, hi: 0.070, kind: 'ig' },
  { label: 'Signed IG, delete 8 tiles', est: 0.074, lo: 0.033, hi: 0.121, kind: 'ig' },
];

export const header = [
  ['Cohort', 'TCGA colorectal, 423 patients'],
  ['MSI-H / MSS', '63 / 360'],
  ['Tiles', '51,918 at 0.5 um/px'],
  ['Evaluation', 'Patient-level 5 x 3 cross-validation'],
  ['External', 'CPTAC-COAD, 62 patients, image only'],
  ['Remarks', 'Research code on public, de-identified data. Not for clinical use.'],
];

// Proxy tests: report section "Genomics and the leakage ladder". random24 row is mean with the 2.5th-97.5th percentile of 200 draws.
export const proxy = [
  { label: 'Strict mutation panel', note: 'Rung 3 as scored', est: 0.931, lo: 0.884, hi: 0.969 },
  { label: 'Minus 24 random genes', note: 'Mean, 2.5th to 97.5th percentile of 200 draws', est: 0.909, lo: 0.861, hi: 0.950 },
  { label: 'Minus 24 MSI-prone genes', note: 'Post hoc list, from memory', est: 0.844, lo: 0.775, hi: 0.900 },
  { label: 'Score residualised on TMB', note: 'A lower bound, not an attribution', est: 0.623, lo: 0.519, hi: 0.718 },
  { label: 'Same frozen model, MSK-IMPACT', note: 'External cohort, 778 patients, targeted panel', est: 0.964, lo: 0.938, hi: 0.984 },
  { label: 'MSK-IMPACT, minus 24 MSI-prone genes', note: 'The drop reproduces', est: 0.897, lo: 0.863, hi: 0.929 },
];
