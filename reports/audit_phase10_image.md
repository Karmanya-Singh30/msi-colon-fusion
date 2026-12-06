# Audit: Phase 10 agent E (image-only), independent

**Verdict: PASS conditional.** Numbers reproduce, no leakage found, the negative headline ("nothing beat the 24-tile Phikon 0.886") is supported. Conditions are four wording fixes (F5, F6, F8, F9). pytest tests/image2 -q: 5 passed.

## Findings

1. **Protocol before results: OK.** PROTOCOL.md mtime 14:56; the earliest fold cache is 15:19 and results are 15:39 and later. K=4 candidates are fixed in the protocol, and the H-optimus-0 substitution (Phikon v1 + v2) is declared there before any run. results.json and oof_scores.npz hold all 4 candidates plus the diagnostics; none dropped. The five cap-40 seeds are all reported (0.881, 0.869, 0.877, 0.885, 0.886; mean 0.880, sd 0.007), not best-of. Caveat: the protocol is a file timestamp, not a registered or committed document. The whole reports/phase10_image/ folder is untracked, so there is no git proof of order.

2. **Leakage: none found.**
   - Splits are `repeated_cv(pat,5,3,0,site="tss")`, and the baseline matches stored `phase9_encoders/variance_oof.npz` exactly (max abs diff 0.0). The script asserts this.
   - C and the threshold come from `fit_fold`, which runs inner 5-fold CV on training patients only. The scaler sits inside the pipeline. Pooling uses no labels. The C4 selection uses inner AUROC only.
   - Two minor, non-material points. (a) Inner folds are stratified but not TSS-grouped, so the inner AUROC can be optimistic. This affects C selection only, not outer scores. (b) In C4 the LR inner AUROC is the max over 11 C values, while ABMIL has one fixed config. That biases toward LR, and so toward "LR won 15/15". The README should say this. It does not change C4's value, since plain ABMIL (0.875) is shown too.

3. **Recomputed from oof_scores.npz.**
   - Baseline AUROC 0.8860 [0.8335, 0.9283].
   - C1 AUROC 0.8851 [0.8302, 0.9305].
   - Paired bootstrap C1 − baseline: −0.0010 [−0.0249, 0.0235], p_le_0 0.537. My own independent bootstrap gave −0.0009 [−0.024, 0.023].
   - Holm p is 1.0. All of this matches the README. Patient ids and labels match patients.csv, and the `n_tiles` column matches the stored tile counts.

4. **Bag-size confound: verified.**
   - Median tiles: MSS-train 42 (n=239, max 99), MSI-H-train 250 (n=42), TEST 250 in both classes.
   - log(n_tiles) raw AUROC is 0.840 overall, 0.976 in TRAIN and 0.567 in TEST. The README's CV-fitted version is 0.833 [0.788, 0.872], with TRAIN 0.980 and TEST 0.523, and it matches. With a 40-tile cap it is 0.574.
   - Phikon is not driven by bag size. C1 AUROC is 0.881 in TRAIN, where size alone gives 0.98, and 0.891 in TEST, where size is uninformative. It is 0.884 among patients with ≥100 tiles (n=172), where the size link is weak. Within-class Spearman with n_tiles: C1 −0.035 (MSS) and +0.030 (MSI-H), baseline −0.054 and −0.136.
   - TEST-split AUROC is 0.891 for C1 and 0.892 for the baseline, with n=142 and 21 MSI-H, matching "~0.89".
   - Note the README says "TEST ~250"; the TEST max is 500. Harmless.

5. **ResNet-50 all-tile 0.897.** It is correctly labelled a control outside K and is not in the headline. But "More tiles clearly help the weak encoder" is an overclaim, because the README itself says the run is confounded (MSS rho 0.29). Change it to: "ResNet-50 all-tile reaches 0.897, but this is confounded by bag size (MSS rho 0.29) and is not evidence that more tiles help."

6. **Label sensitivity: OK.** It is scoring-only, with no retraining. The headline stays the full-cohort AUROC. Subsets come from repo files (`independent_msi_label`, MSIsensor >= 3.5 in msi_scores.csv). The sizes match results.json: A n=410 (60 positive), B n=405 (58), independent label n=421. It is correctly flagged as optimistic. The table text is fine.

7. **Disclosure: OK.**
   - Phikon and Phikon-v2 pretraining on TCGA is stated, both in PROTOCOL and in the README's first paragraph.
   - The non-commercial licence is recorded.
   - H-optimus-0 was not run because it is gated, and no token was used. I could not check this independently, but the protocol and README are consistent.
   - The README admits it did not read LICENSE.pdf.

8. **"All-tile does not help at n=423": slightly overstated.** The evidence is C1 0.885 vs baseline 0.886, and cap-40 0.880. That supports "no detectable gain", with CI about ±0.025 to ±0.03, a single CV split seed, and no equivalence test. The capped control also still leaves small MSS bags. Suggested wording: "No gain was detected from using more tiles (all-tile −0.001 [−0.025, 0.023]); with 63 positives a gain below about 0.03 cannot be excluded." Also note that C1 differs from the baseline in two ways at once, all tiles and inner-CV C vs fixed C=0.1. This is declared.

9. **Control numbering** in the code differs from the protocol (disclosed in the README). Accepted. NOTES.md is a progress log only.

## Report framing (your question)
Yes. Keep ABMIL ResNet-50 (0.680) as the pre-registered primary. Present Phikon 0.886 as an exploratory post hoc encoder comparison. It was chosen after seeing Phase 9 results, it was tested on the same 423 patients, and Phase 10 shows no further gain. The Phase 10 K=4 contrast is a separate, properly pre-declared analysis whose null result strengthens the "no hidden gain" statement. Do not call Phikon the primary.

## Could not check
- The code paths of `abmil_mask`, the ABMIL fits and the extraction (not re-run).
- Phikon-v2 features: only the counts in the logs were read, and nothing was re-extracted.
- That the folds are identical to the project's beyond the exact baseline reproduction.
- The H-optimus-0 gating (no network, per instructions).
- Whether PROTOCOL.md was edited after the fact. Only the mtime is available.
