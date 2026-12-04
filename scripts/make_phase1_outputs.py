"""Phase 1 committed outputs: tile counts, fixed-N choice, split tables, manifest. Deterministic (seed 0).

Usage: python scripts/make_phase1_outputs.py [--data D:/Data/msi-colon] [--out reports/phase1]
"""
import argparse, hashlib, json, re, subprocess, sys, zipfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from msi.eval.groups import leave_site_out  # noqa: E402
from msi.eval.leakage import assert_no_patient_overlap, bag_size_check  # noqa: E402
from msi.eval.splits import repeated_cv  # noqa: E402

SEED = 0
CANDIDATES = (8, 16, 24, 32, 48, 64, 100)
MIN_RETAIN = 0.90  # rule: largest candidate N keeping >= 90% of train non-MSIH patients with N real tiles
NAME = re.compile(r"^(TRAIN|TEST)/(MSIH|nonMSIH)/(TCGA-[A-Z0-9]{2}-[A-Z0-9]{4})-[^/]*\.jpg$")


def md_table(df: pd.DataFrame) -> str:
    rows = [list(map(str, df.columns))] + [[str(v) for v in r] for r in df.itertuples(index=False)]
    return chr(10).join(["| " + " | ".join(rows[0]) + " |", "|" + "---|" * len(rows[0])] + ["| " + " | ".join(r) + " |" for r in rows[1:]])


def sha256(p) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def zip_tile_counts(raw: Path) -> pd.Series:
    """Tiles per patient from zip member names only (no extraction)."""
    ids = []
    for z in ("TRAIN", "TEST"):
        for n in zipfile.ZipFile(raw / f"{z}.zip").namelist():
            if not n.endswith("/"):
                m = NAME.match(n)
                assert m, f"unparsable member name {n}"
                ids.append(m[3])
    return pd.Series(ids).value_counts()


def tile_tables(pat: pd.DataFrame, zip_counts: pd.Series, cands=CANDIDATES):
    pat = pat.copy()
    assert (pat.set_index("patient_id").n_tiles == zip_counts.reindex(pat.patient_id).to_numpy()).all(), \
        "patients.csv n_tiles disagrees with zip member names"
    zero = pat.loc[pat.n_tiles == 0, "patient_id"].tolist()
    assert not zero, f"zero-tile patients: {zero}"
    for N in cands:
        pat[f"below_{N}"] = pat.n_tiles < N
    summ = (pat.groupby(["image_split", "image_label"]).n_tiles
            .agg(n_patients="count", min="min", median="median", max="max", mean="mean").round(1).reset_index())
    return pat, summ


def choose_N(pat: pd.DataFrame, cands=CANDIDATES):
    rows = []
    tr0 = pat[(pat.image_split == "train") & (pat.image_label == 0)]
    for N in cands:
        r = {"N": N}
        for (s, l), d in pat.groupby(["image_split", "image_label"]):
            r[f"{s}_{'MSIH' if l else 'non'}_kept"] = f"{int((d.n_tiles >= N).sum())}/{len(d)}"
        r["train_nonMSIH_retained_frac"] = round(float((tr0.n_tiles >= N).mean()), 3)
        rows.append(r)
    t = pd.DataFrame(rows)
    ok = t[t.train_nonMSIH_retained_frac >= MIN_RETAIN]
    return t, int(ok.N.max()) if len(ok) else int(min(cands))


def subsample_sizes(pat: pd.DataFrame, N: int):
    """Seeded subsample WITHOUT replacement to min(n, N) tiles; returns realised bag sizes."""
    rng = np.random.default_rng(SEED)
    return np.array([len(rng.choice(n, size=min(n, N), replace=False)) for n in pat.n_tiles])


def split_tables(pat: pd.DataFrame):
    p = pat.rename(columns={"image_label": "label"})
    expected = p.patient_id.tolist()
    cv = repeated_cv(p, folds=5, repeats=3, seed=SEED, label="label", site="tss")
    assert_no_patient_overlap(cv, expected_patients=expected)
    note, lso = None, None
    for k in (5, 4, 3, 2):
        try:
            lso = leave_site_out(p, folds=k, label="label")
            break
        except ValueError as e:
            note = (note or "") + f"leave_site_out folds={k} raised: {e}\n"
    assert lso is not None, "leave_site_out failed for every fold count: " + str(note)
    assert_no_patient_overlap(lso, expected_patients=expected)
    return cv, lso, k, note


def main(data: Path, out: Path):
    out.mkdir(parents=True, exist_ok=True)
    raw, pcsv = data / "raw", data / "tables" / "patients.csv"
    pat = pd.read_csv(pcsv)
    assert len(pat) == 423 and pat.patient_id.is_unique, "expected 423 unique patients"
    pat, summ = tile_tables(pat, zip_tile_counts(raw))
    pat.to_csv(out / "tile_counts.csv", index=False)
    summ.to_csv(out / "tile_count_summary.csv", index=False)

    table, N = choose_N(pat)
    sizes = subsample_sizes(pat, N)
    bag = bag_size_check(sizes, pat.image_label.to_numpy(), (pat.image_split == "test").astype(int).to_numpy())
    raw_bag = bag_size_check(pat.n_tiles.to_numpy(), pat.image_label.to_numpy(), (pat.image_split == "test").astype(int).to_numpy())
    short = pat[pat.n_tiles < N]
    sc = short.groupby(["image_split", "image_label"]).size().to_dict()
    md = f"""# Fixed per-patient tile count N (Phase 1, seed {SEED})

Source: `D:\\Data\\msi-colon\\tables\\patients.csv`, tile counts cross-checked against zip member names. 423 patients, zero-tile patients: none (asserted).

Tile counts per split and class (`tile_count_summary.csv`):

{md_table(summ)}

Patients with at least N real tiles, per candidate N (`kept = n_tiles >= N`):

{md_table(table)}

## Recommendation: N = {N}
Rule (fixed before looking at results): the largest candidate N for which at least {MIN_RETAIN:.0%} of train non-MSIH patients have N real tiles.
Train non-MSIH is the binding group (mean 41 tiles, max 99) vs 233 mean for train MSIH, so N must sit inside the non-MSIH range; larger N would force heavy padding of exactly one class and recreate the bag-size shortcut. At N={N}, {len(short)} patients have fewer than N tiles: {sc} (split, label: count).

## Patients below N (options)
1. Drop them: rejected. They are almost all non-MSIH, so it removes cohort members based on a label-correlated quantity and silently changes the evaluation population.
2. Keep all their real tiles, variable bag size with masking: leaves bag size correlated with label for these patients.
3. Resample their tiles with replacement up to N (seeded), keep them in every training and evaluation fold: **recommended**. Bag size is then identical (N) for everyone, the `n_unique_tiles` of each is recorded (= `n_tiles` in `tile_counts.csv`), and a sensitivity analysis reruns the primary endpoint excluding patients with `n_tiles < N`. Limit: duplicated tiles carry no new information, so these patients' scores are noisier.
No patient is dropped from evaluation under any option used.

## bag_size_check (msi.eval.leakage)
Realised bag sizes after seeded subsampling without replacement to min(n_tiles, N), before any padding rule:
corr_label = {bag['corr_label']:.3f}, corr_split(test=1) = {bag['corr_split']:.3f}, passes = {bag['passes']}.
For reference, raw unsubsampled tile counts: corr_label = {raw_bag['corr_label']:.3f}, corr_split = {raw_bag['corr_split']:.3f}, passes = {raw_bag['passes']}.
After the recommended resample-to-N rule every bag has size N, so the correlation is 0 by construction (not an independent finding).
"""
    (out / "chosen_N.md").write_text(md, encoding="utf-8")

    cv, lso, k, note = split_tables(pat)
    cv.to_csv(out / "splits_repeated_cv.csv", index=False)
    lso.to_csv(out / "splits_leave_site_out.csv", index=False)
    (out / "README.md").write_text(f"""# reports/phase1
Generated by `scripts/make_phase1_outputs.py` (seed {SEED}). Regenerate to reproduce; do not hand-edit.
- `tile_counts.csv`: per patient tiles and below-N flags. `tile_count_summary.csv`: min/median/max per split and class.
- `chosen_N.md`: fixed tile count N = {N}, retention table, below-N rule, bag-size check.
- `splits_repeated_cv.csv`: 5 folds x 3 repeats on all 423 patients, stratified by label and TSS (`repeated_cv`).
- `splits_leave_site_out.csv`: `leave_site_out` with folds={k}. assert_no_patient_overlap(expected_patients=full cohort) passed on both tables.
- `manifest.json`: sha256 of the above, raw zips, patients.csv, and git HEAD.

Leave-site-out fold count: {"5 worked, no fallback." if k == 5 else f"fell back to {k} folds (library not edited). Errors:" + chr(10) + (note or "")}
""", encoding="utf-8")

    files = ["tile_counts.csv", "tile_count_summary.csv", "chosen_N.md", "splits_repeated_cv.csv",
             "splits_leave_site_out.csv", "README.md"]
    head = subprocess.run(["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True).stdout.strip()
    dirty = bool(subprocess.run(["git", "status", "--porcelain", "--", "src", "scripts"], cwd=ROOT, capture_output=True, text=True).stdout.strip())
    zips = {l.split()[1].lstrip("*"): l.split()[0] for l in (raw / "manifest.sha256").read_text().splitlines() if l.strip()}
    (out / "manifest.json").write_text(json.dumps({
        "seed": SEED, "chosen_N": N, "leave_site_out_folds": k, "git_head": head, "src_or_scripts_dirty": dirty,
        "patients_csv_sha256": sha256(pcsv), "raw_zip_sha256": zips,
        "outputs_sha256": {f: sha256(out / f) for f in files}}, indent=2), encoding="utf-8")
    print(f"N={N} short={len(short)} lso_folds={k} bag={bag}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", type=Path, default=Path("D:/Data/msi-colon"))
    ap.add_argument("--out", type=Path, default=ROOT / "reports" / "phase1")
    a = ap.parse_args()
    main(a.data, a.out)
