# Product

<!-- impeccable:product-schema 1 -->

## Platform

web

## Stack

Astro (user chose "a framework (Astro/Next)"; Astro recommended as the static-output fit). Local only: no deploy target. The PDF and the existing plain `site/index.html` stay produced by `scripts/build_site.py`.

## Users

Primary: a course reviewer or portfolio viewer judging the project. They need the headline finding quickly, then depth on method, audits and caveats. Not clinicians; not a clinical tool.

## Product Purpose

A results site for a research study, MSI-H vs MSS colorectal cancer from H&E tiles and genomics, asking how much of the apparent performance is signal and how much is leakage or proxy. Success: a reviewer leaves understanding the honest findings (strict genomics 0.931 but proxy-bearing, fusion adds nothing beyond genomics, image model weak and no detectable transfer to CPTAC, attention explanations fail faithfulness) and trusting the rigour.

## Positioning

The study's mechanism: a leakage ladder plus independent audits that measure inflation explicitly and report null and negative results instead of hiding them. Few student projects publish their own failed faithfulness test and failed external transfer.

## Operating Context

Source of truth is `report/report.md`, `reports/**` result CSV/JSON files and `report/numbers_index.csv`. Figures live in `report/figures`, `reports/phase6_explain`, `reports/phase6_external`. Opened locally from a folder; the PDF is a separate printable artefact.

## Capabilities and Constraints

Static, no live predictions, no model inference. Every number shown must come from a results file (`numbers_index.csv`). All caveats stay: 63 MSI-H patients, wide CIs, TCGA only plus a 62-patient CPTAC check (probably frozen slides), post hoc ABMIL config, proxy-bearing "strict" genomics, attention not faithful, no clinical use. Not deployed or published; any publication is the user's separate decision. Phikon is under a non-commercial licence.

## Brand Commitments

Honest, sober, scientific. No product-marketing tone, no clinical or diagnostic claims, no stock medical imagery. Title: "MSI-H versus MSS colorectal cancer from H&E tiles and genomics: how much of the performance is signal, and how much is leakage?"

## Evidence on Hand

Report draft (10-page PDF), seven audit reports, results tables, the leakage ladder figure, attention gallery, tile map, CPTAC slide montage. No patient data or identifiers are shown beyond public TCGA/CPTAC ids already in result files; do not fabricate screenshots of a tool, testimonials or benchmarks.

## Product Principles

1. Lead with the honest finding, including nulls and failures.
2. Every number traces to a file; no decorative statistics.
3. Motion explains (inflation, ladder, shift), it never decorates or implies a working diagnostic.
4. Caveats are part of the design, not a footnote.

## Accessibility & Inclusion

Respect `prefers-reduced-motion`; text contrast AA; keyboard-reachable; the page must work and read fully with animation off.
