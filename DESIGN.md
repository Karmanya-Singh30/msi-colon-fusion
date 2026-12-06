# Design: borehole well-log notebook

Local results site for the MSI-H vs MSS study. Source: `web/` (Astro 5, static). Built from `report/report.md`; chart numbers are checked against it at build time (`web/scripts/check-numbers.mjs`).

## Concept
A geologist's well log on ruled paper. The page scrolls down a "bore": a fixed depth rail on the left (ruler ticks, a moving red bit, percent of log), one section per formation (Answer, Ladder, Proxy, Image, Calibration, Metrics, Fusion, Attention, Report). Charts are rock-bed strips with lithology fills, so each kind of evidence has a texture.

## Lithology (meaning of fills)
- Red diagonal hatch: leakage (tile-level split).
- Blue dashes: honest image result.
- Green dots: strict genomics.
- Amber cross-hatch: forbidden control or single feature (TMB).

## Tokens
Light: ground oklch(0.975 0.008 195), ink oklch(0.22 0.035 255), grid oklch(0.88 0.035 175). Dark mode is a `data-theme="dark"` override of the same variables (ink and fills re-tuned for contrast); it follows the system setting first, then the stored choice. Print forces a light palette.

## Type
Barlow Condensed (headings, labels, uppercase, tracking) and Source Serif 4 Variable (body, 1.0625rem/1.65). Numbers use lining tabular figures.

## Motion
Beds grow, whiskers open and points land as they scroll into view (CSS scroll-driven animation, `animation-timeline: view()`); the default state is fully drawn. All motion is removed under `prefers-reduced-motion`.

## Rules
- Honest content first: nulls, intervals and caveats stay on the page. Every chart row is keyboard focusable and shows its value and interval in a readout.
- Research code, not for clinical use: stamped in the header remarks and footer.
- Under 960px the rail becomes a sticky horizontal strip; charts scroll sideways below 700px rather than shrinking.
- Accessibility: visible focus ring, contrast checked in both themes, `aria-current` on the rail, theme button labelled.
