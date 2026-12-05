"""Phase 8: render report/report.md (+refs.md) to a static site/index.html and a PDF (headless Edge).
Run with system python (needs `markdown`): python scripts/build_site.py. Output: site/index.html, report/report.pdf.
Nothing is published; deploying site/ is a separate decision."""
import re, subprocess, pathlib
import markdown

root = pathlib.Path(__file__).resolve().parents[1]
md = (root / "report/report.md").read_text(encoding="utf-8")
refs = (root / "report/refs.md").read_text(encoding="utf-8")
md = md.replace("figures/ladder.png", "figures/ladder.png")  # same relative path in site/
extra = """
## Figures from the explanation and external phases

![Attention gallery](figures/gallery_top_tiles.png)

*Figure 2. Highest and lowest attention tiles for six patients chosen by rule (extreme scores). Attention failed the faithfulness test; these show only what the model attended to.*

![Tile map](figures/tile_map.png)

*Figure 3. Sparse tile coordinate map, not a slide-overlay heatmap.*

![CPTAC montage](figures/slide_montage.jpg)

*Figure 4. The 62 CPTAC slides with tissue mask (green) and accepted tile centres, inspected before any model score.*
"""
body = markdown.markdown(md + extra + "\n\n## References\n\n" + refs, extensions=["tables", "fenced_code"])
css = """body{font:15px/1.55 Georgia,serif;max-width:860px;margin:2rem auto;padding:0 1rem;color:#1b1b1b}
h1{font-size:1.6rem}h2{margin-top:2rem;border-bottom:1px solid #ccc}table{border-collapse:collapse;margin:1rem 0;font:13px sans-serif}
td,th{border:1px solid #bbb;padding:3px 7px}img{max-width:100%}code{background:#f2f2f2;padding:0 3px}
.note{background:#fff3cd;padding:.6rem 1rem;border-left:4px solid #e0a800;font:14px sans-serif}
@page{size:A4;margin:12mm}@media print{body{max-width:none;font-size:10px;line-height:1.4;margin:0}h2{margin-top:1rem}img{page-break-inside:avoid;max-width:78%}table{page-break-inside:avoid;font-size:9.5px}}"""
banner = '<p class="note">Research code on public, de-identified data. Not for clinical use. Results are a negative/null study: strict genomics is proxy-bearing, fusion adds nothing beyond genomics, and the image model did not transfer to CPTAC.</p>'
html = f'<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>MSI-H vs MSS: signal versus leakage</title><style>{css}</style><body>{banner}{body}</body></html>'
(root / "site/index.html").write_text(html, encoding="utf-8")
edge = pathlib.Path("C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe")
pdf = root / "report/report.pdf"
subprocess.run([str(edge), "--headless", "--disable-gpu", f"--print-to-pdf={pdf}", "--no-pdf-header-footer",
                (root / "site/index.html").as_uri()], check=True, timeout=120)
print(pdf.exists(), pdf.stat().st_size if pdf.exists() else 0)
