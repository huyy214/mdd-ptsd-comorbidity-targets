# figures: Figure panels

Paper: Figs 2-5, S1-S9. Data of record: `data/figures`.

Panel scripts were ported into `code/figures/<figure>` with inputs from `data/figures/`.
Verified on 2026-12-08: **Fig 5 A-E** (six SVG panels re-run from `code/figures/fig5ae`; sizes
and all text elements identical to the archived final panels) and **Fig S3-S9** (14 SVG
panels re-run; Table S11 values, captions and original-panel comparisons match - the
automated checker flags only precision-level notes: plotted P values carry full precision
where the annotation table rounds, and bar-length scales differ by <= 0.13 pt). **Not yet
re-run** (scripts ported): fig2, fig3, figS_loci (Q-Q), fig4 panels. The
analytical values these panels display are all verified in the analysis steps above.
Board assembly and TIFF export scripts (PowerPoint COM) are Windows-specific and were not
ported into this repository.
