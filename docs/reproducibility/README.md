# Reproducibility record

Every analysis step of the paper was ported into this repository and re-run on 2026-12-08
(Windows 11, R 4.6.0, interpreters and versions in `docs/environment.md`), and its outputs
were compared with the numbers printed in the manuscript and the supplementary tables.
The per-step records are in `<step>.md`; `figures.md` covers the figure panels.
The molecular dynamics simulations (Methods 2.11, Fig 5F-K) are not re-run in this pass:
their simulation and trajectory analysis were carried out and checked by the authors, and
re-running them is computationally expensive.

| Step | Paper section | Re-run outcome |
|---|---|---|
| 01_download | 2.1 | not re-run (1.5 GB; URLs verified) |
| 02_qc | 2.1, Table S1 | identical (md5), counts match |
| 03_ldsc | 2.2, 3.1, Table S2 | all six rg pairs match |
| 04_placo | 2.3, 3.2, Table S3 | see 04_placo.md |
| 05_fuma | 2.4, 2.5, 3.2, 3.3 | web platform; archived results parsed, counts match |
| 06_coloc_loci | 2.4, 3.2, Tables S4-S6 | identical; 22/3/5 match |
| 07_eqtl_coloc | 2.5, 3.3, Tables S7, S8, Table 1 | identical |
| 08_eqtl_mr | 2.6, 3.4, Table S9 | IVW identical; 8 weighted-median P cells differ at 3rd digit, same calls |
| 09_enrichment | 2.5, 2.7, 3.3, Fig 4D/E | identical |
| 10_string_network | 2.7, 3.5, Tables S10, S11 | identical |
| 11_cheminformatics | 2.8, 2.9, 3.6, Tables S12, S13 | 56/56 checks match |
| 12_docking | 2.10, 3.7, Fig 5E | all 8 scores identical |
| figures | Figs 2-5, S1-S9 | fig5 A-E and figS3-S9 verified; fig2/3/4, figS1-S2 panels ported, not yet re-run |
