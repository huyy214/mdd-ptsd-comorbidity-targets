# Software environment

The analyses were run on Windows 11 (10.0.26200) with an Intel Core i7-14650HX (24 threads) and 24 GB RAM.
Software versions below are the ones with which the results in the paper were produced and re-checked.

## R

R 4.6.0 (2026-04-24, UCRT).

| Package | Version | Used for |
|---|---|---|
| coloc | 5.2.3 | colocalization (`coloc.abf`) |
| TwoSampleMR | 0.7.9 | eQTL-MR |
| ieugwasr | 1.1.0 | imported by TwoSampleMR |
| igraph | 2.3.3 | STRING network, Louvain communities, betweenness |
| jsonlite | 2.0.0 | reading `config/config.json` |
| data.table | 1.18.4 | table I/O |
| ggplot2 | 4.0.3 | figures |
| svglite | 2.2.2 | SVG export of figure panels |
| dplyr | 1.2.1 | figures |
| readr | 2.2.0 | figures |
| tidyr | 1.3.2 | figures |
| patchwork | 1.3.2 | figures |
| cowplot | 1.2.0 | figures |
| scales | 1.4.0 | figures |

## Python and command-line tools

| Tool | Version | Used for |
|---|---|---|
| Python | 3.13 (LibreOffice build 3.13.17, Anaconda 3.13.9) | QC, parsing, figure assembly |
| LDSC | v1.0.1 (Python 2.7.18, numpy 1.16.6, scipy 1.2.3, pandas 0.24.2) | heritability and genetic correlation |
| PLACO+ | v0.2.0 (source script `PLACO_v0.2.0.R`, not an installed package) | pleiotropic variants |
| AutoDock Vina | 1.2.7 | molecular docking |
| meeko | 0.7.1 | receptor and ligand preparation |
| RDKit | 2026.03.6 | WLOGP, TPSA, molecular weight |
| GROMACS | 2026.3 | molecular dynamics (AMBER14SB, GAFF2 via ACPYPE, TIP3P) |
| python-pptx + PowerPoint COM | | figure boards and TIFF export (Windows only) |

Web services used with the settings documented in the step READMEs: FUMA (https://fuma.ctglab.nl),
Enrichr (https://maayanlab.cloud/Enrichr), STRING (https://string-db.org, v12.5), SwissADME
(https://www.swissadme.ch).

Reference data (downloaded, not redistributed): 1000 Genomes phase 3 LD scores and weights for the
European population (`https://data.broadinstitute.org/alkesgroup/LDSCORE/`), 1000 Genomes phase 3 EUR
reference panel for local LD clumping, GTEx v8 significant cis-eQTL pairs of 13 brain regions.

## Setting up

1. Copy `config/config.example.json` to `config/config.json` and set the paths.
2. Check the step README in `code/<step>/README.md` for the exact command and its inputs.
3. Run scripts from their own folder: `cd code/<step>` and then `Rscript script.R` or `python script.py`.

Under Windows, Rscript exits with a segmentation fault instead of an error when the script path is
wrong, and Python 2 LDSC cannot write to paths that contain non-ASCII characters; run LDSC in an
ASCII scratch folder (`scratch` in the configuration).
