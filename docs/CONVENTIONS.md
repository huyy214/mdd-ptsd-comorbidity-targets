# Repository conventions

This file is the working guide for anyone adding or editing analysis code here.
Read it before touching `code/`.

## Layout

```
config/                 configuration (paths, tools); config.example.json is the template
code/<step>/            one folder per analysis step, numbered in run order
code/_common/           shared config loaders (repo_config.R, repo_config.py)
code/figures/           figure scripts, one sub-folder per figure (fig2, fig3, fig4, fig5, figS)
data/<step>/            small result tables that underlie the paper (committed)
results/<step>/         outputs of re-runs on your machine (not committed)
docs/reproducibility/   per-step record of how outputs were checked against the paper
```

| Step | Paper section | Output in the paper |
|---|---|---|
| `01_download` | 2.1 | Table S1 (data sources) |
| `02_qc` | 2.1 | Table S1 (variant counts) |
| `03_ldsc` | 2.2 | 3.1, Table S2, Fig 2 |
| `04_placo` | 2.3 | 3.2, Table S3, Fig 3B, Fig S1 |
| `05_fuma` | 2.4, 2.5 | 3.2, 3.3, Tables S3 to S5 |
| `06_coloc_loci` | 2.4 | 3.2, Tables S4 to S6, Fig 3D to 3K, Fig S2 |
| `07_eqtl_coloc` | 2.5 | 3.3, Tables S7, S8, Fig 4A, 4B |
| `08_eqtl_mr` | 2.6 | 3.4, Table S9, Fig 4C |
| `09_enrichment` | 2.5, 2.7 | 3.3, Fig 4D, 4E, Table S11, Fig S3 to S9 |
| `10_string_network` | 2.7 | 3.5, Tables S10, S11, Fig 5A to 5D |
| `11_cheminformatics` | 2.8, 2.9 | 3.6, Tables S12, S13 |
| `12_docking` | 2.10 | 3.7, Fig 5E |

The molecular dynamics simulations (Methods 2.11, Results 3.8, Fig 5F to 5K) are not redistributed
with this repository (run and checked by the authors).

## Scripts

* File and folder names are ASCII. Scripts are numbered in run order (`01_...`, `02_...`).
* The analysis logic of a ported script stays identical to the script that produced the
  paper. Only paths, input/output locations and wrappers change. A header comment records
  where the script came from.
* No absolute paths and no non-ASCII path literals inside scripts. Every path comes from
  `config/config.json` (copied from `config/config.example.json`). Values may contain the
  token `{project_dir}`.
* Each script starts with the loader block documented at the top of `code/_common/repo_config.R`
  or `code/_common/repo_config.py`. It provides `REPO`, `STEP`, `CFG`, `P("key")`, `OUT` and
  `SCRATCH`.
* Scripts write to `OUT` (small outputs that are worth keeping) or to `SCRATCH` (large
  intermediates). They never write next to the input data.
* A step that needs a path or parameter which `config/config.example.json` does not offer
  adds it in `config/extra/<step>.json`, with a matching
  `config/extra/<step>.example.json` containing placeholders.
* Every step folder has a `README.md` (English): purpose, inputs, outputs, the command that
  runs the step, the key numbers it should reproduce, and the corresponding paper section.
* Start R scripts from their own folder (`cd code/<step> && Rscript script.R`). Rscript
  exits with a segfault instead of an error when the script path does not exist, and R
  source files must not contain non-ASCII path literals.

## Data

* `data/<step>/` holds derived result tables (TSV/CSV/JSON, a few MB at most) that
  correspond to a supplementary table or a figure. Each folder has a `README.md` that maps
  files to tables and figures.
* Raw or third-party data are never committed: GWAS summary statistics, GTEx eQTL files,
  LD reference panels, PDB structures, docking intermediates, MD trajectories.
* Files downloaded from the web are inputs, not code. Do not extract an archive into a
  folder that contains scripts, and do not run an interpreter from inside such a folder.
