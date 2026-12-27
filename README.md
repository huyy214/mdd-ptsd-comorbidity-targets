# mdd-ptsd-comorbidity-targets

Analysis code and derived data of:

> *Torreya grandis* aril essential oil and the comorbidity of major depressive disorder and
> post-traumatic stress disorder: a genome-wide association and molecular simulation study.

The study asks whether the two disorders share genetic liability and druggable targets, and
whether the main constituents of the essential oil are plausible actives on the top target:

1. **GWAS layer** - quality control of four public GWAS (MDD, PTSD, and AMD/cataract as
   negative controls), genetic correlation (LDSC), pleiotropic variants (PLACO+), independent
   loci (FUMA SNP2GENE) and locus colocalization (coloc.abf).
2. **Gene layer** - gene attribution by eQTL colocalization across 13 GTEx v8 brain regions,
   two-sample Mendelian randomization (GTEx v8 cis-eQTL instruments, disease outcomes),
   Enrichr GO/KEGG enrichment, STRING network with Louvain communities and betweenness
   ranking. Four targets pass the MR step in at least one brain region: **LRFN5, CD40, CNTF
   and B3GLCT**.
3. **Compound layer** - GC-MS composition of the oil, SwissADME descriptors with the
   BOILED-Egg blood-brain-barrier criterion, fpocket pocket detection on the four targets,
   AutoDock Vina docking of the six most abundant BBB-permeant compounds, and 50-ns molecular
   dynamics (three independent replicates) of (+)-limonene and δ-cadinol in the top pocket of
   B3GLCT.


## Layout

```
code/<step>/    analysis scripts, numbered in run order (see the table below)
code/figures/   figure panel scripts, one folder per figure
config/         config.example.json -> copy to config.json and set your paths
data/<step>/    committed result tables that underlie the paper's tables and figures
docs/           CONVENTIONS.md, environment.md, reproducibility/
results/        outputs of your re-runs (git-ignored)
```

| Step | Paper section | Supplies |
|---|---|---|
| `01_download` | 2.1 | Table S1 (data sources) |
| `02_qc` | 2.1 | Table S1 (variant counts) |
| `03_ldsc` | 2.2 | Results 3.1, Table S2, Fig 2 |
| `04_placo` | 2.3 | Results 3.2, Table S3, Fig 3B, Fig S1 |
| `05_fuma` | 2.4, 2.5 | Results 3.2, 3.3, Tables S3-S5 |
| `06_coloc_loci` | 2.4 | Results 3.2, Tables S4-S6, Fig 3D-K, Fig S2 |
| `07_eqtl_coloc` | 2.5 | Results 3.3, Tables S7, S8, Table 1, Fig 4A/B |
| `08_eqtl_mr` | 2.6 | Results 3.4, Tables 2-3, S10, S25, Fig 4C |
| `09_enrichment` | 2.5, 2.7 | Results 3.3, Fig 4D/E, Table S11 |
| `10_string_network` | 2.7 | Results 3.5, Tables S10, S11, Fig 5A-D |
| `11_cheminformatics` | 2.8, 2.9 | Results 3.6, Tables S12, S13 |
| `12_docking` | 2.10 | Results 3.7, Fig 5E |
| `13_md` | 2.10 | Results 3.6/3.7, Fig 6, Figs S3-S5, Table S26 |

Note on figure/table numbers: the section and figure numbers in the overview table above follow the
original draft; the current correspondence is maintained per step, notably `data/13_md/README.md`
(Figure 6, Figs S3-S5, Table S26) and `data/11_cheminformatics` (GC-MS composition table = S12 Table).

Note on `data/08_eqtl_mr`: since 2026-12-25 the MR step is the **recomputation of 2026-12-18**
(one gene × one brain region, 24 tests), which is the data of record for the revised manuscript;
the earlier first-pass tables were removed (git history) and the superseded 2026-12-17 tables used
by the comparison are kept in `data/08_eqtl_mr/previous_2026-12-17/`.

Getting started: copy `config/config.example.json` to `config/config.json`, set the paths,
then follow the README of each step folder. Software versions: `docs/environment.md`.
What was re-run, how, and how it compares with the printed numbers:
`docs/reproducibility/README.md`.

## Data availability

* **Raw GWAS summary statistics, GTEx v8 eQTL files, LD reference panels and PDB structures
  are not redistributed.** They are obtained from the public sources listed in Table S1 of
  the paper (Edinburgh Datashare, PGC, GWAS Catalog GCST010723 and GCST90018814, GTEx
  Portal, 1000 Genomes, RCSB); `code/01_download` fetches the four GWAS files.
* **Derived result tables are committed** under `data/` (a few MB in total); each folder has
  a README that maps files to the supplementary tables and figure panels.
* Large intermediates (munged sumstats, PLACO+ full results, docking grids) are regenerated
  by the scripts and are not stored.

## License

Code: MIT (see LICENSE). The derived data tables under `data/` are licensed
CC BY 4.0.
