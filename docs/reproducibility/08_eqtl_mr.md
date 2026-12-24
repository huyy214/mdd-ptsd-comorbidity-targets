# 08_eqtl_mr: eQTL Mendelian randomization

Paper: Methods 2.6, Results 3.4 (Tables 2 and 3), S10, S11 and S25 Tables, Fig 4C.
Data of record: `data/08_eqtl_mr` (recomputation of 2026-12-18).

## Recomputation of 2026-12-18 (final)

The MR step was recomputed from the raw inputs with the unit of analysis **one gene in one brain
region** — the 23 units of step 07 with PP.H4 > 0.7 (10 protein-coding genes), each preprocessed on
the eQTL data of its own brain region and analysed for both disorders (24 of the planned 46 tests
can be run). Every variant of every unit has a recorded fate (`units/<unit>.snps.tsv`); the main
estimates were recomputed a second time without TwoSampleMR (`check_main.tsv`: 24 of 24 agree to
6 significant digits). Differences from the pipeline of 2026-12-17 are documented in
`code/08_eqtl_mr/README.md` (LRFN5 cerebellum grouping rule, variants absent from the LD panel
counted, PTSD sample size in Steiger/power). Two tables of that earlier revision are kept under
`data/08_eqtl_mr/previous_2026-12-17/` for the comparison (`comparison_with_previous.tsv`).

Scripts 01, 02, 03 and 04 were run once more from the repository folder after the move
(TwoSampleMR 0.7.9, PLINK 1.9, 1000 Genomes EUR panel, GTEx v8 brain eQTL files); the re-run
tables are byte-identical to the committed ones under `data/08_eqtl_mr/`. Script 02 re-used the
GWAS Catalog downloads of 2026-12-17 for the variants fetched then and fetched 10 new ones.

## History

* First pass (before 2026-12-25): 48 gene × region pairs built by clumping across all brain regions
  at once; result table `eqtl_mr_full_results.tsv` with the unseeded weighted-median column. The
  scripts and tables were removed on 2026-12-25 (git history) together with the revision
  preparation of 2026-12-17, superseded by the recomputation above.
