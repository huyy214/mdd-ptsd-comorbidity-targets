# data/08_eqtl_mr

Curated result tables of the eQTL-MR step, produced by `code/08_eqtl_mr` (recomputation of 2026-12-18,
the data of record for the revised manuscript). The per-analysis power table (former `mr_power.tsv`, S11)
was removed on 2026-12-26: power reporting was dropped from the manuscript, so it is no longer part of
the data of record. The first-pass tables that were committed before
2026-12-25 have been removed (git history); the two tables needed by the comparison of script 04 are
kept in `previous_2026-12-17/` and are superseded.

| File | Content | Paper |
|---|---|---|
| `instruments_final.tsv` | 22 instrument records (21 SNPs) in 12 units that enter the MR, one row per unit × outcome; eQTL P/beta/SE/F, EUR eaf, R2, decision | S10 Table |
| `screening.tsv` | One row per LD-group representative with its risk-factor hits and the kept / excluded decision | S10 Table |
| `mr_results.tsv` | Wald ratio / IVW estimates with CI, Q, leave-one-out, weighted median, weighted mode, MR-Egger and its intercept, Steiger, BH-adjusted P: 24 tests | Table 3 |
| `mr_harmonised.tsv` | Harmonised SNP-level table behind `mr_results.tsv` | Table 3 |
| `preprocess_summary.tsv` | One row per unit: counts of every preprocessing step (Methods 2.6) | Methods 2.6 |
| `candidates.tsv` | Representative variants that passed preprocessing, with outcome GWAS values | Methods 2.6 |
| `gwascat_associations.tsv` | GWAS Catalog associations of the instruments and their r2 >= 0.8 proxies | S25 Table |
| `proxies.tsv` | LD proxies (r2 >= 0.8, 500 kb, 1000 Genomes EUR) used for the screening and S25 | S25 Table |
| `check_main.tsv` | Independent recomputation of the main estimates without TwoSampleMR (24 of 24 agree to 6 digits) | Results 3.4 |
| `comparison_with_previous.tsv` | Old (2026-12-17) vs new instruments, OR, P, BH P per test (audit of the 2026-12-18 redo) | Results 3.4 |
| `unit_report.tsv` | Per-unit summary of instruments and MR estimates | Table 2 |
| `units/<unit>.snps.tsv` | Fate of every significant cis-eQTL variant of the unit (23 files) | Methods 2.6 |
| `ld/` | PLINK r2 matrices, snplists and `--clump` output per unit, plus the candidate frequency file | Methods 2.6 |
| `previous_2026-12-17/` | Superseded tables of the revision preparation (`eqtl_mr_main_riskfactor*.tsv`, `previous_mr_power.tsv`); read only by script 04 for the comparison | — |

Column meanings follow `code/08_eqtl_mr/README.md`; gene symbols are GTEx v8 symbols (B3GALTL is the
former symbol of B3GLCT). In `mr_harmonised.tsv` the `id.exposure` / `id.outcome` columns are the
per-run random identifiers of TwoSampleMR and carry no data: they differ between runs, every other
column is reproducible.
