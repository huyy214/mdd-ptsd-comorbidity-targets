# 08_eqtl_mr: eQTL Mendelian randomization

Paper: 3.4, Table S9, Fig 4C. Data of record: `data/08_eqtl_mr`.

Re-run on 2026-12-08 from `code/08_eqtl_mr` (01 -> 06, TwoSampleMR 0.7.9, local clumping with
plink and the 1000 Genomes EUR panel). The full 48-row result table: every IVW estimate,
every MR-Egger value, every Steiger value and the whole exposure table are **identical**
to the archived run. Eight `WM_p` cells (LRFN5 and DRD2, cerebellar regions) differ in the
3rd digit (largest relative change 0.61 on a P of 7e-5); the weighted-median standard
error in TwoSampleMR carries a stochastic element, all significance calls are unchanged,
and none of the affected values is the primary (IVW) analysis. The BH-adjusted P column
of Table S9 (`s9_bh.json`) is **identical**. `data/08_eqtl_mr` commits the archived run
(that is what the paper prints); the re-run table is in `results/08_eqtl_mr/`.
