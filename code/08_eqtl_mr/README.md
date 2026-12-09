# 08_eqtl_mr

Two-sample Mendelian randomization of the 10 genes. Corresponding paper parts: Methods 2.6, Results 3.4, Table S9, Fig 4C.

Run the numbered scripts in order from this folder (see the header of each script for its
inputs and outputs). The exact commands used for the verification run of 2026-12-08, the wall
times and the comparison with the paper numbers are documented in
`docs/reproducibility/08_eqtl_mr.md`.

Inputs are read from the locations configured in `config/config.json` (and
`config/extra/08_eqtl_mr.json`); outputs go to `results/08_eqtl_mr` and to the scratch folder.
Committed result tables: `data/08_eqtl_mr`.

`07_instrument_f_stats.py` (added 2026-12-09, reviewer response): per-instrument and
per-pair F statistics of the MR instruments (S9 Table mean-F column). Python 3, same
environment as the other scripts of this step.
