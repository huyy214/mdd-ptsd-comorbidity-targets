# 12_docking

AutoDock Vina docking of the 8 compounds against SLC12A5. Corresponding paper parts: Methods 2.10, Results 3.7, Fig 5E.

Run the numbered scripts in order from this folder (see the header of each script for its
inputs and outputs). The exact commands used for the verification run of 2026-12-08, the wall
times and the comparison with the paper numbers are documented in
`docs/reproducibility/12_docking.md`.

Inputs are read from the locations configured in `config/config.json` (and
`config/extra/12_docking.json`); outputs go to `results/12_docking` and to the scratch folder.
Committed result tables: `data/12_docking`.
