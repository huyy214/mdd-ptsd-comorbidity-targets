# fig5fk

Fig 5 panels F to K: the two molecular dynamics systems (Methods 2.11, Results 3.8).

| Script | Panel | Input |
|---|---|---|
| `01_fig5_F_plots.R` | F (RMSD) and G (relocation timeline), delta-cadinene | `frames.tsv`, `phases.tsv` of the delta-cadinene system (config key `fig5fk.data_dir`) |
| `02_fig5_I_plots.R` | I (RMSD) and J (relocation timeline), (+)-limonene | the same tables of the limonene system (`fig5fk.data_lim_dir`) |
| `03_F3_render.py` | H and K, PyMOL binding-site renders at 50 ns | `final_prot.pdb`, `final_lig.pdb`, `t0_lig.pdb` from the analysis folder (env `F3_DAT`); run with the PyMOL interpreter |
| `04_F3_crop.py` | crop the renders to the board slots (56.3 x 24 mm, 600 dpi) | the render folder (env `F3_RENDER_DIR`) |

Run the R scripts from this folder:

```
cd code/figures/fig5fk
Rscript 01_fig5_F_plots.R
Rscript 02_fig5_I_plots.R
```

Outputs go to `results/fig5fk`. The analysis tables come from step `13_md`.
