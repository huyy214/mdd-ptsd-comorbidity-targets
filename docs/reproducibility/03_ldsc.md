# 03_ldsc: LDSC genetic correlation

Paper: 3.1, Table S2, Fig 2. Data of record: `data/03_ldsc`.

Re-run on 2026-12-08: munge of the four traits (Python 2.7 ldsc, w_hm3.no_hla, ASCII scratch
folder, 104 s total) and the six bivariate LDSC runs with the options of the original
`run_rg_all.bat`. Every estimate matches the paper: MDDxPTSD rg = 0.8474 (SE 0.0196,
Z = 43.29, P < 1e-300), h2_obs MDD 0.0618 / PTSD 0.0201; MDDxAMD -0.0354 (P = 0.0531),
PTSDxAMD -0.0228 (P = 0.206), AMDxCATARACT 0.0159 (P = 0.534), MDDxCATARACT 0.1001
(P = 0.0017), PTSDxCATARACT 0.1714 (P = 5.33e-7). BH q values of the six pairs and the
intercepts are in `results/03_ldsc/ldsc_bh_q.tsv` and `Table_S2A/B_*_rerun.tsv`.
