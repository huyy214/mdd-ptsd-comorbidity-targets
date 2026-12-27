# 08_eqtl_mr

Mendelian randomization of brain gene expression on MDD and PTSD, **recomputed per gene × brain region
(2026-12-18)**. This recomputation is the data of record for the revised manuscript; it replaces the
first-pass pipeline that was committed earlier (see git history) and the revision preparation of
2026-12-17 (removed with the same commit). The superseded tables needed by the comparison of script 04
are kept under `data/08_eqtl_mr/previous_2026-12-17/`.

Unit of analysis: **one gene in one brain region** — the 23 units from the eQTL colocalization of step 07
(PP.H4 > 0.7, 10 protein-coding genes after removing the non-protein-coding transcript AC110781.3). Each
unit is preprocessed on the eQTL data of its own brain region and analysed for both disorders:
46 planned tests, of which **24 can be run** (11 units have no instrument left after preprocessing).

Paper parts: Methods 2.6; Results 3.4 (Table 2 instrument selection, Table 3 MR estimates); S10 Table
(instrument quality and screening), S25 Table (GWAS Catalog associations of the instruments); Fig 4C.
Per-analysis statistical power reporting (the former S11 Table / mr_power.tsv) was dropped from the data of
record on 2026-12-26 by author decision and is no longer part of the pipeline outputs. The purpose of the redo was transparency and a check of the earlier pipeline:
every variant of every unit has a recorded fate, and the main estimates were recomputed a second time
without TwoSampleMR.

## How to run

```
python 01_preprocess.py          # steps 1-7 below, one audit file per unit in results/08_eqtl_mr/units/
python 02_screen.py              # risk-factor screening, needs the GWAS Catalog REST API
Rscript 03_mr.R                  # TwoSampleMR 0.7.9
python 04_power_check_report.py  # optional audit: comparison with 2026-12-17 (its power output mr_power.tsv is no longer part of the data of record)
python 05_workbook.py out.xlsx   # one sheet per question
```

All scripts take their paths from `config/config.json` and `config/extra/08_eqtl_mr.json` through
`code/_common/repo_config` (see `docs/CONVENTIONS.md`); outputs go to `results/08_eqtl_mr/` (gitignored).
The curated result tables are committed under `data/08_eqtl_mr/`.

## Inputs

| Input | Source |
|---|---|
| Units | `results/07_eqtl_coloc/step2_eqtl_coloc_results.tsv` of the repository (`eqtl_coloc_results` in `config/extra/08_eqtl_mr.json`) |
| cis-eQTLs | GTEx v8 `Brain_<tissue>.v8.signif_variant_gene_pairs.txt.gz` (GRCh38); significant by GTEx's own threshold (`gtex_eqtl_dir` in `config/config.json`) |
| rs IDs | `variant_rsid_map.tsv` of step 07 (`variant_rsid_map` in `config/extra/08_eqtl_mr.json`, default `<scratch>/07_eqtl_coloc/variant_rsid_map.tsv`) |
| LD reference | 1000 Genomes phase 3, EUR, 503 samples, 8,550,156 SNPs (GRCh37), PLINK 1.9 (`ld_panel_prefix`, `plink` in the extra config) |
| GRCh38 to GRCh37 | UCSC chain `hg38ToHg19.over.chain.gz` through pyliftover 0.4.1 (`liftover_chain`) |
| Outcome GWAS | QC outputs of step 02: `MDD.qc.tsv.gz` (Howard 2019, without 23andMe) and `PTSD.qc.tsv.gz` (PGC Freeze 3, EUR), under `<scratch>/02_qc` |
| Phenotype associations | GWAS Catalog REST API v2 (`/gwas/rest/api/v2/associations?rs_id=`); 732 variants fetched 2026-12-17 and reused (`gwascat_old_dl`), 10 fetched 2026-12-18 |

## Preprocessing of each unit (Methods 2.6)

1. Significant cis-eQTLs of the gene in the brain region (GTEx's own threshold).
2. Drop variants without an rs ID, then palindromic variants (AT, TA, CG, GC).
3. Link each variant to the LD panel by rs ID; if the rs ID is absent or carries other alleles, by
   lifted-over position and alleles. Variants that cannot be linked cannot be evaluated for LD and take
   no part in the grouping.
4. LD grouping inside the unit: two variants at most 500 kb apart with r2 >= 0.1 belong to one group; the
   variant with the smallest eQTL P of a group is the representative. r2 from PLINK 1.9 `--r2 square`.
   When several variants share the smallest P (perfect LD, identical statistics) the one reported by
   PLINK `--clump` is taken, so that names agree with the earlier pipeline; `--clump` is also run for
   comparison and recorded.
5. Drop representatives missing from the MDD or the PTSD GWAS.
6. Drop representatives with F = beta^2 / se^2 below 10.
7. Effect-allele frequency in the panel; R2 = 2 f (1 - f) beta^2.

Risk-factor screening (script 02): LD proxies with r2 >= 0.8 within 500 kb (PLINK `--r2 --ld-snps`); all
Catalog associations of the candidate and of its proxies; exclusion when a genome-wide significant
association (P < 5e-8) concerns a risk factor (smoking; alcohol and cannabis; body mass index and body
shape; sleep and insomnia; educational attainment).

## Analysis (script 03)

Wald ratio for 1 instrument, IVW with multiplicative random effects for 2 or more; Benjamini–Hochberg
over all 24 tests. Steiger test with the variance actually explained (exposure: sqrt(R2); outcome:
`get_r_from_lor` with cases / controls 118,811 / 381,379 for MDD and 137,136 / 1,085,746 for PTSD and the
lifetime prevalences 14.6 % and 6.1 %). Cochran Q and leave-one-out from 2 instruments; weighted median,
weighted mode, MR-Egger and its intercept from 3 instruments. No MR-PRESSO.
OR80 = exp[(z 0.975 + z 0.80) / sqrt(N P (1 - P) sum R2)].

## Results

| Step | All 23 units |
|---|---|
| Significant cis-eQTL pairs | 2,094 |
| Without rs ID / palindromic | 0 / 306 |
| Linked to the LD panel (rs ID / position) | 1,620 (1,606 / 14) |
| Not in the LD panel (indels / SNPs) | 168 (148 / 20) |
| LD groups = representatives | 41 |
| Missing from the PTSD GWAS | 3 (rs6122520, rs8006120, rs504921) |
| F below 10 | 0 (F 15.1 to 120.5) |
| Excluded by a risk factor | 16 records (13 SNPs) |
| Instruments | 22 records (21 SNPs) in 12 units |

24 tests. Both disorders with BH-adjusted P < 0.05 in at least one unit: **LRFN5, CD40, CNTF, B3GLCT**
(the files use the GTEx symbol B3GALTL). Steiger: 24 of 24 in the expected direction, 20 with P < 0.05.
OR80 1.014 to 1.182.

## Agreement with the pipeline of 2026-12-17, and the three differences

* 22 of the 24 tests have the same instruments and the same OR and P.
* **LRFN5 cerebellum.** In the earlier pipeline the representative set was taken from PLINK `--clump`,
  which kept rs7157532 although its r2 with rs61990289 is 0.104 (189 kb apart), so by the stated rule it
  belongs to the group of rs61990289. Under the rule the group of rs7157532 is led by rs7142150 instead.
  MDD: OR 1.046, P 8.1e-10 becomes OR 1.043 (1.026 to 1.061), P 1.1e-06; PTSD: OR 1.027, P 7.2e-06 becomes
  OR 1.026 (1.014 to 1.038), P 2.6e-05. Both remain significant after correction (6.6e-06 and 8.9e-05).
  The BH-adjusted P of B3GLCT (MDD) and CNTF (MDD) move accordingly (3.0e-07 to 4.0e-07; 7.5e-05 to
  8.8e-05).
* **Variants absent from the LD panel** (168 records) were dropped silently before; they are now counted.
  The 14 SNPs whose rs ID differs from the panel were recovered by position; none became a representative.
* **PTSD sample size** in the Steiger test and the power calculation: 1,222,882 (as in the Methods)
  instead of 1,235,102 (largest per-variant NTOT of the file).

The Wald and IVW estimates were recomputed from the harmonised SNP table without TwoSampleMR: 24 of 24
agree to 6 significant digits (`check_main.tsv`).

## Files

`results/08_eqtl_mr/` (gitignored) holds the run outputs; the curated tables are committed under
`data/08_eqtl_mr/`:

`preprocess_summary.tsv` (one row per unit), `units/<unit>.snps.tsv` (fate of every variant),
`candidates.tsv`, `screening.tsv`, `instruments_final.tsv`, `mr_results.tsv`, `mr_harmonised.tsv`,
`comparison_with_previous.tsv`, `check_main.tsv`, `unit_report.tsv`,
`gwascat_associations.tsv`, `proxies.tsv`, `ld/` (PLINK matrices and `--clump` output),
`previous_2026-12-17/` (superseded tables read by script 04; see `data/08_eqtl_mr/README.md`).
