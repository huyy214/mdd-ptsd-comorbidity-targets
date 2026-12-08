# data/09_enrichment: Enrichr tables of Results 3.3 and Table S11

Reference tables of the two Enrichr analyses. Every file is the output of the re-run of
2026-12-08 (code/09_enrichment) and is byte-identical to its archived original:
`enrichr_10_all.tsv` to `C:\gpa_run\enrichr_10_all.tsv` (2026-11-25, also archived in the
project as `enrichment_10targets`), the `enrichr10_calibrated_*` tables to
`gwas/gene_attribution/enrichment_enrichr` (2026-11-16), the community tables to
`C:\gpa_run\string_net_v2\enrichr_7comm_all.tsv` (2026-11-30).

## The 10 protein-coding target genes (Results 3.3, Fig 4D, 4E)

| File | Content | Used for |
|---|---|---|
| `enrichr_10_all.tsv` | all terms returned by Enrichr for GO BP, MF, CC (2023 libraries) and KEGG (2021 Human): ontology, term, number and names of overlapping genes, P, adjusted P, size of the query (344 rows) | Fig 4D (8 terms per ontology with the lowest adjusted P) and 4E (10 KEGG terms); input of `Fig4_D_10.R` |
| `enrichr10_calibrated_GO_BP_table.tsv`, `.._GO_CC_table.tsv`, `.._GO_MF_table.tsv`, `.._KEGG_table.tsv` | top 10 terms per library of the run with the GO 2026 and KEGG 2026 libraries: P, adjusted P, odds ratio, combined score, overlap, genes | source of the adjusted P of the CD40 receptor complex quoted in Results 3.3 (3.3e-4, `GO_CC` table, row 1) |

The figure and the main text come from these two different library versions: the CD40 receptor
complex has adjusted P 2.2e-4 in `enrichr_10_all.tsv` and 3.3e-4 in the GO 2026 table.

## The 7 STRING communities (Table S11, Fig S3 to S9)

Libraries GO BP, CC, MF 2023 and KEGG 2021 Human; adjusted P = Benjamini-Hochberg over all
terms returned for the library.

| File | Content | Used for |
|---|---|---|
| `S11_new_7comm.tsv` | 28 rows: community (with number of genes), library, terms tested, significant terms, best term | Supplementary Table S11 (Chinese column titles in the paper) |
| `comm1_annotation_full.tsv` ... `comm7_annotation_full.tsv` | every term of the four libraries for one community: library, term, number and names of overlapping genes, P, adjusted P | Fig S3 (community 1) to Fig S9 (community 7); "full annotation tables" of the data file |
| `enrichr_7comm_all.tsv` | the same 2344 terms in one table with community number and size | source of the two file types above |

Community numbers follow `data/10_string_network/communities.tsv`: 1 TMEM106B (9 genes),
2 CNTF (16), 3 BAG5 (17), 4 CD40 and TRAF3 (26), 5 SLC12A5 (9), 6 B3GLCT (9), 7 LRFN5 (3).
