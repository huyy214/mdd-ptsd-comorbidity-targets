# 09_enrichment: Enrichr analysis of the 10 target genes and of the 7 STRING communities

Paper: Methods 2.5 and 2.7, Results 3.3, Fig 4D and 4E, Table S11, Fig S3 to S9.

## Purpose

Two Enrichr analyses of the paper are reproduced here:

1. The 10 protein-coding target genes (GO BP, CC, MF and KEGG): data of Fig 4D and 4E and
   the terms summarised in Results 3.3.
2. The 7 Louvain communities of the STRING network (GO BP, CC, MF and KEGG): Table S11 and
   the annotation tables of Fig S3 to S9.

The community analysis needs the communities of `10_string_network` (scripts 01 and 02 there,
or the archived `data/10_string_network/communities.tsv`); the gene lists of the 7 communities
are constants of script 03, taken from the original script.

## Scripts (run in this order)

| Script | Ported from | What it does | Output (results/09_enrichment) |
|---|---|---|---|
| `_enrichr_api.py` | new helper (transport only) | Enrichr `addList` and `enrich` requests | - |
| `01_enrichr_10genes.py` | reconstructed from `C:\gpa_run\_enrichr_check.py` and the archived `enrichr_10_all.tsv` | 10 genes, libraries GO 2023 and KEGG 2021 Human; all returned terms with the Enrichr adjusted P | `enrichr_10_all.tsv` (Fig 4D/4E), `enrichr_10_raw.json` |
| `02_enrichr_10genes_go2026_kegg2026.py` | `_enrichr10_submit.py`, `_enrichr10_fetch.py`, `_enrichr10_build.py` | the same 10 genes with the GO 2026 and KEGG 2026 libraries; top 10 terms per library. This run of 2026-11-16 is the source of the adjusted P quoted in Results 3.3 | `enrichr10_calibrated_{GO_BP,GO_CC,GO_MF,KEGG}_table.tsv`, `enrichr10_calibrated_raw.json` |
| `03_enrichr_communities.py` | `string_net_v2\enrichr_submit.py`, `fetch_all_enrichr.py` | 7 community gene lists, 4 libraries; Benjamini-Hochberg P recomputed over the returned terms of each library | `enrichr_7comm_all.tsv`, `enrichr_7comm_raw.json`, `enrichr_7comm_ids.json` |
| `04_build_comm_annotation.py` | `string_net_v2\gen_comm_annotations.py` | one annotation table per community (all terms) | `comm1..7_annotation_full.tsv` (Fig S3 to S9) |
| `05_build_s11.py` | `string_net_v2\gen_s10_s11.py` (S11 part) | Table S11: terms tested, significant terms and best term per community and library | `S11_new_7comm.tsv` |
| `06_compare_reference.py` | new (verification) | compares the re-run with `data/09_enrichment` term by term and prints the numbers of Results 3.3 and Table S11 | `comparison_with_reference.tsv` |

## Configuration

`config/config.json` as usual, plus `config/extra/09_enrichment.json` (copy
`09_enrichment.example.json`): `enrichr.base_url` (`https://maayanlab.cloud/Enrichr`),
`enrichr.proxy` (optional proxy for the fallback, `''` = none) and `enrichr.timeout`.
Python needs only the standard library.

## Run

```
cd code/09_enrichment
python 01_enrichr_10genes.py                   # 10 genes, GO 2023 / KEGG 2021, about 8 s
python 02_enrichr_10genes_go2026_kegg2026.py   # 10 genes, GO 2026 / KEGG 2026, about 12 s
python 03_enrichr_communities.py               # 7 communities x 4 libraries, about 1 min
python 04_build_comm_annotation.py             # Fig S3 to S9 tables
python 05_build_s11.py                         # Table S11
python 06_compare_reference.py                 # verification against data/09_enrichment
```

## Key numbers (re-run of 2026-12-08)

| Number | Paper | Re-run |
|---|---|---|
| Terms returned, 10 genes (BP / MF / CC / KEGG) | - | 248 / 31 / 22 / 43, identical with the archived file (344 rows) |
| Significant terms, 10 genes (adjP < 0.05) | - | 109 / 13 / 9 / 2, identical |
| KEGG, CD40 + TRAF3: NF-kB and Toll-like receptor signalling | significant | adjP 0.0252 each (0.0302 with KEGG 2026) |
| CD40 receptor complex, most significant GO CC term | 3.3e-4 | 2.2e-4 in the data of Fig 4D (GO CC 2023); 3.3e-4 in the GO CC 2026 run (script 02) |
| Potassium:chloride symporter activity (SLC12A5) | significant | adjP 0.0174 |
| Chloride transmembrane transport (SLC12A5) | named in the text | adjP 0.0508 (GO BP 2023) and 0.0521 (GO BP 2026): not significant |
| Table S11: 28 rows (tested / significant / best term) | - | identical |
| Annotation tables of Fig S3 to S9 | - | 2344 terms, identical |

Every table of scripts 01 to 05 was byte-identical to its archived original; the Enrichr
libraries did not change between the original runs (2026-11-16 and 2026-11-25/30) and this
re-run.

## Notes for the authors

* Two library versions are behind Results 3.3. Fig 4D/4E were drawn from the run with
  GO 2023 and KEGG 2021 Human (script 01). The adjusted P of the CD40 receptor complex quoted
  in the main text (3.3e-4) comes from the earlier run with GO 2026 and KEGG 2026 (script 02),
  where this term has 3.33e-4. With the libraries of the figure the value is 2.2e-4. Methods
  2.5 names no library version.
* "Chloride transmembrane transport" (GO:1902476), named in Results 3.3 for SLC12A5, has an
  adjusted P just above 0.05 in both library versions. The significant chloride terms of SLC12A5
  are "chloride ion homeostasis" (BP, 0.035), "potassium:chloride symporter activity" and
  "chloride:monoatomic cation symporter activity" (MF, 0.017).
* In the figure data, "neuron projection" (CC) contains CNTF, SLC12A5 and DRD2; TMEM106B is in
  "neuron projection morphogenesis" (BP) and LRFN5 in none of the neuron-projection terms.
  TMEM106B has no significant "synaptic transmission" term.
* The adjusted P values of the two analyses are not computed the same way: script 01 takes the
  adjusted P returned by Enrichr (for the 10 genes equal to a BH correction over the returned
  terms); script 03 recomputes BH over the returned terms of each library, as the original
  `fetch_all_enrichr.py` did. This value differs from the Enrichr column for 808 of the 2344
  community terms.
* The earlier three-pool enrichment (`run_enrich_3pools.R`, `run_go_full.R`,
  `run_kegg_full.R`, `run_kegg_manual.R`: clusterProfiler with org.Hs.eg.db and a manual KEGG
  test on the 736, 288 and 10 gene sets) belongs to earlier versions of Fig 4D and is not part
  of the paper's final numbers; it is not ported.
