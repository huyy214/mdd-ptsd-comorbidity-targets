# 10_string_network: STRING network, Louvain communities, betweenness ranking

Paper: Methods 2.7, Results 3.5, Table S10, Fig 5A to 5D (input of Table S11 and Fig S3 to S9).

## Purpose

The 8 genes that are significant by eQTL-MR toward both MDD and PTSD ("seed targets") are
expanded with their first-shell interaction partners in STRING v12.5 (at most 15 partners per
seed, combined score >= 0.700). All nodes are resubmitted to STRING to obtain every edge among
them (induced subnetwork). The network is split into Louvain communities and the 8 targets are
ranked by betweenness.

## Scripts (run in this order)

| Script | Ported from | What it does | Output (results/10_string_network) |
|---|---|---|---|
| `01_string_query.py` | `C:\gpa_run\string_net_v2\step1_string_api.py` | STRING REST API: `interaction_partners` (limit 15, required_score 700) then `network` (required_score 700), species 9606 | `step1_partners.tsv`, `step2_induced.tsv`, `nodes.txt`, `string_version.tsv` |
| `02_network_analysis.R` | `analyze_v2.R` | graph from the edge list (undirected, weight = combined score), Louvain (`cluster_louvain`, weights = combined score, `set.seed(42)`), betweenness (`normalized = TRUE`), degree, empirical P of the targets against the 81 other nodes | `communities.tsv`, `rank_metrics_89.csv`, `target_rank.csv` |
| `03_build_s10.py` | `gen_s10_s11.py` (S10 part) | Table S10: 89 genes with community, degree and betweenness | `S10_new_89genes.tsv` |
| `04_compare_reference.py` | new (verification) | compares the re-run with the archived tables in `data/10_string_network` and prints the numbers of Results 3.5 | `comparison_with_reference.tsv` |

## Configuration

`config/config.json` as usual, plus `config/extra/10_string_network.json` (copy
`10_string_network.example.json`):

* `string.api_base`: `https://string-db.org/api/tsv`
* `string.proxy`: optional HTTP proxy, tried when the direct connection fails (`''` = none)
* `string.timeout`: request timeout in seconds
* `string.edge_list`: `''` analyses the edge list downloaded by script 01; any other value is
  an existing edge table, for example `<repo>/data/10_string_network/step2_induced.tsv` to
  analyse the archived network of the paper without a web query.

The 8 seed genes, the parameters (15 partners, score 700) and the random seed are constants of
the scripts, as in the originals. Python needs only the standard library.

## Run

```
cd code/10_string_network
python 01_string_query.py          # network query, about 5 s
Rscript 02_network_analysis.R      # Louvain + betweenness, about 1 s
python 03_build_s10.py             # Table S10
python 04_compare_reference.py     # verification against data/10_string_network (exit 1 on mismatch)
```

## Key numbers (re-run of 2026-12-08, all reproduced)

| Number | Paper | Re-run |
|---|---|---|
| STRING version | v12.5 | 12.5 |
| Nodes / edges | 89 / 424 | 89 / 424 |
| Mean degree | 9.5 | 9.528 |
| Louvain communities | 7 | 7 (sizes 26, 17, 16, 9, 9, 9, 3) |
| Seeds sharing a community | CD40 and TRAF3 only | CD40 and TRAF3 only (community 4) |
| B3GLCT community | disconnected, 9 nodes | 9 nodes, identical with the small component (main component 80 nodes) |
| Betweenness SLC12A5 | 0.153, rank 1 | 0.1531, rank 1 (1.92 times TMEM106B, 0.0799) |
| Betweenness B3GLCT | last of the 8 targets | rank 8 (0.0061) |
| Table S10 | 89 rows | 89 rows identical |

Every output file of scripts 01 to 03 was byte-identical to the archived file of 2026-11-30.

## Notes

* igraph: the archived result was produced with the installed igraph 2.3.3 (installed
  2026-08-20, the only igraph on the machine); Methods 2.7 cites v2.1. With igraph 2.3.3 and
  seed 42 the partition and all betweenness values are reproduced exactly. Other random seeds
  (1 to 200) give the same 7 communities in 188 trials; the other 12 trials end in 6
  communities (8 trials: 26/26/16/9/9/3, modularity 0.6234; 3 trials: 24/17/17/13/9/9,
  modularity 0.6253, slightly above the 0.6246 of the reported partition; 1 trial:
  24/21/17/9/9/9, modularity 0.6235). The reported partition is the most frequent solution.
* The Table S10 footnote is right that the communities are weighted by the combined score:
  unweighted Louvain gives 6 communities.
* Betweenness is normalized with the size of the whole graph (89 nodes), so nodes of the
  disconnected 9-node community get small but non-zero values (B3GLCT 0.0061).
* SLC12A5 has the highest betweenness among the 8 targets; TNF, BDNF and HSPA4 have higher
  values in the network (0.276, 0.219, 0.183).
* Community numbering follows `communities.tsv` of the archived run (1 = TMEM106B, 2 = CNTF,
  3 = BAG5, 4 = CD40/TRAF3, 5 = SLC12A5, 6 = B3GLCT, 7 = LRFN5); Table S10, Table S11 and the
  figures use these numbers.
