# data/10_string_network: network tables of Results 3.5

Reference tables of the STRING network (89 genes). Every file is the output of the re-run of
2026-12-08 (code/10_string_network) and is byte-identical to the archived original of
2026-11-30 (`C:\gpa_run\string_net_v2`).

STRING v12.5, Homo sapiens; 8 seed targets with at most 15 first-shell partners each, combined
score >= 0.700; edges among all 89 nodes from a second query with the same score threshold.
STRING data are available under CC BY 4.0.

| File | Content | Used for |
|---|---|---|
| `step1_partners.tsv` | 88 seed-to-partner edges returned by `interaction_partners` (STRING columns) | intermediate; node set of the network |
| `step2_induced.tsv` | the network: 424 edges among 89 nodes, combined score and evidence-channel scores | Fig 5A to 5D; input of Table S10 and Table S11 |
| `nodes.txt` | the 89 node names | intermediate |
| `string_version.tsv` | STRING version reported by the API on the day of the re-run (12.5) | provenance |
| `communities.tsv` | Louvain community of every node (igraph 2.3.3, weighted by combined score, seed 42) | Fig 5B, 5C; column "community" of Table S10; communities of Table S11 |
| `rank_metrics_89.csv` | betweenness (normalized), degree, empirical P (targets against the 81 other nodes) | Fig 5D; Table S10 |
| `target_rank.csv` | the 8 targets ordered by betweenness, with rank | Fig 5D; Results 3.5 (SLC12A5 0.1531, TMEM106B 0.0799, B3GLCT last) |
| `S10_new_89genes.tsv` | Table S10: gene, community, degree, betweenness (4 decimals, `<0.0001` below 0.0001) | Supplementary Table S10 (Chinese column titles in the paper) |

Community numbers: 1 TMEM106B (9 genes), 2 CNTF (16), 3 BAG5 (17), 4 CD40 and TRAF3 (26),
5 SLC12A5 (9), 6 B3GLCT (9, the disconnected component), 7 LRFN5 (3).

The archived network lets `code/10_string_network/02_network_analysis.R` be run without the
STRING API (`string.edge_list` in `config/extra/10_string_network.json`).

Note: node symbols follow HGNC current names (B3GLCT; GTEx v8 uses the former symbol B3GALTL).
