# 10_string_network: STRING network and centrality

Paper: 3.5, Tables S10, S11, Fig 5A-D. Data of record: `data/10_string_network`.

Re-run on 2026-12-08: STRING v12.5 query of the 8 seed genes (at most 15 partners each,
combined score >= 0.700), induced network, Louvain communities and betweenness. Everything
matches the archived analysis: 89 nodes, 424 edges, mean degree 9.53, 7 communities with
sizes [26, 17, 16, 9, 9, 9, 3], CD40 and TRAF3 sharing a community, the B3GLCT community
being a disconnected 9-node component, and the betweenness order SLC12A5 (0.1531) >
TMEM106B (0.0799) > BAG5 > CD40 > CNTF > LRFN5 > TRAF3 > B3GLCT
(`results/10_string_network/comparison_with_reference.tsv`).
