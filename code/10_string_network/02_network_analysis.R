# =====================================================================
# 10_string_network / 02: Louvain communities and betweenness ranking
#
# Ported from C:\gpa_run\string_net_v2\analyze_v2.R (2026-11-30), which produced
# communities.tsv, rank_metrics_89.csv and target_rank.csv of the paper
# (Results 3.5, Table S10, Fig 5B to 5D).
# Changes to the original: input and output folders come from the repository
# configuration and the igraph version is printed. Graph construction, seed,
# Louvain settings, betweenness, degree and the empirical P values are unchanged.
#
# Input : OUT/step2_induced.tsv (from 01_string_query.py, or an archived copy
#         named by "edge_list" in config/extra/10_string_network.json)
# Output: OUT/communities.tsv   node, community (Louvain, seed 42, weighted by combined score)
#         OUT/rank_metrics_89.csv   node, bt, deg, is_target, bt_p, bt_q
#         OUT/target_rank.csv   the 8 seed targets ordered by betweenness
# =====================================================================
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

suppressMessages({library(igraph); library(data.table)})
cat("R", R.version.string, "| igraph", as.character(packageVersion("igraph")),
    "| data.table", as.character(packageVersion("data.table")), "\n")

t8 <- c("CD40","SLC12A5","TRAF3","LRFN5","TMEM106B","BAG5","B3GLCT","CNTF")
edge_file <- P("string.edge_list")
if (is.na(edge_file) || edge_file == "") edge_file <- file.path(OUT, "step2_induced.tsv")
cat("Edge list:", edge_file, "\n")
ie <- fread(edge_file)

edges <- unique(ie[, .(from = preferredName_A, to = preferredName_B, w = score)])
g <- graph_from_data_frame(edges, directed = FALSE)
g <- simplify(g, edge.attr.comb = list(w = "mean"))
cat("Graph:", vcount(g), "nodes,", ecount(g), "edges\n")

set.seed(42)
mem <- membership(cluster_louvain(g, weights = E(g)$w))
comm_dt <- data.table(node = names(mem), community = as.integer(mem))

bt <- betweenness(g, normalized = TRUE)
deg <- degree(g)
bt_v <- as.numeric(bt); names(bt_v) = names(bt)
deg_v <- as.integer(deg); names(deg_v) = names(deg)

res <- data.table(node = names(bt_v), bt = bt_v)
res[, deg := deg_v[node]]
res[, is_target := node %in% t8]

bg <- res[is_target == FALSE]
emp <- function(v, ref) mean(ref >= v)
res[, bt_p := ifelse(is_target, sapply(bt, emp, ref = bg$bt), NA)]
res[is_target == TRUE, bt_q := pmin(1, bt_p * 8)]

tt <- res[is_target == TRUE][order(-bt)]
tt[, bt_rank := seq_len(.N)]
cat("\n=== 8 targets ranked by betweenness ===\n")
print(tt[, .(node, bt = round(bt, 4), bt_p = round(bt_p, 3), bt_q = round(bt_q, 3), deg, bt_rank)])

fwrite(comm_dt, file.path(OUT, "communities.tsv"))
fwrite(res, file.path(OUT, "rank_metrics_89.csv"))
fwrite(tt, file.path(OUT, "target_rank.csv"))
cat("\nBackground (81 neighbours): bt median =", round(median(bg$bt), 4),
    "| max =", round(max(bg$bt), 4), "\n")
cat("Saved: communities.tsv, rank_metrics_89.csv, target_rank.csv\n")
