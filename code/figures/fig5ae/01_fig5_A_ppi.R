# ---- repository config loader -------------------------------------
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")
INDIR <- file.path(REPO, "data", "figures", "fig5ae")
# -------------------------------------------------------------------
# =====================================================================
#  Fig5-A  PPI induced-subnetwork (onion layout, style adapted from the
#          previous project: PPI_combined.R / 成分评估20260926)
#  Data: C:/gpa_run/string_net/step2_induced.tsv (424 edges, 89 nodes)
#  Core = 8 final targets; outer ring by angle of strongest core link.
#  Output: 92 x 88 mm, svglite SVG (Arial, real text) + PNG preview
#  NOTE: keep comments in English (Rscript reads .R as GBK on this machine)
# =====================================================================
suppressPackageStartupMessages({
  library(igraph); library(ggplot2); library(ggraph); library(tidygraph); library(svglite)
})
windowsFonts(Arial = windowsFont("Arial"))

NET <- INDIR
core_targets <- c("CD40","SLC12A5","TRAF3","LRFN5",
                  "TMEM106B","BAG5","B3GLCT","CNTF")
CORE_R <- 15; R_OUT <- 28
EDGE_ALPHA <- 0.10
pal <- c("#0098B6","#F8D05B","#F08072","#F8B6B9","#98A880","#D090C5","#8FB8D6")   # user palette
pt <- function(x) x * 0.3528

edges <- read.delim(file.path(NET, "step2_induced.tsv"), check.names = FALSE)
edges <- edges[, c("preferredName_A","preferredName_B","score")]
names(edges) <- c("node1","node2","combined_score")
g <- graph_from_data_frame(edges, directed = FALSE)
g <- simplify(g, edge.attr.comb = list(combined_score = "mean"))
set.seed(42)
mem <- membership(cluster_louvain(g, weights = E(g)$combined_score))
V(g)$degree <- degree(g)
V(g)$core   <- V(g)$name %in% core_targets
V(g)$comm   <- as.integer(mem)
comm_ids <- sort(unique(V(g)$comm))
pal_named <- setNames(pal[seq_along(comm_ids)], as.character(comm_ids))
dmax <- max(V(g)$degree)
brks <- if (dmax >= 60) c(10, 25, 40) else c(5, 15, 25)
cat("nodes:", vcount(g), "| edges:", ecount(g),
    "| communities:", length(comm_ids), "| sizes:", paste(sort(table(V(g)$comm), decreasing = TRUE), collapse = ","), "\n")

# ---- onion layout: core (FR) centred, outer ring by angle of strongest core link ----
core_names <- V(g)$name[V(g)$core]
set.seed(42)
g_core <- induced_subgraph(g, core_names)
lay_core <- layout_with_fr(g_core, weights = E(g_core)$combined_score)
lay_core <- sweep(lay_core, 2, colMeans(lay_core))
lay_core <- lay_core / max(sqrt(rowSums(lay_core^2))) * CORE_R

lay <- matrix(NA_real_, vcount(g), 2, dimnames = list(V(g)$name, c("x","y")))
lay[core_names, ] <- lay_core
outer  <- V(g)$name[!V(g)$core]
d_core <- distances(g, v = V(g)[core_names], weights = NA)
ang_core <- setNames(atan2(lay_core[, 2], lay_core[, 1]), core_names)
strongest <- vapply(outer, function(v) {
  nb <- intersect(igraph::neighbors(g, v)$name, core_names)
  if (length(nb) == 0) return(core_names[which.min(d_core[, v])])
  w  <- sapply(nb, function(c) E(g)[v %--% c]$combined_score)
  nb[which.max(w)]
}, FUN.VALUE = character(1), USE.NAMES = TRUE)
outer <- outer[order(ang_core[strongest[outer]])]
theta <- seq(0, 2 * pi, length.out = length(outer) + 1)[-(length(outer) + 1)]
lay[outer, 1] <- R_OUT * cos(theta)
lay[outer, 2] <- R_OUT * sin(theta)

g_tbl <- g %>% as_tbl_graph() %>% activate(nodes) %>% arrange(core)
lay   <- lay[g_tbl %>% activate(nodes) %>% pull(name), , drop = FALSE]

p <- ggraph(g_tbl, layout = lay) +
  geom_edge_link(aes(width = combined_score), colour = "grey55",
                 alpha = EDGE_ALPHA, show.legend = FALSE) +
  scale_edge_width(range = c(0.05, 0.4)) +
  geom_node_point(aes(size = degree, fill = factor(comm)),
                  shape = 21, colour = "white", stroke = 0.5) +
  scale_fill_manual(values = pal_named, name = "Community",
                    guide = guide_legend(override.aes =
                             list(shape = 21, colour = "white", stroke = 0.5))) +
  scale_size_continuous(range = c(1.5, 7), name = "Degree",
                        breaks = brks,
                        guide = guide_legend(override.aes =
                             list(fill = "grey40", colour = "white"))) +
  geom_node_point(data = function(d) d[d$core, ],
                  aes(x, y, size = degree), fill = NA,
                  colour = "#7A0C1B", shape = 21, stroke = 1.0,
                  show.legend = FALSE) +
  geom_node_label(aes(label = name, filter = core), repel = TRUE, fill = "white",
                 fontface = "bold", size = pt(8), family = "Arial",
                 colour = "grey10", segment.colour = "grey60",
                 point.padding = 0.8, box.padding = 1.2,
                 force = 5, force_pull = 0.4,
                 max.overlaps = 40, seed = 20261126, segment.size = 0.2) +
  coord_fixed(ratio = 1) +
  theme_void() +
  theme(text = element_text(family = "Arial", size = 8),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(2, 3, 2, 5, "mm"),
        legend.position = "bottom",
        # two legends stacked (Degree row above Community row): side by side they
        # overflow the 92 mm panel and communities 5-6 were clipped at the right edge
        legend.box = "vertical",
        legend.box.margin = margin(1, 0, 0, 0, "mm"),
        legend.box.spacing = unit(0, "mm"),
        legend.margin = margin(0, 0, 0, 0, "mm"),
        legend.spacing.x = unit(2, "mm"),
        legend.text = element_text(family = "Arial", size = 10),
        legend.title = element_text(family = "Arial", size = 8),
        legend.key.size = unit(2.6, "mm"),
        legend.key.spacing.x = unit(1.2, "mm"))

svglite(file.path(OUT, "Fig5_A_ppi.svg"), width = 92 / 25.4, height = 84 / 25.4, bg = "white")
print(p); dev.off()
png(file.path(OUT, "Fig5_A_ppi.png"), width = 92, height = 84, units = "mm", res = 600,
    family = "Arial", type = "windows", bg = "white")
print(p); dev.off()
cat("done\n")
