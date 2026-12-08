# ---- repository config loader -------------------------------------
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")
INDIR <- file.path(REPO, "data", "figures", "fig5ae")
# -------------------------------------------------------------------
# =====================================================================
#  Fig5-B  Target prioritisation — THREE separate SVGs (one per row)
#    B1: genes per community        (community colours)   80 x 28 mm
#    B2: targets per community      (community colours)   80 x 28 mm
#    B3: betweenness of 9 targets   (9 gene colours)      80 x 28 mm
#  Each SVG is inserted into the board individually (no cowplot stitching).
#  9-gene palette = 6 community colours + 3 lightened variants (teal/coral/
#  purple lightened 45%; yellow and pink are already too light to lighten)
#  for the second target of the three two-target communities.
#  NOTE: keep comments in English (Rscript reads .R as GBK on this machine)
# =====================================================================
suppressPackageStartupMessages({
  library(igraph); library(ggplot2); library(data.table); library(svglite); library(grid)
})
windowsFonts(Arial = windowsFont("Arial"))

NET <- INDIR
t8 <- c("CD40","SLC12A5","TRAF3","LRFN5","TMEM106B","BAG5","B3GLCT","CNTF")
comm_pal <- c("1" = "#0098B6", "2" = "#F8D05B", "3" = "#F08072",
              "4" = "#F8B6B9", "5" = "#98A880", "6" = "#D090C5", "7" = "#8FB8D6")

lighten <- function(hex, amt = 0.45) {
  m <- col2rgb(hex)
  rgb(m[1, ] + (255 - m[1, ]) * amt,
      m[2, ] + (255 - m[2, ]) * amt,
      m[3, ] + (255 - m[3, ]) * amt, maxColorValue = 255)
}
# second target of each two-target community gets a lightened variant
gene_col <- c(
  TMEM106B = "#0098B6",            # community 1 (teal)
  CNTF     = "#F8D05B",            # community 2 (yellow)
  BAG5     = "#F08072",            # community 3 (coral)
  CD40     = "#F8B6B9",            # community 4 (pink)
  TRAF3    = lighten("#F8B6B9"),   # community 4, light pink (second target)
  SLC12A5  = "#98A880",            # community 5 (sage)
  B3GLCT   = "#D090C5",            # community 6 (purple)
  LRFN5    = "#8FB8D6")            # community 7 (blue)

edges <- fread(file.path(NET, "step2_induced.tsv"))
g <- graph_from_data_frame(edges[, .(node1 = preferredName_A, node2 = preferredName_B,
                                     w = score)], directed = FALSE)
g <- simplify(g, edge.attr.comb = list(w = "mean"))
set.seed(42)
mem <- membership(cluster_louvain(g, weights = E(g)$w))
comm_named <- setNames(as.integer(mem), names(mem))   # NAMED vector (see A-panel note)

sizes <- table(comm_named)
tper  <- as.integer(table(factor(comm_named[t8], levels = names(sizes))))
bt    <- betweenness(g, normalized = TRUE)
tb <- data.frame(gene = t8, bt = as.numeric(bt[t8]))
tb <- tb[order(-tb$bt), ]
tb$gene <- factor(tb$gene, levels = tb$gene)
tb$fill <- gene_col[as.character(tb$gene)]
cat("genes/community:", paste(sizes, collapse = ","),
    "| targets/community:", paste(tper, collapse = ","), "\n")
cat("betweenness order:", paste(tb$gene, collapse = " > "), "\n")

th <- theme_minimal(base_size = 8, base_family = "Arial") +
  theme(panel.grid = element_blank(),
        panel.background = element_rect(fill = "white", colour = NA),
        axis.text = element_text(size = 8, colour = "black", family = "Arial"),
        axis.title = element_text(size = 8, colour = "black", family = "Arial"),
        axis.line = element_line(colour = "black", linewidth = 0.4),
        axis.ticks = element_line(colour = "black", linewidth = 0.4),
        axis.ticks.length = unit(1, "mm"),
        plot.margin = margin(3, 3, 2, 3, "mm"))

# heights differ per row: B1/B2 are single-row bar charts (19 mm is enough),
# B3 needs 9 rows (46 mm). 19+2+19+2+46 = 88 = height of panel A.
save2 <- function(p, f, h_mm) {
  svglite(file.path(OUT, paste0(f, ".svg")), width = 80 / 25.4, height = h_mm / 25.4, bg = "white")
  print(p); dev.off()
  png(file.path(OUT, paste0(f, ".png")), width = 80, height = h_mm, units = "mm", res = 600,
      family = "Arial", type = "windows", bg = "white")
  print(p); dev.off()
}


# ---- axis alignment -------------------------------------------------------
# The three rows must have their plot areas (the y-axis line where bars start)
# at the same x position, otherwise the stacked panels look misaligned.  The
# left region width differs because B3 carries gene names while B1/B2 carry a
# rotated axis title.  Measure the gtable, then pad plot.margin.left so all
# three left regions become identical.
LEFT_PAD <- c()
left_region_mm <- function(pl) {
  # widths carry "null" panel units, which only resolve while a device is open
  png(tempfile(fileext = ".png"), width = 1200, height = 400, res = 150,
      type = "windows", family = "Arial")
  on.exit(dev.off(), add = TRUE)
  g <- ggplotGrob(pl)
  i <- g$layout$l[g$layout$name == "panel"][1]   # ggplot2 4.x: layout is a data.frame
  sum(convertWidth(g$widths[seq_len(i - 1)], "mm", TRUE))
}
pad_to <- function(pl, target) {
  cur <- left_region_mm(pl)
  add <- max(0, target - cur)
  pl + theme(plot.margin = margin(2, 2, 1, 2 + add, "mm"))
}

# ---- B1: genes per community ----
d1 <- data.frame(comm = factor(names(sizes), levels = names(sizes)), n = as.integer(sizes))
p1 <- ggplot(d1, aes(comm, n, fill = comm)) +
  geom_col(colour = "grey30", linewidth = 0.3, width = 0.68) +
  geom_text(aes(label = n), vjust = -0.35, size = 8 / .pt, family = "Arial",
            colour = "black", fontface = "bold") +
  scale_fill_manual(values = comm_pal, guide = "none") +
  scale_y_continuous(limits = c(0, 36), breaks = c(0, 15), expand = c(0, 0)) +
  labs(x = "Community", y = "Genes") + th +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(4, 2, 1, 2, "mm"))

# ---- B2: targets per community ----
d2 <- data.frame(comm = factor(names(sizes), levels = names(sizes)), n = tper)
p2 <- ggplot(d2, aes(comm, n, fill = comm)) +
  geom_col(colour = "grey30", linewidth = 0.3, width = 0.68) +
  geom_text(aes(label = n), vjust = -0.35, size = 8 / .pt, family = "Arial",
            colour = "black", fontface = "bold") +
  scale_fill_manual(values = comm_pal, guide = "none") +
  scale_y_continuous(limits = c(0, 3.0), breaks = c(0, 1, 2), expand = c(0, 0)) +
  labs(x = "Community", y = "Targets") + th +
  theme(plot.margin = margin(1.5, 2, 1, 2, "mm"))

# ---- B3: betweenness ranking, one colour per gene ----
p3 <- ggplot(tb, aes(gene, bt, fill = fill)) +
  geom_col(width = 0.62, colour = "grey30", linewidth = 0.3) +
  coord_flip() +
  scale_fill_identity(guide = "none") +
  scale_y_continuous(limits = c(0, 0.17), breaks = c(0, 0.05, 0.10, 0.15),
                     expand = c(0, 0), labels = function(v) format(v, nsmall = 2)) +
  labs(x = NULL, y = "Betweenness centrality") + th +
  theme(plot.margin = margin(2, 2, 1, 2, "mm"))

# ---- save all three with aligned plot areas ----
# different left region widths (B3 carries gene names) would put the y-axis line
# of each row at a different x; pad every panel so all three start at the same x
TARGET_LEFT <- max(left_region_mm(p1), left_region_mm(p2), left_region_mm(p3))
cat(sprintf("left regions: B1=%.1f  B2=%.1f  B3=%.1f mm -> align to %.1f mm\n",
            left_region_mm(p1), left_region_mm(p2), left_region_mm(p3), TARGET_LEFT))
save2(pad_to(p1, TARGET_LEFT), "Fig5_B1_comm_genes", 19)
save2(pad_to(p2, TARGET_LEFT), "Fig5_B2_comm_targets", 19)
save2(pad_to(p3, TARGET_LEFT), "Fig5_B3_betweenness", 42)

cat("done\n")
