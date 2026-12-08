# =====================================================================
#  Fig4-D / Fig4-E  enrichment of the 10 protein targets (bar-chart
#  version, author's final style)
#  SUBMITTED VERSION: this is the script that produced the bitmaps of
#  panels D (GO) and E (KEGG) in the final figure (Fig4.tif, exported
#  2026-12-08 from the board "Fig4_183x172mm_new" as 104 x 96 mm and
#  73 x 96 mm PNG).
#
#  Ported from the project's gene-figure folder, backup copy
#  fig/_backup_20261127_before_8pt/<gene-figure folder>/Fig4_D_10.R
#  (version of 2026-11-25 16:14).  The later version of the same script
#  (2026-11-27, 8 pt, svglite SVG, labels wrapped by measured width) is
#  ported as 22_fig4_DE_enrich_8pt.R; it did not go into the submitted
#  figure.
#
#  Changes to the original: the input path comes from the repository
#  configuration and the outputs go to results/figures/fig4/submitted.
#  The plotting code is unchanged (font family "sans", sizes 4.2-7 pt,
#  cairo svg() + 600 dpi png; left GO 104 x 96 mm, right KEGG 73 x 96 mm).
#
#  Bar length = gene ratio (n / 10); bar colour = -log10(adjP)
#  Right of the bar: number of genes hit + red * for adjP < 0.05
#  White background, no grid
#
#  Input : fig4.enrichr_10_all_tsv  enrichr_10_all.tsv (Enrichr: GO BP, CC,
#          MF and KEGG; adjP = BH-adjusted P over the queried library)
#  Output: results/figures/fig4/submitted/Fig4_D_GO10.svg/.png    (GO, panel D)
#          results/figures/fig4/submitted/Fig4_D_KEGG10.svg/.png  (KEGG, panel E)
#          (the PNG files are the ones that were inserted into the board)
#  Run: cd code/figures/fig4 && Rscript 12_fig4_DE_enrich_submitted.R
# =====================================================================
# ---- repository configuration loader (code/_common/repo_config.R) ----------
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

# Figure scripts keep their outputs under results/figures/<figure>
# (the shared loader points OUT to results/<STEP>).
OUT <- file.path(REPO, "results", "figures", STEP)
OUT <- file.path(OUT, "submitted")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SCRATCH <- file.path(P("scratch"), "figures", STEP)
dir.create(SCRATCH, recursive = TRUE, showWarnings = FALSE)

# Config values are either absolute paths or relative to the repository root
repo_path <- function(v) if (grepl("^[A-Za-z]:/", v) || startsWith(v, "/")) v else file.path(REPO, v)
# ---------------------------------------------------------------------------
suppressMessages({library(ggplot2); library(data.table)})

E <- fread(repo_path(P("fig4.enrichr_10_all_tsv")))

clean <- function(x) trimws(sub("\\s*\\(GO:\\d+\\)$", "", x))
wrapf <- function(s, w = 34) vapply(s, function(x) {
  if (is.na(x) || !nzchar(x)) return("")
  out <- character(0); rest <- x
  while (nchar(rest) > w) {
    sp <- gregexpr(" ", rest)[[1]]; sp <- sp[sp > 0]
    le <- sp[sp <= w]; gt <- sp[sp > w]
    cut <- if (length(gt)) { if (length(le) && tail(le,1) >= 10) tail(le,1) else gt[1] } else if (length(sp)) tail(sp,1) else nchar(rest)
    out <- c(out, trimws(substr(rest, 1, cut - 1)))
    rest <- trimws(substr(rest, cut + 1, nchar(rest)))
  }
  paste(c(out, rest), collapse = "\n")
}, character(1), USE.NAMES = FALSE)

theme_bar <- function() theme_minimal(base_size = 7, base_family = "sans") +
  theme(panel.grid = element_blank(),
        panel.background = element_rect(fill = "white", colour = NA),
        axis.text.y = element_text(size = 4.2, colour = "black", lineheight = 0.78, face = "bold"),
        axis.text.x = element_text(size = 6, colour = "black"),
        axis.title.x = element_text(size = 6.8),
        axis.line.x  = element_line(linewidth = 0.5 / .pt, colour = "black"),
        axis.ticks.x = element_line(linewidth = 0.4 / .pt, colour = "black"),
        axis.ticks.y = element_blank(),
        legend.text = element_text(size = 5.4, family = "sans"),
        legend.title = element_text(size = 5.8, family = "sans"),
        legend.key.size = unit(2.4, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        plot.margin = margin(2, 1, 1.5, 1, "mm"))

GRAD <- scale_fill_gradientn(colours = c("#FBE3DE", "#F2A79B", "#E8796B", "#5FA8C0", "#00708A"),
                             values = c(0, 0.25, 0.45, 0.75, 1),
                             name = expression(-log[10](adjP)))

# ---------------- left: GO ----------------
go <- E[ont %in% c("BP", "CC", "MF")][order(adjP)]
go[, term := clean(term)]
go[, fold := n / query]
go[, nlogq := -log10(pmax(adjP, 1e-4))]
go[, sig := adjP < 0.05]
NSHOW <- 8
go10 <- go[, head(.SD, NSHOW), by = ont]
go10[, ont := factor(ont, levels = c("BP","CC","MF"))]
setorder(go10, ont, -nlogq)
go10[, yid := factor(paste0(ont, "_", seq_len(.N)), levels = rev(paste0(ont, "_", seq_len(.N)))), by = ont]
# global y order: BP on top, CC in the middle, MF at the bottom
ord <- rbindlist(lapply(c("BP","CC","MF"), function(o) {
  s <- go10[ont == o][order(-nlogq)]
  data.table(ont = o, yid = paste0(o, "_", seq_len(nrow(s))), term = s$term,
             fold = s$fold, nlogq = s$nlogq, sig = s$sig, n = s$n)
}))
ord[, yid := factor(yid, levels = rev(yid))]
ord[, lab := wrapf(gsub("G protein-coupled receptor", "GPCR", term), 52)]
ord[!grepl("
", lab), lab := paste0(lab, "
")]
XMAX <- 0.42
p_go <- ggplot(ord, aes(fold, yid, fill = nlogq)) +
  geom_col(width = 0.52, colour = "black", linewidth = 0.25 / .pt) + GRAD +
  geom_text(aes(x = 0.315, label = n), hjust = 0, size = 5.4 / .pt,
            family = "sans", colour = "grey25") +
  geom_text(data = ord[sig == TRUE], aes(x = 0.365, label = "*"), hjust = 0,
            size = 9 / .pt, family = "sans", colour = "#D62728", fontface = "bold") +
  geom_text(data = ord[sig == FALSE], aes(x = 0.365, label = "ns"), hjust = 0,
            size = 5.2 / .pt, family = "sans", colour = "grey45") +
  facet_grid(ont ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_y_discrete(labels = setNames(ord$lab, as.character(ord$yid))) +
  scale_x_continuous(limits = c(0, XMAX), breaks = c(0, 0.1, 0.2, 0.3),
                     labels = function(v) format(v, nsmall = 1, trim = TRUE)) +
  labs(x = "Gene ratio (of 10 targets)", y = NULL, title = "GO enrichment (10 protein targets)",
       subtitle = "numbers = genes hit;  * adjP < 0.05") +
  theme_bar() +
  theme(strip.background = element_blank(),
        strip.text.y.left = element_text(size = 6, angle = 90, face = "bold",
                                         margin = margin(r = 1, unit = "mm")),
        strip.placement = "outside",
        plot.title = element_text(size = 7.2, face = "bold", hjust = 0,
                                  margin = margin(b = 0.3, unit = "mm")),
        plot.subtitle = element_text(size = 5.6, hjust = 0, colour = "grey30",
                                     margin = margin(b = 1.2, unit = "mm")))

# ---------------- right: KEGG ----------------
ke <- E[ont == "KEGG"][order(adjP)][1:10]
ke[, `:=`(fold = n / query, nlogq = -log10(pmax(adjP, 1e-4)), sig = adjP < 0.05)]
ke[, lab := wrapf(term, 34)]
ke[!grepl("
", lab), lab := paste0(lab, "
")]
ke[, yid := factor(lab, levels = rev(lab))]

p_kegg <- ggplot(ke, aes(fold, yid, fill = nlogq)) +
  geom_col(width = 0.52, colour = "black", linewidth = 0.25 / .pt) + GRAD +
  geom_text(aes(x = 0.225, label = n), hjust = 0, size = 5.4 / .pt,
            family = "sans", colour = "grey25") +
  geom_text(data = ke[sig == TRUE], aes(x = 0.262, label = "*"), hjust = 0,
            size = 9 / .pt, family = "sans", colour = "#D62728", fontface = "bold") +
  geom_text(data = ke[sig == FALSE], aes(x = 0.262, label = "ns"), hjust = 0,
            size = 5.2 / .pt, family = "sans", colour = "grey45") +
  scale_x_continuous(limits = c(0, 0.29), breaks = c(0, 0.1, 0.2),
                     labels = function(v) format(v, nsmall = 1, trim = TRUE)) +
  labs(x = "Gene ratio (of 10 targets)", y = NULL, title = "KEGG enrichment (10 protein targets)",
       subtitle = "numbers = genes hit;  * adjP < 0.05") +
  theme_bar() +
  theme(plot.title = element_text(size = 7.2, face = "bold", hjust = 0,
                                  margin = margin(b = 0.3, unit = "mm")),
        plot.subtitle = element_text(size = 5.6, hjust = 0, colour = "grey30",
                                     margin = margin(b = 1.2, unit = "mm")))

save2 <- function(p, f, wmm, hmm) {
  svg(file.path(OUT, paste0(f, ".svg")), width = wmm / 25.4, height = hmm / 25.4, family = "sans")
  print(p); dev.off()
  png(file.path(OUT, paste0(f, ".png")), width = wmm, height = hmm, units = "mm", res = 600,
      family = "sans", type = "windows", bg = "white")
  print(p); dev.off()
}
save2(p_go,   "Fig4_D_GO10",   104, 96)
save2(p_kegg, "Fig4_D_KEGG10", 73, 96)
cat("done\n")
