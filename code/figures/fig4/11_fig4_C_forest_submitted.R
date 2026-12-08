# =====================================================================
#  Fig4-C  eQTL-MR table-style forest plot (NEJM-style table-forest layout)
#  SUBMITTED VERSION: this is the script that produced the bitmap of
#  panel C in the final figure (Fig4.tif, exported 2026-12-08 from the
#  board "Fig4_183x172mm_new" as 103 x 56 mm PNG).
#
#  Ported from the project's gene-figure folder, backup copy
#  fig/_backup_20261127_before_8pt/<gene-figure folder>/Fig4_C_forest.R
#  (version of 2026-11-25 16:03).  The later version of the same script
#  (2026-11-27, 8 pt, svglite SVG, two axis ticks) is ported as
#  21_fig4_C_forest_8pt.R; it did not go into the submitted figure.
#
#  Changes to the original: the input path comes from the repository
#  configuration and the outputs go to results/figures/fig4/submitted.
#  The plotting code is unchanged (font family "sans", sizes 6-7 pt,
#  cairo svg() + 600 dpi png, 103 x 56 mm).
#
#  One coordinate system: all columns (gene / brain region / P / beta / CI
#  squares) are drawn in one ggplot; the x axis is in millimetres (0-103),
#  y = row number, so the rows line up by construction.
#  Columns: Gene | Brain region | [->MDD: P, beta, forest] | [->PTSD: P, beta, forest]
#  Rows = 10 genes, ordered by the MDD beta (beta > 0 on top, beta < 0 at the
#  bottom); MDD and PTSD share the rows.
#  Significant (P < 0.05): dark blue filled square; not significant: grey open circle
#  Representative tissue of each gene = colocalization-positive tissue with the
#  smallest IVW P toward MDD.
#  Note: rows with nSNP = 1 have IVW = Wald ratio (stated in the figure legend).
#
#  Input : fig4.eqtl_mr_full_results_tsv  eqtl_mr_full_results.tsv
#  Output: results/figures/fig4/submitted/Fig4_C_forest.svg  (cairo)
#          results/figures/fig4/submitted/Fig4_C_forest.png  (600 dpi; the
#          file that was inserted into the figure board)
#  Run: cd code/figures/fig4 && Rscript 11_fig4_C_forest_submitted.R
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
library(ggplot2); library(data.table)

d <- fread(repo_path(P("fig4.eqtl_mr_full_results_tsv")))
lead <- data.table(
  symbol = c("LRFN5","SLC12A5","TMEM106B","BAG5","TRAF3",
             "CNTF","B3GALTL","CD40","MED19","DRD2"),
  region = c("Cerebellar_Hemisphere","Putamen_basal_ganglia","Cerebellum",
             "Cerebellum","Spinal_cord_cervical_c-1",
             "Cortex","Cortex","Cortex","Cerebellar_Hemisphere","Cerebellar_Hemisphere"),
  tis    = c("Cbl. hemisphere","Putamen","Cerebellum","Cerebellum","Spinal cord",
             "Cortex","Cortex","Cortex","Cbl. hemisphere","Cbl. hemisphere"))

d2 <- merge(d[, .(symbol, region, outcome, IVW_b, IVW_se, IVW_p)], lead,
            by = c("symbol", "region"))
stopifnot(nrow(d2) == 20)
d2[, `:=`(lo = IVW_b - 1.96 * IVW_se, hi = IVW_b + 1.96 * IVW_se)]

mdd  <- copy(d2[outcome == "MDD"][order(-IVW_b)])
ptsd <- copy(d2[outcome == "PTSD"]); ptsd <- ptsd[match(mdd$symbol, symbol)]
n  <- nrow(mdd)
mdd[, y := n:1]; ptsd[, y := mdd$y]
for (D in c("mdd", "ptsd")) {
  X <- get(D)
  X[, sig := IVW_p < 0.05]
  X[, p_t := sprintf("%.1e", IVW_p)]   # all in scientific notation (author's final choice)
  X[, b_t := sprintf("%.3f", IVW_b)]
  assign(D, X)
}

# ---- column positions in mm (total width 103) ----
#   left labels ~38 mm (gene 2 | region 16.5), two outcomes of ~32 mm each:
#   MDD  : P 40 | beta 48.5 | forest 53.5-71.5
#   PTSD : P 74.5 | beta 83 | forest 88-102.5
XM <- list(gene = 2.0, reg = 16.5,
           m_p = 40.0, m_b = 48.5, m_f0 = 53.5, m_f1 = 71.5,
           p_p = 74.5, p_b = 83.0, p_f0 = 88.0, p_f1 = 102.5)
stopifnot(XM$p_f1 <= 103)

XL <- c(-0.16, 0.28)   # actual CI range -0.129 ~ 0.241
fx <- function(x, f0, f1) f0 + (x - XL[1]) / diff(XL) * (f1 - f0)

pt <- 1 / .pt
NAVY <- "#2F4F8F"; GREY <- "#8C8C8C"
txt_col <- function(D) ifelse(D$sig, NAVY, GREY)

blk <- function(D, P, B, F0, F1) list(
  geom_text(data = D, aes(x = P, y = y, label = p_t), hjust = 0.5, size = 6.5 / .pt,
            family = "sans", colour = txt_col(D)),
  geom_text(data = D, aes(x = B, y = y, label = b_t), hjust = 0.5, size = 6.5 / .pt,
            family = "sans", colour = txt_col(D)),
  geom_segment(data = D, aes(x = fx(lo, F0, F1), xend = fx(hi, F0, F1), y = y, yend = y),
               linewidth = 0.5 / .pt, colour = NAVY, lineend = "butt"),
  geom_point(data = D, aes(x = fx(IVW_b, F0, F1), y = y, shape = sig),
             size = 1.5, colour = NAVY, stroke = 0.5 / .pt, show.legend = FALSE)
)
hdr <- function(x, y, lab, hjust = 0.5, sz = 7) {
  annotate("text", x = x, y = y, label = lab, hjust = hjust, size = sz / .pt,
           family = "sans", fontface = "bold")
}
n_pos <- sum(mdd$IVW_b > 0)

brk <- c(-0.1, 0, 0.1, 0.2)
tk <- rbind(
  data.table(x = fx(brk, XM$m_f0, XM$m_f1), lab = sprintf("%.1f", brk)),
  data.table(x = fx(brk, XM$p_f0, XM$p_f1), lab = sprintf("%.1f", brk)))

p <- ggplot() +
  annotate("rect", xmin = 0, xmax = 103, ymin = n_pos + 0.5, ymax = n + 0.5,
           fill = "#F08072", alpha = 0.08) +
  annotate("rect", xmin = 0, xmax = 103, ymin = 0.5, ymax = n_pos + 0.5,
           fill = "#0098B6", alpha = 0.08) +
  annotate("segment", x = fx(0, XM$m_f0, XM$m_f1), xend = fx(0, XM$m_f0, XM$m_f1),
           y = 0.5, yend = n + 0.5, colour = "grey75", linewidth = 0.4 / .pt) +
  annotate("segment", x = fx(0, XM$p_f0, XM$p_f1), xend = fx(0, XM$p_f0, XM$p_f1),
           y = 0.5, yend = n + 0.5, colour = "grey75", linewidth = 0.4 / .pt) +
  geom_text(data = mdd, aes(x = XM$gene, y = y, label = symbol), hjust = 0, size = 7 / .pt,
            family = "sans", fontface = "bold", colour = "black") +
  geom_text(data = mdd, aes(x = XM$reg, y = y, label = tis), hjust = 0, size = 6 / .pt,
            family = "sans", colour = "grey30") +
  blk(mdd,  XM$m_p, XM$m_b, XM$m_f0, XM$m_f1) +
  blk(ptsd, XM$p_p, XM$p_b, XM$p_f0, XM$p_f1) +
  scale_shape_manual(values = c(`TRUE` = 15, `FALSE` = 1)) +
  hdr(XM$gene, 11.9, "Gene", hjust = 0) +
  hdr(XM$reg,  11.9, "Brain region", hjust = 0) +
  hdr(mean(c(XM$m_p, XM$m_f1)), 11.9, "Expression \u2192 MDD") +
  hdr(mean(c(XM$p_p, XM$p_f1)), 11.9, "Expression \u2192 PTSD") +
  hdr(XM$m_p, 11.35, "P") + hdr(XM$m_b, 11.35, "\u03b2") +
  hdr(XM$p_p, 11.35, "P") + hdr(XM$p_b, 11.35, "\u03b2") +
  hdr(mean(c(XM$m_f0, XM$m_f1)), 11.35, "\u03b2 (95% CI)") +
  hdr(mean(c(XM$p_f0, XM$p_f1)), 11.35, "\u03b2 (95% CI)") +
  annotate("segment", x = 0, xend = 103, y = 11.0, yend = 11.0,
           colour = "black", linewidth = 0.5 / .pt) +
  annotate("segment", x = XM$m_f0, xend = XM$m_f1, y = 0.5, yend = 0.5,
           colour = "black", linewidth = 0.6 / .pt) +
  annotate("segment", x = XM$p_f0, xend = XM$p_f1, y = 0.5, yend = 0.5,
           colour = "black", linewidth = 0.6 / .pt) +
  geom_text(data = tk, aes(x = x, y = 0.0, label = lab), size = 6 / .pt,
            family = "sans", colour = "black") +
  scale_x_continuous(limits = c(0, 103), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-0.7, 12.2), expand = c(0, 0)) +
  theme_void(base_family = "sans") +
  theme(plot.margin = margin(1.5, 1.5, 1.5, 1.5, "mm"))

svg(file.path(OUT, "Fig4_C_forest.svg"), width = 103 / 25.4, height = 56 / 25.4, family = "sans")
print(p); dev.off()
tryCatch({
  png(file.path(OUT, "Fig4_C_forest.png"), width = 103, height = 56, units = "mm", res = 600,
      family = "sans", type = "windows", bg = "white")
  print(p); dev.off()
}, error = function(e) message("PNG not written (file in use?): ", conditionMessage(e)))
cat("done\n")
