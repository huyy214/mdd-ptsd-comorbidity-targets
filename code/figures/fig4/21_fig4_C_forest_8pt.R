# =====================================================================
#  Fig4-C  eQTL-MR table-style forest plot (NEJM-style table-forest layout)
#  8 PT RESTYLE OF 2026-11-27 -- NOT the version in the submitted figure.
#  It belongs to the board "Fig4_183x220mm" that was built after the
#  plotting standard (8 pt, Arial, SVG) had been fixed; the final Fig4.tif
#  was exported from the older board with the bitmap of 11_fig4_C_forest_submitted.R.
#
#  Ported from the project's gene-figure folder:
#  fig/<gene-figure folder>/Fig4_C_forest.R (version of 2026-11-27 18:17).
#  Changes to the original: the input path comes from the repository
#  configuration and the outputs go to results/figures/fig4/restyle_8pt.
#  The plotting code is unchanged.
#
#  One coordinate system: all columns (gene / brain region / P / beta / CI
#  squares) are drawn in one ggplot; the x axis is in millimetres (0-109),
#  y = row number, so the rows line up by construction.
#  Columns: Gene | Brain region | [->MDD: P, beta, forest] | [->PTSD: P, beta, forest]
#  Rows = 10 genes, ordered by the MDD beta (beta > 0 on top, beta < 0 at the
#  bottom); MDD and PTSD share the rows.
#  Significant (P < 0.05): dark blue filled square; not significant: grey open circle
#  Representative tissue of each gene = colocalization-positive tissue with the
#  smallest IVW P toward MDD.
#  Note: rows with nSNP = 1 have IVW = Wald ratio (stated in the figure legend).
#  Fonts (checked against the plotting standard on 2026-11-27): Arial 8 pt
#  throughout (before 6-7 pt); column positions re-laid out for 8 pt text:
#  P column 9.6 mm wide, beta column 8 mm; the CI axis is too narrow for four
#  ticks at 8 pt, so only 0.0 / 0.2 remain.
#  Size 109 x 57 mm (slot C). Output: svglite SVG (inserted through PowerPoint
#  COM) + 600 dpi PNG preview
#
#  Input : fig4.eqtl_mr_full_results_tsv  eqtl_mr_full_results.tsv
#  Output: results/figures/fig4/restyle_8pt/Fig4_C_forest.svg
#          results/figures/fig4/restyle_8pt/Fig4_C_forest_preview.png
#  Run: cd code/figures/fig4 && Rscript 21_fig4_C_forest_8pt.R
# =====================================================================
# ---- repository configuration loader (code/_common/repo_config.R) ----------
.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

# Figure scripts keep their outputs under results/figures/<figure>
# (the shared loader points OUT to results/<STEP>).
OUT <- file.path(REPO, "results", "figures", STEP)
OUT <- file.path(OUT, "restyle_8pt")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
SCRATCH <- file.path(P("scratch"), "figures", STEP)
dir.create(SCRATCH, recursive = TRUE, showWarnings = FALSE)

# Config values are either absolute paths or relative to the repository root
repo_path <- function(v) if (grepl("^[A-Za-z]:/", v) || startsWith(v, "/")) v else file.path(REPO, v)
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({library(ggplot2); library(data.table); library(svglite)})
windowsFonts(Arial = windowsFont("Arial"))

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

# ---- column positions in mm (total width 109; gaps follow the width of 8 pt Arial text) ----
#   gene 1.5 | region 18.1 (width 20.6) | MDD: P 45.7, beta 55.5, CI 60.7-72.9
#   PTSD: P 79.2, beta 89.0, CI 94.1-106.3
XM <- list(gene = 1.5, reg = 18.1,
           m_p = 45.7, m_b = 55.5, m_f0 = 60.7, m_f1 = 72.9,
           p_p = 79.2, p_b = 89.0, p_f0 = 94.1, p_f1 = 106.3)
XMAX <- 109

XL <- c(-0.16, 0.28)   # actual CI range -0.129 ~ 0.241
fx <- function(x, f0, f1) f0 + (x - XL[1]) / diff(XL) * (f1 - f0)

FS <- 8; FF <- "Arial"; pt <- 1 / .pt
NAVY <- "#2F4F8F"; GREY <- "#8C8C8C"
txt_col <- function(D) ifelse(D$sig, NAVY, GREY)

blk <- function(D, P, B, F0, F1) list(
  geom_text(data = D, aes(x = P, y = y, label = p_t), hjust = 0.5, size = FS / .pt,
            family = FF, colour = txt_col(D)),
  geom_text(data = D, aes(x = B, y = y, label = b_t), hjust = 0.5, size = FS / .pt,
            family = FF, colour = txt_col(D)),
  geom_segment(data = D, aes(x = fx(lo, F0, F1), xend = fx(hi, F0, F1), y = y, yend = y),
               linewidth = 0.5 / .pt, colour = NAVY, lineend = "butt"),
  geom_point(data = D, aes(x = fx(IVW_b, F0, F1), y = y, shape = sig),
             size = 1.5, colour = NAVY, stroke = 0.5 / .pt, show.legend = FALSE)
)
hdr <- function(x, y, lab, hjust = 0.5) {
  annotate("text", x = x, y = y, label = lab, hjust = hjust, size = FS / .pt,
           family = FF, fontface = "bold")
}
n_pos <- sum(mdd$IVW_b > 0)

# rows 1..10; two header levels (8 pt needs ~0.8 line spacing); tick row below the axis line
Y_HDR1 <- 11.75; Y_HDR2 <- 10.98; Y_RULE <- 10.4; Y_AXIS <- 0.5; Y_TICK <- -0.02
brk <- c(0, 0.2)
tk <- rbind(
  data.table(x = fx(brk, XM$m_f0, XM$m_f1), lab = sprintf("%.1f", brk)),
  data.table(x = fx(brk, XM$p_f0, XM$p_f1), lab = sprintf("%.1f", brk)))

p <- ggplot() +
  annotate("rect", xmin = 0, xmax = XMAX, ymin = n_pos + 0.5, ymax = n + 0.5,
           fill = "#F08072", alpha = 0.08) +
  annotate("rect", xmin = 0, xmax = XMAX, ymin = 0.5, ymax = n_pos + 0.5,
           fill = "#0098B6", alpha = 0.08) +
  annotate("segment", x = fx(0, XM$m_f0, XM$m_f1), xend = fx(0, XM$m_f0, XM$m_f1),
           y = 0.5, yend = n + 0.5, colour = "grey75", linewidth = 0.4 / .pt) +
  annotate("segment", x = fx(0, XM$p_f0, XM$p_f1), xend = fx(0, XM$p_f0, XM$p_f1),
           y = 0.5, yend = n + 0.5, colour = "grey75", linewidth = 0.4 / .pt) +
  geom_text(data = mdd, aes(x = XM$gene, y = y, label = symbol), hjust = 0, size = FS / .pt,
            family = FF, fontface = "bold", colour = "black") +
  geom_text(data = mdd, aes(x = XM$reg, y = y, label = tis), hjust = 0, size = FS / .pt,
            family = FF, colour = "grey30") +
  blk(mdd,  XM$m_p, XM$m_b, XM$m_f0, XM$m_f1) +
  blk(ptsd, XM$p_p, XM$p_b, XM$p_f0, XM$p_f1) +
  scale_shape_manual(values = c(`TRUE` = 15, `FALSE` = 1)) +
  hdr(XM$gene, Y_HDR1, "Gene", hjust = 0) +
  hdr(XM$reg,  Y_HDR1, "Brain region", hjust = 0) +
  hdr(mean(c(XM$m_p, XM$m_f1)), Y_HDR1, "Expression \u2192 MDD") +
  hdr(mean(c(XM$p_p, XM$p_f1)), Y_HDR1, "Expression \u2192 PTSD") +
  hdr(XM$m_p, Y_HDR2, "P") + hdr(XM$m_b, Y_HDR2, "\u03b2") +
  hdr(XM$p_p, Y_HDR2, "P") + hdr(XM$p_b, Y_HDR2, "\u03b2") +
  hdr(mean(c(XM$m_f0, XM$m_f1)), Y_HDR2, "\u03b2 (95% CI)") +
  hdr(mean(c(XM$p_f0, XM$p_f1)), Y_HDR2, "\u03b2 (95% CI)") +
  annotate("segment", x = 0, xend = XMAX, y = Y_RULE, yend = Y_RULE,
           colour = "black", linewidth = 0.5 / .pt) +
  annotate("segment", x = XM$m_f0, xend = XM$m_f1, y = Y_AXIS, yend = Y_AXIS,
           colour = "black", linewidth = 0.6 / .pt) +
  annotate("segment", x = XM$p_f0, xend = XM$p_f1, y = Y_AXIS, yend = Y_AXIS,
           colour = "black", linewidth = 0.6 / .pt) +
  geom_text(data = tk, aes(x = x, y = Y_TICK, label = lab), size = FS / .pt,
            family = FF, colour = "black") +
  scale_x_continuous(limits = c(0, XMAX), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-0.62, 12.2), expand = c(0, 0)) +
  theme_void(base_family = FF) +
  theme(plot.margin = margin(1, 1, 1, 1, "mm"))

W <- 109; H <- 57
svglite(file.path(OUT, "Fig4_C_forest.svg"), width = W / 25.4, height = H / 25.4, bg = "white")
print(p); dev.off()
png(file.path(OUT, "Fig4_C_forest_preview.png"), width = W, height = H, units = "mm", res = 600,
    family = "Arial", type = "windows", bg = "white")
print(p); dev.off()
cat("done\n")
