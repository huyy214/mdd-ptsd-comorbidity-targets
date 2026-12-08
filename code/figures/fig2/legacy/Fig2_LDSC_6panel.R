# =====================================================================
# SUPERSEDED version of Fig 2: the six panels in one patchwork figure, letters inside the panels.
# Ported from: <project>/fig/LDSC/Fig2_LDSC_6panel.R (version of 2026-11-24)
#
# Inputs : data/figures/fig2/ldsc_binned_scatter.tsv
#        : data/figures/fig2/ldsc_log_estimates.tsv
# Outputs: results/figures/fig2/legacy/Fig2_LDSC_6panel.tiff / .svg / _preview.png
# Config : none
# Changes: paths only. Not used for the final figure, kept for provenance only.
# Run from the folder legacy/:  Rscript Fig2_LDSC_6panel.R
# =====================================================================

.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

# ---- port block: paths only (everything below 'end of port block' is the original code) ----
invisible(data.table::setDTthreads(1))                # single-threaded run
OUT  <- file.path(REPO, "results", "figures", STEP, "legacy")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
DATA <- file.path(REPO, "data", "figures", STEP)       # committed figure source tables
SCRATCH <- file.path(P("scratch"), "figures", STEP)     # large intermediates
dir.create(SCRATCH, recursive = TRUE, showWarnings = FALSE)
# ---- end of port block ----

# =====================================================================
#  Fig2 (Part 1)  LDSC bivariate regression — 6 panels, PLOS ONE
#  版式：六个独立 ggplot 拼装（patchwork）——每个面板自带完整 x 轴刻度
#  （参照文献 LDSC 图的多面板惯例；facet 共享轴默认只在底行画刻度，故弃用）
#  A MDD×PTSD | B–E 两疾病×两对照 | F AMD×Cataract
#  散点：每面板独立配色（用户论文系列色板）；拟合线黑色 1 pt
#  标注：rg (SE) + BH q；gencov 截距 + BH q（各 6 检验 BH 校正）
#  显示截断 LD ≤ 100（每面板 99 bin，最高 LD bin 噪声杠杆会压弯趋势线）；
#  所有估计（rg/截距/q）均来自全量 SNP。
#  Arial(sans) 8 pt 全图，轴线 1 pt，183 × 110 mm，300 dpi TIFF LZW
# =====================================================================
library(ggplot2)
library(data.table)
library(patchwork)
library(grid)

d   <- fread(file.path(DATA, "ldsc_binned_scatter.tsv"))
est <- fread(file.path(DATA, "ldsc_log_estimates.tsv"))

est[, p_int := 2 * pnorm(-abs(gcov_int / gcov_int_se))]
est[, q_rg  := p.adjust(p,     "BH")]
est[, q_int := p.adjust(p_int, "BH")]

# q 值以 -log10 展示；星号：** q<0.01（极显著），* 0.01<=q<0.05（显著），ns 其余
# 标注为四行短格式（每行<=18字符）：面板宽约42mm，8pt下长行会被绘图区右缘裁切
qtxt <- function(q) {
  if (q == 0) return("> 300**")
  v <- sprintf("%.1f", -log10(q))
  star <- if (q < 0.01) "**" else if (q < 0.05) "*" else " ns"
  paste0("= ", v, star)
}

disp <- c(MDD = "MDD", PTSD = "PTSD", AMD = "AMD", CATARACT = "Cataract")
want <- list(c("MDD", "PTSD"), c("MDD", "AMD"), c("MDD", "CATARACT"),
             c("PTSD", "AMD"), c("PTSD", "CATARACT"), c("AMD", "CATARACT"))
pal  <- c("#0098B6", "#F8D05B", "#F08072", "#F8B6B9", "#98A880", "#D090C5")
pt   <- 1 / .pt   # 1 pt = 0.3528 mm

base_theme <- theme_classic(base_size = 8, base_family = "sans") +
  theme(axis.text  = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 8),
        axis.line  = element_line(linewidth = 1 * pt, colour = "black"),
        axis.ticks = element_line(linewidth = 1 * pt, colour = "black"),
        plot.title = element_text(size = 8, face = "bold", hjust = 0.5,
                                  margin = margin(b = 1, unit = "mm")),
        plot.margin = margin(2, 2, 2, 2, "mm"))

mk <- function(i) {
  a  <- want[[i]]
  s  <- d[p1 == a[1] & p2 == a[2]][ldscore <= 100]
  e  <- est[p1 == a[1] & p2 == a[2]]
  lab <- sprintf("rg = %.3f (SE %.3f)\n-log10(q) %s\nint. = %.3f (SE %.3f)\n-log10(q) %s",
                 e$rg, e$se, qtxt(e$q_rg), e$gcov_int, e$gcov_int_se, qtxt(e$q_int))
  left  <- i %in% c(1, 4)     # 左列：显示 y 轴题（x 轴题六面板全显，2026-11-24 用户定稿）
  ggplot(s, aes(ldscore, mean_z1z2)) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = "grey55", linewidth = 0.3 * pt) +
    geom_point(shape = 16, size = 0.6, colour = pal[i], alpha = 0.85) +
    geom_smooth(aes(weight = n), method = "lm", se = FALSE,
                colour = "black", linewidth = 1 * pt) +
    annotate("text", x = -Inf, y = Inf, label = LETTERS[i],          # 面板字母：左上角
             hjust = -0.15, vjust = 1.4, size = 8 / .pt,
             fontface = "bold", family = "sans") +
    annotation_custom(grid::rectGrob(x = 1, y = 1, width = 0.78, height = 0.42,
                                     just = c("right", "top"),
                                     gp = grid::gpar(col = NA, fill = "white", alpha = 0.85)),
                      xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.6,   # 右上角文字
             size = 8 / .pt, lineheight = 0.95, family = "sans", label = lab) +
    scale_x_continuous(breaks = seq(0, 100, 20), limits = c(0, 100)) +
    labs(title = sprintf("%s \u00d7 %s", disp[a[1]], disp[a[2]]),
         x = "LD score",
         y = if (left) expression(Mean~z[1]%.%z[2]~"per bin") else NULL) +
    base_theme
}

p <- (mk(1) | mk(2) | mk(3)) / (mk(4) | mk(5) | mk(6)) +
     plot_layout(heights = c(1, 1))

tiff(file.path(OUT, "Fig2_LDSC_6panel.tiff"), width = 183, height = 110, units = "mm", res = 300,
     compression = "lzw", family = "sans", type = "windows", bg = "white")
print(p); dev.off()

svg(file.path(OUT, "Fig2_LDSC_6panel.svg"), width = 183 / 25.4, height = 110 / 25.4, family = "sans")
print(p); dev.off()

png(file.path(OUT, "Fig2_LDSC_6panel_preview.png"), width = 183, height = 110, units = "mm", res = 150,
    family = "sans", type = "windows", bg = "white")
print(p); dev.off()

cat("done (6 independent panels, x ticks on every panel)\n")
