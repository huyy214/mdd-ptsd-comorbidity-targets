# =====================================================================
# Fig 3 A-C (three Manhattan tracks, PNG 600 dpi) and the 25 LocusCompare panels (SVG + PNG).
# Ported from: <project>/fig/placo/Fig3_panels.R (version of 2026-11-27; the script of the final panels)
#
# Inputs : <fig3.placo_results_full> (PLACO table, 6,272,634 variants) for the tracks
#        : data/figures/fig3/fuma_loci.tsv, key_shared_snvs.tsv (markers of the PLACO track)
#        : data/figures/fig3/fig3_lc_data.tsv (LocusCompare panels; 8 go into Fig 3 D-K, 17 into Fig S2)
# Outputs: results/figures/fig3/Fig3_track_{MDD,PLACO,PTSD}.png (Fig 3 A-C)
#        : results/figures/fig3/Fig3_LC_<i>_<chr>_<end>.svg / .png, i = 1..25 (see README for the panel map)
# Config : fig3.placo_results_full
# Changes: paths only. The SVG device is the base svg() of the original, not svglite.
# Run from this folder:  Rscript 04_fig3_panels.R          Rscript 04_fig3_panels.R PLACO   (one track: MDD | PLACO | PTSD)
# =====================================================================

.local <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
.here <- dirname(normalizePath(.local, mustWork = TRUE))
while (!file.exists(file.path(.here, "_common", "repo_config.R"))) .here <- dirname(.here)
source(file.path(.here, "_common", "repo_config.R"), encoding = "UTF-8")

# ---- port block: paths only (everything below 'end of port block' is the original code) ----
invisible(data.table::setDTthreads(1))                # single-threaded run
OUT  <- file.path(REPO, "results", "figures", STEP)
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
DATA <- file.path(REPO, "data", "figures", STEP)       # committed figure source tables
SCRATCH <- file.path(P("scratch"), "figures", STEP)     # large intermediates
dir.create(SCRATCH, recursive = TRUE, showWarnings = FALSE)
# ---- end of port block ----

# =====================================================================
#  Fig3 分面板导出（2026-11-24，PPT 拼装路线）
#   3 条曼哈顿轨（183 mm 宽 × 30/31/34 mm）+ 25 张 LocusCompare（43×42 mm）
#   LocusCompare：X = MDD -log10P，Y = PTSD -log10P，点色 = 与 index SNP
#   的 LD r2 渐变（灰->金->橙->红->深红），虚线 y=x，标题两行（坐标 + PP）
#   面板字母不入图——PPT 文本框单独放。输出 SVG（矢量）+ PNG（600 dpi）
#   字体（2026-11-27 按绘图标准复核）：全图 Arial 8 pt；PLACO 轨的图例文字 10 pt（图例刻度，原 8 pt）
#   用法：Rscript Fig3_panels.R            -> 全部（3 轨 + 25 LC）
#         Rscript Fig3_panels.R PLACO      -> 只重出 PLACO 轨
#   运行目录：fig/placo（数据用相对路径，避开中文路径 GBK 坑）
# =====================================================================
library(ggplot2)
library(data.table)

ONLY <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else ""
windowsFonts(Arial = windowsFont("Arial"))

pt <- 1 / .pt
FS_BODY <- 8; FS_LEGEND <- 10
base_theme <- theme_classic(base_size = FS_BODY, base_family = "Arial") +
  theme(axis.text  = element_text(size = FS_BODY, colour = "black", family = "Arial"),
        axis.title = element_text(size = FS_BODY, family = "Arial"),
        axis.line  = element_line(linewidth = 1 * pt, colour = "black"),
        axis.ticks = element_line(linewidth = 1 * pt, colour = "black"),
        plot.title = element_text(size = FS_BODY, face = "bold", hjust = 0.5, family = "Arial",
                                  margin = margin(b = 0.5, unit = "mm")),
        plot.margin = margin(2, 3, 2, 3, "mm"),
        legend.position = "none")

## ---------------- 1) 三条曼哈顿轨 ----------------
d <- fread(P("fig3.placo_results_full"),
           select = c("rsid", "chr", "pos", "p1", "p2", "p_placo"))
loc <- fread(file.path(DATA, "fuma_loci.tsv"))
key <- fread(file.path(DATA, "key_shared_snvs.tsv"))

setorder(d, chr, pos)
GAP <- 5e6   # 2026-11-24: 10Mb->5Mb, 末端小染色体区更紧凑
base <- d[, .(m = max(pos)), by = chr][order(chr)]
base[, off := cumsum(as.numeric(m) + GAP) - (as.numeric(m) + GAP)]
d[base, on = "chr", x := pos + i.off]
mids <- base[, .(chr, mid = off + m / 2)]

d[, l1 := -log10(pmax(p1, 1e-300))]
d[, l2 := -log10(pmax(p2, 1e-300))]
d[, lp := -log10(pmax(p_placo, 1e-300))]
d[, grp := factor(chr %% 2)]
d[, m30 := rsid %chin% loc$lead_rsid]
key[, chr := as.integer(sub(":.*", "", locus))]
key[, st  := as.integer(sub("-.*", "", sub("^\\d+:", "", locus)))]
key[loc, on = c("chr", "st" = "start"), lead := i.lead_rsid]
key[, mark_rsid := fifelse(best_shared_snp %chin% d$rsid, best_shared_snp, lead)]
d[, m22 := rsid %chin% key$mark_rsid]

set.seed(42)
keep <- d[, l1 >= 2 | l2 >= 2 | lp >= 2 | sample(.N) < .N * 0.02]
d <- d[keep]
cat("manhattan rows after thinning:", nrow(d), "\n")

GREY <- c("#454545", "#9E9E9E"); TEAL <- c("#0098B6", "#8FC9DE")

mktrack <- function(ycol, ylim, ttl, cols, marks = FALSE, xlab = FALSE) {
  g <- ggplot(d, aes(x = x)) +
    geom_point(aes(y = .data[[ycol]], colour = grp), shape = 16, size = 0.25, alpha = 0.8,
               show.legend = FALSE) +
    scale_colour_manual(values = c(`0` = cols[1], `1` = cols[2])) +
    geom_hline(yintercept = -log10(5e-8), linetype = "dashed",
               colour = "grey35", linewidth = 0.3 * pt) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(ylim = c(0, ylim)) +
    labs(title = ttl, y = expression(-log[10](P)),
         x = if (xlab) "Chromosome" else NULL) +
    base_theme
  g <- g + scale_x_continuous(breaks = mids$mid, labels = if (xlab) mids$chr else NULL,
                              expand = expansion(mult = 0.005))
  if (!xlab) g <- g + theme(axis.text.x = element_blank())
  if (marks) {
    g <- g +
      annotation_custom(grid::rectGrob(x = 0.015, y = 0.985, width = 0.50, height = 0.13,
                                       just = c("left", "top"),
                                       gp = grid::gpar(col = NA, fill = "white", alpha = 0.85)),
                        xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf)
    g <- g +
      geom_point(data = d[m30 == TRUE],
                 aes(x = x, y = .data[[ycol]], shape = "Lead SNV of independent loci"),
                 size = 1.0, colour = "black") +
      geom_point(data = d[m22 == TRUE],
                 aes(x = x, y = .data[[ycol]], shape = "SNV of colocalized loci"),
                 size = 1.0, colour = "#F08072") +
      scale_shape_manual(values = c("Lead SNV of independent loci" = 18,
                                    "SNV of colocalized loci" = 16), guide = "legend") +
      guides(shape = guide_legend(override.aes = list(size = 2, alpha = 1))) +
      theme(legend.position = "top", legend.direction = "horizontal",
            legend.title = element_blank(),
            legend.text = element_text(size = FS_LEGEND, family = "Arial", colour = "black"),
            legend.key = element_blank(),
            legend.background = element_rect(fill = "white", colour = NA),
            legend.margin = margin(1, 1, 1, 1, "mm"),
            legend.box.margin = margin(0, 0, 0, 0)) +
      annotate("text", x = -Inf, y = Inf, hjust = -0.02, vjust = 1.6,
               label = "1,985 pleiotropic SNVs \u2192 30 independent loci \u2192 22 colocalized",
               size = FS_BODY / .pt, family = "Arial")
  }
  g
}

export <- function(p, file, wmm, hmm, res, do_svg = TRUE) {
  if (do_svg) {
    svg(file.path(OUT, paste0(file, ".svg")), width = wmm / 25.4, height = hmm / 25.4, family = "Arial")
    print(p); dev.off()
  }
  png(file.path(OUT, paste0(file, ".png")), width = wmm, height = hmm, units = "mm", res = res,
      family = "Arial", type = "windows", bg = "white")
  print(p); dev.off()
}

# tracks stay PNG: ~550,000 points each make an SVG of tens of MB (see 说明.md)
if (ONLY %in% c("", "MDD"))    export(mktrack("l1", 18.5, "GWAS of MDD",  GREY),               "Fig3_track_MDD",  179, 30, 600, do_svg = FALSE)
if (ONLY %in% c("", "PLACO"))  export(mktrack("lp", 14.2, "PLACO",        TEAL, marks = TRUE), "Fig3_track_PLACO", 179, 31, 600, do_svg = FALSE)
if (ONLY %in% c("", "PTSD"))   export(mktrack("l2", 16.0, "GWAS of PTSD", GREY, xlab = TRUE),  "Fig3_track_PTSD", 179, 34, 600, do_svg = FALSE)
if (nzchar(ONLY)) { cat("done: track", ONLY, "\n"); quit(save = "no") }

## ---------------- 2) 25 张 LocusCompare ----------------
lc <- fread(file.path(DATA, "fig3_lc_data.tsv"))
meta <- lc[, .(n = .N), by = .(locus, cls, featured, pp, index_snp)]

mk_lc <- function(s, m) {
  chr_n <- as.integer(sub(":.*", "", m$locus))
  st <- as.numeric(sub("-.*", "", sub("^\\d+:", "", m$locus))) / 1e6
  en <- as.numeric(sub(".*-", "", m$locus)) / 1e6
  ttl1 <- sprintf("chr%d:%.2f-%.2f Mb", chr_n, st, en)
  ttl2 <- if (m$cls == "H4") sprintf("PP.H4 = %.2f", m$pp) else sprintf("PP.H3 = %.2f", m$pp)
  ggplot(s, aes(x = -log10(pmax(p_mdd, 1e-300)), y = -log10(pmax(p_ptsd, 1e-300)))) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey55") +
    geom_point(aes(colour = r2), shape = 16, size = 0.5, alpha = 0.85) +
    geom_point(data = s[rsid == m$index_snp], shape = 21, colour = "black",
               fill = NA, stroke = 0.5 * pt, size = 1.6) +
    scale_colour_gradientn(colours = c("grey75", "#F7DC6F", "#E67E22", "#CB4335", "#7B241C"),
                           values = c(0, 0.2, 0.5, 0.8, 1), limits = c(0, 1)) +
    labs(title = paste(ttl1, ttl2, sep = "\n"),
         x = "MDD -log10(P)", y = "PTSD -log10(P)") +
    base_theme +
    theme(plot.title = element_text(size = 8, face = "bold", hjust = 0.5, lineheight = 1.1))
}

for (i in seq_len(nrow(meta))) {
  m <- meta[i]
  s <- lc[locus == m$locus]
  f <- sprintf("Fig3_LC_%d_%s_%s", i, sub(":.*", "", m$locus),
               sub(".*-(.*)", "\\1", m$locus))
  export(mk_lc(s, m), f, 43, 42, 600)
}
cat("done:", nrow(meta), "LC panels + 3 tracks\n")
