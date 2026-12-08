# =====================================================================
# SUPERSEDED version of Fig S1: three Q-Q panels (MDD, PLACO, PTSD) in one patchwork figure.
# Ported from: <project>/fig/placo/FigS_QQ.R (version of 2026-11-25)
#
# Inputs : <figS_loci.placo_results_full> (columns p1, p2, p_placo)
# Outputs: results/figures/figS_loci/legacy/FigS_QQ.tiff, FigS_QQ_preview.png
# Config : figS_loci.placo_results_full
# Changes: paths and the text of one error message. Not used for the final figure.
# Run from the folder legacy/:  Rscript FigS_QQ.R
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
#  FigS_QQ  PLACO Q-Q 图（Gong eFigure2 对应）
#  三面板：A GWAS of MDD (p1) | B PLACO (p_placo) | C GWAS of PTSD (p2)
#  x = Expected -log10(P)，y = Observed -log10(P)，灰带 = 逐点 95% 置信带
#  λGC（基因组控制因子）用全量 6,272,634 SNP 计算，与显示抽稀无关
#  Arial(sans) 8 pt；183 × 68 mm；PNG 600 dpi + TIFF 300 dpi
#  运行目录：fig/PLACO（中文路径 GBK 坑，一律相对路径）
# =====================================================================
library(data.table)
library(ggplot2)
library(patchwork)

TSV <- P("figS_loci.placo_results_full")
if (!file.exists(TSV)) stop("PLACO results file not found: ", TSV)
d <- fread(TSV, select = c("p1", "p2", "p_placo"))
n <- nrow(d)
cat("SNPs:", n, "\n")

lam <- function(p) {
  ch <- qchisq(1 - pmin(pmax(p, 1e-300), 1 - 1e-16), df = 1)
  median(ch) / qchisq(0.5, df = 1)
}
L <- c(MDD = lam(d$p1), PLACO = lam(d$p_placo), PTSD = lam(d$p2))
cat("lambdaGC:", sprintf("%s=%.3f", names(L), L), "\n")

pt <- 1 / .pt
theme_qq <- theme_classic(base_size = 8, base_family = "sans") +
  theme(axis.text  = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 8),
        axis.line  = element_line(linewidth = 1 * pt, colour = "black"),
        axis.ticks = element_line(linewidth = 1 * pt, colour = "black"),
        plot.title = element_text(size = 8, face = "bold", hjust = 0.5,
                                  margin = margin(b = 1, unit = "mm")),
        plot.margin = margin(2, 2.5, 2, 2.5, "mm"))

# 置信带：按期望 -log10P 网格，用二项分位数算（比 Beta 分位数数值稳定）
xs <- c(seq(0, 2, by = 0.1), seq(2.2, 5, by = 0.2))
pe <- 10^(-xs)
band <- data.table(
  exp = xs,
  lo  = -log10(pmax(qbinom(0.975, n, pe), 1) / (n + 1)),
  hi  = -log10(pmax(qbinom(0.025, n, pe), 1) / (n + 1)))
# 带的上沿要画在"观测"侧，取较大者为上
band[, `:=`(ylo = pmin(lo, hi), yhi = pmax(lo, hi))]

mkqq <- function(p, ttl, col) {
  o <- sort(p)
  obs <- -log10(pmax(o, 1e-300))
  ex  <- -log10(seq_len(n) / (n + 1))
  set.seed(1)
  keep <- obs >= 2 | runif(n) < 0.02          # 信号点全留 + 2% 背景（显示用）
  gg <- data.table(ex = ex[keep], obs = obs[keep])
  ggplot(gg, aes(ex, obs)) +
    geom_ribbon(data = band, aes(x = exp, ymin = ylo, ymax = yhi),
                inherit.aes = FALSE, fill = "grey80", alpha = 0.75) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                colour = "grey30", linewidth = 0.4 * pt) +
    geom_point(shape = 16, size = 0.25, colour = col, alpha = 0.5) +
    coord_cartesian(xlim = c(0, NA), ylim = c(0, NA)) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.06, vjust = 1.6,
             size = 8 / .pt, family = "sans",
             label = sprintf("lambda[GC] == %.3f", L[[ttl]]), parse = TRUE) +
    labs(title = ttl, x = expression(Expected~~-log[10](P)),
         y = expression(Observed~~-log[10](P))) +
    theme_qq
}

p <- mkqq(d$p1, "MDD", "#454545") |
     mkqq(d$p_placo, "PLACO", "#0098B6") |
     mkqq(d$p2, "PTSD", "#454545")

png(file.path(OUT, "FigS_QQ_preview.png"), width = 183, height = 68, units = "mm", res = 300,
    family = "sans", type = "windows", bg = "white")
print(p); dev.off()
tiff(file.path(OUT, "FigS_QQ.tiff"), width = 183, height = 68, units = "mm", res = 300,
     compression = "lzw", family = "sans", type = "windows", bg = "white")
print(p); dev.off()
cat("done\n")
