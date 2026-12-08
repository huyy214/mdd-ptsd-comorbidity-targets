# =====================================================================
# SUPERSEDED single-panel Q-Q plot of the PLACO test (90 x 90 mm).
# Ported from: <project>/fig/placo/Fig_PLACO_QQ.R (version of 2026-11-25)
#
# Inputs : <figS_loci.placo_results_full> (column p_placo)
# Outputs: results/figures/figS_loci/legacy/Fig_PLACO_QQ.png, Fig_PLACO_QQ.tiff
# Config : figS_loci.placo_results_full
# Changes: paths only. Not used for the final figure.
# Run from the folder legacy/:  Rscript Fig_PLACO_QQ.R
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

# PLACO Q-Q plot (as Gong eFigure2, single panel).
# x = -log10(expected uniform quantile), y = -log10(observed p_placo)
# red line y=x; grey band = 95% CI (order statistics, beta distribution, coarse grid); lambdaGC annotated.
# background thinning: keep all -log10P >= 2 plus a 2% sample (the Q-Q shape is set by the quantiles, unaffected).
# output: PNG 600 dpi + TIFF 300 dpi, 90 x 90 mm, Arial 8 pt.
library(data.table)
library(ggplot2)

d <- fread(P("figS_loci.placo_results_full"), select = "p_placo")
p <- pmax(pmin(d$p_placo, 1 - 1e-300), 1e-300)   # a few p overflow above 1, clamp.
n <- length(p)

# lambda (median chi2 inflation)
lmb <- median(qchisq(1 - p, 1)) / qchisq(0.5, 1)

obs <- sort(-log10(pmax(p, 1e-300)))
exp_ <- -log10(ppoints(n, a = 0.5))

# display thinning (subset after sorting, the Q-Q line is unchanged).
keep <- obs >= 2 | (seq_len(n) %% 50 == 0)
dat <- data.table(x = exp_[keep], y = obs[keep])

# 95% CI on a coarse grid (~500 x positions).
gx <- seq(min(exp_), max(exp_), length.out = 500)
k <- round((n + 1) * 10^-gx)
lo <- -log10(qbeta(0.025, k, n + 1 - k))
hi <- -log10(qbeta(0.975, k, n + 1 - k))
band <- data.table(x = gx, lo = lo, hi = hi)

pt <- 1 / .pt
g <- ggplot() +
  geom_ribbon(data = band, aes(x = x, ymin = lo, ymax = hi),
              fill = "grey85", alpha = 0.6) +
  geom_point(data = dat, aes(x, y), shape = 16, size = 0.3,
             colour = "#0098B6", alpha = 0.5) +
  geom_abline(slope = 1, intercept = 0, colour = "#D62728",
              linewidth = 0.5 * pt, linetype = "dashed") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.6,
           label = sprintf("lambda[GC] == %.3f", lmb), parse = TRUE,
           size = 8 / .pt, family = "sans") +
  labs(x = expression(Expected~-log[10](P)),
       y = expression(Observed~-log[10](P)),
       title = "PLACO (MDD \u00d7 PTSD)") +
  coord_fixed() +
  theme_classic(base_size = 8, base_family = "sans") +
  theme(axis.text  = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 8),
        axis.line  = element_line(linewidth = 1 * pt, colour = "black"),
        axis.ticks = element_line(linewidth = 1 * pt, colour = "black"),
        plot.title = element_text(size = 8, face = "bold", hjust = 0.5),
        plot.margin = margin(3, 3, 3, 3, "mm"))

png(file.path(OUT, "Fig_PLACO_QQ.png"), width = 90, height = 90, units = "mm", res = 600,
    family = "sans", type = "windows", bg = "white")
print(g); dev.off()

tiff(file.path(OUT, "Fig_PLACO_QQ.tiff"), width = 90, height = 90, units = "mm", res = 300,
     compression = "lzw", family = "sans", type = "windows", bg = "white")
print(g); dev.off()

cat(sprintf("n = %d SNPs | lambda_GC = %.3f | max -log10(P) = %.2f\n",
            n, lmb, max(obs)))
