# =====================================================================
# Fig S1: five Q-Q plots A-E (MDD, PLACO, PTSD, AMD, cataract), PNG 600 dpi, 55 x 50 mm each.
# Ported from: <project>/fig/placo/FigS_QQ_panels.R (version of 2026-11-27; the script of the final panels)
#
# Inputs : <tools.ldsc_run_dir>/{MDD,PTSD,AMD,CATARACT}.sumstats.gz (Z of the munged HapMap3 variants)
#        : <figS_loci.placo_results_full> (column p_placo, 6,272,634 variants)
# Outputs: results/figures/figS_loci/FigS_QQ_<A..E>.png (letters are text boxes of the board)
# Config : tools.ldsc_run_dir
#        : figS_loci.placo_results_full
# Changes: paths and the text of one error message.
# Run from this folder:  Rscript 01_figS_QQ_panels.R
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
#  FigS_QQ panel exports (supplementary material): five Q-Q panels.
#    A GWAS of MDD | B PLACO | C GWAS of PTSD | D GWAS of AMD | E GWAS of Cataract
#  The four GWAS panels use the munged sumstats (Z -> p); n and lambda match Table S2 of the paper.
#  The PLACO panel uses p_placo of the full results (6.27M, computed separately).
#  Shared axes (x 0-7 / y 0-30) for cross-panel comparison; the strongest AMD signal exceeds 30 (stated in the caption).
#  Fonts (checked 2026-11-27 against the plotting standard): Arial 8 pt throughout (including the "n = ..." line, formerly 7 pt);
#    each panel 55 x 50 mm, PNG 600 dpi (too many points for SVG, as with the Manhattan tracks).
#  Run from this folder.
# =====================================================================
library(data.table)
library(ggplot2)

RUN <- P("tools.ldsc_run_dir")  # munged summary statistics <trait>.sumstats.gz
PLACO_TSV <- P("figS_loci.placo_results_full")
if (!file.exists(PLACO_TSV)) stop("PLACO results file not found: ", PLACO_TSV)

windowsFonts(Arial = windowsFont("Arial"))

lam <- function(p) {
  ch <- qchisq(1 - pmin(pmax(p, 1e-300), 1 - 1e-16), df = 1)
  median(ch) / qchisq(0.5, df = 1)
}

get_p_gwas <- function(t) {
  d <- fread(sprintf("%s/%s.sumstats.gz", RUN, t), select = c("SNP", "Z"))
  d <- d[!is.na(Z)]
  2 * pnorm(-abs(d$Z))
}

FS_BODY <- 8    # axis ticks / titles / in-panel text
pt <- 1 / .pt
theme_qq <- theme_classic(base_size = FS_BODY, base_family = "Arial") +
  theme(axis.text  = element_text(size = FS_BODY, colour = "black", family = "Arial"),
        axis.title = element_text(size = FS_BODY, family = "Arial"),
        axis.line  = element_line(linewidth = 1 * pt, colour = "black"),
        axis.ticks = element_line(linewidth = 1 * pt, colour = "black"),
        plot.title = element_text(size = FS_BODY, face = "bold", hjust = 0.5, family = "Arial",
                                  margin = margin(b = 1, unit = "mm")),
        plot.margin = margin(2, 2.5, 2, 2.5, "mm"))

XLIM <- 7; YLIM <- 30

# lambdaGC display values follow Table S2 (the LDSC logs) to avoid a second set of numbers;
# the PLACO panel has no Table S2 entry and keeps the value computed here (0.914).
T1_LAMBDA <- c("GWAS of MDD" = 1.467, "GWAS of PTSD" = 1.432,
               "GWAS of AMD" = 1.028, "GWAS of Cataract" = 1.121)

mkqq <- function(p, ttl, col, setseed = 1) {
  n <- length(p)
  o <- sort(p)
  obs <- -log10(pmax(o, 1e-300))
  ex  <- -log10(seq_len(n) / (n + 1))
  set.seed(setseed)
  keep <- obs >= 2 | runif(n) < 0.02
  gg <- data.table(ex = ex[keep], obs = obs[keep])
  # 95% binomial confidence band
  xs <- c(seq(0, 2, by = 0.1), seq(2.2, XLIM, by = 0.2))
  pe <- 10^(-xs)
  band <- data.table(exp = xs,
                     lo = -log10(pmax(qbinom(0.975, n, pe), 1) / (n + 1)),
                     hi = -log10(pmax(qbinom(0.025, n, pe), 1) / (n + 1)))
  band[, `:=`(ylo = pmin(lo, hi), yhi = pmax(lo, hi))]
  L <- lam(p)
  Ldisp <- if (!is.na(T1_LAMBDA[ttl])) unname(T1_LAMBDA[ttl]) else L
  cat(sprintf("%-18s n=%9d  lambdaGC=%.4f (displayed: %.3f)\n", ttl, n, L, Ldisp))
  ggplot(gg, aes(ex, obs)) +
    geom_ribbon(data = band, aes(x = exp, ymin = ylo, ymax = yhi),
                inherit.aes = FALSE, fill = "grey82", alpha = 0.8) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                colour = "grey30", linewidth = 0.4 * pt) +
    geom_point(shape = 16, size = 0.25, colour = col, alpha = 0.5) +
    coord_cartesian(xlim = c(0, XLIM), ylim = c(0, YLIM)) +
    annotate("text", x = 0.15, y = YLIM * 0.96, hjust = 0, vjust = 1,
             size = FS_BODY / .pt, family = "Arial", lineheight = 1.1,
             label = sprintf("lambda[GC] == %.3f", Ldisp), parse = TRUE) +
    annotate("text", x = 0.15, y = YLIM * 0.86, hjust = 0, vjust = 1,
             size = FS_BODY / .pt, family = "Arial",
             label = sprintf("n = %s", format(n, big.mark = ","))) +
    labs(title = ttl, x = expression(Expected~~-log[10](P)),
         y = expression(Observed~~-log[10](P))) +
    theme_qq
}

panels <- list(
  A = list(p = get_p_gwas("MDD"),      ttl = "GWAS of MDD",      col = "#454545"),
  B = list(p = NULL,                    ttl = "PLACO",            col = "#0098B6"),
  C = list(p = get_p_gwas("PTSD"),     ttl = "GWAS of PTSD",     col = "#454545"),
  D = list(p = get_p_gwas("AMD"),      ttl = "GWAS of AMD",      col = "#454545"),
  E = list(p = get_p_gwas("CATARACT"), ttl = "GWAS of Cataract", col = "#454545"))

panels$B$p <- fread(PLACO_TSV, select = "p_placo")$p_placo

W <- 55 / 25.4; H <- 50 / 25.4          # 55 x 50 mm board slots
for (k in names(panels)) {
  s <- panels[[k]]
  p <- mkqq(s$p, s$ttl, s$col)
  f <- sprintf("FigS_QQ_%s", k)
  # PNG 600 dpi, as for the Manhattan tracks: these plots carry 10^4-10^5 points and the
  # SVG of a single panel runs to 5-30 MB (tested 2026-11-27), which PowerPoint cannot handle.
  png(file.path(OUT, paste0(f, ".png")), width = 55, height = 50, units = "mm", res = 600,
      family = "Arial", type = "windows", bg = "white")
  print(p); dev.off()
  cat("exported", f, "(png 600 dpi)\n")
}
cat("done: 5 panels\n")
